#include "path_tempo/Planner.h"

#include "BoundaryRefinement.h"
#include "Spatial.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <format>
#include <initializer_list>
#include <numeric>
#include <optional>
#include <utility>

#include <ruckig/ruckig.hpp>

namespace path_tempo {
    namespace {
        // Eight extra forward/backward passes let endpoint reductions propagate
        // beyond the theoretical two passes per piece before convergence testing.
        constexpr std::size_t REACHABILITY_EXTRA_PASSES = 8;
        // Fifty-two bisections span the significand precision of a double.
        constexpr unsigned VELOCITY_BISECTION_ITERATIONS = 52;
        // Safeguarded Halley inversion normally converges in a few steps. If it
        // does not, forty bisections retain the old near-machine resolution.
        constexpr unsigned STATION_TIME_HALLEY_ITERATIONS = 12;
        constexpr unsigned STATION_TIME_INVERSION_MAXIMUM_ITERATIONS = 52;
        constexpr double STATION_TIME_INVERSION_EPSILON_MULTIPLIER = 8.0;
        // Values at this scale are below useful double-precision resolution for
        // the planner's subtraction and polynomial-extremum calculations.
        constexpr double NUMERICAL_ZERO_TOLERANCE = 1e-15;
        // Preserve a small amount of piece length so a reachability estimate is
        // conservative when the resulting boundary is materialized by Ruckig.
        constexpr double REACHABILITY_ABSOLUTE_DISTANCE_MARGIN = 1e-12;
        constexpr double REACHABILITY_RELATIVE_DISTANCE_MARGIN = 1e-6;
        // Constraint comparisons allow relative roundoff from coupled polynomial
        // evaluation without accepting a materially over-limit state.
        constexpr double CONSTRAINT_RELATIVE_TOLERANCE = 1e-10;
        // Ruckig can leave a tiny negative residual when its phase durations are
        // summed independently. Positive phases are always retained.
        constexpr double NEGATIVE_PHASE_DURATION_TOLERANCE = 1e-12;
        // Ruckig endpoint reconstruction accumulates error with distance and
        // speed, so validation uses both an absolute floor and relative term.
        constexpr double TRANSITION_ABSOLUTE_TOLERANCE = 1e-12;
        constexpr double TRANSITION_DISTANCE_RELATIVE_TOLERANCE = 1e-9;
        constexpr double TRANSITION_VELOCITY_RELATIVE_TOLERANCE = 1e-10;
        // Reachability passes stop once further boundary-speed changes are below
        // meaningful solver resolution; fixed endpoints get a slightly looser test.
        constexpr double REACHABILITY_CONVERGENCE_TOLERANCE = 1e-11;
        constexpr double FIXED_ENDPOINT_REACHABILITY_TOLERANCE = 1e-10;
        // Time scales within one part per billion of unity are numerical noise.
        constexpr double CORRECTION_SIGNIFICANCE_TOLERANCE = 1e-9;
        // Add 1% when a sampled violation is real so the next solve lands inside
        // the feasible region instead of repeating at the same numerical boundary.
        constexpr double CORRECTION_SAFETY_FACTOR = 1.01;
        // Limit the proposed difference between a boundary acceleration and a
        // piece's average acceleration to a conservative fraction of the
        // jerk-limited change available during its crossing time.
        constexpr double SLACK_TENT_FRACTION = 1.0 / 16.0;
        // At the acceleration bound the jerk tent must stay inside the bound,
        // so bang regions get only half the nominal slack.
        constexpr double SLACK_BOUND_FRACTION = 1.0 / 32.0;
        // Seeded slopes stay this fraction inside the acceleration limit so the
        // per-piece solver always has room to structure its jerk phases.
        constexpr double ACCELERATION_SEED_RESERVE = 1e-2;
        // Alternating Gauss-Seidel sweeps converge the slope-rate proposal;
        // the cap bounds the loop while leaving headroom for long runs of tiny
        // corner pieces to propagate the projection.
        constexpr std::size_t SLOPE_SMOOTHING_MAXIMUM_SWEEPS = 64;
        // Smoothing stops once the residual slope-rate violation is below
        // meaningful acceleration resolution.
        constexpr double SLOPE_SMOOTHING_CONVERGENCE_TOLERANCE = 1e-9;
        // Failed non-zero boundary-state proposals repeatedly retain sixty-five
        // percent of their weight toward the proposed profile. Extra rounds leave
        // room for those reductions to propagate along the complete path.
        constexpr std::size_t BOUNDARY_REPAIR_EXTRA_ROUNDS = 24;
        constexpr double BOUNDARY_REPAIR_MINIMUM_WEIGHT = 1.0 / (1u << 20);
        // Retaining sixty-five percent per repair step gives useful proposal
        // resolution without requiring the many exact solves of a finer decay.
        constexpr double BOUNDARY_REPAIR_WEIGHT_FACTOR = 0.65;
        // Alternating local refinements propagate improvements through the
        // look-ahead window. Six bisections resolve each boundary weight to
        // better than two percent of its remaining interval.
        constexpr std::size_t BOUNDARY_REFINEMENT_MAXIMUM_SWEEPS = 8;
        constexpr unsigned BOUNDARY_REFINEMENT_BISECTIONS = 6;
        constexpr double BOUNDARY_REFINEMENT_DURATION_TOLERANCE = 1e-12;
        constexpr double BOUNDARY_REFINEMENT_CONVERGENCE_TOLERANCE = 1e-2;
        constexpr std::size_t BOUNDARY_STATE_REFINEMENT_MAXIMUM_SWEEPS = 12;
        // Acceleration candidates inside this duration resolution are
        // equivalent. Prefer the smaller acceleration so insignificant timing
        // gains cannot introduce full-jerk micro-phases.
        constexpr double BOUNDARY_STATE_REFINEMENT_DURATION_RESOLUTION = 1e-6;

        double transitionDistanceTolerance(const double length) {
            return std::max(TRANSITION_ABSOLUTE_TOLERANCE, length * TRANSITION_DISTANCE_RELATIVE_TOLERANCE);
        }

        double stationTime(const CubicTimeSegment &segment, const double requestedDistance) {
            const auto from = segment.position(0.0);
            const auto to = segment.position(segment.duration);
            const auto distance = std::clamp(requestedDistance, from, to);

            if (distance == from) {
                return 0.0;
            }
            if (distance == to) {
                return segment.duration;
            }

            auto low = 0.0;
            auto high = segment.duration;
            auto time = segment.duration * (distance - from) / (to - from);
            const auto tolerance = STATION_TIME_INVERSION_EPSILON_MULTIPLIER * std::numeric_limits<double>::epsilon() * std::max(1.0, std::abs(distance));

            for (unsigned iteration = 0; iteration < STATION_TIME_INVERSION_MAXIMUM_ITERATIONS; ++iteration) {
                const auto position = segment.position(time);
                const auto error = position - distance;

                if (std::abs(error) <= tolerance) {
                    return time;
                }

                if (error < 0.0) {
                    low = time;
                } else {
                    high = time;
                }

                const auto velocity = segment.velocity(time);
                // Halley's correction uses both derivatives of the cubic.
                // Near rest or outside the bracket, bisect instead.
                const auto denominator = velocity * velocity - 0.5 * error * segment.acceleration(time);
                const auto trial = velocity > NUMERICAL_ZERO_TOLERANCE && denominator > 0 ? time - error * velocity / denominator : time;
                time = iteration < STATION_TIME_HALLEY_ITERATIONS && trial > low && trial < high ? trial : std::midpoint(low, high);
            }

            return std::midpoint(low, high);
        }
    }

    double velocityTransitionDistance(const double fromVelocity, const double toVelocity, const double acceleration, const double jerk) {
        const auto change = std::abs(toVelocity - fromVelocity);

        if (change <= NUMERICAL_ZERO_TOLERANCE) {
            return 0.0;
        }

        const auto threshold = acceleration * acceleration / jerk;
        const auto duration = change <= threshold ? 2.0 * std::sqrt(change / jerk) : change / acceleration + acceleration / jerk;

        return std::midpoint(fromVelocity, toVelocity) * duration;
    }

    // End-acceleration treatment used by the seeding distance models: Zero
    // pins acceleration to zero at the boundary; Free lets the model pick any
    // magnitude up to the acceleration limit.
    enum class EndAcceleration {
        Zero,
        Free,
    };

    // Minimum distance to raise velocity from fromVelocity to toVelocity
    // (toVelocity >= fromVelocity) under acceleration and jerk limits with the
    // given end-acceleration treatments.
    double acceleratingTransitionDistance(const double fromVelocity, const double toVelocity, const double acceleration, const double jerk, const EndAcceleration from, const EndAcceleration to) {
        const auto change = toVelocity - fromVelocity;

        if (change <= NUMERICAL_ZERO_TOLERANCE) {
            return 0.0;
        }

        if (from == EndAcceleration::Free && to == EndAcceleration::Free) {
            return (toVelocity * toVelocity - fromVelocity * fromVelocity) / (2.0 * acceleration);
        }

        if (from == EndAcceleration::Zero && to == EndAcceleration::Zero) {
            return velocityTransitionDistance(fromVelocity, toVelocity, acceleration, jerk);
        }

        const auto rampChange = acceleration * acceleration / (2.0 * jerk);
        const auto rampDuration = acceleration / jerk;

        if (from == EndAcceleration::Zero) {
            // Acceleration ramps up from zero, then holds at the limit.
            if (change >= rampChange) {
                const auto rampDistance = fromVelocity * rampDuration + acceleration * rampDuration * rampDuration / 6.0;
                const auto holdDuration = (change - rampChange) / acceleration;
                const auto holdEntry = fromVelocity + rampChange;

                return rampDistance + holdEntry * holdDuration + acceleration * holdDuration * holdDuration / 2.0;
            }

            const auto duration = std::sqrt(2.0 * change / jerk);

            return fromVelocity * duration + jerk * duration * duration * duration / 6.0;
        }

        // Acceleration holds at the limit, then ramps down to zero.
        if (change >= rampChange) {
            const auto holdDuration = (change - rampChange) / acceleration;
            const auto holdDistance = fromVelocity * holdDuration + acceleration * holdDuration * holdDuration / 2.0;
            const auto rampEntry = fromVelocity + acceleration * holdDuration;

            return holdDistance + rampEntry * rampDuration + acceleration * rampDuration * rampDuration / 3.0;
        }

        const auto peak = std::sqrt(2.0 * change * jerk);
        const auto duration = peak / jerk;

        return fromVelocity * duration + peak * duration * duration / 2.0 - jerk * duration * duration * duration / 6.0;
    }

    // Invert the symmetric zero-acceleration distance for a speed increase.
    double zeroBoundaryVelocity(const double velocity, const double distance, const double acceleration, const double jerk) {
        const auto rampChange = acceleration * acceleration / jerk;

        if (distance >= (2.0 * velocity + rampChange) * (acceleration / jerk)) {
            // With an acceleration plateau, complete the square in end speed.
            const auto offset = velocity - rampChange / 2.0;

            return std::sqrt(offset * offset + 2.0 * acceleration * distance) - rampChange / 2.0;
        }

        // Triangular acceleration: J*t^3 + 2*v*t = distance for ramp time t.
        // Cardano gives t = u - p/u. Factor the difference of cubes to
        // avoid subtracting nearly equal terms for short moves at speed.
        const auto scaled = distance / jerk;
        const auto p = (2.0 / 3.0) * velocity / jerk;
        const auto half = scaled / 2.0;
        const auto u = std::cbrt(half + std::sqrt(half * half + p * p * p));
        if (!(u > 0.0) || !std::isfinite(u)) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        const auto other = p / u;
        const auto time = scaled / (u * u + p + other * other);

        return velocity + jerk * time * time;
    }

    double reachableEndVelocity(const double fromVelocity, const double cap, const double length, const double acceleration, const double jerk, const EndAcceleration from, const EndAcceleration to) {
        if (cap <= fromVelocity) {
            return cap;
        }

        const auto available = std::max(0.0, length - std::max(REACHABILITY_ABSOLUTE_DISTANCE_MARGIN, length * REACHABILITY_RELATIVE_DISTANCE_MARGIN));
        const auto fits = [&](const double velocity) {
            return acceleratingTransitionDistance(fromVelocity, velocity, acceleration, jerk, from, to) <= available;
        };

        if (fits(cap)) {
            return cap;
        }

        auto low = fromVelocity;
        auto high = cap;

        if (from == EndAcceleration::Zero && to == EndAcceleration::Zero && available > 0.0) {
            // Verify the rounded root against the original distance model.
            // Only return a feasible speed with an infeasible upper neighbor.
            constexpr unsigned MAXIMUM_ROUNDING_STEPS = 6;
            auto trial = zeroBoundaryVelocity(fromVelocity, available, acceleration, jerk);

            for (unsigned step = 0; step < MAXIMUM_ROUNDING_STEPS && trial >= low && trial <= high; ++step) {
                if (fits(trial)) {
                    low = trial;
                    trial = std::nextafter(low, high);
                } else {
                    high = trial;
                    trial = std::nextafter(high, low);
                }

                if (trial == low || trial == high) {
                    return low;
                }
            }
        }

        // Mixed endpoints and poorly scaled roots retain bracketed inversion.
        for (unsigned iteration = 0; iteration < VELOCITY_BISECTION_ITERATIONS; ++iteration) {
            const auto middle = std::midpoint(low, high);

            if (fits(middle)) {
                low = middle;
            } else {
                high = middle;
            }
        }

        return low;
    }

    double reachableVelocity(const double fixedVelocity, const double cap, const double length, const double acceleration, const double jerk) {
        return reachableEndVelocity(fixedVelocity, cap, length, acceleration, jerk, EndAcceleration::Zero, EndAcceleration::Zero);
    }

    // Piece seeding data reduced to the scalar timing inputs.
    struct SeedPiece {
        double length = 0.0;
        double maximumVelocity = 0.0;
        double maximumAcceleration = 0.0;
        double maximumJerk = 0.0;
        double accelerationFraction = 1.0 - ACCELERATION_SEED_RESERVE;
    };

    // Acceleration bound applied while seeding so requested profiles stay
    // strictly inside the per-piece limit.
    double seedAcceleration(const SeedPiece &piece) {
        return piece.maximumAcceleration * piece.accelerationFraction;
    }

    // Highest deceleration slope a piece may end with: the per-piece solver
    // requires the peak velocity of the final jerk ramp, v + a^2/(2j), to stay
    // under the velocity cap, so |slope| <= sqrt(2 j (vMax - v)).
    double decelerationSlopeCap(const SeedPiece &piece, const double endVelocity) {
        return std::sqrt(2.0 * piece.maximumJerk * std::max(piece.maximumVelocity - endVelocity, 0.0));
    }

    // Forward/backward boundary-velocity envelope for squared velocities under
    // the per-boundary end-acceleration plan. Reductions alternate until they
    // reach the greatest fixed point of the per-piece reachability bounds.
    std::expected<std::vector<double>, PlanningError> boundaryVelocityEnvelope(const std::span<const SeedPiece> pieces, const std::span<const double> stationCaps, const std::span<const EndAcceleration> boundaryPlan, const BoundaryState &beginning, const BoundaryState &ending) {
        const auto stationCount = pieces.size() + 1;
        std::vector<double> squared(stationCount, 0.0);

        for (std::size_t station = 0; station < stationCount; ++station) {
            squared[station] = stationCaps[station] * stationCaps[station];
        }

        squared.front() = beginning.velocity * beginning.velocity;
        squared.back() = ending.velocity * ending.velocity;
        const auto reachabilityPasses = 2 * pieces.size() + REACHABILITY_EXTRA_PASSES;

        for (std::size_t pass = 0; pass < reachabilityPasses; ++pass) {
            auto maximumChange = 0.0;

            for (std::size_t pieceIndex = 0; pieceIndex < pieces.size(); ++pieceIndex) {
                const auto &piece = pieces[pieceIndex];
                const auto acceleration = seedAcceleration(piece);
                double reachable = 0.0;

                if (boundaryPlan[pieceIndex] == EndAcceleration::Free && boundaryPlan[pieceIndex + 1] == EndAcceleration::Free) {
                    reachable = std::min(std::sqrt(squared[pieceIndex] + 2.0 * acceleration * piece.length), stationCaps[pieceIndex + 1]);
                } else {
                    reachable = reachableEndVelocity(std::sqrt(squared[pieceIndex]), stationCaps[pieceIndex + 1], piece.length, acceleration, piece.maximumJerk, boundaryPlan[pieceIndex], boundaryPlan[pieceIndex + 1]);
                }

                if (pieceIndex + 1 == pieces.size()) {
                    if (reachable + FIXED_ENDPOINT_REACHABILITY_TOLERANCE < ending.velocity) {
                        return std::unexpected(PlanningError {.code = PlanningErrorCode::SolverFailure, .message = "fixed ending velocity is not forward reachable"});
                    }
                } else {
                    const auto reduced = std::min(squared[pieceIndex + 1], reachable * reachable);
                    maximumChange = std::max(maximumChange, squared[pieceIndex + 1] - reduced);
                    squared[pieceIndex + 1] = reduced;
                }
            }

            for (std::size_t pieceIndex = pieces.size(); pieceIndex-- > 0;) {
                const auto &piece = pieces[pieceIndex];
                const auto acceleration = seedAcceleration(piece);
                double reachable = 0.0;

                if (boundaryPlan[pieceIndex] == EndAcceleration::Free && boundaryPlan[pieceIndex + 1] == EndAcceleration::Free) {
                    reachable = std::min(std::sqrt(squared[pieceIndex + 1] + 2.0 * acceleration * piece.length), stationCaps[pieceIndex]);
                } else {
                    // Reverse time for deceleration, including both endpoint treatments.
                    reachable = reachableEndVelocity(std::sqrt(squared[pieceIndex + 1]), stationCaps[pieceIndex], piece.length, acceleration, piece.maximumJerk, boundaryPlan[pieceIndex + 1], boundaryPlan[pieceIndex]);
                }

                if (pieceIndex == 0) {
                    if (reachable + FIXED_ENDPOINT_REACHABILITY_TOLERANCE < beginning.velocity) {
                        return std::unexpected(PlanningError {.code = PlanningErrorCode::SolverFailure, .message = "fixed beginning velocity cannot reach the remaining path"});
                    }
                } else {
                    const auto reduced = std::min(squared[pieceIndex], reachable * reachable);
                    maximumChange = std::max(maximumChange, squared[pieceIndex] - reduced);
                    squared[pieceIndex] = reduced;
                }
            }

            if (maximumChange <= REACHABILITY_CONVERGENCE_TOLERANCE) {
                break;
            }
        }

        return squared;
    }

    // How far a proposed boundary acceleration may deviate from a piece's own
    // average acceleration. Exact feasibility is checked by Ruckig later.
    double pieceSlack(const SeedPiece &piece, const double slope, const double crossingTime) {
        const auto tent = piece.maximumJerk * crossingTime;
        const auto headroom = std::max(0.0, seedAcceleration(piece) - std::abs(slope));

        return std::min(tent * SLACK_TENT_FRACTION, headroom + tent * SLACK_BOUND_FRACTION);
    }

    // Smooths the squared-velocity envelope so adjacent piece-average
    // accelerations produce useful continuous boundary-acceleration proposals.
    // Interior boundary values move within their energy-consistent windows,
    // keeping the fixed end states and per-piece acceleration bounds intact.
    void smoothVelocityEnvelope(const std::span<const SeedPiece> pieces, const std::span<const double> stationCaps, const std::span<double> squared) {
        const auto pieceCount = pieces.size();
        const auto stationCount = pieceCount + 1;

        const auto smoothBoundary = [&](const std::size_t station) -> double {
            const auto &left = pieces[station - 1];
            const auto &right = pieces[station];
            const auto velocityLeft = std::sqrt(squared[station - 1]);
            const auto velocity = std::sqrt(squared[station]);
            const auto velocityRight = std::sqrt(squared[station + 1]);
            const auto slopeLeft = (squared[station] - squared[station - 1]) / (2.0 * left.length);
            const auto slopeRight = (squared[station + 1] - squared[station]) / (2.0 * right.length);
            const auto timeLeft = velocityLeft + velocity > NUMERICAL_ZERO_TOLERANCE ? 2.0 * left.length / (velocityLeft + velocity) : std::numeric_limits<double>::infinity();
            const auto timeRight = velocity + velocityRight > NUMERICAL_ZERO_TOLERANCE ? 2.0 * right.length / (velocity + velocityRight) : std::numeric_limits<double>::infinity();
            const auto rate = pieceSlack(left, slopeLeft, timeLeft) + pieceSlack(right, slopeRight, timeRight);
            const auto gap = slopeRight - slopeLeft;
            const auto violation = std::abs(gap) - rate;

            if (violation <= 0.0) {
                return 0.0;
            }

            const auto excess = gap - std::copysign(rate, gap);
            const auto adjusted = squared[station] + excess * (2.0 * left.length * right.length) / (left.length + right.length);

            // Keep the boundary inside the energy window shared with both
            // neighbors so per-piece acceleration bounds and caps survive.
            const auto floorLeft = std::max(0.0, squared[station - 1] - 2.0 * seedAcceleration(left) * left.length);
            const auto floorRight = std::max(0.0, squared[station + 1] - 2.0 * seedAcceleration(right) * right.length);
            const auto ceilLeft = squared[station - 1] + 2.0 * seedAcceleration(left) * left.length;
            const auto ceilRight = squared[station + 1] + 2.0 * seedAcceleration(right) * right.length;
            const auto lower = std::max(floorLeft, floorRight);
            const auto upper = std::min({stationCaps[station] * stationCaps[station], ceilLeft, ceilRight});

            if (lower > upper) {
                return violation;
            }

            const auto clamped = std::clamp(adjusted, lower, upper);
            squared[station] = clamped;

            return violation;
        };

        for (std::size_t sweep = 0; sweep < SLOPE_SMOOTHING_MAXIMUM_SWEEPS; ++sweep) {
            auto maximumViolation = 0.0;

            if (sweep % 2 == 0) {
                for (std::size_t station = 1; station + 1 < stationCount; ++station) {
                    maximumViolation = std::max(maximumViolation, smoothBoundary(station));
                }
            } else {
                for (std::size_t station = stationCount - 1; station-- > 1;) {
                    maximumViolation = std::max(maximumViolation, smoothBoundary(station));
                }
            }

            if (maximumViolation <= SLOPE_SMOOTHING_CONVERGENCE_TOLERANCE) {
                break;
            }
        }
    }

    // Proposes scalar boundary accelerations from the smoothed velocity-profile
    // slopes, clamped by the shared acceleration limit, cap-binding signs, and
    // the solver's peak-velocity reserves. Exact adjacent-piece feasibility is
    // established later by the transition solver.
    void assignBoundaryAccelerations(const std::span<const SeedPiece> pieces, const std::span<const double> squared, const std::span<BoundaryState> boundaries) {
        const auto stationCount = boundaries.size();

        for (std::size_t station = 1; station + 1 < stationCount; ++station) {
            const auto &left = pieces[station - 1];
            const auto &right = pieces[station];
            const auto velocity = std::sqrt(squared[station]);

            if (velocity <= NUMERICAL_ZERO_TOLERANCE) {
                // A full stop may neither accelerate into the next piece nor
                // decelerate out of the previous one.
                boundaries[station].acceleration = 0.0;
                continue;
            }

            const auto velocityLeft = std::sqrt(squared[station - 1]);
            const auto velocityRight = std::sqrt(squared[station + 1]);
            const auto slopeLeft = (squared[station] - squared[station - 1]) / (2.0 * left.length);
            const auto slopeRight = (squared[station + 1] - squared[station]) / (2.0 * right.length);
            const auto timeLeft = velocityLeft + velocity > NUMERICAL_ZERO_TOLERANCE ? 2.0 * left.length / (velocityLeft + velocity) : std::numeric_limits<double>::infinity();
            const auto timeRight = velocity + velocityRight > NUMERICAL_ZERO_TOLERANCE ? 2.0 * right.length / (velocity + velocityRight) : std::numeric_limits<double>::infinity();
            const auto slackLeft = pieceSlack(left, slopeLeft, timeLeft);
            const auto slackRight = pieceSlack(right, slopeRight, timeRight);
            const auto accelerationLimit = std::min(left.maximumAcceleration, right.maximumAcceleration);
            const auto lower = std::max({slopeLeft - slackLeft, slopeRight - slackRight, -accelerationLimit});
            const auto upper = std::min({slopeLeft + slackLeft, slopeRight + slackRight, accelerationLimit});
            const auto desired = 0.5 * (slopeLeft + slopeRight);
            auto acceleration = lower <= upper ? std::clamp(desired, lower, upper) : std::clamp(desired, -accelerationLimit, accelerationLimit);

            // A boundary riding on one adjacent piece's velocity cap may only
            // accelerate away from that piece's side.
            if (velocity >= left.maximumVelocity * (1.0 - CONSTRAINT_RELATIVE_TOLERANCE)) {
                acceleration = std::max(acceleration, 0.0);
            }

            if (velocity >= right.maximumVelocity * (1.0 - CONSTRAINT_RELATIVE_TOLERANCE)) {
                acceleration = std::min(acceleration, 0.0);
            }

            // The per-piece solver validates its target state's peak velocity
            // during the final jerk ramp against the piece velocity cap.
            if (acceleration < 0.0) {
                acceleration = std::max(acceleration, -decelerationSlopeCap(left, velocity) * (1.0 - CONSTRAINT_RELATIVE_TOLERANCE));
            }

            boundaries[station].acceleration = acceleration;
        }
    }

    // Conservative zero-acceleration boundary velocities used as the feasible
    // fallback floor for local repair.
    std::expected<std::vector<double>, PlanningError> conservativeVelocityFloor(const std::span<detail::ReachabilityCache> cache, const std::span<const SeedPiece> pieces, const std::span<const double> stationCaps, const BoundaryState &beginning, const BoundaryState &ending, const PathPlanningSettings &settings) {
        std::vector<double> stationVelocity(stationCaps.begin(), stationCaps.end());
        const auto reachabilityPasses = 2 * pieces.size() + REACHABILITY_EXTRA_PASSES;

        for (std::size_t pass = 0; pass < reachabilityPasses; ++pass) {
            auto maximumChange = 0.0;

            for (std::size_t pieceIndex = 0; pieceIndex < pieces.size(); ++pieceIndex) {
                settings.checkProgress(pieceIndex);
                const auto &piece = pieces[pieceIndex];
                const auto reachable = cache[pieceIndex].solve(stationVelocity[pieceIndex], std::min(stationCaps[pieceIndex + 1], piece.maximumVelocity), piece.length, piece.maximumAcceleration, piece.maximumJerk);

                if (pieceIndex + 1 == pieces.size()) {
                    if (reachable + FIXED_ENDPOINT_REACHABILITY_TOLERANCE < ending.velocity) {
                        return std::unexpected(PlanningError {.code = PlanningErrorCode::SolverFailure, .message = "fixed ending velocity is not forward reachable"});
                    }
                } else {
                    const auto reduced = std::min(stationVelocity[pieceIndex + 1], reachable);
                    maximumChange = std::max(maximumChange, stationVelocity[pieceIndex + 1] - reduced);
                    stationVelocity[pieceIndex + 1] = reduced;
                }
            }

            for (std::size_t pieceIndex = pieces.size(); pieceIndex-- > 0;) {
                settings.checkProgress(pieceIndex);
                const auto &piece = pieces[pieceIndex];
                const auto reachable = cache[pieceIndex].solve(stationVelocity[pieceIndex + 1], std::min(stationCaps[pieceIndex], piece.maximumVelocity), piece.length, piece.maximumAcceleration, piece.maximumJerk);

                if (pieceIndex == 0) {
                    if (reachable + FIXED_ENDPOINT_REACHABILITY_TOLERANCE < beginning.velocity) {
                        return std::unexpected(PlanningError {.code = PlanningErrorCode::SolverFailure, .message = "fixed beginning velocity cannot reach the remaining path"});
                    }
                } else {
                    const auto reduced = std::min(stationVelocity[pieceIndex], reachable);
                    maximumChange = std::max(maximumChange, stationVelocity[pieceIndex] - reduced);
                    stationVelocity[pieceIndex] = reduced;
                }
            }

            if (maximumChange <= REACHABILITY_CONVERGENCE_TOLERANCE) {
                break;
            }
        }

        return stationVelocity;
    }

    struct ScalarTransitionPlanner::Implementation {
        ruckig::InputParameter<1> input;
        ruckig::Ruckig<1> generator;
        ruckig::Trajectory<1> trajectory;
    };

    struct PathPlanner::Implementation {
        ScalarTransitionPlanner transitionPlanner;
        experimental::SpatialReachability reachability;
    };

    std::size_t ScalarTransition::size() const noexcept {
        return m_size;
    }

    bool ScalarTransition::empty() const noexcept {
        return m_size == 0;
    }

    double ScalarTransition::duration() const noexcept {
        auto result = 0.0;

        for (const auto &segment : *this) {
            result += segment.duration;
        }

        return result;
    }

    const CubicTimeSegment &ScalarTransition::front() const {
        assert(!empty());

        return m_segments.front();
    }

    const CubicTimeSegment &ScalarTransition::back() const {
        assert(!empty());

        return m_segments[m_size - 1];
    }

    const CubicTimeSegment &ScalarTransition::operator[](const std::size_t index) const {
        assert(index < m_size);

        return m_segments[index];

    }

    bool ScalarTransition::push(const CubicTimeSegment &segment) noexcept {
        if (m_size == CAPACITY) {
            return false;
        }

        m_segments[m_size++] = segment;

        return true;
    }

    ScalarTransitionPlanner::ScalarTransitionPlanner() : m_implementation(std::make_unique<Implementation>()) {
    }

    ScalarTransitionPlanner::~ScalarTransitionPlanner() = default;

    ScalarTransitionPlanner::ScalarTransitionPlanner(ScalarTransitionPlanner &&) noexcept = default;

    ScalarTransitionPlanner &ScalarTransitionPlanner::operator=(ScalarTransitionPlanner &&) noexcept = default;

    std::expected<ScalarTransition, PlanningError> ScalarTransitionPlanner::solve(const ScalarTransitionRequest &request) {
        return solveImpl(request, true);
    }

    std::expected<ScalarTransition, PlanningError> ScalarTransitionPlanner::solveSpeculative(const ScalarTransitionRequest &request) {
        return solveImpl(request, false);
    }

    std::expected<ScalarTransition, PlanningError> ScalarTransitionPlanner::solveImpl(const ScalarTransitionRequest &request, const bool detailedErrors) {
        const auto &from = request.beginning;
        const auto &to = request.ending;

        if (!std::isfinite(request.length) || !std::isfinite(from.velocity) || !std::isfinite(from.acceleration) || !std::isfinite(to.velocity) || !std::isfinite(to.acceleration) || !std::isfinite(request.maximumVelocity) || std::isnan(request.maximumAcceleration) || std::isnan(request.maximumJerk) || request.length <= 0.0 || from.velocity < 0.0 || to.velocity < 0.0 || request.maximumVelocity <= 0.0 || request.maximumAcceleration <= 0.0 || request.maximumJerk <= 0.0 || from.velocity > request.maximumVelocity * (1.0 + CONSTRAINT_RELATIVE_TOLERANCE) || to.velocity > request.maximumVelocity * (1.0 + CONSTRAINT_RELATIVE_TOLERANCE) || std::abs(from.acceleration) > request.maximumAcceleration * (1.0 + CONSTRAINT_RELATIVE_TOLERANCE) || std::abs(to.acceleration) > request.maximumAcceleration * (1.0 + CONSTRAINT_RELATIVE_TOLERANCE)) {
            return std::unexpected(PlanningError {
                .code = PlanningErrorCode::InvalidInput,
                .message = "local time law received invalid distance, state, or limits",
            });
        }

        if (std::isinf(request.maximumAcceleration)) {
            if (from.velocity != to.velocity || from.velocity <= 0.0 || from.acceleration != 0.0 || to.acceleration != 0.0) {
                return std::unexpected(PlanningError {
                    .code = PlanningErrorCode::InvalidInput,
                    .message = "unbounded-acceleration local time law requires equal positive speeds and zero acceleration",
                });
            }

            const auto duration = request.length / from.velocity;

            if (!std::isfinite(duration) || duration <= 0.0) {
                return std::unexpected(PlanningError {
                    .code = PlanningErrorCode::InvalidInput,
                    .message = "unbounded-acceleration local time law produced a non-positive or non-finite duration",
                });
            }

            ScalarTransition result;
            result.beginning = from;
            result.ending = to;
            result.push({
                .piece = request.piece,
                .duration = duration,
                .c0 = 0.0,
                .c1 = from.velocity,
            });

            return result;
        }

        auto &input = m_implementation->input;
        input.current_position = {0.0};
        input.current_velocity = {from.velocity};
        input.current_acceleration = {from.acceleration};
        input.target_position = {request.length};
        input.target_velocity = {to.velocity};
        input.target_acceleration = {to.acceleration};
        input.max_velocity = {request.maximumVelocity};
        input.max_acceleration = {request.maximumAcceleration};
        input.max_jerk = {request.maximumJerk};

        auto &trajectory = m_implementation->trajectory;

        if (m_implementation->generator.calculate(input, trajectory) != ruckig::Result::Working) {
            return std::unexpected(PlanningError {
                .code = PlanningErrorCode::SolverFailure,
                .message = detailedErrors ? std::format("Ruckig failed local position timing: length={} state (v={}, a={}) -> (v={}, a={}) limits v={} a={} j={}", request.length, from.velocity, from.acceleration, to.velocity, to.acceleration, request.maximumVelocity, request.maximumAcceleration, request.maximumJerk) : std::string {},
            });
        }

        const auto profiles = trajectory.get_profiles();
        const auto &profile = profiles.front().front();
        ScalarTransition result;
        result.beginning = from;
        result.ending = to;
        auto distance = 0.0;
        auto velocity = from.velocity;
        auto acceleration = from.acceleration;

        auto invalidPhase = false;
        const auto appendPhase = [&](const double duration, const double jerk) -> bool {
            if (!std::isfinite(duration) || !std::isfinite(jerk) || duration < -NEGATIVE_PHASE_DURATION_TOLERANCE) {
                invalidPhase = true;

                return false;
            }

            if (duration <= 0.0) {
                return true;
            }

            if (!result.push({
                .piece = request.piece,
                .duration = duration,
                .c0 = distance,
                .c1 = velocity,
                .c2 = acceleration / 2.0,
                .c3 = jerk / 6.0,
            })) {
                return false;
            }

            distance += velocity * duration + acceleration * duration * duration / 2.0 + jerk * duration * duration * duration / 6.0;
            velocity += acceleration * duration + jerk * duration * duration / 2.0;
            acceleration += jerk * duration;

            return true;
        };

        for (std::size_t phase = 0; phase < profile.brake.t.size(); ++phase) {
            if (!appendPhase(profile.brake.t[phase], profile.brake.j[phase])) {
                return std::unexpected(PlanningError {
                    .code = invalidPhase ? PlanningErrorCode::SolverFailure : PlanningErrorCode::CapacityExceeded,
                    .message = invalidPhase ? "Ruckig produced an invalid local phase" : "local time law exceeded its fixed phase capacity",
                });
            }
        }

        for (std::size_t phase = 0; phase < profile.t.size(); ++phase) {
            if (!appendPhase(profile.t[phase], profile.j[phase])) {
                return std::unexpected(PlanningError {
                    .code = invalidPhase ? PlanningErrorCode::SolverFailure : PlanningErrorCode::CapacityExceeded,
                    .message = invalidPhase ? "Ruckig produced an invalid local phase" : "local time law exceeded its fixed phase capacity",
                });
            }
        }

        if (!appendPhase(trajectory.get_duration() - result.duration(), 0.0)) {
            return std::unexpected(PlanningError {
                .code = invalidPhase ? PlanningErrorCode::SolverFailure : PlanningErrorCode::CapacityExceeded,
                .message = invalidPhase ? "Ruckig produced an invalid local phase" : "local time law exceeded its fixed phase capacity",
            });
        }

        const auto distanceTolerance = transitionDistanceTolerance(request.length);
        const auto velocityTolerance = std::max(TRANSITION_ABSOLUTE_TOLERANCE, request.maximumVelocity * TRANSITION_VELOCITY_RELATIVE_TOLERANCE);
        const auto accelerationTolerance = std::max(TRANSITION_ABSOLUTE_TOLERANCE, request.maximumAcceleration * TRANSITION_VELOCITY_RELATIVE_TOLERANCE);
        auto previousTime = 0.0;
        auto previousDistance = 0.0;

        for (std::size_t phase = 0; phase < result.size(); ++phase) {
            const auto &segment = result[phase];
            const auto time = previousTime + segment.duration;
            const auto phaseDistance = segment.position(segment.duration);
            const auto phaseVelocity = segment.velocity(segment.duration);
            const auto phaseAcceleration = segment.acceleration(segment.duration);

            if (!std::isfinite(time) || !std::isfinite(phaseDistance) || !std::isfinite(phaseVelocity) || !std::isfinite(phaseAcceleration) || phaseDistance < -distanceTolerance || phaseDistance > request.length + distanceTolerance || phaseVelocity < -velocityTolerance || time <= previousTime || phaseDistance < previousDistance - distanceTolerance) {
                return std::unexpected(PlanningError {
                    .code = PlanningErrorCode::NonMonotoneResult,
                    .message = detailedErrors ? std::format("Ruckig produced a non-monotone local path law at boundary {} of {}: time={} distance={} velocity={} acceleration={} previous time={} previous distance={} length={} distance tolerance={} velocity tolerance={}", phase + 1, result.size() + 1, time, phaseDistance, phaseVelocity, phaseAcceleration, previousTime, previousDistance, request.length, distanceTolerance, velocityTolerance) : std::string {},
                });
            }

            auto minimumVelocity = std::min(segment.c1, phaseVelocity);

            if (std::abs(segment.jerk()) > NUMERICAL_ZERO_TOLERANCE) {
                const auto extremum = -segment.acceleration(0.0) / segment.jerk();

                if (extremum > 0.0 && extremum < segment.duration) {
                    minimumVelocity = std::min(minimumVelocity, segment.velocity(extremum));
                }
            }

            if (minimumVelocity < -velocityTolerance) {
                return std::unexpected(PlanningError {
                    .code = PlanningErrorCode::DirectionReversal,
                    .message = detailedErrors ? std::format("Ruckig local position timing reverses path direction in phase {}: minimum_velocity={} tolerance={} duration={} length={} state (v={}, a={}) -> (v={}, a={}) limits v={} a={} j={}", phase, minimumVelocity, velocityTolerance, segment.duration, request.length, from.velocity, from.acceleration, to.velocity, to.acceleration, request.maximumVelocity, request.maximumAcceleration, request.maximumJerk) : std::string {},
                });
            }

            previousTime = time;
            previousDistance = phaseDistance;
        }

        if (result.empty() || std::abs(previousDistance - request.length) > distanceTolerance || std::abs(result.back().velocity(result.back().duration) - to.velocity) > velocityTolerance || std::abs(result.back().acceleration(result.back().duration) - to.acceleration) > accelerationTolerance) {
            return std::unexpected(PlanningError {
                .code = PlanningErrorCode::SolverFailure,
                .message = detailedErrors ? std::format("Ruckig local position timing missed its requested endpoint: distance={} requested={} velocity={} requested={} acceleration={} requested={}", previousDistance, request.length, result.empty() ? from.velocity : result.back().velocity(result.back().duration), to.velocity, result.empty() ? from.acceleration : result.back().acceleration(result.back().duration), to.acceleration) : std::string {},
            });
        }

        return result;
    }

    PathPlanner::PathPlanner() : m_implementation(std::make_unique<Implementation>()) {
    }

    PathPlanner::~PathPlanner() = default;

    PathPlanner::PathPlanner(PathPlanner &&) noexcept = default;

    PathPlanner &PathPlanner::operator=(PathPlanner &&) noexcept = default;

    // A proposal is accepted only after all slices pass the original limits.
    // The same operation can construct a missing fixed-endpoint seed.
    struct PathPlanner::TransitionGroups {
        static constexpr double minimumSaving = 1e-8;
        const std::vector<LocalPiece> &localPieces;
        ScalarTransitionPlanner &planner;
        const std::function<bool(const LocalPiece &, const ScalarTransition &)> feasible;
        std::vector<BoundaryState> &boundaryStates;
        std::vector<ScalarTransition> &transitions;
        std::vector<ScalarTransition> trial{};

        // Acceleration is linear. Speed extrema can also occur where it crosses zero.
        static bool respectsLimits(const LocalPiece &piece, const CubicTimeSegment &segment, double speedTolerance = 0,
                                   double accelerationTolerance = 0) {
            const auto jerk = segment.jerk();
            if (!(segment.duration > 0 &&
                  std::abs(jerk) <= piece.maximumJerk * (1 + TRANSITION_VELOCITY_RELATIVE_TOLERANCE) + TRANSITION_ABSOLUTE_TOLERANCE)) {
                return false;
            }

            const double extremum = jerk == 0 ? 0 : std::clamp(-segment.acceleration(0) / jerk, 0., segment.duration);
            for (double time : {0., segment.duration, extremum}) {
                const double v = segment.velocity(time);
                if (!(v >= -speedTolerance && v <= piece.maximumVelocity + speedTolerance &&
                      std::abs(segment.acceleration(time)) <= piece.maximumAcceleration + accelerationTolerance)) {
                    return false;
                }
            }

            return true;
        }

        struct Phase {
            double duration;
            double jerk;
        };

        // Reconstruct from the emitted coefficients and check the actual
        // extrema, including the speed peak inside a negative jerk phase.
        bool buildTransition(std::size_t i, std::initializer_list<Phase> phases, ScalarTransition &result) const {
            const auto &piece = localPieces[i];
            result.beginning = boundaryStates[i];
            result.ending = boundaryStates[i + 1];
            auto time = 0.0;
            auto distance = 0.0;
            auto velocity = result.beginning.velocity;
            auto acceleration = result.beginning.acceleration;

            for (const auto [duration, jerk] : phases) {
                const auto end = time + duration;
                if (!(end > time && std::isfinite(end))) {
                    return false;
                }

                const CubicTimeSegment segment{piece.id, duration, distance, velocity, acceleration / 2.0, jerk / 6.0};
                if (!respectsLimits(piece, segment) || !result.push(segment)) {
                    return false;
                }

                time = end;
                distance = segment.position(duration);
                velocity = segment.velocity(duration);
                acceleration = segment.acceleration(duration);
            }

            return std::abs(distance - piece.length) <= transitionDistanceTolerance(piece.length) &&
                std::abs(velocity - result.ending.velocity) <= TRANSITION_ABSOLUTE_TOLERANCE &&
                std::abs(acceleration - result.ending.acceleration) <= TRANSITION_ABSOLUTE_TOLERANCE;
        }

        // With no speed or acceleration plateau, the jerks +J, -J, +J
        // has durations r, h, s. Zero final acceleration gives h = r + s,
        // v1 - v0 = J*h*(r - s) and L = h*(v0 + v1 + J*r*s).
        // For a feasible switch pair this maximizes distance in time 2h
        // under the jerk bound alone. Here difference = r - s.
        static double peakDistance(double h, double difference, double speedSum, double jerk) {
            return h * (speedSum + 0.25 * jerk * (h * h - difference * difference));
        }

        bool zeroAccelerationTransition(std::size_t i) {
            const auto &piece = localPieces[i];
            const auto from = boundaryStates[i];
            const auto to = boundaryStates[i + 1];
            if (from.acceleration != 0.0 || to.acceleration != 0.0) {
                return false;
            }

            const auto sum = from.velocity + to.velocity;
            const auto change = to.velocity - from.velocity;
            const auto jerk = piece.maximumJerk;
            ScalarTransition result;
            if (change == 0.0 && from.velocity == piece.maximumVelocity) {
                if (!buildTransition(i, {{piece.length / from.velocity, 0.0}}, result)) {
                    return false;
                }
            } else {
                if (!(sum > 0.0 && std::max(from.velocity, to.velocity) < piece.maximumVelocity)) {
                    return false;
                }

                // L / (v0 + v1) bounds h from above. The distance is
                // increasing and convex on the feasible branch |r - s| <= h.
                // Bound Newton's work and leave ill-conditioned roots, cruises
                // and acceleration plateaus to the general solver.
                constexpr unsigned maximumIterations = 5;
                const auto tolerance = 8.0 * std::numeric_limits<double>::epsilon() * piece.length;
                auto h = piece.length / sum;
                auto difference = change / (jerk * h);
                for (unsigned iteration = 0; iteration < maximumIterations; ++iteration) {
                    const auto error = peakDistance(h, difference, sum, jerk) - piece.length;
                    if (std::abs(error) <= tolerance) {
                        break;
                    }
                    if (!(h > std::abs(difference))) {
                        return false;
                    }

                    h -= error / (sum + 0.25 * jerk * (3.0 * h * h + difference * difference));
                    difference = change / (jerk * h);
                }

                if (!(std::abs(peakDistance(h, difference, sum, jerk) - piece.length) <= tolerance) ||
                    !buildTransition(i, {{0.5 * (h + difference), jerk}, {h, -jerk}, {0.5 * (h - difference), jerk}}, result)) {
                    return false;
                }
            }

            transitions[i] = result;

            return true;
        }

        enum class Interpolation {
            Repair,
            SpatialSeed,
            ZeroSeed,
        };

        // A fastest scalar transition can reverse or violate a coupled limit.
        // Two equal half-times h give L = (v+w)h + (a-b)h^2/3. Use the
        // cancellation-free smaller root and validate both cubic phases.
        bool interpolate(std::size_t i, Interpolation use = Interpolation::Repair) {
            const auto &p = localPieces[i];
            const auto x = boundaryStates[i], y = boundaryStates[i + 1];
            const double avg = (x.velocity + y.velocity) / 2;
            const double disc = avg * avg + (x.acceleration - y.acceleration) * p.length / 3;
            if (!(disc >= 0 && avg + std::sqrt(disc) > 0)) {
                return false;
            }
            const double h = p.length / (avg + std::sqrt(disc));

            const double j = (y.acceleration - x.acceleration) / (2 * h);
            const double dj = (y.velocity - x.velocity - (x.acceleration + y.acceleration) * h) / (h * h);
            if (!(h > 0 && std::isfinite(h) && std::abs(j) + std::abs(dj) <= p.maximumJerk)) {
                return false;
            }

            // Only seed with this pair if even a 1% shorter transition
            // cannot cover the distance. Repair has no such restriction.
            constexpr double minimumTimeFraction = 0.99;
            const double trialHalfTime = minimumTimeFraction * h;
            if (use == Interpolation::ZeroSeed) {
                // A pair using nearly full jerk rarely avoids a correction.
                // Keep the single-phase cruise when already at the speed cap.
                constexpr double minimumJerkReserve = 0.01;
                if (x.acceleration != 0.0 || y.acceleration != 0.0 || std::abs(dj) > (1.0 - minimumJerkReserve) * p.maximumJerk ||
                    (x.velocity == y.velocity && x.velocity == p.maximumVelocity)) {
                    return false;
                }
                // If |r - s| > r + s, even the speed change alone is impossible.
                const auto difference = (y.velocity - x.velocity) / (p.maximumJerk * trialHalfTime);
                if (std::abs(difference) <= trialHalfTime &&
                    !(peakDistance(trialHalfTime, difference, x.velocity + y.velocity, p.maximumJerk) < p.length)) {
                    return false;
                }
            } else if (use == Interpolation::SpatialSeed) {
                // For general accelerations, integrate the chord between
                // endpoint speeds plus J*t*(T-t)/2.
                const double t = 2 * trialHalfTime;
                if (!(t * (avg + p.maximumJerk * t * t / 12) < p.length)) {
                    return false;
                }
            }

            ScalarTransition pair;
            if (!buildTransition(i, {{h, j + dj}, {h, j - dj}}, pair) || !feasible(p, pair)) {
                return false;
            }
            transitions[i] = pair;

            return true;
        }

        bool publish(std::size_t first, std::size_t end, double old, const ScalarTransition &segments) {
            const auto start = boundaryStates[first], finish = boundaryStates[end];
            if (trial.size() < end - first) {
                trial.resize(end - first);
            }
            auto from = start;
            double pos = 0, duration = 0, offset = 0;
            std::size_t idx = 0;
            for (std::size_t k = first; k < end; ++k) {
                const auto &p = localPieces[k];

                auto &part = trial[k - first];
                part = {};
                part.beginning = from;
                const double stop = pos + p.length;
                const double tol = transitionDistanceTolerance(p.length);
                while (idx < segments.size()) {
                    // Rebase each cubic exactly at the cut. Keep the original
                    // jerk, position relative to the piece and the original ID.
                    const auto &s = segments[idx];
                    if (s.position(s.duration) < s.position(0)) {
                        return false;
                    }

                    const double delta = s.position(s.duration) - stop;
                    const bool aligned = std::abs(delta) <= std::min(tol, 128 * std::numeric_limits<double>::epsilon() * std::max(1., stop));
                    const bool cut = k + 1 < end && !aligned && delta > 0;

                    const auto until = cut ? stationTime(s, stop) : s.duration;
                    if (until > offset && !part.push({.piece = p.id,
                                                      .duration = until - offset,
                                                      .c0 = s.position(offset) - pos,
                                                      .c1 = s.velocity(offset),
                                                      .c2 = s.acceleration(offset) / 2,
                                                      .c3 = s.c3})) {
                        return false;
                    }
                    if (cut) {
                        offset = until;
                        break;
                    }
                    ++idx;
                    offset = 0;
                    if (k + 1 < end && aligned) {
                        break;
                    }
                }
                if (part.empty() || std::abs(part.front().c0) > tol) {
                    return false;
                }
                const auto &last = part.back();
                if (std::abs(last.position(last.duration) - p.length) > tol) {
                    return false;
                }
                part.ending = {.velocity = last.velocity(last.duration), .acceleration = last.acceleration(last.duration)};
                const double vt = std::max(TRANSITION_ABSOLUTE_TOLERANCE, p.maximumVelocity * TRANSITION_VELOCITY_RELATIVE_TOLERANCE);
                const double at = std::max(TRANSITION_ABSOLUTE_TOLERANCE, p.maximumAcceleration * TRANSITION_VELOCITY_RELATIVE_TOLERANCE);
                const auto &head = part.front();
                if (std::abs(head.velocity(0) - from.velocity) > vt || std::abs(head.acceleration(0) - from.acceleration) > at) {
                    return false;
                }
                if (k + 1 == end &&
                    (std::abs(part.ending.velocity - finish.velocity) > vt || std::abs(part.ending.acceleration - finish.acceleration) > at)) {
                    return false;
                }
                for (const auto &seg : part) {
                    if (!respectsLimits(p, seg, vt, at)) {
                        return false;
                    }
                }
                if (!feasible(p, part)) {
                    return false;
                }
                duration += part.duration();
                from = part.ending;
                pos = stop;
            }
            if (idx != segments.size() || duration + minimumSaving >= old) {
                return false;
            }

            trial[end - first - 1].ending = finish;
            for (std::size_t k = first; k < end; ++k) {
                transitions[k] = trial[k - first];
                boundaryStates[k] = transitions[k].beginning;
            }
            return true;
        }

        bool tryWindow(std::size_t first, std::size_t end, bool seed = false) {

            bool coupled = false;
            double length = 0, old = seed ? std::numeric_limits<double>::infinity() : 0;
            double V = std::numeric_limits<double>::infinity(), A = V, J = V;
            for (std::size_t k = first; k < end; ++k) {
                const auto &p = localPieces[k];
                V = std::min(V, p.maximumVelocity);
                A = std::min(A, p.maximumAcceleration);
                J = std::min(J, p.maximumJerk);
                coupled |= p.requiresCoupledCheck;
                length += p.length;
                if (!seed) {
                    old += transitions[k].duration();
                }
            }
            const auto start = boundaryStates[first], finish = boundaryStates[end];
            // Reserve room for geometric terms only in coupled refinement
            // trials. Seed connections still use all available authority.
            const double factor = !seed && coupled ? 0.8 : 1.0;
            A = std::max(A * factor, std::max(std::abs(start.acceleration), std::abs(finish.acceleration)));
            J *= factor;
            if (end - first <= 6) {
                V = std::max({V, start.velocity, finish.velocity});
            }
            if (!std::isfinite(V) || !std::isfinite(A) || !std::isfinite(J)) {
                return false;
            }
            if (length >= V * (old - minimumSaving) || std::max(start.velocity, finish.velocity) > V ||
                std::max(std::abs(start.acceleration), std::abs(finish.acceleration)) > A) {
                return false;
            }

            const auto proposal = planner.solveSpeculative({.piece = localPieces[first].id,
                                                            .length = length,
                                                            .beginning = start,
                                                            .ending = finish,
                                                            .maximumVelocity = V,
                                                            .maximumAcceleration = A,
                                                            .maximumJerk = J});
            if (!proposal || proposal->duration() + minimumSaving >= old) {
                return false;
            }

            return publish(first, end, old, *proposal);
        }
        // A single pass with at least half-window overlap covers every join
        // at the smallest width. Try long ramps before local cleanup.
        void refine(const PathPlanningSettings &settings) {
            for (const std::size_t width : {32, 16, 8, 5, 3, 2}) {
                for (std::size_t first = 0; first + width <= localPieces.size(); first += width / 2) {
                    settings.checkProgress(first / (width / 2));
                    tryWindow(first, first + width);
                }
            }
        }

        // Widen only the connections that cannot reach the interior at zero
        // station acceleration. The remaining interval uses the ordinary floor.
        bool connect(std::size_t &first, std::size_t &end) {
            const auto n = localPieces.size();
            for (std::size_t width = 1; width < n; width *= 2) {
                if (tryWindow(0, width, true)) {
                    first = width;
                    break;
                }
            }
            if (first > 0) {
                for (std::size_t width = 1; width < n - first; width *= 2) {
                    if (tryWindow(n - width, n, true)) {
                        end = n - width;
                        return true;
                    }
                }
            }

            first = end = 0;
            return tryWindow(0, n, true);
        }
    };

    std::expected<PlannedPath, PlanningError> PathPlanner::solveLocal(std::vector<LocalPiece> localPieces, const PieceIndexMap &pieceIndices, const BoundaryState beginning, const BoundaryState ending, const CoupledLimits &limits, const PathPlanningSettings &settings, const MaterializationCorrection &materializationCorrection) {
        auto correctedPieces = std::vector<bool>(localPieces.size(), false);
        std::vector<double> initialMaximumVelocities;
        initialMaximumVelocities.reserve(localPieces.size());

        for (const auto &piece : localPieces) {
            initialMaximumVelocities.push_back(piece.maximumVelocity);
        }

        auto appliedSampledCorrection = false;
        auto appliedMaterializationCorrection = false;
        const auto stationCount = localPieces.size() + 1;
        const auto correctionDescription = [&] {
            if (appliedSampledCorrection && appliedMaterializationCorrection) {
                return "sampled coupled-path and materialization corrections";
            }
            if (appliedMaterializationCorrection) {
                return "materialization correction";
            }

            return "sampled coupled-path constraint correction";
        };

        const auto coupledTimeScale = [&](const LocalPiece &piece, const ScalarTransition &transition) -> std::expected<double, PlanningError> {
            if (!piece.requiresCoupledCheck) {
                return 1.0;
            }

            const auto tolerance = transitionDistanceTolerance(piece.length);

            // Each scale is monotone in the measured ratio. Keep maxima
            // across all stations and phase endpoints before taking roots.
            auto velocityRatio = 1.0;
            auto accelerationRatio = 1.0;
            auto jerkRatio = 1.0;
            auto maximumAccelerationSquared = 0.0;
            auto maximumJerkSquared = 0.0;
            const auto consider = [](const double measured, const double limit, double &ratio) {
                if (measured > limit) {
                    ratio = std::max(ratio, measured / limit);
                }
            };
            const auto checkState = [&](const LocalPiece::Station &station, const double velocity,
                                        const double acceleration, const double jerk) {
                auto accelerationSquared = 0.0;
                auto jerkSquared = 0.0;

                for (std::size_t axis = 0; axis < station.tangent.size(); ++axis) {
                    const auto coordinateVelocity = station.tangent[axis] * velocity;
                    const auto coordinateAcceleration = station.tangent[axis] * acceleration + station.curvature[axis] * velocity * velocity;
                    const auto coordinateJerk = station.tangent[axis] * jerk + 3.0 * station.curvature[axis] * velocity * acceleration + station.thirdDerivative[axis] * velocity * velocity * velocity;
                    accelerationSquared += coordinateAcceleration * coordinateAcceleration;
                    jerkSquared += coordinateJerk * coordinateJerk;
                    consider(std::abs(coordinateVelocity), limits.coordinateVelocity[axis], velocityRatio);
                    consider(std::abs(coordinateAcceleration), limits.coordinateAcceleration[axis], accelerationRatio);
                    consider(std::abs(coordinateJerk), limits.coordinateJerk[axis], jerkRatio);
                }

                maximumAccelerationSquared = std::max(maximumAccelerationSquared, accelerationSquared);
                maximumJerkSquared = std::max(maximumJerkSquared, jerkSquared);
            };

            auto firstSegment = std::size_t {0};

            for (std::size_t stationIndex = 0; stationIndex < piece.stations.size(); ++stationIndex) {
                const auto &station = piece.stations[stationIndex];
                auto visited = false;

                while (firstSegment < transition.size() && station.distance > transition[firstSegment].position(transition[firstSegment].duration) + tolerance) {
                    ++firstSegment;
                }

                for (auto segmentIndex = firstSegment; segmentIndex < transition.size(); ++segmentIndex) {
                    const auto &segment = transition[segmentIndex];
                    const auto from = segment.position(0.0);
                    const auto to = segment.position(segment.duration);

                    if (station.distance < from - tolerance) {
                        break;
                    }
                    if (station.distance > to + tolerance) {
                        continue;
                    }

                    visited = true;
                    // Every time on a cruise gives the same v, a and j.
                    const auto time = segment.c3 == 0.0 && segment.c2 == 0.0 ? 0.0 : stationTime(segment, station.distance);
                    const auto velocity = std::max(0.0, segment.velocity(time));
                    const auto acceleration = segment.acceleration(time);
                    const auto jerk = segment.jerk();
                    checkState(station, velocity, acceleration, jerk);
                }

                if (!visited) {
                    return std::unexpected(PlanningError {
                        .code = PlanningErrorCode::SolverFailure,
                        .message = std::format("scalar transition for piece {} does not cover differential station {} at distance {}", piece.id, stationIndex, station.distance),
                    });
                }
            }

            // A short scalar jerk phase can lie completely between adjacent
            // differential stations. Check both bracketing geometries with
            // each phase's endpoint state so a discontinuous jerk change is
            // not invisible merely because the phase contains no station.
            for (const auto &segment : transition) {
                for (const auto time : std::array {0.0, segment.duration}) {
                    const auto distance = std::clamp(segment.position(time), 0.0, piece.length);
                    const auto upper = std::ranges::lower_bound(piece.stations, distance, {}, &LocalPiece::Station::distance);
                    const auto velocity = std::max(0.0, segment.velocity(time));
                    const auto acceleration = segment.acceleration(time);
                    const auto jerk = segment.jerk();

                    if (upper != piece.stations.end() && std::abs(upper->distance - distance) <= tolerance) {
                        checkState(*upper, velocity, acceleration, jerk);
                    } else {
                        const auto lower = upper == piece.stations.begin() ? upper : std::prev(upper);

                        if (lower != piece.stations.end() && std::abs(lower->distance - distance) <= tolerance) {
                            checkState(*lower, velocity, acceleration, jerk);
                        } else if (upper == piece.stations.begin()) {
                            checkState(*upper, velocity, acceleration, jerk);
                        } else if (upper == piece.stations.end()) {
                            checkState(piece.stations.back(), velocity, acceleration, jerk);
                        } else {
                            checkState(*lower, velocity, acceleration, jerk);
                            checkState(*upper, velocity, acceleration, jerk);
                        }
                    }
                }
            }

            consider(std::sqrt(maximumAccelerationSquared), limits.pathAcceleration, accelerationRatio);
            consider(std::sqrt(maximumJerkSquared), limits.pathJerk, jerkRatio);

            return std::max({velocityRatio, std::sqrt(accelerationRatio), jerkRatio > 1.0 ? std::pow(jerkRatio, 1.0 / 3.0) : 1.0});
        };

        std::optional<PlanningError> coupledCheckFailure;
        const auto coupledFeasible = [&](const LocalPiece &piece, const ScalarTransition &transition) {
            if (coupledCheckFailure) {
                return false;
            }

            const auto required = coupledTimeScale(piece, transition);

            if (!required) {
                coupledCheckFailure = required.error();

                return false;
            }

            return *required <= 1.0 + CORRECTION_SIGNIFICANCE_TOLERANCE;
        };

        const bool zeroRequested = settings.boundaryAccelerationMode == BoundaryAccelerationMode::Zero;
        const bool spatialRequested = settings.boundaryAccelerationMode == BoundaryAccelerationMode::Spatial;
        const bool spatialEligible = spatialRequested && localPieces.size() >= 2;
        const auto validGroup = [&](const LocalPiece &piece, const ScalarTransition &transition) {
            return !settings.applySampledCorrections || coupledFeasible(piece, transition);
        };

        // Keep the baseline in place across correction passes. Piece IDs and
        // lengths are fixed for this solve, so only states and limits can change.
        std::vector<std::array<double, 7>> baselineKeys(localPieces.size());
        std::vector<ScalarTransition> baselineTransitions(localPieces.size());
        std::vector<double> baselineCorrections(localPieces.size());
        std::vector<unsigned> correctionHits(spatialEligible ? localPieces.size() : 0);
        std::vector<detail::ReachabilityCache> reachabilityCache(localPieces.size());

        for (std::size_t correctionPass = 0; correctionPass < settings.maximumCorrectionPasses; ++correctionPass) {
            std::vector<double> stationCaps(stationCount, std::numeric_limits<double>::infinity());
            stationCaps.front() = beginning.velocity;
            stationCaps.back() = ending.velocity;

            for (std::size_t station = 1; station + 1 < stationCount; ++station) {
                stationCaps[station] = std::min(localPieces[station - 1].maximumVelocity, localPieces[station].maximumVelocity);
            }

            if (beginning.velocity > localPieces.front().maximumVelocity * (1.0 + CONSTRAINT_RELATIVE_TOLERANCE) || ending.velocity > localPieces.back().maximumVelocity * (1.0 + CONSTRAINT_RELATIVE_TOLERANCE) || std::abs(beginning.acceleration) > localPieces.front().maximumAcceleration * (1.0 + CONSTRAINT_RELATIVE_TOLERANCE) || std::abs(ending.acceleration) > localPieces.back().maximumAcceleration * (1.0 + CONSTRAINT_RELATIVE_TOLERANCE)) {
                return std::unexpected(PlanningError {
                    .code = PlanningErrorCode::InvalidInput,
                    .message = correctionPass == 0 ? "path boundary state exceeds a local piece limit" : std::format("fixed path boundary state cannot satisfy the limits after {}", correctionDescription()),
                });
            }

            std::vector<SeedPiece> seedPieces;
            seedPieces.reserve(localPieces.size());

            for (const auto &piece : localPieces) {
                seedPieces.push_back({piece.length, piece.maximumVelocity, piece.maximumAcceleration, piece.maximumJerk,
                    spatialEligible ? 0.75 : 1.0 - ACCELERATION_SEED_RESERVE});
            }

            auto floor = conservativeVelocityFloor(reachabilityCache, seedPieces, stationCaps, beginning, ending, settings);
            // The reachability envelope assumes zero station acceleration. A
            // fixed acceleration may need several pieces to reach that envelope.
            std::optional<PlanningError> floorError;
            if (!floor && spatialEligible && (beginning.velocity > 0 || ending.velocity > 0)) {
                floorError = floor.error();
                floor = conservativeVelocityFloor(reachabilityCache, seedPieces, stationCaps, {}, {}, settings);
            }
            if (!floor) {
                return std::unexpected(floorError.value_or(floor.error()));
            }

            std::vector<BoundaryState> baselineBoundaryStates(stationCount);
            const auto initializeFloor = [&] {
                baselineBoundaryStates.front() = beginning;
                baselineBoundaryStates.back() = ending;
                for (std::size_t station = 1; station + 1 < stationCount; ++station) {
                    baselineBoundaryStates[station] = {.velocity = (*floor)[station]};
                }
            };
            initializeFloor();
            std::size_t first = 0, end = localPieces.size();
            TransitionGroups baselineGroups{localPieces, m_implementation->transitionPlanner, validGroup, baselineBoundaryStates, baselineTransitions};
            bool groupedFloor = false;
            if (spatialEligible && (floorError || std::abs(beginning.acceleration) > NUMERICAL_ZERO_TOLERANCE ||
                                    std::abs(ending.acceleration) > NUMERICAL_ZERO_TOLERANCE)) {
                groupedFloor = baselineGroups.connect(first, end);
                if (coupledCheckFailure) {
                    return std::unexpected(*coupledCheckFailure);
                }
                std::fill(baselineKeys.begin(), baselineKeys.end(), std::array<double, 7>{});
                std::fill(baselineCorrections.begin(), baselineCorrections.end(), 1.);
                if (groupedFloor) {
                    for (std::size_t i = 1; i < localPieces.size(); ++i) {
                        (*floor)[i] = baselineBoundaryStates[i].velocity;
                    }
                } else if (floorError) {
                    return std::unexpected(*floorError);
                } else {
                    initializeFloor();
                    first = 0;
                    end = localPieces.size();
                }
            }

            auto maximumBaselineCorrection = 1.0;

            for (std::size_t pieceIndex = first; pieceIndex < end; ++pieceIndex) {
                settings.checkProgress(pieceIndex - first);
                const auto &piece = localPieces[pieceIndex];
                const auto &from = baselineBoundaryStates[pieceIndex];
                const auto &to = baselineBoundaryStates[pieceIndex + 1];
                const std::array key{from.velocity, from.acceleration, to.velocity, to.acceleration,
                    piece.maximumVelocity, piece.maximumAcceleration, piece.maximumJerk};

                if (correctionPass > 0 && baselineKeys[pieceIndex] == key) {
                    maximumBaselineCorrection = std::max(maximumBaselineCorrection, baselineCorrections[pieceIndex]);
                    continue;
                }

                baselineKeys[pieceIndex] = key;
                // On short curves, free scalar jerk for the geometric terms
                // before a full-jerk trial forces another correction pass.
                if ((zeroRequested || spatialEligible) && settings.applySampledCorrections && piece.requiresCoupledCheck &&
                    baselineGroups.interpolate(pieceIndex, zeroRequested ? TransitionGroups::Interpolation::ZeroSeed : TransitionGroups::Interpolation::SpatialSeed)) {
                    baselineCorrections[pieceIndex] = 1.0;
                    continue;
                }
                if (coupledCheckFailure) {
                    return std::unexpected(*coupledCheckFailure);
                }

                if (!zeroRequested || !baselineGroups.zeroAccelerationTransition(pieceIndex)) {
                    const auto transition = m_implementation->transitionPlanner.solve({
                        .piece = piece.id,
                        .length = piece.length,
                        .beginning = from,
                        .ending = to,
                        .maximumVelocity = piece.maximumVelocity,
                        .maximumAcceleration = piece.maximumAcceleration,
                        .maximumJerk = piece.maximumJerk,
                    });

                    if (!transition) {
                        return std::unexpected(PlanningError {
                            .code = transition.error().code,
                            .message = std::format("could not materialize conservative path piece {}: {}", pieceIndex, transition.error().message),
                        });
                    }

                    baselineTransitions[pieceIndex] = *transition;
                }

                auto correction = 1.0;

                if (settings.applySampledCorrections) {
                    const auto sampledCorrection = coupledTimeScale(piece, baselineTransitions[pieceIndex]);
                    if (!sampledCorrection) {
                        return std::unexpected(sampledCorrection.error());
                    }

                    correction = *sampledCorrection > 1.0 + CORRECTION_SIGNIFICANCE_TOLERANCE ? *sampledCorrection * CORRECTION_SAFETY_FACTOR : 1.0;
                }

                baselineCorrections[pieceIndex] = correction;
                maximumBaselineCorrection = std::max(maximumBaselineCorrection, correction);
            }

            if (maximumBaselineCorrection > 1.0 + CORRECTION_SIGNIFICANCE_TOLERANCE) {
                appliedSampledCorrection = true;

                for (std::size_t pieceIndex = 0; pieceIndex < localPieces.size(); ++pieceIndex) {
                    if (baselineCorrections[pieceIndex] <= 1.0 + CORRECTION_SIGNIFICANCE_TOLERANCE) {
                        continue;
                    }

                    correctedPieces[pieceIndex] = true;
                    const auto factor = baselineCorrections[pieceIndex];
                    // Early speed cuts can push the same jerk violation
                    // downstream on every pass. Reserve extra jerk first.
                    auto &piece = localPieces[pieceIndex];
                    if (!spatialEligible || ++correctionHits[pieceIndex] > 2) {
                        piece.maximumVelocity /= factor;
                    }
                    piece.maximumAcceleration /= factor * factor;
                    piece.maximumJerk /= factor * factor * factor;
                    if (spatialEligible) {
                        piece.maximumJerk /= factor * factor;
                    }
                }

                continue;
            }

            PlannedPath result;
            result.timeLaw.beginning = beginning;
            result.timeLaw.ending = ending;
            result.pieceLimits.reserve(localPieces.size());
            result.diagnostics.correctionPasses = correctionPass + 1;
            auto boundaryStates = baselineBoundaryStates;

            // Zero emits the baseline directly. Keep it intact across
            // materialization retries without copying every fixed-size profile.
            auto refinedTransitions = zeroRequested ? std::vector<ScalarTransition>{} : baselineTransitions;
            auto &transitions = zeroRequested ? baselineTransitions : refinedTransitions;

            result.diagnostics.groupedFloor = groupedFloor;
            if (spatialRequested && !spatialEligible) {
                // A single piece has no internal stations to optimize.
                result.diagnostics.spatialOutcome = SpatialOutcome::FixedEndpoints;
            } else if (settings.boundaryAccelerationMode != BoundaryAccelerationMode::Zero) {
                // Seed boundary velocities with the free-acceleration envelope,
                // rounded at the fixed path ends, then smooth the profile so its
                // acceleration changes at jerk-limited rates across boundaries.
                std::vector<EndAcceleration> boundaryPlan(stationCount, EndAcceleration::Free);

                if (std::abs(beginning.acceleration) <= NUMERICAL_ZERO_TOLERANCE) {
                    boundaryPlan.front() = EndAcceleration::Zero;
                }

                if (std::abs(ending.acceleration) <= NUMERICAL_ZERO_TOLERANCE) {
                    boundaryPlan.back() = EndAcceleration::Zero;
                }

                auto envelope = boundaryVelocityEnvelope(seedPieces, stationCaps, boundaryPlan, beginning, ending);
                std::vector<double> squared(stationCount, 0.0);

                if (envelope) {
                    squared = std::move(*envelope);
                } else {
                    for (std::size_t station = 0; station < stationCount; ++station) {
                        squared[station] = (*floor)[station] * (*floor)[station];
                    }
                }

                // Spatial uses the envelope only to normalize its objective.
                // Its Newton variables start at the conservative floor and
                // replace all interior accelerations.
                if (!spatialRequested) {
                    smoothVelocityEnvelope(seedPieces, stationCaps, squared);
                }

                for (std::size_t station = 1; station + 1 < stationCount; ++station) {
                    squared[station] = std::max(squared[station], (*floor)[station] * (*floor)[station]);
                }

                boundaryStates = std::vector<BoundaryState>(stationCount);
                boundaryStates.front() = beginning;
                boundaryStates.back() = ending;

                for (std::size_t station = 1; station + 1 < stationCount; ++station) {
                    boundaryStates[station] = {.velocity = std::sqrt(squared[station])};
                }

                if (!spatialRequested) {
                    assignBoundaryAccelerations(seedPieces, squared, boundaryStates);
                } else {
                    auto *reachability = settings.experimentalPolygonSeed ? &m_implementation->reachability : nullptr;
                    const bool proposed = detail::spatial::optimize(localPieces, baselineBoundaryStates, boundaryStates, limits,
                        result.diagnostics.spatialIterations, reachability, result.diagnostics.polygonSeedWeight, settings);
                    result.diagnostics.spatialOutcome = proposed ? SpatialOutcome::Accepted : SpatialOutcome::ProposalFailed;
                    if (!proposed) {
                        // Refine only validated groups from the conservative seed.
                        boundaryStates = baselineBoundaryStates;
                    }
                }
                const auto proposedBoundaryStates = boundaryStates;
                std::vector<double> boundaryWeights(stationCount, 1.0);
                boundaryWeights.front() = 0.0;
                boundaryWeights.back() = 0.0;
                const auto setBoundaryWeight = [&](const std::size_t station, const double weight) {
                    const auto floorSquared = (*floor)[station] * (*floor)[station];
                    const auto proposedSquared = proposedBoundaryStates[station].velocity * proposedBoundaryStates[station].velocity;
                    const auto maximumJerk = std::min(seedPieces[station - 1].maximumJerk, seedPieces[station].maximumJerk);
                    const auto resolvedWeight = detail::resolveBoundaryRepairWeight(weight,
                        proposedBoundaryStates[station].acceleration, maximumJerk, BOUNDARY_STATE_REFINEMENT_DURATION_RESOLUTION);
                    boundaryWeights[station] = resolvedWeight;
                    boundaryStates[station].velocity = std::sqrt(std::lerp(floorSquared, proposedSquared, resolvedWeight));
                    boundaryStates[station].acceleration = std::lerp(baselineBoundaryStates[station].acceleration,
                        proposedBoundaryStates[station].acceleration, resolvedWeight);
                };

                std::vector<std::size_t> failed;

                const auto solvePiece = [&](const std::size_t pieceIndex) -> bool {
                    settings.checkProgress(pieceIndex);
                    const auto &piece = localPieces[pieceIndex];
                    const auto transition = m_implementation->transitionPlanner.solveSpeculative({
                        .piece = piece.id,
                        .length = piece.length,
                        .beginning = boundaryStates[pieceIndex],
                        .ending = boundaryStates[pieceIndex + 1],
                        .maximumVelocity = piece.maximumVelocity,
                        .maximumAcceleration = piece.maximumAcceleration,
                        .maximumJerk = piece.maximumJerk,
                    });

                    if (!transition) {
                        return false;
                    }

                    transitions[pieceIndex] = *transition;

                    return true;
                };

                TransitionGroups groups{localPieces, m_implementation->transitionPlanner, validGroup, boundaryStates, transitions};
                const auto validatePiece = [&](std::size_t i) {
                    if (spatialRequested && settings.applySampledCorrections && localPieces[i].requiresCoupledCheck && groups.interpolate(i, TransitionGroups::Interpolation::SpatialSeed)) {
                        return true;
                    }
                    if (solvePiece(i) && validGroup(localPieces[i], transitions[i])) {
                        return true;
                    }

                    return spatialRequested && !coupledCheckFailure && groups.interpolate(i);
                };

                for (std::size_t pieceIndex = 0; pieceIndex < localPieces.size(); ++pieceIndex) {
                    if (!validatePiece(pieceIndex)) {
                        failed.push_back(pieceIndex);
                    }
                }

                if (coupledCheckFailure) {
                    return std::unexpected(*coupledCheckFailure);
                }

                // Repair infeasible proposals through a local homotopy. Each
                // affected boundary moves toward the feasible baseline.
                // Exact transition solves decide feasibility at every step. The
                // zero weight restores the baseline station exactly.
                const auto repairFactor = spatialRequested ? 0.3 : BOUNDARY_REPAIR_WEIGHT_FACTOR;
                const auto maximumRepairRounds = 2 * localPieces.size() + BOUNDARY_REPAIR_EXTRA_ROUNDS;

                for (std::size_t repairRound = 0; !failed.empty(); ++repairRound) {
                    settings.checkProgress();
                    result.diagnostics.repairRounds = repairRound + 1;
                    if (repairRound == maximumRepairRounds) {
                        boundaryStates = baselineBoundaryStates;
                        transitions = baselineTransitions;
                        std::fill(boundaryWeights.begin() + 1, boundaryWeights.end() - 1, 0.0);
                        failed.clear();
                        break;
                    }

                    std::vector<char> reduceBoundary(stationCount, false);
                    std::vector<char> dirty(localPieces.size(), false);

                    for (const auto pieceIndex : failed) {
                        dirty[pieceIndex] = true;

                        for (const auto station : {pieceIndex, pieceIndex + 1}) {
                            if (station > 0 && station < localPieces.size() && boundaryWeights[station] > 0.0) {
                                reduceBoundary[station] = true;
                            }
                        }
                    }

                    auto changed = false;

                    for (std::size_t station = 1; station + 1 < stationCount; ++station) {
                        if (!reduceBoundary[station]) {
                            continue;
                        }

                        auto &weight = boundaryWeights[station];
                        weight = weight <= BOUNDARY_REPAIR_MINIMUM_WEIGHT / repairFactor ? 0.0 : weight * repairFactor;
                        setBoundaryWeight(station, weight);
                        changed = true;
                        dirty[station - 1] = true;
                        dirty[station] = true;
                    }

                    if (!changed) {
                        boundaryStates = baselineBoundaryStates;
                        transitions = baselineTransitions;
                        std::fill(boundaryWeights.begin() + 1, boundaryWeights.end() - 1, 0.0);
                        failed.clear();
                        break;
                    }

                    std::vector<std::size_t> stillFailing;

                    for (std::size_t pieceIndex = 0; pieceIndex < localPieces.size(); ++pieceIndex) {
                        if (!dirty[pieceIndex]) {
                            continue;
                        }

                        if (!validatePiece(pieceIndex)) {
                            stillFailing.push_back(pieceIndex);
                        }
                    }

                    if (coupledCheckFailure) {
                        return std::unexpected(*coupledCheckFailure);
                    }

                    failed = std::move(stillFailing);
                }

                const auto refineBoundary = [&](const std::size_t station, double &improvement) {
                    if (boundaryWeights[station] >= 1.0) {
                        return;
                    }

                    const auto leftPiece = station - 1;
                    const auto rightPiece = station;
                    const auto originalWeight = boundaryWeights[station];
                    const auto originalState = boundaryStates[station];
                    const auto originalLeft = transitions[leftPiece];
                    const auto originalRight = transitions[rightPiece];
                    auto bestWeight = originalWeight;
                    auto bestState = originalState;
                    auto bestLeft = originalLeft;
                    auto bestRight = originalRight;
                    auto bestDuration = originalLeft.duration() + originalRight.duration();
                    auto low = originalWeight;
                    auto high = 1.0;

                    for (unsigned iteration = 0; iteration < BOUNDARY_REFINEMENT_BISECTIONS; ++iteration) {
                        const auto trialWeight = std::midpoint(low, high);
                        setBoundaryWeight(station, trialWeight);
                        auto feasible = solvePiece(leftPiece) && solvePiece(rightPiece);

                        if (feasible && settings.applySampledCorrections) {
                            feasible = coupledFeasible(localPieces[leftPiece], transitions[leftPiece]) && coupledFeasible(localPieces[rightPiece], transitions[rightPiece]);
                        }

                        if (!feasible) {
                            high = trialWeight;
                            continue;
                        }

                        low = trialWeight;
                        const auto duration = transitions[leftPiece].duration() + transitions[rightPiece].duration();

                        if (duration + BOUNDARY_REFINEMENT_DURATION_TOLERANCE < bestDuration) {
                            bestWeight = boundaryWeights[station];
                            bestState = boundaryStates[station];
                            bestLeft = transitions[leftPiece];
                            bestRight = transitions[rightPiece];
                            bestDuration = duration;
                        }
                    }

                    boundaryWeights[station] = bestWeight;
                    boundaryStates[station] = bestState;
                    transitions[leftPiece] = bestLeft;
                    transitions[rightPiece] = bestRight;

                    improvement += originalLeft.duration() + originalRight.duration() - bestDuration;
                };

                // A trial depends only on the two adjacent pieces. After a
                // stationary result, revisit it only if a neighbor changes.
                const auto runSweeps = [&](const std::size_t maximumSweeps, const double tolerance, const auto &refine) {
                    std::vector<bool> pending(stationCount, true);
                    auto cycleImprovement = 0.0;
                    const auto visit = [&](const std::size_t station) {
                        if (!pending[station]) {
                            return;
                        }

                        const auto before = boundaryStates[station];
                        const auto weight = boundaryWeights[station];
                        refine(station, cycleImprovement);
                        const auto &after = boundaryStates[station];

                        if (before.velocity != after.velocity || before.acceleration != after.acceleration || weight != boundaryWeights[station]) {
                            pending[station - 1] = true;
                            pending[station + 1] = true;
                        } else {
                            pending[station] = false;
                        }
                    };

                    for (std::size_t sweep = 0; sweep < maximumSweeps; ++sweep) {
                        if (sweep % 2 == 0) {
                            for (std::size_t station = 1; station + 1 < stationCount; ++station) {
                                visit(station);
                            }
                        } else {
                            for (std::size_t station = stationCount - 1; station-- > 1;) {
                                visit(station);
                            }

                            if (cycleImprovement <= tolerance) {
                                break;
                            }

                            cycleImprovement = 0.0;
                        }

                        if (coupledCheckFailure) {
                            break;
                        }
                    }
                };

                if (!spatialRequested) {
                    runSweeps(BOUNDARY_REFINEMENT_MAXIMUM_SWEEPS, BOUNDARY_REFINEMENT_CONVERGENCE_TOLERANCE, refineBoundary);
                }

                if (coupledCheckFailure) {
                    return std::unexpected(*coupledCheckFailure);
                }

                const auto refineAcceleration = [&](const std::size_t station) -> double {
                    const auto leftPiece = station - 1;
                    const auto rightPiece = station;
                    const auto originalState = boundaryStates[station];
                    const auto originalLeft = transitions[leftPiece];
                    const auto originalRight = transitions[rightPiece];
                    const auto accelerationLimit = std::min(localPieces[leftPiece].maximumAcceleration, localPieces[rightPiece].maximumAcceleration);
                    const std::array candidates{
                        0.0,
                        originalState.acceleration / 2.0,
                        std::midpoint(originalState.acceleration, proposedBoundaryStates[station].acceleration),
                        proposedBoundaryStates[station].acceleration,
                        std::clamp(originalState.acceleration - accelerationLimit / 4.0, -accelerationLimit, accelerationLimit),
                        std::clamp(originalState.acceleration + accelerationLimit / 4.0, -accelerationLimit, accelerationLimit),
                    };
                    auto bestState = originalState;
                    auto bestLeft = originalLeft;
                    auto bestRight = originalRight;
                    auto bestDuration = originalLeft.duration() + originalRight.duration();

                    for (std::size_t candidateIndex = 0; candidateIndex < candidates.size(); ++candidateIndex) {
                        const auto acceleration = candidates[candidateIndex];
                        const auto preceding = std::span {candidates}.first(candidateIndex);

                        if (acceleration == originalState.acceleration || std::ranges::find(preceding, acceleration) != preceding.end()) {
                            continue;
                        }

                        boundaryStates[station] = originalState;
                        boundaryStates[station].acceleration = acceleration;
                        if (!solvePiece(leftPiece) || !solvePiece(rightPiece)) {
                            continue;
                        }

                        const auto duration = transitions[leftPiece].duration() + transitions[rightPiece].duration();

                        if (!detail::preferBoundaryAccelerationCandidate(duration, acceleration, bestDuration,
                                bestState.acceleration, BOUNDARY_STATE_REFINEMENT_DURATION_RESOLUTION)) {
                            continue;
                        }

                        if (!settings.applySampledCorrections || (coupledFeasible(localPieces[leftPiece], transitions[leftPiece])
                                && coupledFeasible(localPieces[rightPiece], transitions[rightPiece]))) {
                            bestState = boundaryStates[station];
                            bestLeft = transitions[leftPiece];
                            bestRight = transitions[rightPiece];
                            bestDuration = duration;
                        }
                    }

                    boundaryStates[station] = bestState;
                    transitions[leftPiece] = bestLeft;
                    transitions[rightPiece] = bestRight;

                    return std::max(0.0, originalLeft.duration() + originalRight.duration() - bestDuration);
                };

                const auto refineVelocity = [&](const std::size_t station) -> double {
                    const auto leftPiece = station - 1;
                    const auto rightPiece = station;
                    const auto originalState = boundaryStates[station];
                    const auto originalLeft = transitions[leftPiece];
                    const auto originalRight = transitions[rightPiece];
                    auto bestState = originalState;
                    auto bestLeft = originalLeft;
                    auto bestRight = originalRight;
                    auto bestDuration = originalLeft.duration() + originalRight.duration();
                    auto low = originalState.velocity;
                    auto high = proposedBoundaryStates[station].velocity;

                    if (high <= low + NUMERICAL_ZERO_TOLERANCE) {
                        return 0.0;
                    }

                    for (unsigned iteration = 0; iteration < BOUNDARY_REFINEMENT_BISECTIONS; ++iteration) {
                        const auto velocity = std::midpoint(low, high);
                        boundaryStates[station] = originalState;
                        boundaryStates[station].velocity = velocity;
                        auto feasible = solvePiece(leftPiece) && solvePiece(rightPiece);

                        if (feasible && settings.applySampledCorrections) {
                            feasible = coupledFeasible(localPieces[leftPiece], transitions[leftPiece]) && coupledFeasible(localPieces[rightPiece], transitions[rightPiece]);
                        }

                        if (!feasible) {
                            high = velocity;
                            continue;
                        }

                        low = velocity;
                        const auto duration = transitions[leftPiece].duration() + transitions[rightPiece].duration();

                        if (duration + BOUNDARY_REFINEMENT_DURATION_TOLERANCE < bestDuration) {
                            bestState = boundaryStates[station];
                            bestLeft = transitions[leftPiece];
                            bestRight = transitions[rightPiece];
                            bestDuration = duration;
                        }
                    }

                    boundaryStates[station] = bestState;
                    transitions[leftPiece] = bestLeft;
                    transitions[rightPiece] = bestRight;

                    return originalLeft.duration() + originalRight.duration() - bestDuration;
                };

                if (spatialRequested) {
                    groups.refine(settings);
                } else {
                    runSweeps(BOUNDARY_STATE_REFINEMENT_MAXIMUM_SWEEPS, BOUNDARY_STATE_REFINEMENT_DURATION_RESOLUTION, [&](const std::size_t station, double &improvement) {
                        improvement += refineAcceleration(station);
                        improvement += refineVelocity(station);
                    });
                }

                if (coupledCheckFailure) {
                    return std::unexpected(*coupledCheckFailure);
                }

                const auto transitionDuration = [](const std::span<const ScalarTransition> candidate) {
                    return std::accumulate(candidate.begin(), candidate.end(), 0.0, [](const double total, const ScalarTransition &transition) { return total + transition.duration(); });
                };

                if (transitionDuration(transitions) >= transitionDuration(baselineTransitions)) {
                    if (result.diagnostics.spatialOutcome == SpatialOutcome::Accepted) {
                        result.diagnostics.spatialOutcome = SpatialOutcome::BaselineRetained;
                    }
                    boundaryStates = baselineBoundaryStates;
                    transitions = baselineTransitions;
                }
            }

            result.pieceBoundaries = std::move(boundaryStates);
            result.timeLaw.segments.reserve(3 * localPieces.size());

            for (const auto &piece : localPieces) {
                result.pieceLimits.push_back({
                    .velocity = piece.maximumVelocity,
                    .acceleration = piece.maximumAcceleration,
                    .jerk = piece.maximumJerk,
                });
            }

            std::vector<double> corrections(localPieces.size(), 1.0);
            auto maximumCorrection = 1.0;

            auto refinedPathDistance = 0.0;

            for (std::size_t pieceIndex = 0; pieceIndex < localPieces.size(); ++pieceIndex) {
                result.diagnostics.trajectoryDuration += transitions[pieceIndex].duration();

                for (auto segment : transitions[pieceIndex]) {
                    segment.c0 += refinedPathDistance;
                    result.timeLaw.segments.push_back(segment);
                }

                refinedPathDistance += localPieces[pieceIndex].length;
            }

            settings.checkProgress();
            if (materializationCorrection) {
                const auto requested = materializationCorrection(result);

                if (!requested) {
                    return std::unexpected(PlanningError {
                        .code = PlanningErrorCode::SolverFailure,
                        .message = std::format("materialization correction failed: {}", requested.error()),
                    });
                }

                std::vector<bool> supplied(localPieces.size(), false);

                for (const auto &correction : *requested) {
                    const auto found = pieceIndices.find(correction.piece);

                    if (found == pieceIndices.end() || !std::isfinite(correction.requiredTimeScale) || correction.requiredTimeScale < 1.0) {
                        return std::unexpected(PlanningError {
                            .code = PlanningErrorCode::InvalidInput,
                            .message = std::format("materialization returned an invalid correction for piece {} with time scale {}", correction.piece, correction.requiredTimeScale),
                        });
                    }

                    const auto pieceIndex = found->second;

                    if (supplied[pieceIndex]) {
                        return std::unexpected(PlanningError {
                            .code = PlanningErrorCode::InvalidInput,
                            .message = std::format("materialization returned duplicate corrections for piece {}", correction.piece),
                        });
                    }

                    supplied[pieceIndex] = true;
                    corrections[pieceIndex] = std::max(corrections[pieceIndex], correction.requiredTimeScale);
                    maximumCorrection = std::max(maximumCorrection, corrections[pieceIndex]);
                }
            }

            if (maximumCorrection <= 1.0 + CORRECTION_SIGNIFICANCE_TOLERANCE) {
                result.diagnostics.correctedPieces = std::ranges::count(correctedPieces, true);

                for (std::size_t pieceIndex = 0; pieceIndex < localPieces.size(); ++pieceIndex) {
                    result.diagnostics.maximumAppliedTimeScale = std::max(result.diagnostics.maximumAppliedTimeScale, initialMaximumVelocities[pieceIndex] / localPieces[pieceIndex].maximumVelocity);
                }

                return result;
            }

            appliedMaterializationCorrection = true;

            for (std::size_t pieceIndex = 0; pieceIndex < localPieces.size(); ++pieceIndex) {
                if (corrections[pieceIndex] <= 1.0 + CORRECTION_SIGNIFICANCE_TOLERANCE) {
                    continue;
                }

                correctedPieces[pieceIndex] = true;
                const auto factor = corrections[pieceIndex];
                localPieces[pieceIndex].maximumVelocity /= factor;
                localPieces[pieceIndex].maximumAcceleration /= factor * factor;
                localPieces[pieceIndex].maximumJerk /= factor * factor * factor;
            }
        }

        return std::unexpected(PlanningError {
            .code = PlanningErrorCode::SolverFailure,
            .message = std::format("{} did not converge after {} passes", correctionDescription(), settings.maximumCorrectionPasses),
        });
    }
}
