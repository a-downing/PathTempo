#pragma once

#include "SpatialReachability.h"

#include <algorithm>
#include <cmath>
#include <span>
#include <vector>

// A station stores squared speed and tangential acceleration. Each piece
// couples four consecutive unknowns, giving a three-subdiagonal system.
namespace path_tempo::detail::spatial {
    // The station cap V applies on both sides. Only the side containing the
    // speed peak needs room for the jerk ramp. For |a| <= A, the barrier
    // v^2 + C a^2 <= V^2 implies v <= V - C a^2/(2V). Credit the ramp side's
    // extra speed in proportion to a^2/A^2 so v + a^2/(2J) stays below its cap.
    template <class Piece> double headroomCoefficient(const Piece &left, const Piece &right, double acceleration) {
        const auto &ramp = acceleration > 0 ? right : left;
        const double V = std::min(left.maximumVelocity, right.maximumVelocity);
        const double A = std::min(left.maximumAcceleration, right.maximumAcceleration);
        const double extra = ramp.maximumVelocity - V;
        if (extra == 0) {
            return V / ramp.maximumJerk;
        }

        return std::max(0., V / ramp.maximumJerk - 2 * V * extra / (A * A));
    }

    // Store the lower triangle only. h[d] = H[row,row-d].
    struct Row {
        double h[4]{}, rhs{};
    };

    template <class Piece> double rampWeight(const Piece &p, double left, double right) {
        const double V = p.maximumVelocity, A = p.maximumAcceleration, J = p.maximumJerk;
        double distance = 0;
        for (double v : {left, right}) {
            const double dv = std::max(0., V - v);
            const double time = dv * J > A * A ? dv / A + A / J : 2 * std::sqrt(dv / J);
            distance += time * (V + v) / 2;
        }
        return std::min(p.length, distance + 4 * V * A / J);
    }

    // Gram matrix of tangent, three times curvature, and third derivative.
    // Contract it with [da/ds, a, v^2] to evaluate the coupled jerk norm.
    struct JerkMetric {
        double tt{}, tc{}, td{}, cc{}, cd{}, dd{};

        struct Product {
            double slope, acceleration, speed2;
        };

        Product multiply(double slope, double a, double x) const {
            return {tt * slope + tc * a + td * x, tc * slope + cc * a + cd * x, td * slope + cd * a + dd * x};
        }

        template <class Station> explicit JerkMetric(const Station &station) {
            for (std::size_t i = 0; i < station.tangent.size(); ++i) {
                const double t = station.tangent[i], c = 3 * station.curvature[i], d = station.thirdDerivative[i];
                tt += t * t;
                tc += t * c;
                td += t * d;
                cc += c * c;
                cd += c * d;
                dd += d * d;
            }
        }
    };

    // Each accepted trial sets the mask for its next Newton system.
    // A rejected trial may overwrite a prefix. The next trial always checks
    // every side again before its mask can be used for derivatives.
    struct JerkActivity {
        bool active[2]{true, true};
        static constexpr double fraction = 0.75;
    };

    template <class Piece> double maximumCurvatureSquared(const Piece &piece) {
        double maximum = 0;
        if (piece.requiresCoupledCheck) {
            for (const auto &station : piece.stations) {
                double norm = 0;
                for (double component : station.curvature) {
                    norm += component * component;
                }
                maximum = std::max(maximum, norm);
            }
        }
        return maximum;
    }

    // For linear acceleration in the two halves of a piece, integrating
    // dx/ds = 2a determines the midpoint acceleration and both slopes.
    template <bool derivatives, class Piece, class Limits>
    bool spatialPiece(const Piece &p, const Limits &limits, const double *x, Row *rows, double length, double curvature2,
                      std::span<const JerkMetric> metrics, JerkActivity *activity = nullptr) {
        const double h = 1 / length;
        const double a = x[1], b = x[3], m = (x[2] - x[0]) * h / 2;
        // At the two ends and the midpoint, x means speed squared.
        const double mid = 2 * m - (a + b) / 2;
        auto barrier = [&](double slack, const double *gradient, const double *component, double w) {
            if (!(slack > 0)) {
                return false;
            }
            if constexpr (!derivatives) {
                return true;
            }
            // Accumulate the negative barrier gradient and a positive
            // semidefinite Hessian approximation using the dominant curvature.
            const double r = 1 / slack;
            for (int i = 0; i < 4; ++i) {
                const double d = gradient[i] * r;
                rows[i].rhs += d;
                for (int j = 0; j <= i; ++j) {
                    rows[i].h[i - j] += (d * gradient[j] + w * component[i] * component[j]) * r;
                }
            }
            return true;
        };
        const double dm[] = {-h, -0.5, h, -0.5};

        double da[4];
        for (int i = 0; i < 4; ++i) {
            da[i] = -2 * mid * dm[i];
        }
        if (!barrier(p.maximumAcceleration * p.maximumAcceleration - mid * mid, da, dm, 2)) {
            return false;
        }

        const double center = (x[0] + x[2]) / 2 + length * (a - b) / 4;
        const double dx[] = {.5, length / 4, .5, -length / 4};
        if (!barrier(center, dx, dx, 0)) {
            return false;
        }
        if (curvature2 > 0) {
            // Tangential and normal acceleration are orthogonal in arc length.
            // Use the largest sampled curvature to cover bracketing geometry.
            double gradient[4];
            for (int i = 0; i < 4; ++i) {
                gradient[i] = da[i] - 2 * curvature2 * center * dx[i];
            }
            const double slack = limits.pathAcceleration * limits.pathAcceleration - mid * mid - curvature2 * center * center;
            if (!barrier(slack, gradient, dm, 2)) {
                return false;
            }
        }
        for (int side : {0, 2}) {
            const double X = x[side], acc = x[side + 1];
            const double slope = (side == 0 ? 4 * m - 3 * a - b : a + 3 * b - 4 * m) * h;
            double ds[4];
            for (int i = 0; i < 4; ++i) {
                ds[i] = (side == 0 ? 2 : -2) * h * (dm[i] - (i == side + 1));
            }
            const double J = p.maximumJerk;
            double g[4]{};
            for (bool midPoint : {true, false}) {
                const double speed2 = midPoint ? center : X;
                if constexpr (derivatives) {
                    for (int i = 0; i < 4; ++i) {
                        g[i] = -slope * (slope * (!midPoint ? double(i == side) : dx[i]) + 2 * speed2 * ds[i]);
                    }
                }
                if (!barrier(J * J - speed2 * slope * slope, g, ds, 2 * speed2)) {
                    return false;
                }
            }
            if (!metrics.empty() && (!derivatives || !activity || activity->active[side / 2])) {
                // The midpoint has a different one-sided jerk on each half.
                // Use the largest sampled norm for this side, including its
                // speed, acceleration and slope derivatives.
                double worst = -1, dS = 0, dA = 0, dX = 0;
                for (const auto &q : metrics) {
                    const auto [s, aPart, xPart] = q.multiply(slope, mid, center);
                    const double norm = slope * s + mid * aPart + center * xPart;
                    if (norm > worst) {
                        worst = norm;
                        dS = s;
                        dA = aPart;
                        dX = xPart;
                    }
                }
                if constexpr (derivatives) {
                    for (int i = 0; i < 4; ++i) {
                        g[i] = -worst * dx[i] - 2 * center * (dS * ds[i] + dA * dm[i] + dX * dx[i]);
                    }
                }
                const double squared = center * worst;
                const double limit = limits.pathJerk * limits.pathJerk;
                if (!derivatives && activity) {
                    activity->active[side / 2] = squared >= JerkActivity::fraction * JerkActivity::fraction * limit;
                }
                if (!barrier(limit - squared, g, ds, 2 * center)) {
                    return false;
                }
            }
            if (metrics.empty() || X == 0) {
                continue;
            }
            // At each endpoint, path acceleration is F and jerk is sqrt(X)*B.
            const auto &q = side == 0 ? metrics.front() : metrics.back();
            const auto [dS, dA, dX] = q.multiply(slope, acc, X);
            const double norm = slope * dS + acc * dA + X * dX;
            const double dAa = q.tt * acc + q.tc * X / 3;
            const double dAx = q.tc * acc / 3 + q.cc * X / 9;
            const double normA = acc * dAa + X * dAx;
            for (int i = 0; i < 4; ++i) {
                g[i] = -2 * X * dS * ds[i];
            }
            g[side] -= norm + 2 * X * dX;
            g[side + 1] -= 2 * X * dA;
            if (!barrier(limits.pathJerk * limits.pathJerk - X * norm, g, ds, 2 * X)) {
                return false;
            }
            double ag[4]{}, unit[4]{};
            ag[side] = -2 * dAx;
            ag[side + 1] = -2 * dAa;
            unit[side + 1] = 1;
            if (!barrier(limits.pathAcceleration * limits.pathAcceleration - normA, ag, unit, 2)) {
                return false;
            }
        }
        return true;
    }

    template <class Pieces, class States, class Limits, class Settings>
    bool optimize(const Pieces &pieces, const States &seed, States &states, const Limits &limits, std::size_t &iterations, experimental::SpatialReachability *reachability, double &polygonWeight, const Settings &settings) {
        const auto n = pieces.size();
        std::vector<double> z(2 * n + 2), dz(z.size()), trial(z.size()), weights(n + 1);
        std::vector<JerkActivity> activity(n);
        std::vector<double> curvature2(n);
        std::vector<JerkMetric> metrics;
        std::vector<std::size_t> offsets;
        offsets.reserve(n + 1);
        metrics.reserve(2 * n);
        offsets.push_back(0);
        for (std::size_t i = 0; i < n; ++i) {
            settings.checkProgress(i);
            const auto &piece = pieces[i];
            if (piece.requiresCoupledCheck) {
                for (const auto &station : piece.stations) {
                    metrics.emplace_back(station);
                }
            }
            offsets.push_back(metrics.size());
        }
        const auto samplesFor = [&](std::size_t i) -> std::span<const JerkMetric> {
            return std::span(metrics).subspan(offsets[i], offsets[i + 1] - offsets[i]);
        };
        std::vector<Row> rows(z.size());
        double total = 0;
        for (std::size_t i = 0; i < n; ++i) {
            settings.checkProgress(i);
            const auto &p = pieces[i];
            if (!std::isfinite(p.maximumJerk + p.maximumAcceleration + p.maximumVelocity)) {
                return false;
            }
            const double left = std::max(states[i].velocity, seed[i].velocity);
            const double right = std::max(states[i + 1].velocity, seed[i + 1].velocity);
            const double v = std::max(1e-12, (left + right) / 2);
            curvature2[i] = maximumCurvatureSquared(p);
            const double weight = rampWeight(p, seed[i].velocity, seed[i + 1].velocity);
            weights[i] += weight;
            weights[i + 1] += weight;
            total += 2 * p.length / v;
        }
        // The triangular acceleration model needs length >= v?/A and
        // length? >= 2v?/J for a stop. A time-domain ramp with an acceleration
        // plateau can stop sooner. If that exact ramp fits on a straight end
        // piece, relax only its proposal model to the triangular length.
        // Materialization always uses the actual length and caller limits.
        const auto rampLength = [](const auto &piece, double v) {
            const double A = piece.maximumAcceleration, J = piece.maximumJerk;
            const double duration = v * J < A * A ? 2 * std::sqrt(v / J) : v / A + A / J;
            if (piece.requiresCoupledCheck || piece.length < v * duration / 2 * (1 - 1e-10)) {
                return piece.length;
            }

            return std::max({piece.length, v * v / A, std::sqrt(2 * v * v * v / J)});
        };
        const auto a0 = states.front().acceleration;
        const auto a1 = states.back().acceleration;
        const auto leftLength = a0 == 0 ? rampLength(pieces.front(), states.front().velocity) : pieces.front().length;
        const auto rightLength = a1 == 0 ? rampLength(pieces.back(), states.back().velocity) : pieces.back().length;
        const auto modelLength = [&](std::size_t i) {
            if (i == 0) {
                return leftLength;
            }
            return i + 1 == n ? rightLength : pieces[i].length;
        };

        bool exactEnds = false;
        const auto initialize = [&](double scale) {
            for (std::size_t i = 1; i < n; ++i) {
                z[2 * i] = scale * seed[i].velocity * seed[i].velocity;
            }
            // X = v^2 and dX/ds = 2a. Keep both endpoint pairs fixed on every retry.
            z[1] = a0;
            z[2 * n + 1] = a1;
            // Extend each boundary inward until it meets the interior seed.
            z[0] = states.front().velocity * states.front().velocity;
            z[2 * n] = states.back().velocity * states.back().velocity;
            if (exactEnds) {
                return;
            }
            for (bool reverse : {false, true}) {
                for (std::size_t step = 1; step < n; ++step) {
                    const auto i = reverse ? n - step : step;
                    const auto index = reverse ? i : i - 1;
                    const auto &piece = pieces[index];
                    if (modelLength(index) > piece.length) {
                        break;
                    }
                    const double high = z[2 * (reverse ? i + 1 : i - 1)];
                    auto &low = z[2 * i];
                    if (low >= high) {
                        break;
                    }

                    // With zero station accelerations, |a_mid| = dx/L and
                    // max |j| = 2 sqrt(high) dx/L^2. Retain barrier headroom.
                    const double drop = piece.length * std::min(piece.maximumAcceleration, piece.maximumJerk * piece.length / (2 * std::sqrt(high)));
                    low = std::max(low, high - 0.9 * drop);
                }
            }
        };

        // Assemble the negative gradient and Hessian. For line search,
        // check the same slacks without touching the factored matrix.
        auto assemble = [&](const auto &x, double mu, bool derivatives) {
            settings.checkProgress();
            if (derivatives) {
                std::fill(rows.begin(), rows.end(), Row{});
            }
            for (std::size_t i = 1; i < n; ++i) {
                auto j = 2 * i;
                double X = x[j], a = x[j + 1];
                const auto &l = pieces[i - 1], &r = pieces[i];
                double A = std::min(l.maximumAcceleration, r.maximumAcceleration);
                double V = std::min(l.maximumVelocity, r.maximumVelocity);
                const double C = headroomCoefficient(l, r, a);
                double gap = V * V - X - C * a * a;
                if (!(X > 0 && gap > 0 && std::abs(a) < A)) {
                    return false;
                }
                if (derivatives) {
                    double g = weights[i] * n / total / (2 * X * std::sqrt(X) * mu);
                    rows[j].rhs = g + 1 / X - 1 / gap;
                    rows[j].h[0] = 1.5 * g / X + 1 / (X * X) + 1 / (gap * gap);
                    rows[j + 1].rhs = 1 / (A + a) - 1 / (A - a) - 2 * C * a / gap;
                    rows[j + 1].h[0] = 1 / ((A + a) * (A + a)) + 1 / ((A - a) * (A - a)) + 2 * C / gap + 4 * C * C * a * a / (gap * gap);
                    rows[j + 1].h[1] = 2 * C * a / (gap * gap);
                }
            }
            const std::size_t inset = exactEnds ? 1 : 0;
            for (std::size_t i = inset; i < n - inset; ++i) {
                settings.checkProgress(i);
                const auto &p = pieces[i];
                auto *block = derivatives ? rows.data() + 2 * i : nullptr;
                const auto *state = x.data() + 2 * i;
                const auto length = modelLength(i);
                const auto samples = samplesFor(i);
                const bool feasible = derivatives
                    ? spatialPiece<true>(p, limits, state, block, length, curvature2[i], samples, &activity[i])
                    : spatialPiece<false>(p, limits, state, nullptr, length, curvature2[i], samples, &activity[i]);
                if (!feasible) {
                    return false;
                }
            }
            return true;
        };
        // On a fine grid the required change may be impossible with zero
        // acceleration at every station. A cubic in distance carries acceleration
        // across the cuts while matching the requested endpoint derivatives.
        const auto smoothRamp = [&] {
            double length = 0;
            for (const auto &piece : pieces) {
                length += piece.length;
            }

            double distance = 0;
            const double delta = z[2 * n] - z[0];
            for (std::size_t i = 1; i < n; ++i) {
                distance += pieces[i - 1].length;
                const double t = distance / length;
                const double u = 1 - t;
                z[2 * i] = z[0] + delta * t * t * (3 - 2 * t) + 2 * length * t * u * (u * a0 - t * a1);
                z[2 * i + 1] = 3 * delta * t * u / length + u * (1 - 3 * t) * a0 + t * (3 * t - 2) * a1;
            }
        };

        const bool relaxed = leftLength > pieces.front().length || rightLength > pieces.back().length;
        // A relaxed end ramp can make the interior proposal too aggressive
        // for exact transitions. Start at half the usual interior speed
        // (one quarter of the squared-speed scale) to reduce local repairs.
        double scale = relaxed ? 0.1 : 0.4;
        initialize(scale);
        while (!assemble(z, 1, false)) {
            if (!exactEnds && (z.front() > 0 || z[2 * n] > 0 || a0 != 0 || a1 != 0)) {
                smoothRamp();
                if (assemble(z, 1, false)) {
                    break;
                }
                // If the two-half model cannot fit a fixed endpoint, let the
                // exact transition solver and local repairs join the interior.
                exactEnds = true;
                for (std::size_t i = 1; i < n; ++i) {
                    z[2 * i + 1] = 0;
                }
            }
            scale *= 0.5;
            if (scale < 1e-12) {
                return false;
            }
            initialize(scale);
        }

        if (reachability) {
            auto proposal = z;
            if (polygonSeed(*reachability, pieces, states.front(), states.back(), proposal)) {
                // Keep the original strictly feasible seed as an anchor.
                // Interpolate only internal states and recheck coupled slacks.
                for (double weight = 0.875; weight >= 0.05; weight *= 0.5) {
                    trial = z;
                    for (std::size_t j = 2; j < 2 * n; ++j) {
                        trial[j] = std::lerp(z[j], proposal[j], weight);
                    }
                    if (assemble(trial, 1, false)) {
                        polygonWeight = weight;
                        z.swap(trial);
                        break;
                    }
                }
                if (polygonWeight == 0) {
                    assemble(z, 1, false);
                }
            }
        }

        // Minimize the ramp-weighted sum of inverse speeds. Each accepted
        // step reduces the log barrier weight when backtracking permits it.
        constexpr double initialBarrier = 0.04;
        double mu = initialBarrier;
        for (int iter = 0; iter < 20; ++iter) {
            if (!assemble(z, mu, true)) {
                return false;
            }
            // Eliminate the three subdiagonals, leaving the two fixed
            // variables at each end untouched. Linear cost per iteration.
            for (std::size_t i = 2; i < 2 * n; ++i) {
                auto &r = rows[i];
                if (!(r.h[0] > 0 && std::isfinite(r.h[0]))) {
                    return false;
                }
                for (std::size_t j = i + 1; j < std::min(2 * n, i + 4); ++j) {
                    double f = rows[j].h[j - i] / r.h[0];
                    rows[j].rhs -= f * r.rhs;
                    for (std::size_t m = i + 1; m <= j; ++m) {
                        rows[j].h[j - m] -= f * rows[m].h[m - i];
                    }
                }
            }
            for (std::size_t i = 2 * n; i-- > 2;) {
                double b = rows[i].rhs;
                for (std::size_t j = i + 1; j < std::min(2 * n, i + 4); ++j) {
                    b -= rows[j].h[j - i] * dz[j];
                }
                dz[i] = b / rows[i].h[0];
            }
            // Dampen until strictly feasible. Shrink the barrier weight only
            // after a substantial step.
            double step = 1;
            for (;; step *= .6) {
                if (step < 1e-12) {
                    return false;
                }
                for (std::size_t i = 0; i < z.size(); ++i) {
                    trial[i] = z[i] + step * dz[i];
                }
                if (assemble(trial, mu, false)) {
                    break;
                }
            }
            z.swap(trial);
            ++iterations;
            if (step >= 0.5) {
                mu = std::max(1e-8, mu * 0.5);
                // On coupled paths, pushing closer to the approximate barrier
                // can increase exact transition repairs. Stop after five
                // successful barrier reductions, not five Newton attempts.
                if (!metrics.empty() && mu <= initialBarrier / 32) {
                    break;
                }
            }
        }

        // Restore exact cruise plateaus when very close to the cap.
        // Ruckig and the normal sampled checks still vet the proposal.
        constexpr double snap = 1e-4;
        for (std::size_t i = 1; i < n; ++i) {
            double v = std::sqrt(z[2 * i]);

            const auto V = std::min(pieces[i - 1].maximumVelocity, pieces[i].maximumVelocity);
            const auto A = std::min(pieces[i - 1].maximumAcceleration, pieces[i].maximumAcceleration);
            if (V - v <= snap * V && std::abs(z[2 * i + 1]) < std::sqrt(snap) * A) {
                // Snapping changes both adjacent profiles after the last
                // line search. Recheck them with all derivatives disabled
                // and all constraints enabled, keeping prior accepted snaps.
                const auto fits = [&](std::size_t j) {
                    return spatialPiece<false>(pieces[j], limits, z.data() + 2 * j, nullptr, modelLength(j), curvature2[j], samplesFor(j));
                };
                const double oldX = z[2 * i], oldA = z[2 * i + 1];
                z[2 * i] = V * V;
                z[2 * i + 1] = 0;
                if (!fits(i - 1) || !fits(i)) {
                    z[2 * i] = oldX;
                    z[2 * i + 1] = oldA;
                    states[i] = {.velocity = v, .acceleration = oldA};
                    continue;
                }
                states[i] = {.velocity = V};
            } else {
                states[i] = {.velocity = v, .acceleration = z[2 * i + 1]};
            }
        }
        return true;
    }
} // namespace path_tempo::detail::spatial
