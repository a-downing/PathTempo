#pragma once

#include "path_tempo/Planner.h"

#include <array>
#include <cmath>

namespace path_tempo::detail {
    // One entry per piece across correction passes. Zero endpoint acceleration
    // makes the distance symmetric, so either direction can reuse the result.
    class ReachabilityCache {
    public:
        double solve(const double fixed, const double cap, const double length, const double acceleration, const double jerk) {
            if (cap <= fixed) {
                return cap;
            }

            const std::array key{fixed, cap, length, acceleration, jerk};

            if (key == m_key) {
                return m_result;
            }

            const auto result = reachableVelocity(fixed, cap, length, acceleration, jerk);

            // A cheap cap check must not evict a costly bisection.
            if (result < cap) {
                m_key = key;
                m_result = result;
            }

            return result;
        }

    private:
        std::array<double, 5> m_key{};
        double m_result = 0.0;
    };

    inline double resolveBoundaryRepairWeight(const double weight, const double proposedAcceleration,
        const double maximumJerk, const double durationResolution) {
        if (weight >= 1.0 || !std::isfinite(maximumJerk)) {
            return weight;
        }

        const auto accelerationRampDuration = std::abs(proposedAcceleration * weight) / maximumJerk;

        return accelerationRampDuration <= durationResolution ? 0.0 : weight;
    }

    inline bool preferBoundaryAccelerationCandidate(const double candidateDuration, const double candidateAcceleration,
        const double bestDuration, const double bestAcceleration, const double durationResolution) {
        if (candidateDuration + durationResolution < bestDuration) {
            return true;
        }

        if (bestDuration + durationResolution < candidateDuration) {
            return false;
        }

        return std::abs(candidateAcceleration) < std::abs(bestAcceleration);
    }
}
