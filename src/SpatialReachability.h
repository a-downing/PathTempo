#pragma once

#include "path_tempo/SpatialReachability.h"

namespace path_tempo::detail::spatial {
    // Keep the solver's interleaved squared speeds and accelerations private.
    inline bool polygonSeed(experimental::SpatialReachability &reachability, const auto &pieces, BoundaryState state, BoundaryState end, std::span<double> proposal) {
        std::vector<experimental::ReachabilityPiece> limits;
        limits.reserve(pieces.size());
        for (const auto &piece : pieces) {
            limits.push_back({piece.length, piece.maximumVelocity, piece.maximumAcceleration, piece.maximumJerk});
        }
        if (!reachability.update(limits, end)) {
            return false;
        }

        for (std::size_t i = 0; i < pieces.size(); ++i) {
            const auto next = reachability.next(i, state);
            if (!next) {
                return false;
            }
            state = *next;
            proposal[2 * i + 2] = state.velocity * state.velocity;
            proposal[2 * i + 3] = state.acceleration;
        }

        return true;
    }
}
