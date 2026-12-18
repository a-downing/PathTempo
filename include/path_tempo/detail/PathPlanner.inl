#pragma once

#include <algorithm>
#include <cmath>
#include <format>

namespace path_tempo {
    namespace detail {
        // Tiny tangent components do not produce stable finite constraint
        // quotients in double precision and are treated as zero.
        inline constexpr double TANGENT_COMPONENT_ZERO_TOLERANCE = 1e-15;
        // The squared tangent norm accumulates one rounding contribution per
        // coordinate; 1e-9 accepts sampled unit vectors without masking bad input.
        inline constexpr double UNIT_TANGENT_SQUARED_TOLERANCE = 1e-9;
        // Station endpoints originate in independent arc-length calculations,
        // so accept a small absolute roundoff floor near the distance origin.
        inline constexpr double STATION_DISTANCE_ABSOLUTE_TOLERANCE = 1e-12;
        // Scale endpoint coverage tolerance with piece length to accommodate
        // accumulated integration and inversion error on long pieces.
        inline constexpr double STATION_DISTANCE_RELATIVE_TOLERANCE = 1e-10;
        // Adjacent samples may differ by ordinary normalization noise, but a
        // larger tangent change represents a real C1 discontinuity.
        inline constexpr double TANGENT_CONTINUITY_TOLERANCE = 1e-9;
        // Scale the near-zero floor by local path length so it has curvature
        // units and remains invariant when the same geometry changes units.
        inline constexpr double CURVATURE_CONTINUITY_SCALED_ABSOLUTE_TOLERANCE = 1e-9;
        // Curvature is numerically derived, so allow modest relative roundoff
        // without masking a meaningful jump at small nonzero curvature.
        inline constexpr double CURVATURE_CONTINUITY_RELATIVE_TOLERANCE = 1e-8;
    }

    template<std::size_t DoF>
    std::expected<PlannedPath, PlanningError> PathPlanner::solve(const PathPlanningRequest<DoF> &request, const MaterializationCorrection &materializationCorrection) {
        if (request.pieces.empty()) {
            return std::unexpected(PlanningError {
                .code = PlanningErrorCode::InvalidInput,
                .message = "path planning requires at least one piece",
            });
        }

        if (!std::isfinite(request.beginning.velocity) || !std::isfinite(request.beginning.acceleration) || !std::isfinite(request.ending.velocity) || !std::isfinite(request.ending.acceleration) || request.beginning.velocity < 0.0 || request.ending.velocity < 0.0 || request.settings.maximumCorrectionPasses == 0 || (request.settings.boundaryAccelerationMode != BoundaryAccelerationMode::Zero && request.settings.boundaryAccelerationMode != BoundaryAccelerationMode::Optimized && request.settings.boundaryAccelerationMode != BoundaryAccelerationMode::Spatial)) {
            return std::unexpected(PlanningError {
                .code = PlanningErrorCode::InvalidInput,
                .message = "path planning received invalid boundary state or solver settings",
            });
        }

        if (std::isnan(request.limits.pathAcceleration) || request.limits.pathAcceleration <= 0.0 || std::isnan(request.limits.pathJerk) || request.limits.pathJerk <= 0.0) {
            return std::unexpected(PlanningError {
                .code = PlanningErrorCode::InvalidInput,
                .message = "path planning requires positive aggregate acceleration and jerk limits",
            });
        }

        for (std::size_t axis = 0; axis < DoF; ++axis) {
            if (!(request.limits.coordinateVelocity[axis] > 0.0 && request.limits.coordinateAcceleration[axis] > 0.0 && request.limits.coordinateJerk[axis] > 0.0)) {
                return std::unexpected(PlanningError {
                    .code = PlanningErrorCode::InvalidInput,
                    .message = "path planning requires positive coordinate limits",
                });
            }
        }

        // Reserve one stable backing array for every station view in solveLocal.
        std::vector<LocalPiece::Station> stationStorage;
        std::size_t totalStations = 0;
        for (std::size_t i = 0; i < request.pieces.size(); ++i) {
            request.settings.checkProgress(i);
            const auto &piece = request.pieces[i];
            if (piece.stations.size() > stationStorage.max_size() - totalStations) {
                return std::unexpected(PlanningError {
                    .code = PlanningErrorCode::CapacityExceeded,
                    .message = "too many differential stations",
                });
            }
            totalStations += piece.stations.size();
        }
        stationStorage.reserve(totalStations);

        std::vector<LocalPiece> localPieces;
        localPieces.reserve(request.pieces.size());
        PieceIndexMap pieceIndices;
        pieceIndices.reserve(request.pieces.size());

        for (std::size_t pieceIndex = 0; pieceIndex < request.pieces.size(); ++pieceIndex) {
            request.settings.checkProgress(pieceIndex);
            const auto &piece = request.pieces[pieceIndex];
            const auto inserted = pieceIndices.emplace(piece.id, pieceIndex).second;

            if (!inserted) {
                return std::unexpected(PlanningError {
                    .code = PlanningErrorCode::InvalidInput,
                    .message = std::format("path piece {} repeats piece ID {}", pieceIndex, piece.id),
                });
            }

            if (!std::isfinite(piece.length) || piece.length <= 0.0 || !std::isfinite(piece.maxVelocity) || piece.maxVelocity <= 0.0 || piece.stations.empty()) {
                return std::unexpected(PlanningError {
                    .code = PlanningErrorCode::InvalidInput,
                    .message = std::format("path piece {} has invalid length, maximum velocity, or stations", pieceIndex),
                });
            }

            if (std::isnan(piece.initialLimits.velocity) || piece.initialLimits.velocity <= 0.0 || std::isnan(piece.initialLimits.acceleration) || piece.initialLimits.acceleration <= 0.0 || std::isnan(piece.initialLimits.jerk) || piece.initialLimits.jerk <= 0.0) {
                return std::unexpected(PlanningError {
                    .code = PlanningErrorCode::InvalidInput,
                    .message = std::format("path piece {} has invalid initial scalar limits", pieceIndex),
                });
            }

            auto maximumVelocity = std::min(piece.maxVelocity, piece.initialLimits.velocity);
            auto maximumAcceleration = std::min(request.limits.pathAcceleration, piece.initialLimits.acceleration);
            auto maximumJerk = std::min(request.limits.pathJerk, piece.initialLimits.jerk);

            // Limits are constant over the piece. Take component maxima and
            // whole-vector maxima separately, then invert each bound once.
            Vector<DoF> maximumTangent{};
            Vector<DoF> maximumCurvature{};
            Vector<DoF> maximumThirdDerivative{};
            auto maximumCurvatureMagnitude = 0.0;
            auto maximumThirdDerivativeMagnitude = 0.0;
            auto previousDistance = -1.0;
            const auto firstStation = stationStorage.size();

            for (std::size_t stationIndex = 0; stationIndex < piece.stations.size(); ++stationIndex) {
                const auto &station = piece.stations[stationIndex];
                auto stationDistance = station.distance;
                const auto endpointTolerance = std::max(detail::STATION_DISTANCE_ABSOLUTE_TOLERANCE, piece.length * detail::STATION_DISTANCE_RELATIVE_TOLERANCE);

                if (stationIndex == 0 && std::abs(stationDistance) <= detail::STATION_DISTANCE_ABSOLUTE_TOLERANCE) {
                    stationDistance = 0.0;
                }
                if (stationIndex + 1 == piece.stations.size() && std::abs(stationDistance - piece.length) <= endpointTolerance) {
                    stationDistance = piece.length;
                }

                if (!std::isfinite(stationDistance) || stationDistance < previousDistance || stationDistance < 0.0 || stationDistance > piece.length) {
                    return std::unexpected(PlanningError {
                        .code = PlanningErrorCode::InvalidInput,
                        .message = std::format("path piece {} has invalid station ordering at station {}: distance={} previous={} length={}", pieceIndex, stationIndex, station.distance, previousDistance, piece.length),
                    });
                }

                auto tangentSquared = 0.0;
                auto curvatureSquared = 0.0;
                auto thirdDerivativeSquared = 0.0;

                for (std::size_t axis = 0; axis < DoF; ++axis) {
                    const auto tangent = station.tangent[axis];
                    const auto curvature = station.curvature[axis];
                    const auto thirdDerivative = station.thirdDerivative[axis];

                    if (!std::isfinite(tangent) || !std::isfinite(curvature) || !std::isfinite(thirdDerivative)) {
                        return std::unexpected(PlanningError {
                            .code = PlanningErrorCode::InvalidInput,
                            .message = std::format("path piece {} has non-finite geometry", pieceIndex),
                        });
                    }

                    tangentSquared += tangent * tangent;
                    curvatureSquared += curvature * curvature;
                    thirdDerivativeSquared += thirdDerivative * thirdDerivative;
                    maximumTangent[axis] = std::max(maximumTangent[axis], std::abs(tangent));
                    maximumCurvature[axis] = std::max(maximumCurvature[axis], std::abs(curvature));
                    maximumThirdDerivative[axis] = std::max(maximumThirdDerivative[axis], std::abs(thirdDerivative));
                }

                if (std::abs(tangentSquared - 1.0) > detail::UNIT_TANGENT_SQUARED_TOLERANCE) {
                    return std::unexpected(PlanningError {
                        .code = PlanningErrorCode::InvalidInput,
                        .message = std::format("path piece {} has a non-unit station tangent", pieceIndex),
                    });
                }

                // Validation above covers every axis. Trailing zero components
                // contribute nothing to any velocity, acceleration or jerk.
                std::size_t axes = DoF;
                while (axes > 0 && station.tangent[axes - 1] == 0 && station.curvature[axes - 1] == 0 && station.thirdDerivative[axes - 1] == 0) {
                    --axes;
                }

                // Use scaled hypot if squaring would lose the vector's scale.
                const auto magnitude = [](const auto &components, const double squared) {
                    if (std::isnormal(squared)) {
                        return std::sqrt(squared);
                    }

                    auto norm = 0.0;
                    for (const auto component : components) {
                        if (component != 0.0) {
                            norm = std::hypot(norm, component);
                        }
                    }

                    return norm;
                };
                maximumCurvatureMagnitude = std::max(maximumCurvatureMagnitude, magnitude(station.curvature, curvatureSquared));
                maximumThirdDerivativeMagnitude = std::max(maximumThirdDerivativeMagnitude, magnitude(station.thirdDerivative, thirdDerivativeSquared));

                stationStorage.push_back({
                    .distance = stationDistance,
                    .tangent = std::span(station.tangent).first(axes),
                    .curvature = std::span(station.curvature).first(axes),
                    .thirdDerivative = std::span(station.thirdDerivative).first(axes),
                });

                previousDistance = stationDistance;
            }

            const auto stations = std::span{stationStorage}.subspan(firstStation);
            if (stations.front().distance != 0.0 || stations.back().distance != piece.length) {
                return std::unexpected(PlanningError {
                    .code = PlanningErrorCode::InvalidInput,
                    .message = std::format("path piece {} stations do not cover the complete piece", pieceIndex),
                });
            }

            auto squaredCap = std::numeric_limits<double>::infinity();
            auto cubedCap = std::numeric_limits<double>::infinity();
            for (std::size_t axis = 0; axis < DoF; ++axis) {
                if (maximumTangent[axis] > detail::TANGENT_COMPONENT_ZERO_TOLERANCE) {
                    maximumVelocity = std::min(maximumVelocity, request.limits.coordinateVelocity[axis] / maximumTangent[axis]);
                    maximumAcceleration = std::min(maximumAcceleration, request.limits.coordinateAcceleration[axis] / maximumTangent[axis]);
                    maximumJerk = std::min(maximumJerk, request.limits.coordinateJerk[axis] / maximumTangent[axis]);
                }
                if (maximumCurvature[axis] > 0.0) {
                    squaredCap = std::min(squaredCap, request.limits.coordinateAcceleration[axis] / maximumCurvature[axis]);
                }
                if (maximumThirdDerivative[axis] > 0.0) {
                    cubedCap = std::min(cubedCap, request.limits.coordinateJerk[axis] / maximumThirdDerivative[axis]);
                }
            }

            const auto requiresCoupledCheck = maximumCurvatureMagnitude > 0.0 || maximumThirdDerivativeMagnitude > 0.0;
            if (maximumCurvatureMagnitude > 0.0) {
                squaredCap = std::min(squaredCap, request.limits.pathAcceleration / maximumCurvatureMagnitude);
                maximumVelocity = std::min(maximumVelocity, std::sqrt(squaredCap));
            }
            if (maximumThirdDerivativeMagnitude > 0.0) {
                cubedCap = std::min(cubedCap, request.limits.pathJerk / maximumThirdDerivativeMagnitude);
                maximumVelocity = std::min(maximumVelocity, std::cbrt(cubedCap));
            }

            if (!std::isfinite(maximumVelocity) || maximumVelocity <= 0.0 || !std::isfinite(maximumAcceleration) || maximumAcceleration <= 0.0 || !std::isfinite(maximumJerk) || maximumJerk <= 0.0) {
                return std::unexpected(PlanningError {
                    .code = PlanningErrorCode::InvalidInput,
                    .message = std::format("path piece {} has no finite positive scalar limits", pieceIndex),
                });
            }

            localPieces.push_back({piece.id, piece.length, maximumVelocity, maximumAcceleration, maximumJerk, requiresCoupledCheck, stations});

            if (pieceIndex > 0) {
                const auto &previous = request.pieces[pieceIndex - 1].stations.back();
                const auto &current = piece.stations.front();

                for (std::size_t axis = 0; axis < DoF; ++axis) {
                    if (std::abs(previous.tangent[axis] - current.tangent[axis]) > detail::TANGENT_CONTINUITY_TOLERANCE) {
                        return std::unexpected(PlanningError {
                            .code = PlanningErrorCode::InvalidInput,
                            .message = std::format("path pieces {} and {} are not tangent-continuous", pieceIndex - 1, pieceIndex),
                        });
                    }

                    const auto curvatureDifference = std::abs(previous.curvature[axis] - current.curvature[axis]);
                    const auto curvatureMagnitude = std::max(std::abs(previous.curvature[axis]), std::abs(current.curvature[axis]));
                    const auto lengthScale = std::max(request.pieces[pieceIndex - 1].length, piece.length);
                    const auto curvatureTolerance = detail::CURVATURE_CONTINUITY_SCALED_ABSOLUTE_TOLERANCE / lengthScale
                        + detail::CURVATURE_CONTINUITY_RELATIVE_TOLERANCE * curvatureMagnitude;

                    if (curvatureDifference > curvatureTolerance) {
                        return std::unexpected(PlanningError {
                            .code = PlanningErrorCode::InvalidInput,
                            .message = std::format(
                                "path pieces {} and {} are not curvature-continuous on axis {}: previous={} current={} difference={} tolerance={}",
                                pieceIndex - 1, pieceIndex, axis, previous.curvature[axis], current.curvature[axis],
                                curvatureDifference, curvatureTolerance),
                        });
                    }
                }
            }
        }

        CoupledLimits coupledLimits {
            .pathAcceleration = request.limits.pathAcceleration,
            .pathJerk = request.limits.pathJerk,
            .coordinateVelocity = {request.limits.coordinateVelocity.begin(), request.limits.coordinateVelocity.end()},
            .coordinateAcceleration = {request.limits.coordinateAcceleration.begin(), request.limits.coordinateAcceleration.end()},
            .coordinateJerk = {request.limits.coordinateJerk.begin(), request.limits.coordinateJerk.end()},
        };

        return solveLocal(std::move(localPieces), pieceIndices, request.beginning, request.ending, coupledLimits, request.settings, materializationCorrection);
    }
}
