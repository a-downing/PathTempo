#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <span>
#include <vector>

#include "path_tempo/Types.h"

namespace path_tempo::experimental {
    struct ReachabilityPiece {
        double length;
        double maximumVelocity;
        double maximumAcceleration;
        double maximumJerk;

        bool operator==(const ReachabilityPiece &) const = default;
    };

    struct StateRange {
        double minimum;
        double maximum;
    };

    // Scalar candidate generator only. Neither membership nor exclusion
    // certifies feasibility under the original coupled path constraints.
    class SpatialReachability {
        struct Point {
            double x; // squared speed, or its middle Bernstein control
            double a;
        };
        using Polygon = std::vector<Point>;
        static constexpr std::size_t maxVertices = 12;
        struct Section {
            ReachabilityPiece piece;
            std::array<Point, maxVertices> points;
            std::size_t count;

            std::span<const Point> mid() const {
                return std::span(points).first(count);
            }
        };

        // Terminal first: adding or changing a prefix leaves the suffix intact.
        std::vector<Section> sections;
        BoundaryState terminal{};
        std::size_t reused = 0;
        bool ready = false;

        // Clip both sides of a strip in one walk, including edges crossing
        // the entire strip. Keep the original winding and avoid duplicate cuts.
        static void clip(Polygon &poly, Polygon &scratch, double Point::*axis, double low, double high) {
            if (poly.empty()) {
                return;
            }

            if (std::ranges::all_of(poly, [&](Point p) { return p.*axis >= low && p.*axis <= high; })) {
                return;
            }

            scratch.clear();
            auto prev = poly.back();
            for (auto point : poly) {
                const double a = prev.*axis, b = point.*axis;
                const auto cut = [&](double edge) {
                    const double t = (edge - a) / (b - a);
                    Point p{std::lerp(prev.x, point.x, t), std::lerp(prev.a, point.a, t)};
                    p.*axis = edge;
                    scratch.push_back(p);
                };
                if (a < low && b > low) {
                    cut(low);
                }
                if (a > high && b < high) {
                    cut(high);
                }
                if (b < low && a > low) {
                    cut(low);
                } else if (b > high && a < high) {
                    cut(high);
                } else if (low <= b && b <= high) {
                    scratch.push_back(point);
                }
                prev = point;
            }
            poly.swap(scratch);
        }

        // The vertical jerk interval shifts the lower chain down and upper
        // chain up. Shear back to the entry using x0 = m - h*a0.
        static void entrances(const Section &section, Polygon &out) {
            const auto mid = section.mid();
            const auto &p = section.piece;
            const double change = p.length * p.maximumJerk / p.maximumVelocity;
            const auto [left, right] = std::minmax_element(mid.begin(), mid.end(), [](Point p, Point q) {
                return p.x == q.x ? p.a < q.a : p.x < q.x;
            });

            out.clear();
            for (auto it = mid.begin(); it != mid.end(); ++it) {
                const auto add = [&](double a) { out.push_back({it->x - p.length * a, a}); };
                const bool lower = left <= right ? left <= it && it <= right : it >= left || it <= right;
                if (it == left && left != right) {
                    add(it->a + change);
                }
                add(it->a + (lower ? -change : change));
                if (it == right) {
                    add(it->a + change);
                }
            }
        }

        static void simplify(Polygon &polygon) {
            while (polygon.size() > maxVertices) {
                const auto n = polygon.size();
                double smallest = std::numeric_limits<double>::infinity();
                std::size_t least = 0;
                for (std::size_t i = 0; i < n; ++i) {
                    const auto p = polygon[i ? i - 1 : n - 1], q = polygon[i], r = polygon[i + 1 == n ? 0 : i + 1];
                    const double area = std::abs((q.x - p.x) * (r.a - p.a) - (q.a - p.a) * (r.x - p.x));
                    if (area < smallest) {
                        least = i;
                        smallest = area;
                    }
                }
                polygon.erase(polygon.begin() + least);
            }
        }

        static std::optional<StateRange> slice(std::span<const Point> poly, double x, double eps) {
            double lo = std::numeric_limits<double>::infinity(), hi = -lo;
            auto prev = poly.back();
            for (const auto point : poly) {
                if (std::abs(x - point.x) <= eps) {
                    lo = std::min(lo, point.a);
                    hi = std::max(hi, point.a);
                } else if ((prev.x < x && x < point.x) || (point.x < x && x < prev.x)) {
                    const double a = std::lerp(prev.a, point.a, (x - prev.x) / (point.x - prev.x));
                    lo = std::min(lo, a);
                    hi = std::max(hi, a);
                }
                prev = point;
            }
            if (!std::isfinite(lo) || !std::isfinite(hi)) {
                return std::nullopt;
            }

            return StateRange{lo, hi};
        }

        const Section &section(std::size_t i) const {
            return sections[sections.size() - 1 - i];
        }

    public:
        // Reuse requires identical scalar limits and lengths all the way to
        // the same terminal state. A changed end invalidates the entire pass.
        bool update(std::span<const ReachabilityPiece> pieces, BoundaryState end) {
            reused = 0;
            if (ready && end.velocity == terminal.velocity && end.acceleration == terminal.acceleration) {
                while (reused < sections.size() && reused < pieces.size() && sections[reused].piece == pieces[pieces.size() - 1 - reused]) {
                    ++reused;
                }
            }
            ready = false;
            if (pieces.empty() || end.velocity < 0 || !std::isfinite(end.velocity) || !std::isfinite(end.acceleration)) {
                return false;
            }

            terminal = end;
            sections.resize(pieces.size());
            Polygon poly, scratch;
            for (std::size_t k = reused; k < pieces.size(); ++k) {
                auto &row = sections[k];
                row.piece = pieces[pieces.size() - 1 - k];
                const auto &p = row.piece;
                const double v = p.maximumVelocity, a = p.maximumAcceleration, h = p.length;
                if (!(v > 0 && a > 0 && h > 0 && p.maximumJerk > 0 && std::isfinite(v * v) && std::isfinite(a) && std::isfinite(h * p.maximumJerk / v))) {
                    return false;
                }

                if (k == 0) {
                    poly = {{end.velocity * end.velocity, end.acceleration}};
                } else {
                    entrances(sections[k - 1], poly);
                }
                // The outgoing and incoming limits apply at the same station.
                const auto &next = k ? sections[k - 1].piece : p;
                const double speed = std::min(v, next.maximumVelocity);
                const double accel = std::min(a, next.maximumAcceleration);
                clip(poly, scratch, &Point::x, 0, speed * speed);
                clip(poly, scratch, &Point::a, -accel, accel);

                // For linear a(s), x = v^2 has controls x0, m, x1 with
                // m = x1 - h*a1 = x0 + h*a0. Bound m as well as both ends.
                for (auto &point : poly) {
                    point.x -= h * point.a;
                }
                clip(poly, scratch, &Point::x, 0, v * v);
                if (poly.empty()) {
                    return false;
                }

                simplify(poly);
                row.count = poly.size();
                std::copy(poly.begin(), poly.end(), row.points.begin());
            }
            ready = true;

            return true;
        }

        std::size_t reusedSuffixSize() const { return ready ? reused : 0; }

        // Candidate speed interval entering piece i at a given acceleration.
        std::optional<StateRange> velocityRange(std::size_t i, double acceleration) const {
            if (!ready || i >= sections.size() || !std::isfinite(acceleration)) {
                return std::nullopt;
            }
            const auto &row = section(i);
            const auto &p = row.piece;
            const auto &previous = i ? section(i - 1).piece : p;
            if (std::abs(acceleration) > std::min(p.maximumAcceleration, previous.maximumAcceleration)) {
                return std::nullopt;
            }

            Polygon poly;
            entrances(row, poly);
            for (auto &point : poly) {
                std::swap(point.x, point.a);
            }
            const auto range = slice(poly, acceleration, 1e-12 * p.maximumAcceleration);
            const double v = std::min(p.maximumVelocity, previous.maximumVelocity);
            if (!range || range->maximum < 0 || range->minimum > v * v) {
                return std::nullopt;
            }

            return StateRange{std::sqrt(std::max(0., range->minimum)), std::sqrt(std::min(v * v, range->maximum))};
        }

        // Return the exit acceleration interval for a fixed entrance.
        std::optional<StateRange> exitAccelerations(std::size_t i, BoundaryState entry) const {
            if (!ready || i >= sections.size()) {
                return std::nullopt;
            }
            const auto &row = section(i);
            const auto &p = row.piece;
            const double a = entry.acceleration, v = p.maximumVelocity;
            const auto &previous = i ? section(i - 1).piece : p;
            if (!(entry.velocity >= 0 && entry.velocity <= std::min(v, previous.maximumVelocity) &&
                  std::abs(a) <= std::min(p.maximumAcceleration, previous.maximumAcceleration))) {
                return std::nullopt;
            }

            const double m = entry.velocity * entry.velocity + p.length * a;
            const auto range = slice(row.mid(), m, 1e-12 * std::max(1., v * v));
            if (!range) {
                return std::nullopt;
            }
            const double change = p.length * p.maximumJerk / v;
            const double lo = std::max(range->minimum, a - change), hi = std::min(range->maximum, a + change);
            if (lo > hi + 1e-10 * p.maximumAcceleration) {
                return std::nullopt;
            }

            return StateRange{lo, std::max(lo, hi)};
        }

        std::optional<BoundaryState> next(std::size_t i, BoundaryState entry, double fraction = 0.95) const {
            const auto range = exitAccelerations(i, entry);
            if (!range || !(fraction >= 0 && fraction <= 1)) {
                return std::nullopt;
            }
            if (i + 1 == sections.size()) {
                return terminal;
            }
            const auto cap = std::min(section(i).piece.maximumAcceleration, section(i + 1).piece.maximumAcceleration);
            const double a = std::clamp(std::lerp(range->minimum, range->maximum, fraction), -cap, cap);
            const double x = entry.velocity * entry.velocity + section(i).piece.length * (entry.acceleration + a);

            return BoundaryState{std::min({std::sqrt(std::max(0., x)), section(i).piece.maximumVelocity, section(i + 1).piece.maximumVelocity}), a};
        }
    };
}
