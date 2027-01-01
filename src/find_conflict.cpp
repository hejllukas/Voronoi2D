// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#include "find_conflict.hpp"

#include "geometry/turn.hpp"
#include "voronoi2d/build.hpp"
#include "voronoi2d/geometry.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <optional>
#include <set>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace voronoi2d::detail {

namespace {

/**
 * @brief Segment of the input that goes from left to right, or up when it is vertical.
 */
struct InputSegment
{
    Segment segment;
    Site    site;
};

/**
 * @brief Point of the input or an endpoint of a segment.
 */
struct InputPlace
{
    Point place;
    Site  site;
};

/**
 * @brief Returns the turn from the line of the segment to the point. It is left when the point lies above the line.
 */
TurnType side_of(const Segment &line, const Point &point)
{
    return turn_of(line.end - line.start, point - line.start);
}

/**
 * @brief Tells whether the point lies on the segment, but not in its endpoint.
 */
bool contains_inside(const Segment &segment, const Point &point)
{
    return PointOrder()(segment.start, point) && PointOrder()(point, segment.end) &&
           side_of(segment, point) == TurnType::Straight;
}

bool are_on_opposite_sides(const Segment &line, const Point &first, const Point &second)
{
    const TurnType side1 = side_of(line, first);
    const TurnType side2 = side_of(line, second);
    return side1 != side2 && side1 != TurnType::Straight && side2 != TurnType::Straight;
}

/**
 * @brief Tells whether two different segments have a common place other than a shared endpoint.
 */
bool are_in_conflict(const Segment &first, const Segment &second)
{
    return contains_inside(first, second.start) || contains_inside(first, second.end) ||
           contains_inside(second, first.start) || contains_inside(second, first.end) ||
           (are_on_opposite_sides(first, second.start, second.end) &&
            are_on_opposite_sides(second, first.start, first.end));
}

/**
 * @brief The order in which segments are met, and from one place from the lowest one. Segments that overlap from their
 * start are next to each other.
 */
bool is_before(const InputSegment &first, const InputSegment &second)
{
    const Segment &segment1 = first.segment;
    const Segment &segment2 = second.segment;
    if (segment1.start != segment2.start) {
        return PointOrder()(segment1.start, segment2.start);
    }

    const TurnType turn = turn_of(segment1.end - segment1.start, segment2.end - segment2.start);
    return turn == TurnType::Straight ? PointOrder()(segment1.end, segment2.end) : turn == TurnType::Left;
}

/**
 * @brief The order of segments that one vertical line crosses, from the lowest one.
 *
 * It does not change while the line moves, unless two of them meet. A point can be compared with them too, it is equal
 * to those that go through it.
 */
struct IsBelow
{
    using is_transparent = void;

    bool operator()(const InputSegment *first, const InputSegment *second) const
    {
        const Segment &segment1 = first->segment;
        const Segment &segment2 = second->segment;
        if (segment1.start == segment2.start) {
            return is_before(*first, *second);
        }

        // The one that starts later is compared where it starts, there the other one is already.
        return PointOrder()(segment1.start, segment2.start) ? (*this)(first, segment2.start)
                                                            : (*this)(segment1.start, second);
    }

    bool operator()(const InputSegment *segment, const Point &point) const
    {
        return side_of(segment->segment, point) == TurnType::Left;
    }

    bool operator()(const Point &point, const InputSegment *segment) const
    {
        return side_of(segment->segment, point) == TurnType::Right;
    }
};

/**
 * @brief Puts segments before points and lower indices before higher ones.
 */
Conflict make_conflict(const Site &first, const Site &second)
{
    const auto order = [](const Site &site) { return std::pair(site.type == SiteType::InputPoint, site.input_index); };
    return order(second) < order(first) ? Conflict{second, first} : Conflict{first, second};
}

} // namespace

std::optional<Conflict> find_conflict(std::span<const Point>   points,
                                      std::span<const Segment> segments,
                                      bool                     reports_same_segments)
{
    // The algorithm of Shamos and Hoey. A vertical line goes from left to right and keeps the segments that it crosses
    // sorted from the lowest one. Before two of them meet they have to be neighbors, so only new neighbors are
    // compared. Places with the same x are visited from the lowest one, as if the line was turned a little. That is why
    // vertical segments are like any others.
    std::vector<InputSegment> input_segments;
    std::vector<InputPlace>   places;
    input_segments.reserve(segments.size());
    places.reserve(points.size() + 2 * segments.size());
    for (std::uint32_t i = 0; i < points.size(); ++i) {
        places.push_back({points[i], {SiteType::InputPoint, i}});
    }

    for (std::uint32_t i = 0; i < segments.size(); ++i) {
        const auto [start, end] = segments[i];
        const Site site         = {SiteType::Segment, i};
        places.push_back({start, site});
        // A segment of zero length is only a point.
        if (start != end) {
            places.push_back({end, site});
            input_segments.push_back({PointOrder()(start, end) ? Segment{start, end} : Segment{end, start}, site});
        }
    }

    // Equal items keep the order of the input, so the result is always the same.
    std::ranges::stable_sort(places, PointOrder(), &InputPlace::place);
    std::ranges::stable_sort(input_segments, is_before);
    if (!reports_same_segments) {
        const auto copies = std::ranges::unique(input_segments, {}, &InputSegment::segment);
        input_segments.erase(copies.begin(), copies.end());
    }

    const auto overlap =
        std::ranges::adjacent_find(input_segments, [](const InputSegment &first, const InputSegment &second) {
            return first.segment.start == second.segment.start &&
                   side_of(first.segment, second.segment.end) == TurnType::Straight;
        });
    if (overlap != input_segments.end()) {
        return make_conflict(overlap->site, std::next(overlap)->site);
    }

    std::set<const InputSegment *, IsBelow> crossed_segments;
    auto                                    next_segment = input_segments.cbegin();
    for (auto it = places.cbegin(); it != places.cend();) {
        const Point place      = it->place;
        const auto [on, above] = crossed_segments.equal_range(place);
        const auto inside =
            std::find_if(on, above, [&](const InputSegment *segment) { return segment->segment.end != place; });
        if (inside != above) {
            return make_conflict((*inside)->site, it->site);
        }

        crossed_segments.erase(on, above);
        const InputSegment *lower = above == crossed_segments.begin() ? nullptr : *std::prev(above);
        for (; next_segment != input_segments.cend() && next_segment->segment.start == place; ++next_segment) {
            if (lower != nullptr && are_in_conflict(lower->segment, next_segment->segment)) {
                return make_conflict(lower->site, next_segment->site);
            }

            lower = &*next_segment;
            crossed_segments.insert(above, lower);
        }

        if (lower != nullptr && above != crossed_segments.end() && are_in_conflict(lower->segment, (*above)->segment)) {
            return make_conflict(lower->site, (*above)->site);
        }

        it = std::ranges::find_if(it, places.cend(), [&](const InputPlace &other) { return other.place != place; });
    }

    return std::nullopt;
}

void require_32_bit_indices(std::span<const Point> points, std::span<const Segment> segments)
{
    // A segment gives three sites and a site at most six half-edges. A straight corner adds two more.
    constexpr std::size_t max_sites = std::numeric_limits<std::uint32_t>::max() / 8;
    if (points.size() > max_sites || segments.size() > (max_sites - points.size()) / 3) {
        throw std::length_error("Too many points or segments for a Voronoi diagram with 32-bit indices.");
    }
}

} // namespace voronoi2d::detail

namespace voronoi2d {

std::optional<Conflict> find_conflict(std::span<const Point> points, std::span<const Segment> segments)
{
    detail::require_32_bit_indices(points, segments);
    return detail::find_conflict(points, segments, true);
}

} // namespace voronoi2d
