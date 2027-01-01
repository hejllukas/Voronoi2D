// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "sweep/arc_search.hpp"

#include "circle/exact_circle.hpp"
#include "geometry/site.hpp"
#include "geometry/turn.hpp"
#include "numeric/cross_product.hpp"
#include "sweep/arc_boundary.hpp"
#include "voronoi2d/geometry.hpp"

#include <cstdint>
#include <optional>

namespace voronoi2d::detail {

bool HitsRightArc::operator()(const SiteEvent &left_site, const SiteEvent &right_site, const Point &new_point) const
{
    if (!left_site.is_segment()) {
        if (!right_site.is_segment()) {
            return hits_right_arc_of_points(left_site, right_site, new_point);
        } else {
            return hits_right_arc_of_point_and_segment(left_site, right_site, new_point, false);
        }
    } else {
        if (!right_site.is_segment()) {
            return hits_right_arc_of_point_and_segment(right_site, left_site, new_point, true);
        } else {
            return hits_right_arc_of_segments(left_site, right_site, new_point);
        }
    }
}

bool HitsRightArc::hits_right_arc_of_points(const SiteEvent &left_site,
                                            const SiteEvent &right_site,
                                            const Point     &new_point) const
{
    const Point &left_point  = left_site.from();
    const Point &right_point = right_site.from();
    if (left_point.x > right_point.x) {
        if (new_point.y <= left_point.y) {
            return false;
        }
    } else if (left_point.x < right_point.x) {
        if (new_point.y >= right_point.y) {
            return true;
        }
    } else {
        return static_cast<std::int64_t>(left_point.y) + static_cast<std::int64_t>(right_point.y) <
               static_cast<std::int64_t>(new_point.y) * 2;
    }

    return is_less(left_site, right_site, new_point);
}

bool HitsRightArc::hits_right_arc_of_point_and_segment(const SiteEvent &left_site,
                                                       const SiteEvent &right_site,
                                                       const Point     &new_point,
                                                       bool             reverse_order) const
{
    const std::optional<bool> answer = decide_quickly(left_site, right_site, new_point, reverse_order);
    if (answer) {
        return *answer;
    }

    return reverse_order ^ is_less(left_site, right_site, new_point);
}

bool HitsRightArc::hits_right_arc_of_segments(const SiteEvent &left_site,
                                              const SiteEvent &right_site,
                                              const Point     &new_point) const
{
    // Handle temporary segment sites.
    if (left_site.sorted_index() == right_site.sorted_index()) {
        return turn_of(left_site.from(), left_site.to(), new_point) == TurnType::Left;
    }

    return is_less(left_site, right_site, new_point);
}

bool HitsRightArc::is_less(const SiteEvent &site1, const SiteEvent &site2, const Point &point) const
{
    // The undefined ulp range is equal to 7EPS + 7EPS <= 14ULP.
    const int order = compare_ulps(find_distance_to_arc(site1, point), find_distance_to_arc(site2, point), arc_ulps);
    if (order) {
        return order < 0;
    }

    return is_less_exactly(site1, site2, point);
}

bool HitsRightArc::is_less_exactly(const SiteEvent &site1, const SiteEvent &site2, const Point &point) const
{
    // The distances are n1 / (r1 + sqrt(w1)) and n2 / (r2 + sqrt(w2)) and the
    // denominators are positive.
    OneCircleNumbers    numbers;
    const ExactDistance dist1 = find_exact_distance_to_arc(numbers, site1, point);
    const ExactDistance dist2 = find_exact_distance_to_arc(numbers, site2, point);
    return numbers.sign(numbers.subtract(numbers.multiply(dist1.numerator, dist2.denominator),
                                         numbers.multiply(dist2.numerator, dist1.denominator))) < 0;
}

HitsRightArc::ExactDistance HitsRightArc::find_exact_distance_to_arc(OneCircleNumbers &numbers,
                                                                     const SiteEvent  &site,
                                                                     const Point      &point)
{
    const Direction place = point - site.from();
    if (!site.is_segment()) {
        return {numbers.negate(product(numbers, place.x, place.y, place.x, place.y)), numbers.integer(2 * place.x)};
    }

    if (is_vertical(site)) {
        return {numbers.integer(-place.x), numbers.integer(2)};
    }

    const Direction way = site.to() - site.from();
    return {product(numbers, way.x, -way.y, place.y, place.x),
            numbers.add(numbers.integer(way.y), numbers.length(way.x, way.y))};
}

double HitsRightArc::find_distance_to_point_arc(const SiteEvent &site, const Point &point) const
{
    double dx = static_cast<double>(site.from().x) - static_cast<double>(point.x);
    double dy = static_cast<double>(site.from().y) - static_cast<double>(point.y);
    // The relative error is at most 3EPS.
    return (dx * dx + dy * dy) / (2.0 * dx);
}

double HitsRightArc::find_distance_to_segment_arc(const SiteEvent &site, const Point &point) const
{
    if (is_vertical(site)) {
        return (static_cast<double>(site.from().x) - static_cast<double>(point.x)) * 0.5;
    } else {
        const Point &segment0 = site.from();
        const Point &segment1 = site.to();
        double       a1       = static_cast<double>(segment1.x) - static_cast<double>(segment0.x);
        double       b1       = static_cast<double>(segment1.y) - static_cast<double>(segment0.y);
        double       k        = get_sqrt(a1 * a1 + b1 * b1);
        // Avoid subtraction while computing k.
        if (!is_neg(b1)) {
            k = 1.0 / (b1 + k);
        } else {
            k = (k - b1) / (a1 * a1);
        }

        // The relative error is at most 7EPS.
        const Direction way   = segment1 - segment0;
        const Direction place = point - segment0;
        return k * robust_cross_product<double>(way.x, way.y, place.x, place.y);
    }
}

std::optional<bool> HitsRightArc::decide_quickly(const SiteEvent &left_site,
                                                 const SiteEvent &right_site,
                                                 const Point     &new_point,
                                                 bool             reverse_order) const
{
    const Point &site_point    = left_site.from();
    const Point &segment_start = right_site.from();
    const Point &segment_end   = right_site.to();

    if (turn_of(segment_start, segment_end, new_point) != TurnType::Right) {
        return !right_site.is_reversed();
    }

    double way_x = static_cast<double>(new_point.x) - static_cast<double>(site_point.x);
    double way_y = static_cast<double>(new_point.y) - static_cast<double>(site_point.y);
    double a     = static_cast<double>(segment_end.x) - static_cast<double>(segment_start.x);
    double b     = static_cast<double>(segment_end.y) - static_cast<double>(segment_start.y);

    if (is_vertical(right_site)) {
        if (new_point.y < site_point.y && !reverse_order) {
            return false;
        }

        if (new_point.y > site_point.y && reverse_order) {
            return true;
        }

        return std::nullopt;
    } else {
        TurnType orientation = turn_of(segment_end - segment_start, new_point - site_point);
        if (orientation == TurnType::Left) {
            if (reverse_order == right_site.is_reversed()) {
                return std::nullopt;
            }

            return reverse_order;
        }
    }

    double left_value  = a * (way_y + way_x) * (way_y - way_x);
    double right_value = (2.0 * b) * way_x * way_y;
    // Each expression has at most 2 roundings.
    int order = compare_ulps(left_value, right_value, 8);
    // The line of a segment is never farther than its endpoint, so distances
    // do not tell where the arc of the endpoint ends.
    if (!order && (site_point == segment_start || site_point == segment_end)) {
        const Direction        way   = segment_end - segment_start;
        const Direction        place = new_point - site_point;
        const OneCircleInteger x(place.x);
        const OneCircleInteger y(place.y);
        const OneCircleInteger exact_dif = (y * y - x * x) * way.x - x * y * way.y * 2;
        if (!is_zero(exact_dif)) {
            order = is_neg(exact_dif) ? -1 : 1;
        }
    }

    if (order && (order > 0) != reverse_order) {
        return reverse_order;
    }

    return std::nullopt;
}

bool IsBoundaryBelow::operator()(const ArcBoundary &node, const SiteEvent &new_site) const
{
    const SiteEvent &left_site     = node.left_site();
    const SiteEvent &right_site    = node.right_site();
    const bool       is_left_newer = left_site.sorted_index() > right_site.sorted_index();
    const SiteEvent &newer_site    = is_left_newer ? left_site : right_site;
    const Point     &new_point     = new_site.from();
    const bool       is_reversed   = newer_site.is_reversed();
    const Point     &start         = is_reversed ? newer_site.to() : newer_site.from();
    if (start.x < new_point.x) {
        return hits_right_arc_(left_site, right_site, new_point);
    }

    // The newer site is on the sweepline too, so its arc has no height yet,
    // only a vertical segment has. The new site is in the same place only if
    // it is a segment that starts there, and then it belongs into the arc, or
    // if it is the upper end of the vertical segment.
    const std::int32_t y =
        is_left_newer && newer_site.is_segment() && is_vertical(newer_site) ? newer_site.from().y : start.y;
    return y != new_point.y ? y < new_point.y : !newer_site.is_segment() && !is_left_newer;
}

} // namespace voronoi2d::detail
