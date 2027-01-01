// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include "circle/circle_event.hpp"
#include "geometry/site.hpp"
#include "geometry/turn.hpp"
#include "numeric/cross_product.hpp"
#include "numeric/ulp_comparison.hpp"
#include "sweep/arc_boundary.hpp"
#include "voronoi2d/geometry.hpp"

#include <cstdint>
#include <utility>

namespace voronoi2d::detail {

/// Rounded numbers that are at most so many steps apart count as equal.
inline constexpr unsigned int max_ulps = 64;

// The order in which the sweepline gets to the sites and circles.
class EventOrder
{
public:
    bool operator()(const SiteEvent &lhs, const SiteEvent &rhs) const
    {
        if (lhs.from().x != rhs.from().x) {
            return lhs.from().x < rhs.from().x;
        }
        if (!lhs.is_segment()) {
            if (!rhs.is_segment()) {
                return lhs.from().y < rhs.from().y;
            }
            if (is_vertical(rhs)) {
                return lhs.from().y <= rhs.from().y;
            }
            return true;
        } else {
            if (is_vertical(rhs)) {
                if (is_vertical(lhs)) {
                    return lhs.from().y < rhs.from().y;
                }
                return false;
            }
            if (is_vertical(lhs)) {
                return true;
            }
            if (lhs.from().y != rhs.from().y) {
                return lhs.from().y < rhs.from().y;
            }
            return turn_of(lhs.to(), lhs.from(), rhs.to()) == TurnType::Left;
        }
    }

    bool operator()(const SiteEvent &lhs, const CircleEvent &rhs) const
    {
        int xCmp = compare_ulps(static_cast<double>(lhs.from().x), static_cast<double>(rhs.rightmost_x()), max_ulps);
        return xCmp < 0;
    }

    bool operator()(const CircleEvent &lhs, const SiteEvent &rhs) const
    {
        int xCmp = compare_ulps(static_cast<double>(lhs.rightmost_x()), static_cast<double>(rhs.from().x), max_ulps);
        return xCmp < 0;
    }

    bool operator()(const CircleEvent &lhs, const CircleEvent &rhs) const
    {
        if (lhs.rightmost_x() != rhs.rightmost_x()) {
            return lhs.rightmost_x() < rhs.rightmost_x();
        }
        return lhs.y() < rhs.y();
    }

private:
    UlpComparison compare_ulps;
};

// Decides which of two neighboring arcs a horizontal ray from a new site hits.
class HitsRightArc
{
public:
    // Returns true if a horizontal line going through a new site intersects
    // right arc at first, else returns false. If horizontal line goes
    // through intersection point of the given two arcs returns false also.
    bool operator()(const SiteEvent &left_site, const SiteEvent &right_site, const Point &new_point) const
    {
        if (!left_site.is_segment()) {
            if (!right_site.is_segment()) {
                return pp(left_site, right_site, new_point);
            } else {
                return ps(left_site, right_site, new_point, false);
            }
        } else {
            if (!right_site.is_segment()) {
                return ps(right_site, left_site, new_point, true);
            } else {
                return ss(left_site, right_site, new_point);
            }
        }
    }

private:
    // Represents the result of the epsilon robust predicate. If the
    // result is undefined some further processing is usually required.
    enum Answer {
        LESS      = -1,
        UNDEFINED = 0,
        MORE      = 1
    };

    // Robust predicate, avoids using high-precision libraries.
    // Returns true if a horizontal line going through the new point site
    // intersects right arc at first, else returns false. If horizontal line
    // goes through intersection point of the given two arcs returns false.
    bool pp(const SiteEvent &left_site, const SiteEvent &right_site, const Point &new_point) const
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

        double dist1 = find_distance_to_point_arc(left_site, new_point);
        double dist2 = find_distance_to_point_arc(right_site, new_point);

        // The undefined ulp range is equal to 3EPS + 3EPS <= 6ULP.
        return dist1 < dist2;
    }

    bool ps(const SiteEvent &left_site, const SiteEvent &right_site, const Point &new_point, bool reverse_order) const
    {
        Answer fast_res = fast_ps(left_site, right_site, new_point, reverse_order);
        if (fast_res != UNDEFINED) {
            return fast_res == LESS;
        }

        double dist1 = find_distance_to_point_arc(left_site, new_point);
        double dist2 = find_distance_to_segment_arc(right_site, new_point);

        // The undefined ulp range is equal to 3EPS + 7EPS <= 10ULP.
        return reverse_order ^ (dist1 < dist2);
    }

    bool ss(const SiteEvent &left_site, const SiteEvent &right_site, const Point &new_point) const
    {
        // Handle temporary segment sites.
        if (left_site.sorted_index() == right_site.sorted_index()) {
            return turn_of(left_site.from(), left_site.to(), new_point) == TurnType::Left;
        }

        double dist1 = find_distance_to_segment_arc(left_site, new_point);
        double dist2 = find_distance_to_segment_arc(right_site, new_point);

        // The undefined ulp range is equal to 7EPS + 7EPS <= 14ULP.
        return dist1 < dist2;
    }

    double find_distance_to_point_arc(const SiteEvent &site, const Point &point) const
    {
        double dx = static_cast<double>(site.from().x) - static_cast<double>(point.x);
        double dy = static_cast<double>(site.from().y) - static_cast<double>(point.y);
        // The relative error is at most 3EPS.
        return (dx * dx + dy * dy) / (2.0 * dx);
    }

    double find_distance_to_segment_arc(const SiteEvent &site, const Point &point) const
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
            return k * robust_cross_product<double>(
                           static_cast<std::int64_t>(segment1.x) - static_cast<std::int64_t>(segment0.x),
                           static_cast<std::int64_t>(segment1.y) - static_cast<std::int64_t>(segment0.y),
                           static_cast<std::int64_t>(point.x) - static_cast<std::int64_t>(segment0.x),
                           static_cast<std::int64_t>(point.y) - static_cast<std::int64_t>(segment0.y));
        }
    }

    Answer fast_ps(const SiteEvent &left_site,
                   const SiteEvent &right_site,
                   const Point     &new_point,
                   bool             reverse_order) const
    {
        const Point &site_point    = left_site.from();
        const Point &segment_start = right_site.from();
        const Point &segment_end   = right_site.to();

        if (turn_of(segment_start, segment_end, new_point) != TurnType::Right) {
            return (!right_site.is_reversed()) ? LESS : MORE;
        }

        double dif_x = static_cast<double>(new_point.x) - static_cast<double>(site_point.x);
        double dif_y = static_cast<double>(new_point.y) - static_cast<double>(site_point.y);
        double a     = static_cast<double>(segment_end.x) - static_cast<double>(segment_start.x);
        double b     = static_cast<double>(segment_end.y) - static_cast<double>(segment_start.y);

        if (is_vertical(right_site)) {
            if (new_point.y < site_point.y && !reverse_order) {
                return MORE;
            } else if (new_point.y > site_point.y && reverse_order) {
                return LESS;
            }
            return UNDEFINED;
        } else {
            TurnType orientation = turn_of(segment_end - segment_start, new_point - site_point);
            if (orientation == TurnType::Left) {
                if (!right_site.is_reversed()) {
                    return reverse_order ? LESS : UNDEFINED;
                }
                return reverse_order ? UNDEFINED : MORE;
            }
        }

        double fast_left_expr  = a * (dif_y + dif_x) * (dif_y - dif_x);
        double fast_right_expr = (2.0 * b) * dif_x * dif_y;
        int    expr_cmp        = compare_ulps(fast_left_expr, fast_right_expr, 4);
        if (expr_cmp != 0) {
            if ((expr_cmp > 0) ^ reverse_order) {
                return reverse_order ? LESS : MORE;
            }
            return UNDEFINED;
        }
        return UNDEFINED;
    }

private:
    UlpComparison compare_ulps;
};

// The order of two places in the beach line where neighboring arcs meet.
class BoundaryOrder
{
public:
    // Compares nodes in the balanced binary search tree. Nodes are
    // compared based on the y coordinates of the arcs intersection points.
    // Nodes with less y coordinate of the intersection point go first.
    // Comparison is only called during the new site events processing.
    // That's why one of the nodes will always lie on the sweepline and may
    // be represented as a straight horizontal line.
    bool operator()(const ArcBoundary &node1, const ArcBoundary &node2) const
    {
        // Get x coordinate of the rightmost site from both nodes.
        const SiteEvent &site1  = get_comparison_site(node1);
        const SiteEvent &site2  = get_comparison_site(node2);
        const Point     &point1 = get_comparison_point(site1);
        const Point     &point2 = get_comparison_point(site2);

        if (point1.x < point2.x) {
            // The second node contains a new site.
            return hits_right_arc_(node1.left_site(), node1.right_site(), point2);
        } else if (point1.x > point2.x) {
            // The first node contains a new site.
            return !hits_right_arc_(node2.left_site(), node2.right_site(), point1);
        } else {
            // This checks were evaluated experimentally.
            if (site1.sorted_index() == site2.sorted_index()) {
                // Both nodes are new (inserted during same site event processing).
                return get_comparison_y(node1) < get_comparison_y(node2);
            } else if (site1.sorted_index() < site2.sorted_index()) {
                std::pair<std::int32_t, int> y1 = get_comparison_y(node1, false);
                std::pair<std::int32_t, int> y2 = get_comparison_y(node2, true);
                if (y1.first != y2.first) {
                    return y1.first < y2.first;
                }
                return (!site1.is_segment()) ? (y1.second < 0) : false;
            } else {
                std::pair<std::int32_t, int> y1 = get_comparison_y(node1, true);
                std::pair<std::int32_t, int> y2 = get_comparison_y(node2, false);
                if (y1.first != y2.first) {
                    return y1.first < y2.first;
                }
                return (!site2.is_segment()) ? (y2.second > 0) : true;
            }
        }
    }

private:
    // Get the newer site.
    const SiteEvent &get_comparison_site(const ArcBoundary &node) const
    {
        if (node.left_site().sorted_index() > node.right_site().sorted_index()) {
            return node.left_site();
        }
        return node.right_site();
    }

    const Point &get_comparison_point(const SiteEvent &site) const
    {
        return point_order_(site.from(), site.to()) ? site.from() : site.to();
    }

    // Get comparison pair: y coordinate and direction of the newer site.
    std::pair<std::int32_t, int> get_comparison_y(const ArcBoundary &node, bool is_new_node = true) const
    {
        if (node.left_site().sorted_index() == node.right_site().sorted_index()) {
            return std::make_pair(node.left_site().from().y, 0);
        }
        if (node.left_site().sorted_index() > node.right_site().sorted_index()) {
            if (!is_new_node && node.left_site().is_segment() && is_vertical(node.left_site())) {
                return std::make_pair(node.left_site().from().y, 1);
            }
            return std::make_pair(node.left_site().to().y, 1);
        }
        return std::make_pair(node.right_site().from().y, -1);
    }

    PointOrder   point_order_;
    HitsRightArc hits_right_arc_;
};

// Tells whether there is a circle that touches the sites.
class CircleExistence
{
public:
    bool operator()(const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3) const
    {
        if (!site1.is_segment()) {
            if (!site2.is_segment()) {
                return site3.is_segment() ? pps(site1, site2, site3, 3) : ppp(site1, site2, site3);
            }

            return site3.is_segment() ? pss(site1, site2, site3, 1) : pps(site1, site3, site2, 2);
        }

        if (!site2.is_segment()) {
            return site3.is_segment() ? pss(site2, site1, site3, 2) : pps(site2, site3, site1, 1);
        }

        return site3.is_segment() ? sss(site1, site2, site3) : pss(site3, site1, site2, 3);
    }

private:
    bool ppp(const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3) const
    {
        return turn_of(site1.from(), site2.from(), site3.from()) == TurnType::Right;
    }

    bool pps(const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3, int segment_index) const
    {
        if (segment_index != 2) {
            TurnType orient1 = turn_of(site1.from(), site2.from(), site3.from());
            TurnType orient2 = turn_of(site1.from(), site2.from(), site3.to());
            if (segment_index == 1 && site1.from().x >= site2.from().x) {
                if (orient1 != TurnType::Right) {
                    return false;
                }
            } else if (segment_index == 3 && site2.from().x >= site1.from().x) {
                if (orient2 != TurnType::Right) {
                    return false;
                }
            } else if (orient1 != TurnType::Right && orient2 != TurnType::Right) {
                return false;
            }
        } else {
            return (site3.from() != site1.from()) || (site3.to() != site2.from());
        }
        return true;
    }

    bool pss(const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3, int point_index) const
    {
        if (site2.sorted_index() == site3.sorted_index()) {
            return false;
        }
        if (point_index == 2) {
            if (!site2.is_reversed() && site3.is_reversed()) {
                return false;
            }
            if (site2.is_reversed() == site3.is_reversed() &&
                turn_of(site2.from(), site1.from(), site3.to()) != TurnType::Right) {
                return false;
            }
        }
        return true;
    }

    bool sss(const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3) const
    {
        return (site1.sorted_index() != site2.sorted_index()) && (site2.sorted_index() != site3.sorted_index());
    }
};

} // namespace voronoi2d::detail
