// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include "circle/circle_event.hpp"
#include "geometry/site.hpp"
#include "geometry/turn.hpp"
#include "numeric/ulp_comparison.hpp"
#include "sweep/arc_boundary.hpp"
#include "sweep/arc_search.hpp"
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

} // namespace voronoi2d::detail
