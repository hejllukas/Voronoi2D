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

} // namespace voronoi2d::detail
