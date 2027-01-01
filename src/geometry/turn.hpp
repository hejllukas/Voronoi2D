// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include "geometry/site.hpp"
#include "numeric/cross_product.hpp"
#include "voronoi2d/geometry.hpp"

namespace voronoi2d::detail {

/**
 * @brief The way from the first vector to the second one.
 *
 * Right is clockwise.
 */
enum class TurnType {
    Right    = -1,
    Straight = 0,
    Left     = 1
};

inline bool is_vertical(const Point &point1, const Point &point2)
{
    return point1.x == point2.x;
}

/**
 * @brief Tells whether the site is a vertical segment or a point.
 */
inline bool is_vertical(const SiteEvent &site)
{
    return is_vertical(site.from(), site.to());
}

/**
 * @brief Returns the turn for the cross product of two vectors.
 */
template<typename T>
TurnType turn_of(T value)
{
    if (is_zero(value)) {
        return TurnType::Straight;
    }

    return is_neg(value) ? TurnType::Right : TurnType::Left;
}

/**
 * @brief Returns the turn from the first vector to the second one. It is always exact.
 */
inline TurnType turn_of(const Direction &first, const Direction &second)
{
    return turn_of(robust_cross_product<double>(first.x, first.y, second.x, second.y));
}

/**
 * @brief Returns the turn in the middle point on the way through three points. It is always exact.
 */
inline TurnType turn_of(const Point &point1, const Point &point2, const Point &point3)
{
    return turn_of(point2 - point1, point3 - point2);
}

/**
 * @brief The order in which the sweepline gets to points, from the left and for the same x from below.
 */
class PointOrder
{
public:
    bool operator()(const Point &first, const Point &second) const
    {
        if (first.x == second.x) {
            return first.y < second.y;
        }

        return first.x < second.x;
    }
};

} // namespace voronoi2d::detail
