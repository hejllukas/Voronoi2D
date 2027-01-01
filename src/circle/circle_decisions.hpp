// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#pragma once

#include "circle/circle_event.hpp"
#include "geometry/site.hpp"

#include <cstdint>

namespace voronoi2d::detail {

/**
 * @brief Exact centers are integers divided by this number.
 */
inline constexpr double exact_scale = 8;

/**
 * @brief The vector from an exact center to the place where the circle touches the site.
 *
 * The center and the vector are multiplied by exact_scale. The angle of a segment has to be a multiple of 45 degrees,
 * otherwise the result is not valid.
 */
struct ExactTouch
{
    ExactTouch(double center_x, double center_y, const SiteEvent &site);

    std::int64_t square() const
    {
        return x * x + y * y;
    }

    bool         is_valid;
    std::int64_t x, y;
};

/**
 * @brief Exact questions about circles.
 */
class CirclePredicate
{
public:
    /**
     * @brief Returns true if there is a circle that touches the sites.
     *
     * It has to be on the right side of every segment, so that is where all the points are.
     */
    [[nodiscard]] static bool exists(const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3);

    /**
     * @brief Moves the circle to the exact center if it is a multiple of 1/8.
     *
     * Returns false if it is not. Regular shapes have many such circles and they need no long integers.
     */
    static bool set_exact_center(CircleEvent &circle);

    static void round_exactly(CircleEvent &circle);

    /**
     * @brief Returns the index of the site that is a common endpoint of the other two sites, or minus one.
     */
    static int corner_index(const CircleEvent &circle);

    static bool ends_in(const SiteEvent &segment, const SiteEvent &point)
    {
        return segment.is_segment() && !point.is_segment() &&
               (segment.from() == point.from() || segment.to() == point.from());
    }
};

} // namespace voronoi2d::detail
