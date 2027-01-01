// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#pragma once

#include "circle/circle_event.hpp"
#include "geometry/site.hpp"
#include "geometry/turn.hpp"
#include "voronoi2d/geometry.hpp"

#include <cmath>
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
 * @brief Decides about circles and bisectors.
 *
 * The answers are exact.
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

    /**
     * @brief Checks the rounded center of an event.
     *
     * When it may be less accurate than the filters expect, the event is decided again without it and the exact center
     * is rounded. Returns false if there is no event.
     */
    [[nodiscard]] bool verify(CircleEvent &circle) const;

    static void round_exactly(CircleEvent &circle);

    /**
     * @brief Returns true if the arcs of the three sites really end in the circle.
     *
     * The circle may be one that touches the lines of the segments and not the segments. Its sites are clockwise, but
     * the first one does not have to be the first one from the sweepline.
     */
    [[nodiscard]] bool is_event(const CircleEvent &circle) const;

    /**
     * @brief Compares two circles on the bisector of two neighboring arcs, the lower arc is first.
     *
     * The bisector gets to the first circle before the second one if the result is negative, and zero means that the
     * circles are the same.
     */
    int compare_on_bisector(const CircleEvent &circle1,
                            const CircleEvent &circle2,
                            const SiteEvent   &site1,
                            const SiteEvent   &site2) const;

    /**
     * @brief Returns the direction in which the breakpoint of two neighboring arcs moves, the lower arc is first.
     *
     * For a curved bisector it is the direction of the segment, where the center always moves forward too.
     */
    static Direction direction_of(const SiteEvent &site1, const SiteEvent &site2);

    /**
     * @brief Returns the index of the site that is a common endpoint of the other two sites, or minus one.
     */
    static int corner_index(const CircleEvent &circle);

    static bool ends_in(const SiteEvent &segment, const SiteEvent &point)
    {
        return segment.is_segment() && !point.is_segment() &&
               (segment.from() == point.from() || segment.to() == point.from());
    }

private:
    static int compare_exactly(const CircleEvent &circle1, const CircleEvent &circle2, const Direction &direction);

    /// A circle that is calculated exactly when a question needs it for the first time. More questions about the same
    /// circle follow each other.
    class LazyExactCircle;

    static std::int64_t sum(std::int32_t a, std::int32_t b)
    {
        return static_cast<std::int64_t>(a) + static_cast<std::int64_t>(b);
    }

    /**
     * @brief Returns true if the circle touches the segment and not only its line.
     */
    bool touches(LazyExactCircle &exact, const SiteEvent &site) const;

    /**
     * @brief Returns the part of the circle where it touches the site.
     *
     * The numbers go clockwise. Zero is the right point, 1 the lower half, 2 the left point and 3 the upper half.
     */
    int part_of_circle(LazyExactCircle &exact, const SiteEvent &site) const;

    /**
     * @brief Returns true if the circle touches the sites in the order of their arcs, clockwise from its right point.
     */
    bool is_ordered(LazyExactCircle &exact,
                    const SiteEvent &site1,
                    const SiteEvent &site2,
                    const SiteEvent &site3) const;

    /**
     * @brief Returns true if the circle touches the first site before the second one on the clockwise way from its
     * right point.
     */
    bool is_ordered(LazyExactCircle &exact, const SiteEvent &site1, int part1, const SiteEvent &site2, int part2) const;

    /**
     * @brief Returns the sign of the way from the point to the center along the direction of the segment.
     */
    int sign_from(LazyExactCircle &exact, const Point &point, const SiteEvent &site) const;

    /**
     * @brief Returns the sign of (2 * center - origin) * (x, y).
     */
    int sign_along(
        LazyExactCircle &exact, std::int64_t x, std::int64_t y, std::int64_t origin_x, std::int64_t origin_y) const;

    /**
     * @brief Returns true if the coordinate difference is below 2^32.
     */
    static bool is_short(double way)
    {
        return std::fabs(way) < 0x1p32;
    }

    /**
     * @brief Returns the sign of way_x * x + way_y * y.
     */
    static int sign_of_way(double way_x, double way_y, std::int64_t x, std::int64_t y)
    {
        return static_cast<int>(
            turn_of(Direction{static_cast<std::int64_t>(way_x), static_cast<std::int64_t>(way_y)}, Direction{-y, x}));
    }

    /**
     * @brief Returns true if the error can't change the sign of the value.
     *
     * The error comes from the coordinates of the circle, the size is the sum of all absolute terms.
     */
    static bool is_certain(double value, double size, double error)
    {
        return std::fabs(value) > 1.01 * error + 0x1p-50 * size;
    }
};

} // namespace voronoi2d::detail
