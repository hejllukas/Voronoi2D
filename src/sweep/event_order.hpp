// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include "circle/circle_decisions.hpp"
#include "circle/circle_event.hpp"
#include "geometry/site.hpp"
#include "numeric/cross_product.hpp"
#include "numeric/ulp_comparison.hpp"

#include <cmath>
#include <cstdint>
#include <optional>

namespace voronoi2d::detail {

/**
 * @brief The order in which the sweepline gets to the sites and circles.
 */
class EventOrder
{
public:
    static constexpr unsigned int circle_ulps = 128;

    /**
     * @brief Sorts the sites from the left.
     *
     * For the same x the points and vertical segments go first, from below, and then the other segments, also from
     * below. Those that start in one place are sorted clockwise.
     */
    bool operator()(const SiteEvent &first, const SiteEvent &second) const;

    /**
     * @brief The order of a site and a circle is always exact. The order of circles is exact only on demand, otherwise
     * it follows from the rounded coordinates.
     */
    explicit EventOrder(bool is_exact = false) : is_exact_(is_exact) {}

    /**
     * @brief Returns true if the sweepline gets to the site first. For the same x the circle goes first.
     */
    bool operator()(const SiteEvent &first, const CircleEvent &second) const
    {
        return compare(second, first.from().x) > 0;
    }

    bool operator()(const CircleEvent &first, const SiteEvent &second) const
    {
        return compare(first, second.from().x) < 0;
    }

    bool operator()(const CircleEvent &first, const CircleEvent &second) const;

private:
    /**
     * @brief Compares the right edge of the circle with the coordinate.
     */
    int compare(const CircleEvent &circle, std::int32_t x) const;

    static int compare_exactly(const CircleEvent &circle, std::int32_t x);

    /**
     * @brief Compares the right edges.
     *
     * When they are the same, the circle with the lower center is first and then the smaller one. That is the exact
     * order for a sweepline that is turned a little.
     */
    int compare(const CircleEvent &first, const CircleEvent &second) const;

    static int compare_exactly(const CircleEvent &first, const CircleEvent &second);

    template<typename T>
    static int compare(T first, T second)
    {
        return first < second ? -1 : first > second;
    }

    /**
     * @brief Compares the right edges of two circles with exact centers, if 64 bits are enough.
     *
     * That is r1 - r2 compared with the distance of the centers.
     */
    static std::optional<int> compare_exact_centers(const CircleEvent &first, const CircleEvent &second);

    static std::int64_t nearest_root(std::int64_t square)
    {
        return static_cast<std::int64_t>(std::floor(get_sqrt(static_cast<double>(square)) + 0.5));
    }

    /**
     * @brief Returns the square of the scaled radius of a circle with exact center.
     */
    static std::int64_t square_of_radius(const CircleEvent &circle)
    {
        return ExactTouch(circle.x() * exact_scale, circle.y() * exact_scale, circle.site(0)).square();
    }

    bool          is_exact_;
    UlpComparison compare_ulps;
};

} // namespace voronoi2d::detail
