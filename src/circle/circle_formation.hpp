// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include "circle/approximate_circle.hpp"
#include "circle/circle_check.hpp"
#include "circle/circle_decisions.hpp"
#include "circle/circle_event.hpp"
#include "geometry/site.hpp"
#include "geometry/turn.hpp"
#include "numeric/double_double.hpp"
#include "numeric/ulp_comparison.hpp"
#include "predicates.hpp"

namespace voronoi2d::detail {

/**
 * @brief Calculates the circle that touches three sites.
 */
template<typename Start = ApproximateCircle<double>, typename PreciseStart = ApproximateCircle<DoubleDouble>>
class CircleFormation
{
public:
    /**
     * @brief Returns false if there is no circle in which the arc of the second site ends.
     */
    [[nodiscard]] bool operator()(const SiteEvent &site1,
                                  const SiteEvent &site2,
                                  const SiteEvent &site3,
                                  CircleEvent     &circle)
    {
        if (!has_circle_(site1, site2, site3) || !circle_predicate_.exists(site1, site2, site3)) {
            return false;
        }

        circle.sites(&site1, &site2, &site3);
        // The circle in a corner is a point.
        const int corner = circle_predicate_.corner_index(circle);
        if (corner >= 0) {
            circle.x(static_cast<double>(circle.site(corner).from().x));
            circle.y(static_cast<double>(circle.site(corner).from().y));
            circle.rightmost_x(circle.x());
            circle.has_exact_center(true);
            return true;
        }

        // An approximate center is enough for Newton's method. It fails only for extreme circles.
        using check = CircleCheck;
        if (!check::refine(Start::calculate(circle), circle)) {
            const check::CircleCenter center = PreciseStart::calculate(circle);
            if (!check::refine(center, circle) && !check::round_precise(center, circle)) {
                circle_predicate_.round_exactly(circle);
            }
        }

        circle_predicate_.set_exact_center(circle);
        return !lies_outside_vertical_segment(circle, site1) && !lies_outside_vertical_segment(circle, site2) &&
               !lies_outside_vertical_segment(circle, site3);
    }

private:
    /**
     * @brief Returns true if the circle touches the line of a vertical segment, but not the segment.
     */
    bool lies_outside_vertical_segment(const CircleEvent &circle, const SiteEvent &site) const
    {
        if (!site.is_segment() || !is_vertical(site)) {
            return false;
        }

        const double bottom = static_cast<double>(site.is_reversed() ? site.to().y : site.from().y);
        const double top    = static_cast<double>(site.is_reversed() ? site.from().y : site.to().y);
        return compare_ulps_(circle.y(), bottom, max_ulps) < 0 || compare_ulps_(circle.y(), top, max_ulps) > 0;
    }

    CircleExistence has_circle_;
    CirclePredicate circle_predicate_;
    UlpComparison   compare_ulps_;
};

} // namespace voronoi2d::detail
