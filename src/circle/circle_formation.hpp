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
#include "numeric/double_double.hpp"

namespace voronoi2d::detail {

/**
 * @brief Creates the event of three neighboring arcs. The tests use other first estimates of the center.
 */
template<typename Start = ApproximateCircle<double>, typename PreciseStart = ApproximateCircle<DoubleDouble>>
class CircleFormation
{
public:
    /**
     * @brief Calculates the circle that touches the three sites. Returns false if there is no such event.
     *
     * When is_checked is set, the circle also gets an accurate right edge. The exact order of events needs that.
     */
    [[nodiscard]] bool operator()(const SiteEvent &site1,
                                  const SiteEvent &site2,
                                  const SiteEvent &site3,
                                  CircleEvent     &circle,
                                  bool             is_checked = false)
    {
        if (!circle_predicate_.exists(site1, site2, site3)) {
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
            return circle_predicate_.is_event(circle);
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
        if (is_checked) {
            check::refine_edge(circle);
            circle.is_accurate(CircleCheck::is_center_accurate(circle) && CircleCheck::is_edge_accurate(circle));
        }

        return circle_predicate_.is_event(circle);
    }

private:
    CirclePredicate circle_predicate_;
};

} // namespace voronoi2d::detail
