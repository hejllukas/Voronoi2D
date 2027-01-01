// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include "circle/exact_circle.hpp"
#include "geometry/site.hpp"
#include "numeric/ulp_comparison.hpp"
#include "sweep/arc_boundary.hpp"
#include "voronoi2d/geometry.hpp"

#include <cstdint>
#include <optional>

namespace voronoi2d::detail {

/**
 * @brief Decides which of two neighboring arcs a horizontal ray from a new site hits.
 */
class HitsRightArc
{
public:
    static constexpr unsigned int arc_ulps = 64;

    /**
     * @brief Returns true if the ray hits the arc of the right site first.
     *
     * When it hits the place where the arcs meet, the result is true only if the left site is a segment and the right
     * one is a point.
     */
    bool operator()(const SiteEvent &left_site, const SiteEvent &right_site, const Point &new_point) const;

private:
    /**
     * @brief Two points. The result is false when the ray hits the place where the arcs meet.
     */
    bool hits_right_arc_of_points(const SiteEvent &left_site,
                                  const SiteEvent &right_site,
                                  const Point     &new_point) const;

    /**
     * @brief A point and a segment, the point is always the first argument. The order of the arcs is reversed when the
     * segment has the left one.
     */
    bool hits_right_arc_of_point_and_segment(const SiteEvent &left_site,
                                             const SiteEvent &right_site,
                                             const Point     &new_point,
                                             bool             reverse_order) const;

    /**
     * @brief Two segments, or both sides of one segment.
     */
    bool hits_right_arc_of_segments(const SiteEvent &left_site,
                                    const SiteEvent &right_site,
                                    const Point     &new_point) const;

    /**
     * @brief Returns true if the arc of the first site is closer to the point than the arc of the second one.
     *
     * It is always exact. Exact numbers are used only when rounding errors could change the result.
     */
    bool is_less(const SiteEvent &site1, const SiteEvent &site2, const Point &point) const;

    bool is_less_exactly(const SiteEvent &site1, const SiteEvent &site2, const Point &point) const;

    /**
     * @brief A distance as a fraction. The denominator is positive.
     */
    struct ExactDistance
    {
        OneCircleNumbers::Number numerator, denominator;
    };

    /**
     * @brief Returns the horizontal distance from the point to the arc.
     */
    static ExactDistance find_exact_distance_to_arc(OneCircleNumbers &numbers,
                                                    const SiteEvent  &site,
                                                    const Point      &point);

    /**
     * @brief Returns x1 * x2 + y1 * y2.
     */
    static OneCircleNumbers::Number product(
        const OneCircleNumbers &numbers, std::int64_t x1, std::int64_t y1, std::int64_t x2, std::int64_t y2)
    {
        return numbers.add(numbers.multiply(numbers.integer(x1), numbers.integer(x2)),
                           numbers.multiply(numbers.integer(y1), numbers.integer(y2)));
    }

    /**
     * @brief Returns the rounded horizontal distance from the point to the arc.
     */
    double find_distance_to_arc(const SiteEvent &site, const Point &point) const
    {
        return site.is_segment() ? find_distance_to_segment_arc(site, point) : find_distance_to_point_arc(site, point);
    }

    /**
     * @brief Returns the distance to the arc of a point, its relative error is at most 3 * 2^-53.
     */
    double find_distance_to_point_arc(const SiteEvent &site, const Point &point) const;

    /**
     * @brief Returns the distance to the arc of a segment, its relative error is at most 7 * 2^-53.
     */
    double find_distance_to_segment_arc(const SiteEvent &site, const Point &point) const;

    /**
     * @brief The answer for a point and a segment, or nothing when only the distances can tell.
     */
    std::optional<bool> decide_quickly(const SiteEvent &left_site,
                                       const SiteEvent &right_site,
                                       const Point     &new_point,
                                       bool             reverse_order) const;

private:
    UlpComparison compare_ulps;
};

/**
 * @brief Finds the place of a new site in the beach line.
 */
class IsBoundaryBelow
{
public:
    /**
     * @brief Returns true if the arcs of the node meet below the new site.
     */
    bool operator()(const ArcBoundary &node, const SiteEvent &new_site) const;

private:
    HitsRightArc hits_right_arc_;
};

} // namespace voronoi2d::detail
