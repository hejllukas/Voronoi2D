// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include "geometry/site.hpp"

#include <array>
#include <limits>

namespace voronoi2d::detail {

/**
 * @brief A circle that touches three sites. The arc of the second site disappears when the sweepline gets to its right
 * edge.
 *
 * The center is a vertex of the diagram, unless the event becomes inactive because another site is inserted between the
 * arcs.
 */
class CircleEvent
{
public:
    CircleEvent() : has_exact_center_(false), is_accurate_(true), is_active_(true) {}

    CircleEvent(double x, double y, double rightmost_x) :
        center_x_(x),
        center_y_(y),
        rightmost_x_(rightmost_x),
        has_exact_center_(false),
        is_accurate_(true),
        is_active_(true)
    {}

    double x() const
    {
        return center_x_;
    }

    CircleEvent &x(double center_x)
    {
        center_x_ = center_x;
        return *this;
    }

    double y() const
    {
        return center_y_;
    }

    CircleEvent &y(double center_y)
    {
        center_y_ = center_y;
        return *this;
    }

    double rightmost_x() const
    {
        return rightmost_x_;
    }

    double rightmost_x_rest() const
    {
        return rightmost_x_rest_;
    }

    CircleEvent &rightmost_x(double rightmost_x, double rest = 0)
    {
        rightmost_x_      = rightmost_x;
        rightmost_x_rest_ = rest;
        return *this;
    }

    float rightmost_x_error() const
    {
        return rightmost_x_error_;
    }

    CircleEvent &rightmost_x_error(float rightmost_x_error)
    {
        rightmost_x_error_ = rightmost_x_error;
        return *this;
    }

    const SiteEvent &site(int index) const
    {
        return *sites_[index];
    }

    /**
     * @brief The sites are not copied, so they have to live as long as the circle.
     */
    CircleEvent &sites(const SiteEvent *site1, const SiteEvent *site2, const SiteEvent *site3)
    {
        sites_ = {site1, site2, site3};
        return *this;
    }

    bool has_exact_center() const
    {
        return has_exact_center_;
    }

    CircleEvent &has_exact_center(bool has_exact_center)
    {
        has_exact_center_ = has_exact_center;
        return *this;
    }

    /**
     * @brief Returns true if decisions with rounded numbers may use the coordinates.
     */
    bool is_accurate() const
    {
        return is_accurate_;
    }

    CircleEvent &is_accurate(bool is_accurate)
    {
        is_accurate_ = is_accurate;
        return *this;
    }

    /**
     * @brief Returns false if the arcs of the circle are not neighbors any more.
     */
    bool is_active() const
    {
        return is_active_;
    }

    CircleEvent &deactivate()
    {
        is_active_ = false;
        return *this;
    }

private:
    double                           center_x_;
    double                           center_y_;
    double                           rightmost_x_;
    double                           rightmost_x_rest_ = 0;
    std::array<const SiteEvent *, 3> sites_            = {};
    bool                             has_exact_center_;
    bool                             is_accurate_;
    /// It is small, so the event does not get longer.
    float rightmost_x_error_ = std::numeric_limits<float>::infinity();
    bool  is_active_;
};
} // namespace voronoi2d::detail
