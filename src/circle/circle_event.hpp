// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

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
    CircleEvent() : is_active_(true) {}

    CircleEvent(double x, double y, double rightmost_x) :
        center_x_(x),
        center_y_(y),
        rightmost_x_(rightmost_x),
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

    CircleEvent &rightmost_x(double rightmost_x)
    {
        rightmost_x_ = rightmost_x;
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
    double center_x_;
    double center_y_;
    double rightmost_x_;
    bool   is_active_;
};
} // namespace voronoi2d::detail
