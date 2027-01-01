// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include "circle/circle_event.hpp"
#include "geometry/site.hpp"

namespace voronoi2d::detail {

class SweepEdge;

/**
 * @brief A place where two neighboring arcs of the beach line meet.
 *
 * An arc is made of the places that are equally far from its site and from the sweepline. For a point it is a part of a
 * parabola and for a segment a part of a line. Two sites may have two such boundaries, so the order of the arcs
 * matters. The left site is the one with the lower arc.
 */
class ArcBoundary
{
public:
    ArcBoundary(const SiteEvent &left_site, const SiteEvent &right_site) :
        left_site_(left_site),
        right_site_(right_site)
    {}

    const SiteEvent &left_site() const
    {
        return left_site_;
    }

    SiteEvent &left_site()
    {
        return left_site_;
    }

    const SiteEvent &right_site() const
    {
        return right_site_;
    }

    SiteEvent &right_site()
    {
        return right_site_;
    }

    ArcBoundary &right_site(const SiteEvent &site)
    {
        right_site_ = site;
        return *this;
    }

private:
    SiteEvent left_site_;
    SiteEvent right_site_;
};

/**
 * @brief The half-edge that a boundary draws and the event in which the arc below it ends.
 */
class BoundaryData
{
public:
    explicit BoundaryData(SweepEdge *new_edge) : circle_event_(nullptr), edge_(new_edge) {}

    /**
     * @brief Returns the event in which the arc of the left site ends, or null when there is none.
     */
    CircleEvent *circle_event() const
    {
        return circle_event_;
    }

    BoundaryData &circle_event(CircleEvent *circle_event)
    {
        circle_event_ = circle_event;
        return *this;
    }

    SweepEdge *edge() const
    {
        return edge_;
    }

    BoundaryData &edge(SweepEdge *new_edge)
    {
        edge_ = new_edge;
        return *this;
    }

private:
    CircleEvent *circle_event_;
    SweepEdge   *edge_;
};
} // namespace voronoi2d::detail
