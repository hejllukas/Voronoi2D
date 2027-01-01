// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include "circle/circle_event.hpp"
#include "circle/circle_formation.hpp"
#include "geometry/site.hpp"
#include "geometry/turn.hpp"
#include "predicates.hpp"
#include "sweep/arc_boundary.hpp"
#include "sweep/arc_search.hpp"
#include "sweep/beach_line.hpp"
#include "sweep/event_queue.hpp"
#include "sweep/sweep_diagram.hpp"
#include "voronoi2d/geometry.hpp"

#include <cstddef>
#include <cstdint>
#include <queue>
#include <vector>

namespace voronoi2d::detail {

/**
 * @brief The decisions of the sweepline.
 */
struct Predicates
{
    using EventOrder      = detail::EventOrder;
    using IsBoundaryBelow = detail::IsBoundaryBelow;
    using CircleFormation = detail::CircleFormation<>;
};

/**
 * @brief Calculates the Voronoi diagram of points and of segments that may touch only in their endpoints.
 *
 * A vertical line goes over the plane from the left. The beach line are the places that are equally far from this line
 * and from the nearest site that it has passed. Only two kinds of events change it. The line gets to a new site, which
 * adds an arc, or it gets to the right edge of a circle that touches the sites of three neighboring arcs, where the
 * middle arc ends. The places where neighboring arcs meet draw the edges of the diagram and the centers of the circles
 * are its vertices.
 *
 * It takes O(n log n) time and O(n) memory for n sites. A segment gives three sites, one for each endpoint and one for
 * its inside.
 */
template<typename Decisions = Predicates>
class Sweepline
{
public:
    Sweepline() : index_(0) {}

    Sweepline(const Sweepline &)            = delete;
    Sweepline &operator=(const Sweepline &) = delete;

    /**
     * @brief Adds a point and returns its index. Points and segments are numbered together.
     */
    std::size_t insert_point(std::int32_t x, std::int32_t y);

    /**
     * @brief Adds a segment and returns its index. Points and segments are numbered together.
     */
    std::size_t insert_segment(std::int32_t x1, std::int32_t y1, std::int32_t x2, std::int32_t y2);

    void construct(SweepDiagram &output);

private:
    using SiteIterator    = std::vector<SiteEvent>::const_iterator;
    using EventOrder      = typename Decisions::EventOrder;
    using CircleFormation = typename Decisions::CircleFormation;
    using IsBoundaryBelow = typename Decisions::IsBoundaryBelow;

    struct Node
    {
        ArcBoundary  key;
        BoundaryData value;
    };

    using NodeLine     = BeachLine<Node>;
    using NodeIterator = NodeLine::Iterator;

    /**
     * @brief An event with its place in the beach line.
     */
    struct QueuedCircle
    {
        CircleEvent circle;
        /// The bisector between the second and the third site.
        NodeIterator node;
    };

    /**
     * @brief The queue has the largest item first, so the order is reversed.
     */
    struct QueuedCircleOrder
    {
        bool operator()(const QueuedCircle &first, const QueuedCircle &second) const
        {
            return event_order(second.circle, first.circle);
        }

        EventOrder event_order;
    };

    using CircleQueue = EventQueue<QueuedCircle, QueuedCircleOrder>;

    /**
     * @brief The endpoint of a segment that the sweepline has not reached yet.
     */
    struct PendingEndpoint
    {
        Point point;
        /// The temporary node that is there until the sweepline gets to the point.
        NodeIterator node;
    };

    /**
     * @brief Sorts the sites and leaves out those that repeat.
     */
    void init_sites_queue();

    /**
     * @brief Creates the beach line of the first sites, which have no arcs with a height yet.
     */
    void init_beach_line(SweepDiagram &output);

    /**
     * @brief Creates the beach line of the first two sites. The first one is always a point.
     */
    void init_beach_line_default(SweepDiagram &output);

    /**
     * @brief Creates the beach line of all the first sites that lie on one vertical line.
     */
    void init_beach_line_collinear_sites(SweepDiagram &output);

    /**
     * @brief Turns off the event of the boundary, because its arcs are not neighbors any more.
     */
    void deactivate_circle_event(BoundaryData *value);

    /**
     * @brief Inserts the arc of the next site.
     */
    void process_site_event(SweepDiagram &output);

    /**
     * @brief Ends the arc of the next circle. The boundaries A|B and B|C of its neighbors become one boundary A|C.
     */
    void process_circle_event(SweepDiagram &output);

    /**
     * @brief Inserts the boundaries of the new arc before the position and returns the lowest one.
     *
     * A segment also gets a temporary boundary between its sides, it stays until the sweepline gets to the other
     * endpoint.
     */
    NodeIterator insert_new_arc(const SiteEvent &site_arc1,
                                const SiteEvent &site_arc2,
                                const SiteEvent &site_event,
                                NodeIterator     position,
                                SweepDiagram    &output);

    /**
     * @brief Returns the same site from the list where it does not move.
     */
    const SiteEvent &directed_site(const SiteEvent &site) const
    {
        return directed_sites_[2 * site.sorted_index() + site.is_reversed()];
    }

    /**
     * @brief Adds the event in which the arc of the second site ends, if there is one. The node is the boundary between
     * the second and the third site.
     */
    void activate_circle_event(const SiteEvent &site1,
                               const SiteEvent &site2,
                               const SiteEvent &site3,
                               NodeIterator     bisector_node);

private:
    PointOrder point_order_;

    /**
     * @brief The queue has the largest item first, so the order is reversed.
     */
    struct PendingEndpointOrder
    {
        bool operator()(const PendingEndpoint &end1, const PendingEndpoint &end2) const
        {
            return point_order(end2.point, end1.point);
        }

        PointOrder point_order;
    };

    std::vector<SiteEvent> site_events_;
    /// Every site twice, as it is and with the opposite direction. The circles refer to them.
    std::vector<SiteEvent> directed_sites_;
    SiteIterator           site_event_iterator_;
    using EndpointQueue = std::priority_queue<PendingEndpoint, std::vector<PendingEndpoint>, PendingEndpointOrder>;
    EndpointQueue   pending_endpoints_;
    CircleQueue     circle_events_;
    NodeLine        beach_line_;
    IsBoundaryBelow is_boundary_below_;
    CircleFormation form_circle_;
    std::size_t     index_;
};

} // namespace voronoi2d::detail
