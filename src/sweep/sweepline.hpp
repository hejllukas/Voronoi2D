// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include "circle/circle_decisions.hpp"
#include "circle/circle_event.hpp"
#include "circle/circle_formation.hpp"
#include "geometry/site.hpp"
#include "geometry/turn.hpp"
#include "sweep/arc_boundary.hpp"
#include "sweep/arc_search.hpp"
#include "sweep/beach_line.hpp"
#include "sweep/event_order.hpp"
#include "sweep/event_queue.hpp"
#include "sweep/sweep_diagram.hpp"
#include "voronoi2d/geometry.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <queue>
#include <vector>

namespace voronoi2d::detail {

/**
 * @brief How the circles are sorted.
 */
enum class RunType {
    Fast, ///< By their rounded right edges.
    Exact ///< Exactly, which is slow.
};

/**
 * @brief The decisions of the sweepline.
 */
struct Predicates
{
    using EventOrder      = detail::EventOrder;
    using IsBoundaryBelow = detail::IsBoundaryBelow;
    using CircleFormation = detail::CircleFormation<>;
    using CirclePredicate = detail::CirclePredicate;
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
 *
 * The tests make mistakes on purpose with their own decisions.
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

    /**
     * @brief Calculates the diagram. Returns false if the result can't be confirmed.
     *
     * The fast run is almost always enough. The exact one is needed when the fast one fails, and then it fails only for
     * invalid input.
     */
    [[nodiscard]] bool construct(SweepDiagram &output, RunType run);

private:
    using SiteIterator    = std::vector<SiteEvent>::const_iterator;
    using EventOrder      = typename Decisions::EventOrder;
    using CircleFormation = typename Decisions::CircleFormation;
    using CirclePredicate = typename Decisions::CirclePredicate;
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
     * @brief Inserts the arc of the next site. Returns false if the site would not get to its place in the beach line.
     */
    [[nodiscard]] bool process_site_event(SweepDiagram &output);

    /**
     * @brief Ends the arc of the next circle. The boundaries A|B and B|C of its neighbors become one boundary A|C.
     *
     * Returns false if there is no such event, if it was created for other arcs or if one of the edges would go back.
     */
    [[nodiscard]] bool process_circle_event(SweepDiagram &output);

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
     * @brief Returns the circle of the vertex, without its right edge.
     */
    CircleEvent circle_of(std::size_t index, const SweepDiagram &output) const;

    /**
     * @brief Returns true if the new site can be inserted between the arcs.
     *
     * A segment is inside of the arc of its first endpoint. Its second endpoint is between the sides of the segment,
     * where the temporary node was. Any other point is inside of one arc.
     */
    static bool is_place_of(const SiteEvent &site, const SiteEvent &arc1, const SiteEvent &arc2);

    /**
     * @brief Returns true if both nodes have the same arc between them.
     */
    static bool is_same_arc(const SiteEvent &arc1, const SiteEvent &arc2)
    {
        return arc1.sorted_index() == arc2.sorted_index() && arc1.is_reversed() == arc2.is_reversed();
    }

    /**
     * @brief The bisector between the sites of the event with the given index and with the next one ends in the event.
     *
     * Returns false if its other end is farther in the same direction. If both ends are the same, the edge will be
     * removed.
     */
    [[nodiscard]] bool end_bisector(const CircleEvent &circle_event,
                                    SweepEdge         *bisector,
                                    int                index,
                                    SweepDiagram      &output) const;

    /**
     * @brief Returns true if the bisectors that are left at the end can go to infinity.
     *
     * Their directions have to be in the counterclockwise order from the left.
     */
    [[nodiscard]] bool are_infinite_bisectors_ordered();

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

    /**
     * @brief What the diagram does not know about the circle of a vertex.
     */
    struct VertexData
    {
        std::array<const SiteEvent *, 3> sites;
        bool                             has_exact_center;
        bool                             is_accurate;
    };

    std::vector<VertexData> vertices_;
    std::vector<SiteEvent>  site_events_;
    /// Every site twice, as it is and with the opposite direction. The circles refer to them.
    std::vector<SiteEvent> directed_sites_;
    SiteIterator           site_event_iterator_;
    using EndpointQueue = std::priority_queue<PendingEndpoint, std::vector<PendingEndpoint>, PendingEndpointOrder>;
    EndpointQueue   pending_endpoints_;
    CircleQueue     circle_events_;
    NodeLine        beach_line_;
    IsBoundaryBelow is_boundary_below_;
    CircleFormation form_circle_;
    CirclePredicate circle_predicate_;
    bool            is_exact_ = false;
    std::size_t     index_;
};

} // namespace voronoi2d::detail
