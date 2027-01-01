// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file
 * @brief The functions of the template Sweepline.
 *
 * Only sweepline.cpp and the tests with their own decisions include this file, everything else needs just
 * sweepline.hpp.
 */

#include "circle/circle_decisions.hpp"
#include "circle/circle_event.hpp"
#include "geometry/site.hpp"
#include "geometry/turn.hpp"
#include "sweep/arc_boundary.hpp"
#include "sweep/event_order.hpp"
#include "sweep/sweep_diagram.hpp"
#include "sweep/sweepline.hpp"
#include "voronoi2d/geometry.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>

namespace voronoi2d::detail {

template<typename Decisions>
std::size_t Sweepline<Decisions>::insert_point(std::int32_t x, std::int32_t y)
{
    site_events_.push_back(SiteEvent(x, y));
    site_events_.back().insertion_index(index_);
    site_events_.back().type(SiteType::InputPoint);
    return index_++;
}

template<typename Decisions>
std::size_t Sweepline<Decisions>::insert_segment(std::int32_t x1, std::int32_t y1, std::int32_t x2, std::int32_t y2)
{
    const Point p1 = {x1, y1};
    site_events_.push_back(SiteEvent(p1));
    site_events_.back().insertion_index(index_);
    site_events_.back().type(SiteType::SegmentStart);

    const Point p2 = {x2, y2};
    site_events_.push_back(SiteEvent(p2));
    site_events_.back().insertion_index(index_);
    site_events_.back().type(SiteType::SegmentEnd);

    // The inside of the segment goes from the endpoint that the sweepline reaches first.
    if (point_order_(p1, p2)) {
        site_events_.push_back(SiteEvent(p1, p2));
    } else {
        site_events_.push_back(SiteEvent(p2, p1));
    }

    site_events_.back().type(SiteType::Segment);
    site_events_.back().insertion_index(index_);
    return index_++;
}

template<typename Decisions>
bool Sweepline<Decisions>::construct(SweepDiagram &output, RunType run)
{
    init_sites_queue();
    is_exact_ = run == RunType::Exact;
    circle_events_.clear(QueuedCircleOrder{EventOrder(is_exact_)});
    // The last run may have stopped in the middle.
    beach_line_.clear();
    pending_endpoints_ = EndpointQueue();
    output.clear();

    vertices_.clear();
    vertices_.reserve(2 * site_events_.size());
    output.reserve(site_events_.size());
    site_event_iterator_ = site_events_.begin();
    init_beach_line(output);

    EventOrder event_comparison;
    while (!circle_events_.empty() || !(site_event_iterator_ == site_events_.end())) {
        const bool is_site_event =
            circle_events_.empty() || (site_event_iterator_ != site_events_.end() &&
                                       event_comparison(*site_event_iterator_, circle_events_.top().circle));
        if (!(is_site_event ? process_site_event(output) : process_circle_event(output))) {
            return false;
        }

        while (!circle_events_.empty() && !circle_events_.top().circle.is_active()) {
            circle_events_.pop();
        }
    }

    if (!are_infinite_bisectors_ordered()) {
        return false;
    }

    beach_line_.clear();

    output.finish();
    return true;
}

template<typename Decisions>
void Sweepline<Decisions>::init_sites_queue()
{
    // It is stable, so that equal sites stay in the order in which they were inserted.
    std::stable_sort(site_events_.begin(), site_events_.end(), EventOrder());

    site_events_.erase(std::unique(site_events_.begin(), site_events_.end()), site_events_.end());

    for (std::size_t i = 0; i < site_events_.size(); ++i) {
        site_events_[i].sorted_index(i);
    }

    directed_sites_.clear();
    directed_sites_.reserve(2 * site_events_.size());
    for (const SiteEvent &site : site_events_) {
        directed_sites_.push_back(site);
        directed_sites_.push_back(site);
        directed_sites_.back().reverse();
    }
}

template<typename Decisions>
void Sweepline<Decisions>::init_beach_line(SweepDiagram &output)
{
    if (site_events_.empty()) {
        return;
    }

    if (site_events_.size() == 1) {
        output.insert_single_site(site_events_[0]);
        ++site_event_iterator_;
    } else {
        int skip = 0;

        while (site_event_iterator_ != site_events_.end() &&
               is_vertical(site_event_iterator_->from(), site_events_.begin()->from()) &&
               is_vertical(*site_event_iterator_)) {
            ++site_event_iterator_;
            ++skip;
        }

        if (skip == 1) {
            init_beach_line_default(output);
        } else {
            init_beach_line_collinear_sites(output);
        }
    }
}

template<typename Decisions>
void Sweepline<Decisions>::init_beach_line_default(SweepDiagram &output)
{
    SiteIterator first  = site_events_.begin();
    SiteIterator second = site_events_.begin();
    ++second;
    insert_new_arc(*first, *first, *second, beach_line_.end(), output);
    ++site_event_iterator_;
}

template<typename Decisions>
void Sweepline<Decisions>::init_beach_line_collinear_sites(SweepDiagram &output)
{
    SiteIterator first  = site_events_.begin();
    SiteIterator second = site_events_.begin();
    ++second;
    while (second != site_event_iterator_) {
        ArcBoundary new_node(*first, *second);

        SweepEdge *edge = output.insert_edge(*first, *second).edge1;

        beach_line_.insert(beach_line_.end(), Node{new_node, BoundaryData(edge)});

        ++first;
        ++second;
    }
}

template<typename Decisions>
void Sweepline<Decisions>::deactivate_circle_event(BoundaryData *value)
{
    if (value->circle_event()) {
        value->circle_event()->deactivate();
        value->circle_event(nullptr);
    }
}

template<typename Decisions>
bool Sweepline<Decisions>::process_site_event(SweepDiagram &output)
{
    SiteEvent site_event = *site_event_iterator_;

    SiteIterator last = site_event_iterator_ + 1;

    // If a new site is an end point of some segment,
    // remove temporary nodes from the beach line data structure.
    if (!site_event.is_segment()) {
        while (!pending_endpoints_.empty() && pending_endpoints_.top().point == site_event.from()) {
            NodeIterator node = pending_endpoints_.top().node;
            pending_endpoints_.pop();
            beach_line_.erase(node);
        }
    } else {
        while (last != site_events_.end() && last->is_segment() && last->from() == site_event.from()) {
            ++last;
        }
    }

    // Find the node in the binary search tree with left arc
    // lying above the new site point.
    NodeIterator right_node =
        beach_line_.find_first_above([&](const Node &node) { return is_boundary_below_(node.key, site_event); });

    for (; site_event_iterator_ != last; ++site_event_iterator_) {
        site_event             = *site_event_iterator_;
        NodeIterator left_node = right_node;

        // Do further processing depending on the above node position.
        // For any two neighboring nodes the second site of the first node
        // is the same as the first site of the second node.
        if (right_node == beach_line_.end()) {
            // The above arc corresponds to the second arc of the last node.
            // Move the iterator to the last node.
            --left_node;

            const SiteEvent &site_arc = left_node->key.right_site();
            if (!is_place_of(site_event, site_arc, site_arc)) {
                return false;
            }

            right_node = insert_new_arc(site_arc, site_arc, site_event, right_node, output);

            // Add a candidate circle to the circle event queue.
            // There could be only one new circle event formed by
            // a new bisector and the one on the left.
            activate_circle_event(left_node->key.left_site(), left_node->key.right_site(), site_event, right_node);
        } else if (right_node == beach_line_.begin()) {
            // The above arc corresponds to the first site of the first node.
            const SiteEvent &site_arc = right_node->key.left_site();
            if (!is_place_of(site_event, site_arc, site_arc)) {
                return false;
            }

            left_node = insert_new_arc(site_arc, site_arc, site_event, right_node, output);

            // If the site event is a segment, update its direction.
            if (site_event.is_segment()) {
                site_event.reverse();
            }

            // Add a candidate circle to the circle event queue.
            // There could be only one new circle event formed by
            // a new bisector and the one on the right.
            activate_circle_event(site_event, right_node->key.left_site(), right_node->key.right_site(), right_node);
            right_node = left_node;
        } else {
            // The above arc corresponds neither to the first,
            // nor to the last site in the beach line.
            const SiteEvent &site_arc2 = right_node->key.left_site();
            const SiteEvent &site3     = right_node->key.right_site();

            deactivate_circle_event(&right_node->value);
            --left_node;
            const SiteEvent &site_arc1 = left_node->key.right_site();
            const SiteEvent &site1     = left_node->key.left_site();

            if (!is_place_of(site_event, site_arc1, site_arc2)) {
                return false;
            }

            NodeIterator new_node = insert_new_arc(site_arc1, site_arc2, site_event, right_node, output);

            // Add candidate circles to the circle event queue.
            // There could be up to two circle events formed by
            // a new bisector and the one on the left or right.
            activate_circle_event(site1, site_arc1, site_event, new_node);

            // If the site event is a segment, update its direction.
            if (site_event.is_segment()) {
                site_event.reverse();
            }

            activate_circle_event(site_event, site_arc2, site3, right_node);
            right_node = new_node;
        }
    }

    return true;
}

template<typename Decisions>
bool Sweepline<Decisions>::process_circle_event(SweepDiagram &output)
{
    // The sites 1, 2 and 3 are A, B and C of the description. The arc of B ends.
    const QueuedCircle &event        = circle_events_.top();
    CircleEvent         circle_event = event.circle;
    NodeIterator        left_node    = event.node;
    NodeIterator        right_node   = left_node;

    SiteEvent  site3     = left_node->key.right_site();
    SweepEdge *bisector2 = left_node->value.edge();
    --left_node;
    SweepEdge *bisector1 = left_node->value.edge();
    SiteEvent  site1     = left_node->key.left_site();

    if (!circle_predicate_.verify(circle_event) || !is_same_arc(site1, circle_event.site(0)) ||
        !is_same_arc(left_node->key.right_site(), circle_event.site(1)) ||
        !is_same_arc(right_node->key.left_site(), circle_event.site(1)) || !is_same_arc(site3, circle_event.site(2)) ||
        !end_bisector(circle_event, bisector1, 0, output) || !end_bisector(circle_event, bisector2, 1, output)) {
        return false;
    }

    if (!site1.is_segment() && site3.is_segment() && site3.to() == site1.from()) {
        site3.reverse();
    }

    // Change the (A, B) bisector node to the (A, C) bisector node.
    left_node->key.right_site(site3);

    left_node->value.edge(output.insert_edge(site1, site3, circle_event, bisector1, bisector2).edge1);

    vertices_.push_back({{&circle_event.site(0), &circle_event.site(1), &circle_event.site(2)},
                         circle_event.has_exact_center(),
                         circle_event.is_accurate()});

    beach_line_.erase(right_node);
    right_node = left_node;

    circle_events_.pop();

    // Check new triplets formed by the neighboring arcs
    // to the left for potential circle events.
    if (left_node != beach_line_.begin()) {
        deactivate_circle_event(&left_node->value);
        --left_node;
        const SiteEvent &left_site = left_node->key.left_site();
        activate_circle_event(left_site, site1, site3, right_node);
    }

    // Check the new triplet formed by the neighboring arcs
    // to the right for potential circle events.
    ++right_node;
    if (right_node != beach_line_.end()) {
        deactivate_circle_event(&right_node->value);
        const SiteEvent &right_site = right_node->key.right_site();
        activate_circle_event(site1, site3, right_site, right_node);
    }

    return true;
}

template<typename Decisions>
typename Sweepline<Decisions>::NodeIterator Sweepline<Decisions>::insert_new_arc(const SiteEvent &site_arc1,
                                                                                 const SiteEvent &site_arc2,
                                                                                 const SiteEvent &site_event,
                                                                                 NodeIterator     position,
                                                                                 SweepDiagram    &output)
{
    // Create two new bisectors with opposite directions.
    ArcBoundary new_left_node(site_arc1, site_event);
    ArcBoundary new_right_node(site_event, site_arc2);

    // Set correct orientation for the first site of the second node.
    if (site_event.is_segment()) {
        new_right_node.left_site().reverse();
    }

    const SweepDiagram::NewEdges edges = output.insert_edge(site_arc2, site_event);
    position                           = beach_line_.insert(position, Node{new_right_node, BoundaryData(edges.edge2)});

    if (site_event.is_segment()) {
        // Update the beach line with temporary bisector, that will
        // disappear after processing site event corresponding to the
        // second endpoint of the segment site.
        ArcBoundary new_node(site_event, site_event);
        new_node.right_site().reverse();
        position = beach_line_.insert(position, Node{new_node, BoundaryData(nullptr)});

        pending_endpoints_.push({site_event.to(), position});
    }

    position = beach_line_.insert(position, Node{new_left_node, BoundaryData(edges.edge1)});

    return position;
}

template<typename Decisions>
CircleEvent Sweepline<Decisions>::circle_of(std::size_t index, const SweepDiagram &output) const
{
    const VertexData &vertex = vertices_[index];
    CircleEvent       circle(output.vertices()[index].x(), output.vertices()[index].y(), 0);
    circle.sites(vertex.sites[0], vertex.sites[1], vertex.sites[2]);
    circle.has_exact_center(vertex.has_exact_center);
    circle.is_accurate(vertex.is_accurate);
    return circle;
}

template<typename Decisions>
bool Sweepline<Decisions>::is_place_of(const SiteEvent &site, const SiteEvent &arc1, const SiteEvent &arc2)
{
    if (site.is_segment()) {
        return is_same_arc(arc1, arc2) && !arc1.is_segment() && arc1.from() == site.from();
    }

    return is_same_arc(arc1, arc2) || (arc1.sorted_index() == arc2.sorted_index() && arc1.to() == site.from());
}

template<typename Decisions>
bool Sweepline<Decisions>::end_bisector(const CircleEvent &circle_event,
                                        SweepEdge         *bisector,
                                        int                index,
                                        SweepDiagram      &output) const
{
    const std::size_t vertex = output.end_vertex(bisector);
    if (vertex == output.num_vertices()) {
        return true;
    }

    const int order = circle_predicate_.compare_on_bisector(circle_event, circle_of(vertex, output),
                                                            circle_event.site(index), circle_event.site(index + 1));
    if (!order) {
        output.set_degenerate(bisector);
    }

    return order >= 0;
}

template<typename Decisions>
bool Sweepline<Decisions>::are_infinite_bisectors_ordered()
{
    int                last_part      = 0;
    Direction          last_direction = {0, 0};
    const ArcBoundary *last_node      = nullptr;
    for (NodeIterator it = beach_line_.begin(); it != beach_line_.end(); ++it) {
        const SiteEvent &site1 = it->key.left_site();
        const SiteEvent &site2 = it->key.right_site();
        if (last_node && !is_same_arc(last_node->right_site(), site1)) {
            return false;
        }

        // Other bisectors of a segment end where the segment does.
        if ((site1.is_segment() || site2.is_segment()) && !CirclePredicate::ends_in(site1, site2) &&
            !CirclePredicate::ends_in(site2, site1)) {
            return false;
        }

        const Direction direction = CirclePredicate::direction_of(site1, site2);
        // The direction to the left is the first one and also the last one.
        int part = last_part ? 4 : 0;
        if (direction.y != 0) {
            part = direction.y < 0 ? 1 : 3;
        } else if (direction.x > 0) {
            part = 2;
        }

        if (part < last_part) {
            return false;
        }

        if (last_node && part == last_part) {
            const TurnType turn = turn_of(last_direction, direction);
            if (turn == TurnType::Right) {
                return false;
            }

            // Both bisectors start in the endpoints of the segment between them.
            if (turn == TurnType::Straight && site1.is_segment() && site1.to() != site2.from()) {
                return false;
            }
        }

        last_part      = part;
        last_direction = direction;
        last_node      = &it->key;
    }

    return true;
}

template<typename Decisions>
void Sweepline<Decisions>::activate_circle_event(const SiteEvent &site1,
                                                 const SiteEvent &site2,
                                                 const SiteEvent &site3,
                                                 NodeIterator     bisector_node)
{
    CircleEvent circle;
    if (form_circle_(directed_site(site1), directed_site(site2), directed_site(site3), circle, is_exact_)) {
        QueuedCircle &event = circle_events_.push({circle, bisector_node});
        bisector_node->value.circle_event(&event.circle);
    }
}

} // namespace voronoi2d::detail
