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
 * Only sweepline.cpp includes this file, everything else needs just sweepline.hpp.
 */

#include "circle/circle_event.hpp"
#include "geometry/site.hpp"
#include "geometry/turn.hpp"
#include "predicates.hpp"
#include "sweep/arc_boundary.hpp"
#include "sweep/sweep_diagram.hpp"
#include "sweep/sweepline.hpp"
#include "voronoi2d/geometry.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>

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
void Sweepline<Decisions>::construct(SweepDiagram &output)
{
    output.reserve(site_events_.size());
    init_sites_queue();
    init_beach_line(output);

    EventOrder event_comparison;
    while (!circle_events_.empty() || !(site_event_iterator_ == site_events_.end())) {
        const bool is_site_event =
            circle_events_.empty() || (site_event_iterator_ != site_events_.end() &&
                                       event_comparison(*site_event_iterator_, circle_events_.top().circle));
        if (is_site_event) {
            process_site_event(output);
        } else {
            process_circle_event(output);
        }

        while (!circle_events_.empty() && !circle_events_.top().circle.is_active()) {
            circle_events_.pop();
        }
    }

    beach_line_.clear();

    output.finish();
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

    site_event_iterator_ = site_events_.begin();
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

        beach_line_.insert(beach_line_.end(), {new_node, BoundaryData(edge)});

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
void Sweepline<Decisions>::process_site_event(SweepDiagram &output)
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
    NodeIterator right_node = beach_line_.lower_bound(ArcBoundary(site_event, site_event));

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

            const SiteEvent &site_arc = left_node->first.right_site();
            right_node                = insert_new_arc(site_arc, site_arc, site_event, right_node, output);

            // Add a candidate circle to the circle event queue.
            // There could be only one new circle event formed by
            // a new bisector and the one on the left.
            activate_circle_event(left_node->first.left_site(), left_node->first.right_site(), site_event, right_node);
        } else if (right_node == beach_line_.begin()) {
            // The above arc corresponds to the first site of the first node.
            const SiteEvent &site_arc = right_node->first.left_site();
            left_node                 = insert_new_arc(site_arc, site_arc, site_event, right_node, output);

            // If the site event is a segment, update its direction.
            if (site_event.is_segment()) {
                site_event.reverse();
            }

            // Add a candidate circle to the circle event queue.
            // There could be only one new circle event formed by
            // a new bisector and the one on the right.
            activate_circle_event(site_event, right_node->first.left_site(), right_node->first.right_site(),
                                  right_node);
            right_node = left_node;
        } else {
            // The above arc corresponds neither to the first,
            // nor to the last site in the beach line.
            const SiteEvent &site_arc2 = right_node->first.left_site();
            const SiteEvent &site3     = right_node->first.right_site();

            deactivate_circle_event(&right_node->second);
            --left_node;
            const SiteEvent &site_arc1 = left_node->first.right_site();
            const SiteEvent &site1     = left_node->first.left_site();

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
}

template<typename Decisions>
void Sweepline<Decisions>::process_circle_event(SweepDiagram &output)
{
    // The sites 1, 2 and 3 are A, B and C of the description. The arc of B ends.
    const QueuedCircle &event        = circle_events_.top();
    CircleEvent         circle_event = event.circle;
    NodeIterator        left_node    = event.node;
    NodeIterator        right_node   = left_node;

    SiteEvent  site3     = left_node->first.right_site();
    SweepEdge *bisector2 = left_node->second.edge();
    --left_node;
    SweepEdge *bisector1 = left_node->second.edge();
    SiteEvent  site1     = left_node->first.left_site();

    if (!site1.is_segment() && site3.is_segment() && site3.to() == site1.from()) {
        site3.reverse();
    }

    // Change the (A, B) bisector node to the (A, C) bisector node. The order of the map depends only on the other
    // nodes, so it stays right.
    const_cast<ArcBoundary &>(left_node->first).right_site(site3);

    left_node->second.edge(output.insert_edge(site1, site3, circle_event, bisector1, bisector2).edge1);

    beach_line_.erase(right_node);
    right_node = left_node;

    circle_events_.pop();

    // Check new triplets formed by the neighboring arcs
    // to the left for potential circle events.
    if (left_node != beach_line_.begin()) {
        deactivate_circle_event(&left_node->second);
        --left_node;
        const SiteEvent &left_site = left_node->first.left_site();
        activate_circle_event(left_site, site1, site3, right_node);
    }

    // Check the new triplet formed by the neighboring arcs
    // to the right for potential circle events.
    ++right_node;
    if (right_node != beach_line_.end()) {
        deactivate_circle_event(&right_node->second);
        const SiteEvent &right_site = right_node->first.right_site();
        activate_circle_event(site1, site3, right_site, right_node);
    }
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
    position                           = beach_line_.insert(position, {new_right_node, BoundaryData(edges.edge2)});

    if (site_event.is_segment()) {
        // Update the beach line with temporary bisector, that will
        // disappear after processing site event corresponding to the
        // second endpoint of the segment site.
        ArcBoundary new_node(site_event, site_event);
        new_node.right_site().reverse();
        position = beach_line_.insert(position, {new_node, BoundaryData(nullptr)});

        pending_endpoints_.push({site_event.to(), position});
    }

    position = beach_line_.insert(position, {new_left_node, BoundaryData(edges.edge1)});

    return position;
}

template<typename Decisions>
void Sweepline<Decisions>::activate_circle_event(const SiteEvent &site1,
                                                 const SiteEvent &site2,
                                                 const SiteEvent &site3,
                                                 NodeIterator     bisector_node)
{
    CircleEvent circle;
    if (form_circle_(directed_site(site1), directed_site(site2), directed_site(site3), circle)) {
        QueuedCircle &event = circle_events_.push({circle, bisector_node});
        bisector_node->second.circle_event(&event.circle);
    }
}

} // namespace voronoi2d::detail
