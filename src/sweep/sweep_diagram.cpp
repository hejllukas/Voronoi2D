// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "sweep/sweep_diagram.hpp"

#include "circle/circle_event.hpp"
#include "geometry/site.hpp"

#include <algorithm>
#include <cassert>
#include <cstddef>

namespace voronoi2d::detail {

void SweepDiagram::clear()
{
    cells_.clear();
    vertices_.clear();
    edges_.clear();
}

void SweepDiagram::reserve(std::size_t num_sites)
{
    cells_.reserve(num_sites);
    vertices_.reserve(num_sites << 1);
    edges_.reserve((num_sites << 2) + (num_sites << 1));
}

SweepDiagram::NewEdges SweepDiagram::insert_edge(const SiteEvent &site1, const SiteEvent &site2)
{
    std::size_t site_index1 = site1.sorted_index();
    std::size_t site_index2 = site2.sorted_index();

    bool is_linear  = is_linear_edge(site1, site2);
    bool is_primary = is_primary_edge(site1, site2);

    // Pointers to the items have to stay valid, see reserve().
    assert(edges_.size() + 2 <= edges_.capacity() && cells_.size() + (cells_.empty() ? 2 : 1) <= cells_.capacity());

    edges_.push_back(SweepEdge(is_linear, is_primary));
    SweepEdge &edge1 = edges_.back();

    edges_.push_back(SweepEdge(is_linear, is_primary));
    SweepEdge &edge2 = edges_.back();

    // The first edge brings two new sites, any other one only the second site.
    if (cells_.empty()) {
        cells_.push_back(SweepCell(site1.insertion_index(), site1.type()));
    }

    cells_.push_back(SweepCell(site2.insertion_index(), site2.type()));

    edge1.cell(&cells_[site_index1]);
    edge2.cell(&cells_[site_index2]);

    edge1.twin(&edge2);
    edge2.twin(&edge1);

    return {&edge1, &edge2};
}

SweepDiagram::NewEdges SweepDiagram::insert_edge(
    const SiteEvent &site1, const SiteEvent &site3, const CircleEvent &circle, SweepEdge *edge12, SweepEdge *edge23)
{
    // Pointers to the items have to stay valid, see reserve().
    assert(edges_.size() + 2 <= edges_.capacity() && vertices_.size() < vertices_.capacity());

    vertices_.push_back(SweepVertex(circle.x(), circle.y()));
    SweepVertex &new_vertex = vertices_.back();

    edge12->start(&new_vertex);
    edge23->start(&new_vertex);

    bool is_linear  = is_linear_edge(site1, site3);
    bool is_primary = is_primary_edge(site1, site3);

    edges_.push_back(SweepEdge(is_linear, is_primary));
    SweepEdge &new_edge1 = edges_.back();
    new_edge1.cell(&cells_[site1.sorted_index()]);

    edges_.push_back(SweepEdge(is_linear, is_primary));
    SweepEdge &new_edge2 = edges_.back();
    new_edge2.cell(&cells_[site3.sorted_index()]);

    new_edge1.twin(&new_edge2);
    new_edge2.twin(&new_edge1);

    new_edge2.start(&new_vertex);

    edge12->prev(&new_edge1);
    new_edge1.next(edge12);
    edge12->twin()->next(edge23);
    edge23->prev(edge12->twin());
    edge23->twin()->next(&new_edge2);
    new_edge2.prev(edge23->twin());

    return {&new_edge1, &new_edge2};
}

std::size_t SweepDiagram::end_vertex(const SweepEdge *edge) const
{
    const SweepVertex *vertex = edge->end();
    return vertex ? vertex - &vertices_[0] : vertices_.size();
}

void SweepDiagram::set_degenerate(SweepEdge *edge)
{
    edge->set_degenerate();
    edge->twin()->set_degenerate();
}

void SweepDiagram::finish()
{
    // Remove degenerate edges.
    EdgeIterator last_edge = edges_.begin();
    for (EdgeIterator it = edges_.begin(); it != edges_.end(); it += 2) {
        if (it->is_degenerate()) {
            remove_edge(&(*it));
        } else {
            if (it != last_edge) {
                SweepEdge *edge1 = &(*last_edge = *it);
                SweepEdge *edge2 = &(*(last_edge + 1) = *(it + 1));
                edge1->twin(edge2);
                edge2->twin(edge1);
                if (edge1->prev()) {
                    edge1->prev()->next(edge1);
                    edge2->next()->prev(edge2);
                }

                if (edge2->prev()) {
                    edge1->next()->prev(edge1);
                    edge2->prev()->next(edge2);
                }
            }

            last_edge += 2;
        }
    }

    edges_.erase(last_edge, edges_.end());

    // Set up incident edge pointers for cells and vertices.
    for (EdgeIterator it = edges_.begin(); it != edges_.end(); ++it) {
        it->cell()->incident_edge(&(*it));
        if (it->start()) {
            if (!it->start()->incident_edge()) {
                join_vertices(&(*it));
            }

            it->start()->incident_edge(&(*it));
        }
    }

    // Remove degenerate vertices.
    VertexIterator last_vertex = vertices_.begin();
    for (VertexIterator it = vertices_.begin(); it != vertices_.end(); ++it) {
        if (it->incident_edge()) {
            if (it != last_vertex) {
                *last_vertex        = *it;
                SweepVertex *vertex = &(*last_vertex);
                SweepEdge   *edge   = vertex->incident_edge();
                do {
                    edge->start(vertex);
                    edge = edge->next_around_start();
                } while (edge != vertex->incident_edge());
            }

            ++last_vertex;
        }
    }

    vertices_.erase(last_vertex, vertices_.end());

    // Set up next/prev pointers for infinite edges.
    if (vertices_.empty()) {
        if (!edges_.empty()) {
            // Update prev/next pointers for the line edges.
            EdgeIterator edge_it = edges_.begin();
            SweepEdge   *edge1   = &(*edge_it);
            edge1->next(edge1);
            edge1->prev(edge1);
            ++edge_it;
            edge1 = &(*edge_it);
            ++edge_it;

            while (edge_it != edges_.end()) {
                SweepEdge *edge2 = &(*edge_it);
                ++edge_it;

                edge1->next(edge2);
                edge1->prev(edge2);
                edge2->next(edge1);
                edge2->prev(edge1);

                edge1 = &(*edge_it);
                ++edge_it;
            }

            edge1->next(edge1);
            edge1->prev(edge1);
        }
    } else {
        // Update prev/next pointers for the ray edges.
        for (CellIterator cell_it = cells_.begin(); cell_it != cells_.end(); ++cell_it) {
            if (cell_it->is_degenerate()) {
                continue;
            }

            // Move to the previous edge while
            // it is possible in the CW direction.
            SweepEdge *left_edge = cell_it->incident_edge();
            while (left_edge->prev() != nullptr) {
                left_edge = left_edge->prev();
                // Terminate if this is not a boundary cell.
                if (left_edge == cell_it->incident_edge()) {
                    break;
                }
            }

            if (left_edge->prev() != nullptr) {
                continue;
            }

            SweepEdge *right_edge = cell_it->incident_edge();
            while (right_edge->next() != nullptr) {
                right_edge = right_edge->next();
            }

            left_edge->prev(right_edge);
            right_edge->next(left_edge);
        }
    }
}

bool SweepDiagram::is_primary_edge(const SiteEvent &site1, const SiteEvent &site2) const
{
    bool is_segment1 = site1.is_segment();
    bool is_segment2 = site2.is_segment();
    if (is_segment1 && !is_segment2) {
        return (site1.from() != site2.from()) && (site1.to() != site2.from());
    }

    if (!is_segment1 && is_segment2) {
        return (site2.from() != site1.from()) && (site2.to() != site1.from());
    }

    return true;
}

bool SweepDiagram::is_linear_edge(const SiteEvent &site1, const SiteEvent &site2) const
{
    if (!is_primary_edge(site1, site2)) {
        return true;
    }

    return !(site1.is_segment() ^ site2.is_segment());
}

void SweepDiagram::join_vertices(SweepEdge *first_edge)
{
    SweepVertex *vertex = first_edge->start();
    SweepEdge   *edge   = first_edge;
    do {
        vertex = std::max(vertex, edge->start());
        edge   = edge->next_around_start();
    } while (edge != first_edge);
    do {
        edge->start(vertex);
        edge = edge->next_around_start();
    } while (edge != first_edge);
}

void SweepDiagram::remove_edge(SweepEdge *edge)
{
    SweepEdge *edge1 = edge;
    SweepEdge *edge2 = edge->twin();

    SweepEdge *edge1_rot_prev = edge1->prev_around_start();
    SweepEdge *edge1_rot_next = edge1->next_around_start();

    SweepEdge *edge2_rot_prev = edge2->prev_around_start();
    SweepEdge *edge2_rot_next = edge2->next_around_start();

    edge1_rot_next->twin()->next(edge2_rot_prev);
    edge2_rot_prev->prev(edge1_rot_next->twin());
    edge1_rot_prev->prev(edge2_rot_next->twin());
    edge2_rot_next->twin()->next(edge1_rot_prev);
}

} // namespace voronoi2d::detail
