// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include "circle/circle_event.hpp"
#include "geometry/site.hpp"
#include "voronoi2d/geometry.hpp"

#include <cstddef>
#include <vector>

namespace voronoi2d::detail {

class SweepEdge;

/**
 * @brief Cell while the diagram is being built.
 */
class SweepCell
{
public:
    SweepCell(std::size_t source_index, SiteType type) :
        source_index_(source_index),
        type_(type),
        incident_edge_(nullptr)
    {}

    /**
     * @brief Returns true if the site is the inside of a segment.
     */
    bool contains_segment() const
    {
        return type_ == SiteType::Segment;
    }

    /**
     * @brief Returns the index of the input point or segment, in the order in which they were inserted.
     */
    std::size_t source_index() const
    {
        return source_index_;
    }

    SiteType type() const
    {
        return type_;
    }

    bool is_degenerate() const
    {
        return incident_edge_ == nullptr;
    }

    SweepEdge *incident_edge()
    {
        return incident_edge_;
    }

    const SweepEdge *incident_edge() const
    {
        return incident_edge_;
    }

    void incident_edge(SweepEdge *new_edge)
    {
        incident_edge_ = new_edge;
    }

private:
    std::size_t source_index_;
    SiteType    type_;
    SweepEdge  *incident_edge_;
};

/**
 * @brief Vertex while the diagram is being built.
 */
class SweepVertex
{
public:
    SweepVertex(const double &x, const double &y) : x_(x), y_(y), incident_edge_(nullptr) {}

    const double &x() const
    {
        return x_;
    }

    const double &y() const
    {
        return y_;
    }

    SweepEdge *incident_edge()
    {
        return incident_edge_;
    }

    const SweepEdge *incident_edge() const
    {
        return incident_edge_;
    }

    void incident_edge(SweepEdge *new_edge)
    {
        incident_edge_ = new_edge;
    }

private:
    double     x_;
    double     y_;
    SweepEdge *incident_edge_;
};

/**
 * @brief Half-edge while the diagram is being built. The cell is on its left side.
 */
class SweepEdge
{
public:
    SweepEdge(bool is_linear, bool is_primary) : is_linear_(is_linear), is_primary_(is_primary) {}

    SweepCell *cell()
    {
        return cell_;
    }

    const SweepCell *cell() const
    {
        return cell_;
    }

    void cell(SweepCell *new_cell)
    {
        cell_ = new_cell;
    }

    SweepVertex *start()
    {
        return start_;
    }

    const SweepVertex *start() const
    {
        return start_;
    }

    void start(SweepVertex *new_vertex)
    {
        start_ = new_vertex;
    }

    SweepVertex *end()
    {
        return twin_->start();
    }

    const SweepVertex *end() const
    {
        return twin_->start();
    }

    SweepEdge *twin()
    {
        return twin_;
    }

    const SweepEdge *twin() const
    {
        return twin_;
    }

    void twin(SweepEdge *new_edge)
    {
        twin_ = new_edge;
    }

    SweepEdge *next()
    {
        return next_;
    }

    const SweepEdge *next() const
    {
        return next_;
    }

    void next(SweepEdge *new_edge)
    {
        next_ = new_edge;
    }

    SweepEdge *prev()
    {
        return prev_;
    }

    const SweepEdge *prev() const
    {
        return prev_;
    }

    void prev(SweepEdge *new_edge)
    {
        prev_ = new_edge;
    }

    /**
     * @brief Returns the next half-edge that starts in the same vertex, counter-clockwise.
     */
    SweepEdge *next_around_start()
    {
        return prev_->twin();
    }

    const SweepEdge *next_around_start() const
    {
        return prev_->twin();
    }

    /**
     * @brief Returns the previous half-edge that starts in the same vertex, counter-clockwise.
     */
    SweepEdge *prev_around_start()
    {
        return twin_->next();
    }

    const SweepEdge *prev_around_start() const
    {
        return twin_->next();
    }

    /**
     * @brief Returns true if the edge goes to infinity on one side or on both.
     */
    bool is_infinite() const
    {
        return !start() || !end();
    }

    /**
     * @brief Returns true if the edge is a part of a parabola.
     */
    bool is_curved() const
    {
        return !is_linear_;
    }

    /**
     * @brief Returns false if the edge is the border between a segment and its own endpoint.
     */
    bool is_primary() const
    {
        return is_primary_;
    }

    bool is_secondary() const
    {
        return !is_primary_;
    }

    /**
     * @brief Returns true if both vertices are the same point.
     *
     * Such edges are removed at the end of the construction.
     */
    bool is_degenerate() const
    {
        return is_degenerate_;
    }

    void set_degenerate()
    {
        is_degenerate_ = true;
    }

private:
    SweepCell   *cell_  = nullptr;
    SweepVertex *start_ = nullptr;
    SweepEdge   *twin_  = nullptr;
    SweepEdge   *next_  = nullptr;
    SweepEdge   *prev_  = nullptr;
    bool         is_linear_;
    bool         is_primary_;
    bool         is_degenerate_ = false;
};

/**
 * @brief The diagram while it is being built, its parts refer to each other by pointers.
 *
 * Everything goes counter-clockwise, around cells and around vertices.
 */
class SweepDiagram
{
public:
    /**
     * @brief Both halves of a new edge, in the cells of the first and the second site.
     */
    struct NewEdges
    {
        SweepEdge *edge1;
        SweepEdge *edge2;
    };

    SweepDiagram() {}

    SweepDiagram(const SweepDiagram &)            = delete;
    SweepDiagram &operator=(const SweepDiagram &) = delete;

    void clear();

    const std::vector<SweepCell> &cells() const
    {
        return cells_;
    }

    const std::vector<SweepVertex> &vertices() const
    {
        return vertices_;
    }

    const std::vector<SweepEdge> &edges() const
    {
        return edges_;
    }

    std::size_t num_cells() const
    {
        return cells_.size();
    }

    std::size_t num_edges() const
    {
        return edges_.size();
    }

    std::size_t num_vertices() const
    {
        return vertices_.size();
    }

    /**
     * @brief Allocates memory for all cells, edges and vertices, because pointers to them have to stay valid.
     */
    void reserve(std::size_t num_sites);

    /**
     * @brief Adds the only cell of a diagram with one site.
     */
    void insert_single_site(const SiteEvent &site)
    {
        cells_.push_back(SweepCell(site.insertion_index(), site.type()));
    }

    /**
     * @brief Adds an edge between two sites that has no vertex yet. The second site is a new one and it gets a cell.
     */
    NewEdges insert_edge(const SiteEvent &site1, const SiteEvent &site2);

    /**
     * @brief Adds the vertex where the edges 1|2 and 2|3 end, and the edge between the sites 1 and 3 that starts there.
     */
    NewEdges insert_edge(const SiteEvent   &site1,
                         const SiteEvent   &site3,
                         const CircleEvent &circle,
                         SweepEdge         *edge12,
                         SweepEdge         *edge23);

    /**
     * @brief Returns the index of the vertex in which the half-edge ends, or the number of vertices if it is not known.
     */
    std::size_t end_vertex(const SweepEdge *edge) const;

    /**
     * @brief Both vertices of the edge are the same point.
     */
    void set_degenerate(SweepEdge *edge);

    /**
     * @brief Removes the edges without a length and the vertices that are left without edges, and connects the infinite
     * ones, so that the way around every cell is closed.
     */
    void finish();

private:
    using CellIterator   = std::vector<SweepCell>::iterator;
    using VertexIterator = std::vector<SweepVertex>::iterator;
    using EdgeIterator   = std::vector<SweepEdge>::iterator;

    /**
     * @brief Returns false if one of the sites is an endpoint of the other one.
     */
    bool is_primary_edge(const SiteEvent &site1, const SiteEvent &site2) const;

    /**
     * @brief Returns false if the edge is a part of a parabola.
     */
    bool is_linear_edge(const SiteEvent &site1, const SiteEvent &site2) const;

    /**
     * @brief The edges around the start of the given edge may come from different vertices, but only degenerate edges
     * were between them.
     *
     * The last of these vertices stays.
     */
    void join_vertices(SweepEdge *first_edge);

    /**
     * @brief Removes an edge without a length. The vertices are joined later, see join_vertices().
     */
    void remove_edge(SweepEdge *edge);

    std::vector<SweepCell>   cells_;
    std::vector<SweepVertex> vertices_;
    std::vector<SweepEdge>   edges_;
};
} // namespace voronoi2d::detail
