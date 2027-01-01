// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#pragma once

#include "sweep/sweep_diagram.hpp"
#include "voronoi2d/diagram.hpp"
#include "voronoi2d/geometry.hpp"

#include <cstdint>
#include <span>
#include <unordered_map>

namespace voronoi2d::detail {

/**
 * @brief Runs the sweepline and converts its result into the public diagram.
 */
class DiagramBuilder
{
public:
    DiagramBuilder(std::span<const Point> points, std::span<const Segment> segments) :
        points_(points),
        segments_(segments)
    {}

    /**
     * @param skips_fast_run Only the exact run is used. It is needed so rarely that tests would not see it otherwise.
     */
    Diagram build(bool skips_fast_run = false);

private:
    /**
     * @brief Throws when the diagram is broken. It is called for every edge, so the rare part is a function of its own.
     */
    void require(bool condition) const
    {
        if (!condition) {
            throw_broken_diagram();
        }
    }

    /**
     * @brief Throws InvalidInput with the parts of the input that are wrong, or std::logic_error when all of it is
     * valid.
     */
    [[noreturn]] void throw_broken_diagram() const;

    void run_sweepline(SweepDiagram &sweep_diagram, bool skips_fast_run) const;

    void copy_vertices(const SweepDiagram &sweep_diagram);

    static EdgeType type_of(const SweepEdge &edge);

    void copy_edges(const SweepDiagram &sweep_diagram);

    void copy_cells(const SweepDiagram &sweep_diagram);

    /**
     * @brief Returns the site of the cell with the index into the points or into the segments.
     */
    Site convert_site(const SweepCell &cell) const;

    /**
     * @brief Checks that the half-edges around every cell are linked in both directions and follow each other.
     */
    void check_links() const;

    /**
     * @brief Returns the place of a site that is not the inside of a segment.
     */
    Point place_of(const Site &site) const;

    /**
     * @brief Counts in how many segments every place is an endpoint.
     */
    std::unordered_map<std::uint64_t, int> count_segment_ends() const;

    void find_edges_of_vertices();

    /**
     * @brief Adds a vertex where two segments continue each other in a straight line.
     *
     * The cell of their common endpoint P is squeezed into a line there and the sweepline puts no vertex into it. P is
     * handled as a corner that bends only a tiny bit. On the left side of A -> P -> B the cells of A and B touch
     * directly, and on the right side the cell of P stays between them.
     */
    void add_straight_corners();

    /**
     * @brief Adds the vertex and the new edge to one straight corner.
     *
     * The cell of P has two half-edges, one next to A and one next to B.
     *
     *     before                  after
     *
     *        far                    far
     *       |   |                    |
     *     A | P | B                A | B    the new edge
     *       |   |                    |
     *       |   |                  corner
     *     A | P | B                 | |
     *       |   |                 A |P| B
     */
    void split_straight_corner(std::uint32_t edge_a, std::uint32_t edge_b, const Point &corner);

    std::span<const Point>   points_;
    std::span<const Segment> segments_;
    Diagram                  diagram_;
};

} // namespace voronoi2d::detail
