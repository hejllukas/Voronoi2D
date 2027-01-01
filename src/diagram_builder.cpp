// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#include "diagram_builder.hpp"

#include "find_conflict.hpp"
#include "geometry/site.hpp"
#include "geometry/turn.hpp"
#include "sweep/sweep_diagram.hpp"
#include "sweep/sweepline.hpp"
#include "voronoi2d/build.hpp"
#include "voronoi2d/diagram.hpp"
#include "voronoi2d/geometry.hpp"

#include <cfloat>
#include <cmath>
#include <cstdint>
#include <optional>
#include <ranges>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// The error estimates do not hold when the compiler may reorder floating-point operations.
#if defined(__FAST_MATH__) || defined(_M_FP_FAST)
#error "voronoi2d can't be compiled with -ffast-math, -Ofast or /fp:fast."
#endif

static_assert(FLT_EVAL_METHOD == 0, "voronoi2d needs operations that are rounded to double, e.g. -mfpmath=sse.");

namespace voronoi2d::detail {

namespace {

static_assert(std::ranges::forward_range<Diagram::CellEdges>);

/**
 * @brief Tells whether two non-zero vectors point in exactly the same direction.
 */
bool have_same_direction(const Direction &first, const Direction &second)
{
    return turn_of(first, second) == TurnType::Straight && (first.x > 0) == (second.x > 0) &&
           (first.y > 0) == (second.y > 0);
}

/**
 * @brief Packs the coordinates into one number, a key for a hash map.
 */
std::uint64_t pack(const Point &point)
{
    return static_cast<std::uint64_t>(static_cast<std::uint32_t>(point.x)) << 32 | static_cast<std::uint32_t>(point.y);
}

/**
 * @brief Throws when the compiler joins a multiplication and an addition into one operation with one rounding.
 *
 * The error estimates do not hold then and a wrong diagram could look correct.
 */
void require_separate_operations()
{
    // The compiler must not know the values, and it has to read them again for the second product.
    volatile double a       = 1. + 0x1p-30;
    volatile double b       = 1. - 0x1p-31;
    const double    product = a * b;
    if (a * b - product != 0.) {
        throw std::logic_error("voronoi2d has to be compiled with -ffp-contract=off or /fp:precise.");
    }
}

std::string to_string(const Site &site)
{
    return (site.type == SiteType::InputPoint ? "point " : "segment ") + std::to_string(site.input_index);
}

[[noreturn]] void throw_invalid_input(const Conflict &conflict)
{
    throw InvalidInput("Invalid input: " + to_string(conflict.first) + " and " + to_string(conflict.second) +
                           " cross, overlap or touch at a place that is not an endpoint of both.",
                       conflict);
}

} // namespace

Diagram DiagramBuilder::build(bool skips_fast_run)
{
    require_32_bit_indices(points_, segments_);
    require_separate_operations();
    if (points_.empty() && segments_.empty()) {
        return {};
    }

    SweepDiagram sweep_diagram;
    run_sweepline(sweep_diagram, skips_fast_run);
    copy_vertices(sweep_diagram);
    copy_edges(sweep_diagram);
    copy_cells(sweep_diagram);
    check_links();
    add_straight_corners();
    find_edges_of_vertices();
    return std::move(diagram_);
}

void DiagramBuilder::throw_broken_diagram() const
{
    const std::optional<Conflict> conflict = find_conflict(points_, segments_, true);
    if (conflict) {
        throw_invalid_input(*conflict);
    }

    throw std::logic_error("The input is valid, but its Voronoi diagram is wrong. Please report it.");
}

void DiagramBuilder::run_sweepline(SweepDiagram &sweep_diagram, bool skips_fast_run) const
{
    Sweepline<> sweepline;
    // The points go first, because a shared place belongs to whatever was inserted earlier.
    for (const Point &point : points_) {
        sweepline.insert_point(point.x, point.y);
    }

    for (const Segment &segment : segments_) {
        sweepline.insert_segment(segment.start.x, segment.start.y, segment.end.x, segment.end.y);
    }

    if (!skips_fast_run && sweepline.construct(sweep_diagram, RunType::Fast)) {
        return;
    }

    // The exact run is slow and it can't help a wrong input. Repeated segments do not matter, build() mostly accepts
    // them and it should not depend on the run.
    const std::optional<Conflict> conflict = find_conflict(points_, segments_, false);
    if (conflict) {
        throw_invalid_input(*conflict);
    }

    require(sweepline.construct(sweep_diagram, RunType::Exact));
}

void DiagramBuilder::copy_vertices(const SweepDiagram &sweep_diagram)
{
    diagram_.vertices_.reserve(sweep_diagram.num_vertices());
    for (const SweepVertex &vertex : sweep_diagram.vertices()) {
        require(std::isfinite(vertex.x()) && std::isfinite(vertex.y()));
        diagram_.vertices_.push_back({vertex.x(), vertex.y()});
    }
}

EdgeType DiagramBuilder::type_of(const SweepEdge &edge)
{
    if (!edge.is_primary()) {
        return EdgeType::Separator;
    }

    return edge.is_curved() ? EdgeType::Parabola : EdgeType::Line;
}

void DiagramBuilder::copy_edges(const SweepDiagram &sweep_diagram)
{
    const SweepCell   *cells    = sweep_diagram.cells().data();
    const SweepEdge   *edges    = sweep_diagram.edges().data();
    const SweepVertex *vertices = sweep_diagram.vertices().data();
    diagram_.edges_.reserve(sweep_diagram.num_edges());
    diagram_.edge_types_.reserve(sweep_diagram.num_edges() / 2);
    for (const SweepEdge &edge : sweep_diagram.edges()) {
        require(edge.next() != nullptr && edge.prev() != nullptr);
        Diagram::EdgeData data;
        data.start = edge.start() == nullptr ? Diagram::none : static_cast<std::uint32_t>(edge.start() - vertices);
        data.cell  = static_cast<std::uint32_t>(edge.cell() - cells);
        data.next  = static_cast<std::uint32_t>(edge.next() - edges);
        data.prev  = static_cast<std::uint32_t>(edge.prev() - edges);
        diagram_.edges_.push_back(data);
        if (diagram_.edges_.size() % 2 == 0) {
            diagram_.edge_types_.push_back(type_of(edge));
        }
    }
}

void DiagramBuilder::copy_cells(const SweepDiagram &sweep_diagram)
{
    diagram_.cells_.reserve(sweep_diagram.num_cells());
    for (const SweepCell &cell : sweep_diagram.cells()) {
        Diagram::CellData data;
        data.site = convert_site(cell);
        if (cell.incident_edge() != nullptr) {
            data.first_edge = static_cast<std::uint32_t>(cell.incident_edge() - sweep_diagram.edges().data());
        }

        diagram_.cells_.push_back(data);
    }
}

Site DiagramBuilder::convert_site(const SweepCell &cell) const
{
    // The sweepline numbers the points and the segments together.
    const std::uint32_t input = static_cast<std::uint32_t>(cell.source_index());
    const std::uint32_t first_input =
        cell.type() == SiteType::InputPoint ? 0 : static_cast<std::uint32_t>(points_.size());
    return {cell.type(), input - first_input};
}

void DiagramBuilder::check_links() const
{
    const std::vector<Diagram::EdgeData> &edges = diagram_.edges_;
    for (std::uint32_t i = 0; i < edges.size(); ++i) {
        const Diagram::EdgeData &edge = edges[i];
        require(edge.next < edges.size() && edge.prev < edges.size());
        require(edge.start == Diagram::none || edge.start < diagram_.vertices_.size());
        require(edges[edge.next].prev == i && edges[edge.prev].next == i);
        require(edges[edge.next].cell == edge.cell);
        require(edges[edge.next].start == edges[i ^ 1u].start);
    }
}

Point DiagramBuilder::place_of(const Site &site) const
{
    switch (site.type) {
    case SiteType::SegmentStart:
        return segments_[site.input_index].start;
    case SiteType::SegmentEnd:
        return segments_[site.input_index].end;
    default:
        return points_[site.input_index];
    }
}

std::unordered_map<std::uint64_t, int> DiagramBuilder::count_segment_ends() const
{
    std::unordered_map<std::uint64_t, int> counts;
    for (const Segment &segment : segments_) {
        if (segment.start != segment.end) {
            ++counts[pack(segment.start)];
            ++counts[pack(segment.end)];
        }
    }

    return counts;
}

void DiagramBuilder::find_edges_of_vertices()
{
    diagram_.vertex_edges_.assign(diagram_.vertices_.size(), Diagram::none);
    for (std::uint32_t i = static_cast<std::uint32_t>(diagram_.edges_.size()); i-- > 0;) {
        const std::uint32_t start = diagram_.edges_[i].start;
        if (start != Diagram::none) {
            diagram_.vertex_edges_[start] = i;
        }
    }
}

void DiagramBuilder::add_straight_corners()
{
    // Filled only when the first straight corner is found.
    std::unordered_map<std::uint64_t, int> segment_ends;
    for (const Diagram::CellData &cell : diagram_.cells_) {
        if (cell.site.type == SiteType::Segment || cell.first_edge == Diagram::none) {
            continue;
        }

        std::uint32_t edge_a = cell.first_edge;
        std::uint32_t edge_b = diagram_.edges_[edge_a].next;
        if (edge_a == edge_b || diagram_.edges_[edge_b].next != edge_a) {
            continue;
        }

        const Site site_a = diagram_.cells_[diagram_.edges_[edge_a ^ 1u].cell].site;
        const Site site_b = diagram_.cells_[diagram_.edges_[edge_b ^ 1u].cell].site;
        if (site_a.type != SiteType::Segment || site_b.type != SiteType::Segment) {
            continue;
        }

        const Point   corner = place_of(cell.site);
        const Segment a      = segments_[site_a.input_index];
        const Segment b      = segments_[site_b.input_index];
        if ((a.start != corner && a.end != corner) || (b.start != corner && b.end != corner)) {
            continue;
        }

        const Point other_a = a.start == corner ? a.end : a.start;
        const Point other_b = b.start == corner ? b.end : b.start;
        if (!have_same_direction(corner - other_a, other_b - corner)) {
            continue;
        }

        if (segment_ends.empty()) {
            segment_ends = count_segment_ends();
        }

        // Where a third segment meets them, the sweepline has already made the vertex.
        if (segment_ends.at(pack(corner)) != 2) {
            continue;
        }

        // The segment that ends in the corner goes first. If both of them do, or neither does, it is the one with the
        // lower index.
        const bool a_ends_here = a.end == corner;
        const bool b_ends_here = b.end == corner;
        const bool b_is_first  = a_ends_here == b_ends_here ? site_b.input_index < site_a.input_index : b_ends_here;
        if (b_is_first) {
            std::swap(edge_a, edge_b);
        }

        split_straight_corner(edge_a, edge_b, corner);
    }
}

void DiagramBuilder::split_straight_corner(std::uint32_t edge_a, std::uint32_t edge_b, const Point &corner)
{
    std::vector<Diagram::EdgeData> &edges    = diagram_.edges_;
    const std::uint32_t             twin_a   = edge_a ^ 1u;
    const std::uint32_t             twin_b   = edge_b ^ 1u;
    const std::uint32_t             outgoing = static_cast<std::uint32_t>(edges.size());
    const std::uint32_t             incoming = outgoing + 1;
    const std::uint32_t             vertex   = static_cast<std::uint32_t>(diagram_.vertices_.size());
    const std::uint32_t             far      = edges[edge_a].start;
    diagram_.vertices_.push_back({static_cast<double>(corner.x), static_cast<double>(corner.y)});
    edges.push_back({vertex, edges[twin_a].cell, edges[twin_a].next, twin_a});
    edges.push_back({far, edges[twin_b].cell, twin_b, edges[twin_b].prev});
    diagram_.edge_types_.push_back(EdgeType::Line);
    edges[edges[outgoing].next].prev = outgoing;
    edges[twin_a].next               = outgoing;
    edges[edges[incoming].prev].next = incoming;
    edges[twin_b].prev               = incoming;
    edges[edge_a].start              = vertex;
    edges[twin_b].start              = vertex;
}

} // namespace voronoi2d::detail
