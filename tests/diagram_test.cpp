// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#include "voronoi2d/voronoi2d.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <concepts>
#include <cstddef>
#include <limits>
#include <list>
#include <optional>
#include <ranges>
#include <string>
#include <vector>

using voronoi2d::build;
using voronoi2d::Diagram;
using voronoi2d::EdgeType;
using voronoi2d::Point;
using voronoi2d::Segment;
using voronoi2d::Site;
using voronoi2d::SiteType;
using voronoi2d::Vertex;
using voronoi2d::VertexId;

namespace {

const std::vector<Segment> l_shape = {{{1, 1}, {11, 1}}, {{11, 1}, {11, 4}}, {{11, 4}, {5, 4}},
                                      {{5, 4}, {5, 8}},  {{5, 8}, {1, 8}},   {{1, 8}, {1, 1}}};

/**
 * @brief Finds a half-edge that starts exactly in the given place.
 */
std::optional<Diagram::Edge> find_edge_from(const Diagram &diagram, const Vertex &vertex)
{
    for (const Diagram::Edge edge : diagram.edges()) {
        if (edge.start() == vertex) {
            return edge;
        }
    }

    return std::nullopt;
}

/**
 * @brief Lists owners of the cells around the start of the half-edge, counter-clockwise from its own cell.
 */
std::vector<Site> sites_around_start(const Diagram::Edge &first)
{
    std::vector<Site> sites;
    Diagram::Edge     edge = first;
    do {
        sites.push_back(edge.cell().site());
        edge = edge.next_around_start();
    } while (edge != first);

    return sites;
}

std::optional<Diagram::Cell> find_cell(const Diagram &diagram, const Site &site)
{
    for (const Diagram::Cell cell : diagram.cells()) {
        if (cell.site() == site) {
            return cell;
        }
    }

    return std::nullopt;
}

/**
 * @brief Checks a straight corner of segments 0 and 1, which go from left to right.
 */
void expect_straight_corner(const Diagram &diagram, const Vertex &corner, const Site &owner)
{
    const std::optional<Diagram::Edge> edge = find_edge_from(diagram, corner);
    ASSERT_TRUE(edge.has_value());
    std::vector<Site> sites = sites_around_start(*edge);
    ASSERT_EQ(sites.size(), 3u);

    // Start from the segment on the left side of the corner. The order around it is counter-clockwise.
    const auto first = std::ranges::find(sites, Site{SiteType::Segment, 0});
    ASSERT_NE(first, sites.end());
    std::ranges::rotate(sites, first);
    EXPECT_EQ(sites, (std::vector<Site>{{SiteType::Segment, 0}, owner, {SiteType::Segment, 1}}));

    // Above the corner both segments touch directly, and only separators start there otherwise.
    int           lines  = 0;
    Diagram::Edge around = *edge;
    do {
        if (around.type() != EdgeType::Separator) {
            ++lines;
            EXPECT_EQ(around.type(), EdgeType::Line);
            EXPECT_TRUE(!around.end().has_value() || around.end()->y > corner.y);
        }

        around = around.next_around_start();
    } while (around != *edge);

    EXPECT_EQ(lines, 1);
}

template<typename T>
concept HasCells = requires(T &&diagram) { std::forward<T>(diagram).cells(); };

} // namespace

static_assert(std::regular<Diagram>);
static_assert(std::ranges::random_access_range<decltype(std::declval<const Diagram &>().cells())>);
static_assert(std::ranges::random_access_range<decltype(std::declval<const Diagram &>().edges())>);
static_assert(std::ranges::forward_range<Diagram::CellEdges>);
static_assert(std::ranges::forward_range<Diagram::VertexEdges>);
/**
 * @brief The cells would refer to a diagram that no longer exists.
 */
static_assert(HasCells<const Diagram &> && !HasCells<Diagram>);

TEST(Diagram, NoInputGivesAnEmptyDiagram)
{
    const Diagram diagram = build(std::vector<Point>());
    EXPECT_TRUE(diagram.cells().empty());
    EXPECT_TRUE(diagram.edges().empty());
    EXPECT_TRUE(diagram.vertices().empty());
    EXPECT_EQ(diagram, Diagram());
}

TEST(Diagram, SinglePointHasOneCellWithoutEdges)
{
    const Diagram diagram = build(std::vector<Point>{{3, 4}});
    ASSERT_EQ(diagram.cells().size(), 1u);
    EXPECT_EQ(diagram.cells()[0].site(), (Site{SiteType::InputPoint, 0}));
    EXPECT_TRUE(diagram.cells()[0].edges().empty());
}

TEST(Diagram, TwoPointsAreSeparatedByALine)
{
    const Diagram diagram = build(std::vector<Point>{{0, 0}, {2, 0}});
    ASSERT_EQ(diagram.edges().size(), 2u);
    const Diagram::Edge edge = diagram.edges()[0];
    EXPECT_FALSE(edge.start().has_value());
    EXPECT_FALSE(edge.end().has_value());
    EXPECT_FALSE(edge.start_id().has_value());
    EXPECT_FALSE(edge.end_id().has_value());
    EXPECT_FALSE(edge.is_finite());
    EXPECT_EQ(edge.type(), EdgeType::Line);
    EXPECT_NE(edge.cell(), edge.twin().cell());
    EXPECT_EQ(edge.twin().twin(), edge);
}

TEST(Diagram, VertexIsInTheCenterOfTheCircle)
{
    const Diagram diagram = build(std::vector<Point>{{0, 0}, {4, 0}, {0, 4}});
    ASSERT_EQ(diagram.vertices().size(), 1u);
    EXPECT_EQ(diagram.vertices()[0], (Vertex{2, 2}));
    EXPECT_EQ(diagram.edges().size(), 6u);
}

TEST(Diagram, PointAboveASegmentHasAParabola)
{
    const Diagram diagram = build(std::vector<Point>{{2, 2}}, std::vector<Segment>{{{0, 0}, {4, 0}}});
    EXPECT_EQ(diagram.cells().size(), 4u);
    EXPECT_EQ(diagram.edges().size(), 10u);
    ASSERT_EQ(diagram.vertices().size(), 2u);
    EXPECT_EQ(std::ranges::count(diagram.vertices(), Vertex{0, 2}), 1);
    EXPECT_EQ(std::ranges::count(diagram.vertices(), Vertex{4, 2}), 1);
    const auto parabola = std::ranges::find(diagram.edges(), EdgeType::Parabola, &Diagram::Edge::type);
    ASSERT_NE(parabola, diagram.edges().end());
    EXPECT_TRUE((*parabola).is_finite());
}

// The line of the segment touches the circle around (6, 5) too, but behind the end of the segment.
TEST(Diagram, VertexIsNearTheSegmentAndNotOnlyItsLine)
{
    const Diagram diagram = build(std::vector<Point>{{2, 2}, {3, 1}}, std::vector<Segment>{{{-6, 0}, {5, 0}}});
    EXPECT_EQ(std::ranges::count(diagram.vertices(), Vertex{6.5, 5.5}), 1);
    EXPECT_EQ(std::ranges::count(diagram.vertices(), Vertex{6, 5}), 0);
}

TEST(Diagram, HalfEdgesOfLShapeAreLinked)
{
    const Diagram diagram = build(l_shape);
    EXPECT_EQ(diagram.cells().size(), 12u);
    EXPECT_EQ(diagram.vertices().size(), 13u);
    for (const EdgeType type : {EdgeType::Line, EdgeType::Parabola, EdgeType::Separator}) {
        EXPECT_TRUE(
            std::ranges::any_of(diagram.edges(), [&](const Diagram::Edge &edge) { return edge.type() == type; }));
    }

    std::size_t edges_of_cells = 0;
    for (const Diagram::Cell cell : diagram.cells()) {
        EXPECT_EQ(diagram[cell.id()], cell);
        for (const Diagram::Edge edge : cell.edges()) {
            ++edges_of_cells;
            EXPECT_EQ(edge.cell(), cell);
            EXPECT_EQ(diagram[edge.id()], edge);
            EXPECT_EQ(edge.next().prev(), edge);
            EXPECT_EQ(edge.next().start_id(), edge.end_id());
            EXPECT_EQ(edge.next_around_start().start_id(), edge.start_id());
            EXPECT_EQ(edge.is_finite(), edge.start().has_value() && edge.end().has_value());
            if (edge.start_id().has_value()) {
                EXPECT_EQ(diagram[*edge.start_id()], edge.start());
            }
        }
    }

    EXPECT_EQ(edges_of_cells, diagram.edges().size());
}

TEST(Diagram, EdgesAroundAVertexGoCounterClockwise)
{
    // The bisectors of these points meet in (0, 0).
    const std::vector<Point> points  = {{5, 0}, {0, 5}, {-5, 0}, {3, -4}};
    const Diagram            diagram = build(points);
    std::vector<Site>        sites;
    for (std::uint32_t i = 0; i < diagram.vertices().size(); ++i) {
        for (const Diagram::Edge edge : diagram.edges_around(static_cast<VertexId>(i))) {
            sites.push_back(edge.cell().site());
        }
    }

    ASSERT_EQ(diagram.vertices().size(), 1u);
    std::ranges::rotate(sites, std::ranges::find(sites, Site{SiteType::InputPoint, 0}));
    EXPECT_EQ(sites, (std::vector<Site>{{SiteType::InputPoint, 0},
                                        {SiteType::InputPoint, 1},
                                        {SiteType::InputPoint, 2},
                                        {SiteType::InputPoint, 3}}));
}

TEST(Diagram, IdsAreIndicesIntoYourOwnArray)
{
    const Diagram    diagram = build(l_shape);
    std::vector<int> visits(diagram.cells().size());
    for (const Diagram::Edge edge : diagram.edges()) {
        ++visits[voronoi2d::index(edge.cell().id())];
    }

    for (const Diagram::Cell cell : diagram.cells()) {
        EXPECT_EQ(visits[voronoi2d::index(cell.id())], std::ranges::distance(cell.edges()));
    }
}

TEST(Diagram, AlgorithmsReturnIteratorsIntoTheEdgesOfACell)
{
    const Diagram       diagram     = build(l_shape);
    const Diagram::Cell cell        = diagram.cells()[0];
    const auto          is_infinite = [](const Diagram::Edge &edge) { return !edge.end_id().has_value(); };
    const auto          found       = std::ranges::find_if(cell.edges(), is_infinite);
    ASSERT_NE(found, cell.edges().end());
    EXPECT_FALSE((*found).end().has_value());
}

TEST(Diagram, CopyDoesNotDependOnTheOriginal)
{
    Diagram       original = build(l_shape);
    const Diagram copy     = original;
    EXPECT_EQ(copy, original);
    original = Diagram();
    EXPECT_EQ(copy, build(l_shape));
    EXPECT_NE(copy, original);
}

// The ranges of all cells and half-edges are temporary objects, their iterators have to work without them.
TEST(Diagram, IteratorsOutliveTheirRange)
{
    static_assert(std::ranges::random_access_range<Diagram::Cells> && std::ranges::borrowed_range<Diagram::Cells>);
    static_assert(std::ranges::random_access_range<Diagram::Edges> && std::ranges::borrowed_range<Diagram::Edges>);

    const Diagram diagram = build(std::vector<Point>{{0, 0}, {4, 0}, {0, 4}});
    const auto    first   = diagram.cells().begin();
    EXPECT_EQ((*first).site().input_index, 0u);
    EXPECT_EQ(first[2].id(), static_cast<voronoi2d::CellId>(2));
    const auto found = std::ranges::find_if(diagram.edges(), [](const Diagram::Edge &edge) { return !edge.start(); });
    ASSERT_NE(found, diagram.edges().end());
    EXPECT_FALSE((*found).start());

    EXPECT_EQ(diagram.cells().size(), 3u);
    EXPECT_EQ(diagram.edges().size(), 6u);
    EXPECT_EQ(diagram.cells().back(), diagram.cells()[2]);
    EXPECT_EQ(std::ranges::distance(diagram.edges() | std::views::reverse), 6);
    const Diagram empty;
    EXPECT_TRUE(empty.cells().empty());
}

TEST(Diagram, ConvertsYourOwnTypes)
{
    struct Place
    {
        short x;
        short y;
    };

    struct Line
    {
        int from_x;
        int from_y;
        int to_x;
        int to_y;
    };

    const auto to_point   = [](const Place &place) { return Point{place.x, place.y}; };
    const auto to_segment = [](const Line &line) {
        return Segment{{line.from_x, line.from_y}, {line.to_x, line.to_y}};
    };

    const std::list<Place>     places   = {{0, 5}, {3, 9}};
    const std::vector<Line>    lines    = {{-5, 0, 5, 0}, {5, 0, 9, 4}};
    const std::vector<Point>   points   = {{0, 5}, {3, 9}};
    const std::vector<Segment> segments = {{{-5, 0}, {5, 0}}, {{5, 0}, {9, 4}}};
    EXPECT_EQ(build(places, to_point), build(points));

    struct Owner
    {
        Point point;
    };

    // The elements may be made during the conversion, and a pointer to a member is a function too.
    const auto make_place = [](const Point &point) {
        return Place{static_cast<short>(point.x), static_cast<short>(point.y)};
    };

    const auto take_place = [](Place &&place) { return Point{place.x, place.y}; };
    EXPECT_EQ(build(points | std::views::transform(make_place), take_place), build(points));
    EXPECT_EQ(build(std::vector<Owner>{{{0, 5}}, {{3, 9}}}, &Owner::point), build(points));
    EXPECT_EQ(build(lines, to_segment), build(segments));
    EXPECT_EQ(build(places, to_point, lines, to_segment), build(points, segments));
    EXPECT_EQ(build(lines | std::views::transform(to_segment), std::identity()), build(segments));
}

TEST(Diagram, ConvertsPointsBeforeSegments)
{
    std::string calls;
    const auto  to_point = [&](int x) {
        calls += 'p';
        return Point{x, 0};
    };

    const auto to_segment = [&](int x) {
        calls += 's';
        return Segment{{x, 1}, {x, 2}};
    };

    const std::vector<int> places    = {1, 2};
    const Diagram          converted = build(places, to_point, places, to_segment);
    EXPECT_EQ(converted.cells().size(), 8u);
    EXPECT_FALSE(voronoi2d::find_conflict(places, to_point, places, to_segment));
    EXPECT_EQ(calls, "ppssppss");
}

TEST(Diagram, SegmentOfZeroLengthActsAsAPoint)
{
    const std::vector<Segment> segments = {{{0, 0}, {0, 0}}, {{5, -5}, {5, 5}}};
    const Diagram              diagram  = build(segments);
    const Diagram              expected = build(std::vector<Point>{{0, 0}}, std::vector<Segment>{{{5, -5}, {5, 5}}});
    EXPECT_TRUE(std::ranges::equal(diagram.vertices(), expected.vertices()));
    EXPECT_EQ(diagram.edges().size(), expected.edges().size());
    EXPECT_EQ(diagram.cells().size(), 4u);
    EXPECT_TRUE(find_cell(diagram, {SiteType::SegmentStart, 0}).has_value());
}

TEST(Diagram, CornerWithoutReflexAngleHasNoEdges)
{
    // Four walls meet and all the angles between them are 90 degrees.
    const std::vector<Segment> walls   = {{{0, 0}, {10, 0}}, {{0, 0}, {-10, 0}}, {{0, 0}, {0, 10}}, {{0, 0}, {0, -10}}};
    const Diagram              diagram = build(walls);
    const std::optional<Diagram::Cell> corner = find_cell(diagram, {SiteType::SegmentStart, 0});
    ASSERT_TRUE(corner.has_value());
    EXPECT_TRUE(corner->edges().empty());
}

// The corner is one vertex, and its edges come from as many events as there are segments.
TEST(Diagram, CornerOfManySegmentsIsOneVertex)
{
    constexpr int        size = 1000;
    std::vector<Segment> segments;
    for (int i = -size; i < size; ++i) {
        segments.push_back({{0, 0}, {size, i}});
        segments.push_back({{-size, -i}, {0, 0}});
        segments.push_back({{0, 0}, {-i, size}});
        segments.push_back({{i, -size}, {0, 0}});
    }

    const Diagram diagram       = build(segments);
    std::size_t   corners       = 0;
    std::size_t   starting_here = 0;
    for (const Vertex &vertex : diagram.vertices()) {
        corners += vertex == Vertex{0, 0} ? 1 : 0;
    }

    for (const Diagram::Edge edge : diagram.edges()) {
        starting_here += edge.start() && *edge.start() == Vertex{0, 0} ? 1 : 0;
    }

    EXPECT_EQ(corners, 1u);
    EXPECT_EQ(starting_here, segments.size());
}

// The sweepline needs the points inserted before the segments.
TEST(Diagram, SharedPlaceBelongsToThePointAndThenToTheFirstSegment)
{
    std::vector<Segment> zigzag;
    std::vector<Point>   points;
    for (int i = 0; i < 100; ++i) {
        zigzag.push_back({{10 * i, 7 * (i % 2)}, {10 * (i + 1), 7 * ((i + 1) % 2)}});
        if (i % 3 == 0) {
            points.push_back(zigzag.back().start);
            points.push_back(zigzag.back().start);
        }
    }

    const Diagram diagram = build(points, zigzag);
    for (std::uint32_t i = 0; i < 100; ++i) {
        const Site expected = i % 3 == 0 ? Site{SiteType::InputPoint, i / 3 * 2} : Site{SiteType::SegmentEnd, i - 1};
        EXPECT_TRUE(find_cell(diagram, expected).has_value()) << "corner " << i;
    }

    EXPECT_EQ(diagram.cells().size(), 201u);
}

TEST(Diagram, StraightCornerHasAVertex)
{
    const std::vector<Segment> square = {
        {{0, 0}, {10, 0}}, {{10, 0}, {20, 0}}, {{20, 0}, {20, 20}}, {{20, 20}, {0, 20}}, {{0, 20}, {0, 0}}};
    expect_straight_corner(build(square), {10, 0}, {SiteType::SegmentEnd, 0});
}

TEST(Diagram, StraightCornerOfTwoSegmentsAloneHasAVertex)
{
    const std::vector<Segment> segments = {{{0, 0}, {10, 0}}, {{10, 0}, {25, 0}}};
    const Diagram              diagram  = build(segments);
    ASSERT_EQ(diagram.vertices().size(), 1u);
    expect_straight_corner(diagram, {10, 0}, {SiteType::SegmentEnd, 0});
}

TEST(Diagram, StraightCornerOwnedByAPointHasAVertex)
{
    const std::vector<Segment> segments = {{{0, 0}, {10, 0}}, {{10, 0}, {25, 0}}};
    expect_straight_corner(build(std::vector<Point>{{10, 0}}, segments), {10, 0}, {SiteType::InputPoint, 0});
}

TEST(Diagram, StraightCornerOwnedByASegmentOfZeroLengthHasAVertex)
{
    const std::vector<Segment> segments = {{{0, 0}, {10, 0}}, {{10, 0}, {25, 0}}, {{10, 0}, {10, 0}}};
    expect_straight_corner(build(segments), {10, 0}, {SiteType::SegmentEnd, 0});
}

TEST(Diagram, StraightCornerUsesTheOrderOfTheInputWhenTheDirectionsDiffer)
{
    // Both segments start in the corner, or both of them end there.
    const std::vector<Segment> away   = {{{10, 0}, {0, 0}}, {{10, 0}, {25, 0}}};
    const std::vector<Segment> toward = {{{0, 0}, {10, 0}}, {{25, 0}, {10, 0}}};
    expect_straight_corner(build(away), {10, 0}, {SiteType::SegmentStart, 0});
    expect_straight_corner(build(toward), {10, 0}, {SiteType::SegmentEnd, 0});
}

TEST(Diagram, StraightCornerWithAThirdSegmentHasOnlyOneVertex)
{
    const std::vector<Segment> segments = {{{0, 0}, {10, 0}}, {{10, 0}, {25, 0}}, {{10, 0}, {10, 8}}};
    const Diagram              diagram  = build(segments);
    EXPECT_EQ(std::ranges::count(diagram.vertices(), Vertex{10, 0}), 1);
}

TEST(Diagram, EveryStraightCornerOfALongLineHasAVertex)
{
    std::vector<Segment> line;
    for (int i = 0; i < 50; ++i) {
        line.push_back({{3 * i, 2 * i}, {3 * (i + 1), 2 * (i + 1)}});
    }

    const Diagram diagram = build(line);
    EXPECT_EQ(diagram.vertices().size(), 49u);
    for (int i = 1; i < 50; ++i) {
        EXPECT_EQ(std::ranges::count(diagram.vertices(), Vertex{3. * i, 2. * i}), 1) << "corner " << i;
    }
}

TEST(Diagram, StraightCornerWorksInTheWholeRange)
{
    constexpr std::int32_t     highest          = std::numeric_limits<std::int32_t>::max();
    constexpr std::int32_t     lowest           = -highest;
    const std::vector<Segment> straight         = {{{lowest, lowest}, {0, 0}}, {{0, 0}, {highest, highest}}};
    const Diagram              straight_diagram = build(straight);
    EXPECT_EQ(straight_diagram.vertices().size(), 1u);
    EXPECT_EQ(straight_diagram.vertices()[0], (Vertex{0, 0}));
    // This corner bends by about 0.00000001 degrees, so it is not straight.
    const std::vector<Segment> bent         = {{{lowest, lowest}, {0, 0}}, {{0, 0}, {highest, highest - 1}}};
    const Diagram              bent_diagram = build(bent);
    EXPECT_GT(bent_diagram.vertices().size(), 1u);
}
