// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

/**
 * @file
 * @brief Draws the Voronoi diagram of a few points and segments into an SVG file.
 *
 * The picture in the README comes from here.
 *
 * Usage is `draw_svg [diagram.svg]`.
 */

#include <voronoi2d/voronoi2d.hpp>

#include <fstream>
#include <iostream>
#include <vector>

using voronoi2d::Diagram;
using voronoi2d::EdgeType;
using voronoi2d::Point;
using voronoi2d::Segment;
using voronoi2d::SiteType;
using voronoi2d::Vertex;

namespace {

struct Input
{
    std::vector<Point>   points;
    std::vector<Segment> segments;

    /**
     * @brief Returns the place of a cell that does not belong to the inside of a segment.
     */
    Point place_of(const Diagram::Cell &cell) const
    {
        const voronoi2d::Site site = cell.site();
        switch (site.type) {
        case SiteType::SegmentStart:
            return segments[site.input_index].start;
        case SiteType::SegmentEnd:
            return segments[site.input_index].end;
        default:
            return points[site.input_index];
        }
    }
};

/**
 * @brief Returns the control point of the Bezier curve that is exactly the edge.
 *
 * An edge between a point and a segment is a part of a parabola, and every part of a parabola is a quadratic Bezier
 * curve. Its control point is where the tangents in both ends meet.
 *
 * This is good enough for a picture, not for every input. When the point is very close to a long segment, the parabola
 * is so sharp that its control point is far away and the rounding changes the shape.
 */
Vertex control_point(const Diagram::Edge &edge, const Input &input)
{
    const bool          is_segment_here = edge.cell().site().type == SiteType::Segment;
    const Diagram::Cell segment_cell    = is_segment_here ? edge.cell() : edge.twin().cell();
    const Diagram::Cell point_cell      = is_segment_here ? edge.twin().cell() : edge.cell();
    const Segment       segment         = input.segments[segment_cell.site().input_index];
    const Point         focus           = input.place_of(point_cell);

    // The segment is the x axis and the point lies above its origin.
    const double length_x = static_cast<double>(segment.end.x) - segment.start.x;
    const double length_y = static_cast<double>(segment.end.y) - segment.start.y;
    const double squared  = length_x * length_x + length_y * length_y;
    const double to_x     = static_cast<double>(focus.x) - segment.start.x;
    const double to_y     = static_cast<double>(focus.y) - segment.start.y;
    // Both are multiplied by the length of the segment.
    const double height = length_x * to_y - length_y * to_x;
    const auto   along  = [&](const Vertex &place) {
        return (place.x - focus.x) * length_x + (place.y - focus.y) * length_y;
    };

    const double start = along(*edge.start());
    const double end   = along(*edge.end());
    const double x     = (start + end) / 2.;
    const double y     = (start * end / height + height) / 2. - height;
    return {focus.x + (x * length_x - y * length_y) / squared, focus.y + (x * length_y + y * length_x) / squared};
}

/**
 * @brief Writes the way from the start of the edge to its end.
 */
void draw_edge(std::ostream &svg, const Diagram::Edge &edge, const Input &input)
{
    const Vertex end = *edge.end();
    if (edge.type() == EdgeType::Parabola) {
        const Vertex control = control_point(edge, input);
        svg << 'Q' << control.x << ' ' << control.y << ' ' << end.x << ' ' << end.y;
    } else {
        svg << 'L' << end.x << ' ' << end.y;
    }
}

/**
 * @brief Tells whether the cell does not go to infinity.
 */
bool is_finite(const Diagram::Cell &cell)
{
    for (const Diagram::Edge edge : cell.edges()) {
        if (!edge.is_finite()) {
            return false;
        }
    }

    return !cell.edges().empty();
}

void draw(std::ostream &svg, const Diagram &diagram, const Input &input)
{
    svg << "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 1200 520\" stroke-linecap=\"round\">\n"
        << "<rect width=\"1200\" height=\"520\" rx=\"16\" fill=\"#fbfaf7\"/>\n";

    // Cells.
    const char *const point_colors[]   = {"#dbe9f6", "#e4eefb", "#d3e3f1"};
    const char *const segment_colors[] = {"#fdebd3", "#fbe3c6", "#fff1de"};
    for (const Diagram::Cell cell : diagram.cells()) {
        if (!is_finite(cell)) {
            continue;
        }

        const voronoi2d::Site site   = cell.site();
        const auto           &colors = site.type == SiteType::Segment ? segment_colors : point_colors;
        const char *const     color  = colors[site.input_index % 3];
        const Vertex          start  = *(*cell.edges().begin()).start();
        svg << "<path fill=\"" << color << "\" d=\"M" << start.x << ' ' << start.y;
        for (const Diagram::Edge edge : cell.edges()) {
            draw_edge(svg, edge, input);
        }

        svg << "Z\"/>\n";
    }

    // Edges. The other half of every edge is its twin, so only one of them is drawn.
    for (const Diagram::Edge edge : diagram.edges()) {
        if (edge.id() > edge.twin().id() || !edge.is_finite()) {
            continue;
        }

        const bool is_separator = edge.type() == EdgeType::Separator;
        svg << "<path fill=\"none\" stroke=\"" << (is_separator ? "#c9b79c" : "#2f6f9f") << "\" stroke-width=\""
            << (is_separator ? 1. : 2.2) << "\" d=\"M" << edge.start()->x << ' ' << edge.start()->y;
        draw_edge(svg, edge, input);
        svg << "\"/>\n";
    }

    // Input.
    for (const Segment &segment : input.segments) {
        svg << "<path stroke=\"#20242a\" stroke-width=\"5\" d=\"M" << segment.start.x << ' ' << segment.start.y << 'L'
            << segment.end.x << ' ' << segment.end.y << "\"/>\n";
    }

    for (const Point &point : input.points) {
        svg << "<circle cx=\"" << point.x << "\" cy=\"" << point.y << "\" r=\"5.5\" fill=\"#d1495b\"/>\n";
    }

    svg << "</svg>\n";
}

/**
 * @brief Adds a closed line through all the places.
 */
void add_polygon(Input &input, const std::vector<Point> &places)
{
    for (std::size_t i = 0; i < places.size(); ++i) {
        input.segments.push_back({places[i], places[(i + 1) % places.size()]});
    }
}

} // namespace

int main(int count, char **arguments)
{
    Input input;
    // A frame far around the picture, so that no edge in it goes to infinity.
    add_polygon(input, {{-400, -400}, {1600, -400}, {1600, 920}, {-400, 920}});
    // The letters V2D.
    add_polygon(input, {{110, 110}, {180, 110}, {250, 330}, {320, 110}, {390, 110}, {285, 420}, {215, 420}});
    add_polygon(input, {{470, 180},
                        {530, 110},
                        {650, 110},
                        {710, 180},
                        {710, 235},
                        {560, 360},
                        {710, 360},
                        {710, 420},
                        {470, 420},
                        {470, 350},
                        {635, 215},
                        {635, 185},
                        {620, 170},
                        {560, 170},
                        {540, 195},
                        {470, 215}});
    add_polygon(input, {{800, 110}, {960, 110}, {1060, 200}, {1060, 330}, {960, 420}, {800, 420}});
    add_polygon(input, {{870, 175}, {935, 175}, {990, 225}, {990, 305}, {935, 355}, {870, 355}});
    input.points = {{45, 60},    {60, 250},   {130, 340}, {70, 460},  {250, 70},  {250, 200}, {390, 330}, {430, 60},
                    {350, 470},  {600, 265},  {590, 50},  {755, 90},  {760, 300}, {740, 475}, {930, 265}, {1130, 90},
                    {1120, 270}, {1140, 450}, {1000, 60}, {900, 470}, {560, 470}, {425, 440}};

    const Diagram     diagram = voronoi2d::build(input.points, input.segments);
    const char *const path    = count > 1 ? arguments[1] : "diagram.svg";
    std::ofstream     file(path);
    file.precision(7);
    draw(file, diagram, input);
    file.close();
    if (!file) {
        std::cerr << "The file " << path << " can't be written.\n";
        return 1;
    }

    std::cout << path << ": " << diagram.cells().size() << " cells, " << diagram.edges().size() / 2 << " edges\n";
    return 0;
}
