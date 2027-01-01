// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

/**
 * @file
 * @brief Compares the speed of Voronoi2D, Boost.Polygon and CGAL.
 *
 * The kinds of random points and segments are the ones that the benchmark of Boost.Polygon used.
 *
 * Usage is `benchmark [LARGEST_SIZE [SECONDS]]`. The defaults are 100000 and 1, and each measurement takes about that
 * many seconds. The largest size is 1000000, outlines of more segments would not fit into 32-bit coordinates.
 *
 * Only the calculation is measured. Every library gets the input in its own types before the clock starts. The numbers
 * are medians.
 */

#include <voronoi2d/voronoi2d.hpp>

#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Segment_Delaunay_graph_2.h>
#include <CGAL/Segment_Delaunay_graph_filtered_traits_2.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/version.h>
#include <algorithm>
#include <boost/polygon/segment_data.hpp>
#include <boost/polygon/voronoi.hpp>
#include <boost/version.hpp>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <numbers>
#include <optional>
#include <random>
#include <utility>
#include <vector>

using voronoi2d::Point;
using voronoi2d::Segment;

namespace {

std::mt19937 generator(27);

/**
 * @brief Points anywhere in the range of int32.
 */
std::vector<Point> random_points(std::size_t count)
{
    std::vector<Point> points(count);
    for (Point &point : points) {
        point.x = static_cast<std::int32_t>(generator());
        point.y = static_cast<std::int32_t>(generator());
    }

    return points;
}

/**
 * @brief Short segments anywhere in the range of int32. Those that would cross are left out.
 */
std::vector<Segment> random_segments(std::size_t count)
{
    std::vector<Segment> segments(count);
    for (Segment &segment : segments) {
        const auto random_place = [] { return static_cast<std::int32_t>(generator() % 4294960000u - 2147480000u); };
        segment.start           = {random_place(), random_place()};
        segment.end.x           = segment.start.x + static_cast<std::int32_t>(generator() % 1024) + 1;
        segment.end.y           = segment.start.y + static_cast<std::int32_t>(generator() % 1024) + 1;
    }

    while (const std::optional<voronoi2d::Conflict> conflict = voronoi2d::find_conflict(segments)) {
        segments.erase(segments.begin() + conflict->second.input_index);
    }

    return segments;
}

/**
 * @brief Closed wavy lines of 200 segments next to each other, similar to outlines of real shapes.
 */
std::vector<Segment> outlines(std::size_t count)
{
    constexpr int        sides  = 200;
    const int            shapes = std::max(1, static_cast<int>(count / sides));
    const int            row    = static_cast<int>(std::ceil(std::sqrt(shapes)));
    std::vector<Segment> segments;
    for (int shape = 0; shape < shapes; ++shape) {
        const double phase = generator() * 1e-9;
        const auto   place = [&](int side) {
            const double angle  = 2. * std::numbers::pi * (side % sides) / sides;
            const double radius = 4e6 + 9e5 * std::sin(5. * angle + phase) + 2e5 * std::sin(23. * angle);
            return Point{static_cast<std::int32_t>((shape % row) * 11000000. + radius * std::cos(angle)),
                         static_cast<std::int32_t>((shape / row) * 11000000. + radius * std::sin(angle))};
        };

        for (int side = 0; side < sides; ++side) {
            segments.push_back({place(side), place(side + 1)});
        }
    }

    return segments;
}

double seconds_per_case = 1.;

/**
 * @brief Returns the median time of the function in milliseconds.
 */
template<typename Function>
double measure(const Function &function)
{
    using Clock = std::chrono::steady_clock;
    std::vector<double>     times;
    const Clock::time_point begin = Clock::now();
    do {
        const Clock::time_point start = Clock::now();
        function();
        times.push_back(std::chrono::duration<double, std::milli>(Clock::now() - start).count());
    } while (times.size() < 3 || std::chrono::duration<double>(Clock::now() - begin).count() < seconds_per_case);

    std::ranges::nth_element(times, times.begin() + static_cast<std::ptrdiff_t>(times.size() / 2));
    return times[times.size() / 2];
}

/// The compiler must not leave out a calculation whose result nobody reads.
volatile std::size_t result_size = 0;

void print(const char *input, std::size_t size, double ours, double boost, double cgal)
{
    std::printf("| %-16s | %8zu | %9.3f ms | %10.3f ms | %9.3f ms |\n", input, size, ours, boost, cgal);
    std::fflush(stdout);
}

void compare_points(const std::vector<Point> &points)
{
    const double ours = measure([&] {
        const voronoi2d::Diagram diagram = voronoi2d::build(points);
        result_size                      = diagram.vertices().size();
    });

    std::vector<boost::polygon::point_data<int>> boost_points;
    for (const Point &point : points) {
        boost_points.emplace_back(point.x, point.y);
    }

    const double boost = measure([&] {
        boost::polygon::voronoi_diagram<double> diagram;
        boost::polygon::construct_voronoi(boost_points.begin(), boost_points.end(), &diagram);
        result_size = diagram.num_vertices();
    });

    using Triangulation = CGAL::Delaunay_triangulation_2<CGAL::Exact_predicates_inexact_constructions_kernel>;
    std::vector<Triangulation::Point> cgal_points;
    for (const Point &point : points) {
        cgal_points.emplace_back(point.x, point.y);
    }

    const double cgal = measure([&] {
        const Triangulation triangulation(cgal_points.begin(), cgal_points.end());
        result_size = triangulation.number_of_faces();
    });
    print("random points", points.size(), ours, boost, cgal);
}

void compare_segments(const char *input, const std::vector<Segment> &segments)
{
    const double ours = measure([&] {
        const voronoi2d::Diagram diagram = voronoi2d::build(segments);
        result_size                      = diagram.vertices().size();
    });

    std::vector<boost::polygon::segment_data<int>> boost_segments;
    for (const Segment &segment : segments) {
        boost_segments.emplace_back(boost::polygon::point_data<int>(segment.start.x, segment.start.y),
                                    boost::polygon::point_data<int>(segment.end.x, segment.end.y));
    }

    const double boost = measure([&] {
        boost::polygon::voronoi_diagram<double> diagram;
        boost::polygon::construct_voronoi(boost_segments.begin(), boost_segments.end(), &diagram);
        result_size = diagram.num_vertices();
    });

    using Traits = CGAL::Segment_Delaunay_graph_filtered_traits_without_intersections_2<CGAL::Simple_cartesian<double>>;
    using Graph  = CGAL::Segment_Delaunay_graph_2<Traits>;
    std::vector<Graph::Point_2>                      cgal_points;
    std::vector<std::pair<std::size_t, std::size_t>> cgal_segments;
    for (const Segment &segment : segments) {
        cgal_segments.emplace_back(cgal_points.size(), cgal_points.size() + 1);
        cgal_points.emplace_back(segment.start.x, segment.start.y);
        cgal_points.emplace_back(segment.end.x, segment.end.y);
    }

    const double cgal = measure([&] {
        Graph graph;
        graph.insert_segments(cgal_points.begin(), cgal_points.end(), cgal_segments.begin(), cgal_segments.end());
        result_size = graph.number_of_faces();
    });
    print(input, segments.size(), ours, boost, cgal);
}

/**
 * @brief Returns NaN when the text is anything else than a number.
 */
double to_number(const char *text)
{
    char        *end   = nullptr;
    const double value = std::strtod(text, &end);
    return end != text && *end == '\0' ? value : std::numeric_limits<double>::quiet_NaN();
}

} // namespace

int main(int count, char **arguments)
{
    const double largest_argument = count > 1 ? to_number(arguments[1]) : 100000.;
    seconds_per_case              = count > 2 ? to_number(arguments[2]) : 1.;
    if (!(largest_argument >= 100. && largest_argument <= 1000000. && seconds_per_case > 0. &&
          seconds_per_case <= 3600.)) {
        std::fprintf(stderr, "Usage: benchmark [LARGEST_SIZE from 100 to 1000000 [SECONDS up to 3600]]\n");
        return 1;
    }

    const std::size_t largest = static_cast<std::size_t>(largest_argument);
    std::printf("Boost %d.%d, CGAL %s, medians\n\n", BOOST_VERSION / 100000, BOOST_VERSION / 100 % 1000,
                CGAL_VERSION_STR);
    std::printf("| Input            |     Size |    Voronoi2D | Boost.Polygon |         CGAL |\n"
                "|------------------|---------:|-------------:|--------------:|-------------:|\n");
    for (std::size_t size = 100; size <= largest; size *= 10) {
        compare_points(random_points(size));
    }

    for (std::size_t size = 100; size <= largest; size *= 10) {
        compare_segments("random segments", random_segments(size));
    }

    for (std::size_t size = 1000; size <= largest; size *= 10) {
        compare_segments("outlines", outlines(size));
    }
}
