// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file
 * @brief Small inputs and the sizes of their diagrams.
 */

#include "sweep/sweep_diagram.hpp"
#include "sweep/sweepline.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace voronoi2d_test {

using Diagram = voronoi2d::detail::voronoi_diagram<double>;

struct Point
{
    std::int32_t x;
    std::int32_t y;
};

struct Segment
{
    Point start;
    Point end;
};

inline void build(const std::vector<Point> &points, const std::vector<Segment> &segments, Diagram &diagram)
{
    voronoi2d::detail::default_voronoi_builder builder;
    for (const Point &point : points) {
        builder.insert_point(point.x, point.y);
    }

    for (const Segment &segment : segments) {
        builder.insert_segment(segment.start.x, segment.start.y, segment.end.x, segment.end.y);
    }

    builder.construct(&diagram);
}

/**
 * @brief Numbers of the parts of a diagram. The half-edges are counted.
 */
struct Size
{
    std::size_t cells;
    std::size_t vertices;
    std::size_t edges;

    bool operator==(const Size &) const = default;
};

inline Size size_of(const Diagram &diagram)
{
    return {diagram.cells().size(), diagram.vertices().size(), diagram.edges().size()};
}

struct SmallInput
{
    std::vector<Point>   points;
    std::vector<Segment> segments;
    Size                 size;
};

inline std::vector<SmallInput> small_inputs()
{
    return {{{{0, 0}, {0, 1}}, {}, {2, 0, 2}},
            {{{0, 0}, {1, 1}, {2, 2}}, {}, {3, 0, 4}},
            {{{0, 0}, {0, 4}, {2, 1}}, {}, {3, 1, 6}},
            {{{0, 1}, {2, 0}, {2, 4}}, {}, {3, 1, 6}},
            {{{0, 0}, {0, 1}, {1, 0}, {1, 1}}, {}, {4, 1, 8}},
            {{}, {{{0, 0}, {1, 1}}}, {3, 0, 4}},
            {{{3, 1}, {1, 3}}, {{{0, 0}, {4, 4}}}, {5, 4, 16}},
            {{{3, 3}, {1, 1}}, {{{4, 0}, {0, 4}}}, {5, 4, 16}},
            {{{3, 2}, {2, 3}}, {{{4, 0}, {0, 4}}}, {5, 3, 14}},
            {{{-2, -2}, {-2, 4}, {-2, 10}}, {{{0, 0}, {0, 8}}}, {6, 4, 18}},
            {{{-1, 1}}, {{{1, 0}, {1, 2}}}, {4, 2, 10}},
            {{}, {{{0, 0}, {4, 0}}, {{4, 0}, {0, 4}}, {{0, 4}, {4, 4}}}, {7, 6, 24}},
            {{}, {{{0, 0}, {4, 0}}, {{4, 0}, {4, 4}}, {{4, 4}, {0, 4}}, {{0, 4}, {0, 0}}}, {8, 5, 24}}};
}

} // namespace voronoi2d_test
