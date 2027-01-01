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

#include "voronoi2d/voronoi2d.hpp"

#include <cstddef>
#include <vector>

namespace voronoi2d_test {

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

inline Size size_of(const voronoi2d::Diagram &diagram)
{
    return {diagram.cells().size(), diagram.vertices().size(), diagram.edges().size()};
}

struct SmallInput
{
    std::vector<voronoi2d::Point>   points;
    std::vector<voronoi2d::Segment> segments;
    Size                            size;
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
            {{}, {{{0, 0}, {4, 0}}, {{4, 0}, {4, 4}}, {{4, 4}, {0, 4}}, {{0, 4}, {0, 0}}}, {8, 5, 24}},
            // The straight corner in (2, 0) adds one vertex and one edge.
            {{}, {{{0, 0}, {2, 0}}, {{2, 0}, {4, 0}}}, {5, 1, 10}},
            // The arcs next to the corner touch so smoothly that double can't tell which one is closer.
            {{}, {{{-67108864, -1}, {0, 0}}, {{0, 0}, {0, -67108863}}}, {5, 3, 14}},
            // The second wall starts one unit lower, so a circle ends a little behind its start.
            {{}, {{{20000000, 1}, {20000000, 10000000}}, {{25000000, 0}, {25000000, 10000000}}}, {6, 3, 16}},
            // Two vertices are different, but their coordinates are the same after rounding.
            {{},
             {{{-536870913, 268435455}, {-805306369, 536870913}}, {{-805306368, 536870912}, {-536870912, 805306367}}},
             {6, 6, 22}}};
}

} // namespace voronoi2d_test
