// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file
 * @brief Diagrams of small inputs with a known size.
 */

#include "small_inputs.hpp"
#include "voronoi2d/voronoi2d.hpp"

#include <gtest/gtest.h>

#include <vector>

using voronoi2d::build;
using voronoi2d::Diagram;
using voronoi2d::Point;
using voronoi2d::Vertex;

TEST(SmallInputs, HaveTheRightSize)
{
    for (const voronoi2d_test::SmallInput &small : voronoi2d_test::small_inputs()) {
        EXPECT_EQ(voronoi2d_test::size_of(build(small.points, small.segments)), small.size);
    }
}

TEST(SmallInputs, CoordinatesAreExact)
{
    const auto only_vertex = [](const std::vector<Point> &points) {
        const Diagram diagram = build(points);
        return diagram.vertices().front();
    };

    EXPECT_EQ(only_vertex({{0, 0}, {0, 4}, {2, 1}}), (Vertex{0.25, 2.}));
    EXPECT_EQ(only_vertex({{0, 1}, {2, 0}, {2, 4}}), (Vertex{1.75, 2.}));
    EXPECT_EQ(only_vertex({{0, 0}, {0, 1}, {1, 0}, {1, 1}}), (Vertex{0.5, 0.5}));
}
