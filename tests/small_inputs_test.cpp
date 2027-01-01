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

#include <gtest/gtest.h>

#include <utility>
#include <vector>

using voronoi2d_test::build;
using voronoi2d_test::Diagram;
using voronoi2d_test::Point;

TEST(SmallInputs, HaveTheRightSize)
{
    for (const voronoi2d_test::SmallInput &small : voronoi2d_test::small_inputs()) {
        Diagram diagram;
        build(small.points, small.segments, diagram);
        EXPECT_EQ(voronoi2d_test::size_of(diagram), small.size);
    }
}

TEST(SmallInputs, CoordinatesAreExact)
{
    const auto only_vertex = [](const std::vector<Point> &points) {
        Diagram diagram;
        build(points, {}, diagram);
        return std::pair(diagram.vertices().front().x(), diagram.vertices().front().y());
    };

    EXPECT_EQ(only_vertex({{0, 0}, {0, 4}, {2, 1}}), (std::pair{0.25, 2.}));
    EXPECT_EQ(only_vertex({{0, 1}, {2, 0}, {2, 4}}), (std::pair{1.75, 2.}));
    EXPECT_EQ(only_vertex({{0, 0}, {0, 1}, {1, 0}, {1, 1}}), (std::pair{0.5, 0.5}));
}
