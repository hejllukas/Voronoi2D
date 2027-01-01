// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

/**
 * @file
 * @brief Builds the diagram of a triangle with a point inside and prints its edges.
 */

#include <voronoi2d/voronoi2d.hpp>

#include <iostream>
#include <vector>

int main()
{
    const std::vector<voronoi2d::Point>   points   = {{40, 30}};
    const std::vector<voronoi2d::Segment> segments = {{{0, 0}, {100, 0}}, {{100, 0}, {40, 90}}, {{40, 90}, {0, 0}}};

    const voronoi2d::Diagram diagram = voronoi2d::build(points, segments);

    for (const voronoi2d::Diagram::Cell cell : diagram.cells()) {
        for (const voronoi2d::Diagram::Edge edge : cell.edges()) {
            if (edge.is_finite() && edge.type() != voronoi2d::EdgeType::Separator) {
                std::cout << edge.start()->x << ' ' << edge.start()->y << " -> " << edge.end()->x << ' '
                          << edge.end()->y << '\n';
            }
        }
    }
}
