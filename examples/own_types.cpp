// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

/**
 * @file
 * @brief Uses types of your own, attaches data to cells and handles a wrong input.
 */

#include <voronoi2d/voronoi2d.hpp>

#include <iostream>
#include <string>
#include <vector>

/**
 * @brief A type that the library knows nothing about.
 */
struct Wall
{
    std::string name;
    int         from_x, from_y;
    int         to_x, to_y;
};

int main()
{
    const std::vector<Wall> walls = {{"south", 0, 0, 100, 0}, {"east", 100, 0, 100, 80}, {"north", 100, 80, 0, 80}};

    const auto to_segment = [](const Wall &wall) {
        return voronoi2d::Segment{{wall.from_x, wall.from_y}, {wall.to_x, wall.to_y}};
    };

    try {
        const voronoi2d::Diagram diagram = voronoi2d::build(walls, to_segment);

        // The numbers of cells are indices, so data for them can be in an ordinary vector.
        std::vector<std::string> names(diagram.cells().size());
        for (const voronoi2d::Diagram::Cell cell : diagram.cells()) {
            names[voronoi2d::index(cell.id())] = walls[cell.site().input_index].name;
        }

        for (const voronoi2d::Diagram::Edge edge : diagram.edges()) {
            // Every edge has two halves, one of them is enough here.
            if (edge.type() == voronoi2d::EdgeType::Line && edge.id() < edge.twin().id()) {
                std::cout << names[voronoi2d::index(edge.cell().id())] << " is next to "
                          << names[voronoi2d::index(edge.twin().cell().id())] << '\n';
            }
        }
    } catch (const voronoi2d::InvalidInput &error) {
        std::cerr << walls[error.conflict().first.input_index].name << " and "
                  << walls[error.conflict().second.input_index].name << " cross or overlap.\n";
        return 1;
    }
}
