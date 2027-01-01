// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#include "voronoi2d/build.hpp"

#include "diagram_builder.hpp"
#include "voronoi2d/diagram.hpp"
#include "voronoi2d/geometry.hpp"

#include <span>

namespace voronoi2d {

Diagram build(std::span<const Point> points, std::span<const Segment> segments)
{
    return detail::DiagramBuilder(points, segments).build();
}

} // namespace voronoi2d
