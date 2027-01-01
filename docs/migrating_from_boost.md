# Migrating from Boost.Polygon

Voronoi2D is derived from the Voronoi diagram code of [Boost.Polygon](https://github.com/boostorg/polygon). The diagram
has the same parts, cells, half-edges and vertices, but the interface is new. This guide shows what to write instead.

Before you start:

- Voronoi2D needs C++20 and it is a compiled library, not only headers. The [README](../README.md#installation) shows how
  to add it with CMake.
- **The license is different.** Boost has a permissive one, Voronoi2D has the GNU AGPL, version 3 or later.
- For points without segments Boost.Polygon is faster, see [Speed](../README.md#speed).
- Both libraries can be in one program, so you can move one part at a time.

## An example

This program has walls of its own type and prints all edges except those between a wall and its own endpoint. With
Boost.Polygon:

```cpp
#include <boost/polygon/voronoi.hpp>

template<>
struct boost::polygon::geometry_concept<Wall>
{
    using type = segment_concept;
};

template<>
struct boost::polygon::segment_traits<Wall>
{
    using coordinate_type = int;
    using point_type      = point_data<int>;

    static point_type get(const Wall &wall, direction_1d direction)
    {
        return direction.to_int() ? point_type(wall.to_x, wall.to_y) : point_type(wall.from_x, wall.from_y);
    }
};

boost::polygon::voronoi_diagram<double> diagram;
boost::polygon::construct_voronoi(walls.begin(), walls.end(), &diagram);

for (const auto &cell : diagram.cells()) {
    const auto *edge = cell.incident_edge();
    if (edge == nullptr) {
        continue;
    }

    do {
        if (edge->is_finite() && edge->is_primary()) {
            std::cout << edge->vertex0()->x() << ' ' << edge->vertex0()->y() << " -> " << edge->vertex1()->x() << ' '
                      << edge->vertex1()->y() << '\n';
        }

        edge = edge->next();
    } while (edge != cell.incident_edge());
}
```

With Voronoi2D a function converts the walls, and the edges of a cell are a range:

```cpp
#include <voronoi2d/voronoi2d.hpp>

const auto to_segment = [](const Wall &wall) {
    return voronoi2d::Segment{{wall.from_x, wall.from_y}, {wall.to_x, wall.to_y}};
};

const voronoi2d::Diagram diagram = voronoi2d::build(walls, to_segment);

for (const voronoi2d::Diagram::Cell cell : diagram.cells()) {
    for (const voronoi2d::Diagram::Edge edge : cell.edges()) {
        if (edge.is_finite() && edge.type() != voronoi2d::EdgeType::Separator) {
            std::cout << edge.start()->x << ' ' << edge.start()->y << " -> " << edge.end()->x << ' '
                      << edge.end()->y << '\n';
        }
    }
}
```

## Names

| Boost.Polygon | Voronoi2D |
|---|---|
| `construct_voronoi(first, last, &diagram)` | `diagram = build(points)` or `build(segments)` |
| `construct_voronoi(p_first, p_last, s_first, s_last, &diagram)` | `diagram = build(points, segments)` |
| `geometry_concept`, `point_traits`, `segment_traits` | a function that converts one element |
| `diagram.num_cells()`, `num_edges()`, `num_vertices()` | `diagram.cells().size()` and so on |
| `cell.source_index()` | `cell.site().input_index`, [counted differently](#what-behaves-differently) |
| `cell.source_category()` | `cell.site().type` |
| `SOURCE_CATEGORY_SINGLE_POINT` | `SiteType::InputPoint` |
| `SOURCE_CATEGORY_SEGMENT_START_POINT`, `..._END_POINT` | `SiteType::SegmentStart`, `SiteType::SegmentEnd` |
| `SOURCE_CATEGORY_INITIAL_SEGMENT`, `..._REVERSE_SEGMENT` | `SiteType::Segment` |
| `cell.contains_segment()` | `cell.site().type == SiteType::Segment` |
| `cell.contains_point()` | `cell.site().type != SiteType::Segment` |
| `cell.is_degenerate()` | `cell.edges().empty()` |
| `cell.incident_edge()` and a loop with `next()` | `cell.edges()` |
| `vertex.incident_edge()` and a loop with `rot_next()` | `diagram.edges_around(vertex_id)` |
| `edge.vertex0()`, `edge.vertex1()` | `edge.start()`, `edge.end()`, or `start_id()`, `end_id()` |
| `edge.vertex0() == NULL` | `!edge.start()` |
| `edge.cell()`, `twin()`, `next()`, `prev()`, `is_finite()` | the same |
| `edge.rot_next()` | `edge.next_around_start()` |
| `edge.rot_prev()` | `edge.twin().next()` |
| `edge.is_primary()`, `is_secondary()` | `edge.type() != EdgeType::Separator`, `== EdgeType::Separator` |
| `edge.is_curved()`, `is_linear()` | `edge.type() == EdgeType::Parabola`, `!= EdgeType::Parabola` |
| `color()` of cells, edges and vertices | your own vector with `index(cell.id())` as the index |

## What behaves differently

- **The index of a segment starts from zero.** Boost.Polygon counts the segments after the points, so the first segment
  after two points has the number 2. Here `input_index` is the index into your segments.
- **Invalid input is reported.** When segments cross and it spoils the diagram, `build` throws `InvalidInput`, which
  knows the two parts that are wrong. `find_conflict` checks the input without building anything.
- **Cells and edges are small objects, not references into the diagram.** Copy them freely, but do not use them after the
  diagram is gone. Keep ids when you need to remember something, they are valid in copies of the diagram too.
- **Vertices that are only close to each other stay apart.** Boost.Polygon joins them with a tolerance. Here two
  different vertices may have the same coordinates after rounding, and the edge between them has zero length.
- **A corner on a straight line has a vertex.** When two segments continue each other in one line, Boost.Polygon leaves
  out the vertex in the place where they meet.
- **The owner of a shared place is well defined.** It is the input point with the lowest index, or the segment with the
  lowest index when no input point is there.
- **Coordinates may differ in the last digits.** So do not expect equal numbers when you compare the results.

## What is not here

- **The rest of Boost.Polygon**, for example boolean operations on polygons. Keep using it next to Voronoi2D.
- **Other coordinate types.** The input is `int32` and its whole range may be used. Scale larger or fractional numbers.
  There are no traits for changing the internal types.
- **Adding points and segments one by one** as with `voronoi_builder`. Collect them in vectors first.
