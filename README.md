# Voronoi2D

**Voronoi diagrams of points and line segments in 2D, for C++20.** The diagram is correct for every valid input, even
when the shapes are long, thin or almost aligned.

![Letters V2D made of segments, with points around them and the Voronoi cells of everything](docs/images/diagram.svg)

- **Made for segments.** Outlines of shapes, walls, roads. Points work too, but for points alone there are faster
  libraries.
- **Exact decisions.** The usual case is calculated in `double`. Whenever rounding could change the answer, exact
  integer arithmetic decides instead.
- **Small modern interface.** One include, ranges, your own point and segment types, no macros.
- **No dependencies.** Only the standard library.
- **The same result everywhere.** One input gives one diagram, bit for bit, with GCC, Clang and MSVC.
- **Thread-safe.** There is no global state, so many diagrams can be calculated at once.

## A first diagram

A triangle with a point inside:

```cpp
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
```

More is in [examples](examples). One of them, [draw_svg.cpp](examples/draw_svg.cpp), drew the picture above.

## Installation

With CMake, straight from the repository:

```cmake
include(FetchContent)
FetchContent_Declare(voronoi2d
    GIT_REPOSITORY https://github.com/hejllukas/Voronoi2D.git
    GIT_TAG v0.1.0)
FetchContent_MakeAvailable(voronoi2d)

target_link_libraries(your_program PRIVATE voronoi2d::voronoi2d)
```

Or build and install it, and then use `find_package(voronoi2d REQUIRED)`:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
cmake --install build --prefix /where/you/want
```

It needs CMake 3.21 and a compiler with C++20. It is tested with GCC 13, Clang 18 and Visual Studio 2026.

## The diagram

Every place in the plane belongs to the nearest point or segment. The places of one owner are a **cell**, two cells meet
along an **edge**, and three or more of them meet at a **vertex**. A segment has three cells, one for its interior and
one for each of its endpoints. Segments that meet at an endpoint share its cell.

There are three types of edges:

![Two points and two segments with the three types of edges](docs/images/edge_types.svg)

| `EdgeType` | Where it is | Shape |
|---|---|---|
| `Line` | between two points or two segments | straight |
| `Parabola` | between a point and a segment | a part of a parabola |
| `Separator` | between a segment and its own endpoint | straight, perpendicular to the segment |

An endpoint of a segment counts as a point here. When you look for the middle between shapes, for example for a medial
axis, skip the separators.

Edges are stored as two halves with opposite directions, one for each of the cells:

```cpp
edge.twin();               // the other half, its cell is on the other side
edge.next();               // the next half around the same cell, counter-clockwise
edge.start();              // std::optional, empty when the edge comes from infinity
edge.next_around_start();  // the next half that starts in the same vertex, when there is one
```

`Cell` and `Edge` are small objects that only refer to the diagram, so they are cheap to copy and must not outlive it.
Their ids are numbers from zero. `voronoi2d::index(cell.id())` is an index into a vector with data of your own.

## Your own types

You do not have to copy your data into our types. Give `build` a function that converts one element:

```cpp
const auto to_segment = [](const Wall &wall) {
    return voronoi2d::Segment{{wall.from_x, wall.from_y}, {wall.to_x, wall.to_y}};
};

const voronoi2d::Diagram diagram = voronoi2d::build(walls, to_segment);
```

`cell.site().input_index` is then the index of the wall that owns the cell.

## Rules for the input

- Coordinates are 32-bit integers and the whole range may be used. Scale your data so that one unit is as fine as you
  need.
- Segments may touch only at their endpoints. They must not cross, overlap or repeat.
- No point may lie inside a segment, only at its endpoints.
- Points may repeat and a segment may have zero length. Then it acts as a point.

When a broken rule spoils the diagram, `build` throws `InvalidInput`. The member function `conflict()` of the exception
returns the two parts of the input that are wrong. Some invalid inputs give a wrong diagram without an exception,
because checking everything would take time. If you are not sure about your data, call `find_conflict` first. It returns
nothing when the input is valid, otherwise two parts of it that break the rules:

```cpp
if (const std::optional<voronoi2d::Conflict> conflict = voronoi2d::find_conflict(points, segments)) {
    const auto name = [](const voronoi2d::Site &site) {
        return (site.type == voronoi2d::SiteType::Segment ? "segment " : "point ") + std::to_string(site.input_index);
    };
    std::cout << name(conflict->first) << " and " << name(conflict->second) << " conflict with each other.\n";
}
```

## Good to know

- Coordinates of vertices are rounded to `double`. Two different vertices may get the same ones, so compare ids and not
  places.
- Edges on the outside go to infinity. If you only want to draw the inside, add four segments far around your shapes.
- A parabola does not have to be replaced by short lines when you draw it. SVG and most graphics libraries have quadratic
  Bézier curves, and these are parts of parabolas too. `draw_svg.cpp` shows how to get the control point. For a point
  very close to a long segment it needs more precision than `double` has.
- `build` and `find_conflict` take O(n log n) time and O(n) memory for `n` points and segments. In rare cases `build` has
  to calculate everything twice, see the next section, and the second time is slow.

## The ideas behind it

- **Fortune's sweep line for points and segments.** A segment is three sites, its two endpoints and the open part between
  them. The beach line consists of parabolic arcs of points and straight arcs of segments. Site events insert arcs, circle
  events remove them and create the vertices.
- **Arcs are never compared with each other.** The breakpoints of the beach line have an order only for the current
  position of the sweep line, so they cannot be keys in an ordinary search tree. They are kept in a balanced tree by
  their position, and the only question for them is on which side of a breakpoint a new site lies.
- **Exact predicates with a floating-point filter.** Every decision is the sign of an expression. It is calculated in
  `double` together with a bound on its error. When the error could change the sign, integers give the exact one. Square
  roots, which appear as soon as segments do, are not a problem: the sign of a + b√c follows from the signs of a, b and
  a² - b²c, even when a, b and c contain roots themselves.
- **The error of a circle is measured, not estimated in advance.** A short formula gives an approximate center of the
  circle that touches three sites. One step of Newton's method makes it accurate and also bounds the error that is left.
  If the bound is too large, more precise numbers take over, and in the end the exact ones.
- **Circle events are sorted by rounded numbers, and the result is checked.** Comparing two circle events exactly is
  expensive and almost never necessary. A wrong order that changes the diagram leaves a trace there, usually an edge
  that goes backwards. So every vertex and the direction of every edge are checked, by the exact predicates again. If a
  check fails, the sweep runs once more and compares the events exactly.
- **No tolerances.** Two events or two vertices are the same only if they are exactly the same. Four points on a circle
  or a regular grid are ordinary inputs.
- **Invalid input is found by the algorithm of Shamos and Hoey.** `find_conflict` runs a sweep of its own. Before two
  segments cross, they have to be neighbors on its sweep line, so it compares only neighbors.

## Speed

Median times for 100 000 points or segments on one thread of a Ryzen 9 5900X, with GCC 13, Boost 1.83 and CGAL 5.6:

| Input | Voronoi2D | Boost.Polygon | CGAL |
|---|---:|---:|---:|
| closed outlines | **544 ms** | 1727 ms | 1210 ms |
| random short segments | **856 ms** | 938 ms | 1290 ms |
| random points | 194 ms | 109 ms | **43 ms** |

Voronoi2D is made for segments. If you only have points, other libraries are faster. More sizes and what exactly was
measured are in [benchmark](benchmark/README.md).

## Where it comes from

Voronoi2D is an independent project. It has no connection with Boost or with the authors of its libraries.

Its calculation is derived from the code for Voronoi diagrams that **Andrii Sydorchuk** wrote for
[Boost.Polygon](https://github.com/boostorg/polygon), and that uses the sweep line algorithm of Steven Fortune. It is
excellent work and Voronoi2D would not exist without it. Thank you, Andrii.

Why another library? Boost.Polygon decides some questions by numbers that are rounded or compared with a tolerance. For
most inputs that is fine, but there are valid ones for which it returns a wrong diagram. Voronoi2D was made to remove
these cases. The interface is new, so it is not a drop-in replacement, but there is a
[guide for moving from Boost.Polygon](docs/migrating_from_boost.md). [THIRD_PARTY.md](THIRD_PARTY.md) lists the files with
code from it.

## Contributing

Bug reports are welcome. The best one contains the input that gives a wrong diagram, as small as you can make it. Pull
requests are not accepted, so please describe problems and ideas in an issue.

## License

Voronoi2D is published under the [GNU Affero General Public License](LICENSE), version 3 or later. The code that comes
from Boost.Polygon was published under the [Boost Software License 1.0](LICENSE_1_0.txt).
