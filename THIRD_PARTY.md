# Third-party code

## Boost.Polygon

Voronoi2D is derived from the Voronoi part of [Boost.Polygon](https://github.com/boostorg/polygon), commit
[`ddb9c8a`](https://github.com/boostorg/polygon/tree/ddb9c8adadbbb539fe52cb7f8ee0a446ba5ead04). That part was written by
Andrii Sydorchuk and published under the Boost Software License 1.0, see [LICENSE_1_0.txt](LICENSE_1_0.txt).

These files contain code or test inputs from Boost.Polygon. All of them were modified in 2026.

| File | Original file |
|---|---|
| `src/numeric/big_integer.hpp` | `include/boost/polygon/detail/voronoi_ctypes.hpp` |
| `src/numeric/ulp_comparison.hpp` | `include/boost/polygon/detail/voronoi_ctypes.hpp` |
| `src/numeric/wide_exponent_double.hpp` | `include/boost/polygon/detail/voronoi_ctypes.hpp` |
| `src/circle/circle_formation.hpp` | `include/boost/polygon/detail/voronoi_predicates.hpp` |
| `src/geometry/turn.hpp` | `include/boost/polygon/detail/voronoi_predicates.hpp` |
| `src/sweep/arc_search.hpp`, `src/sweep/arc_search.cpp` | `include/boost/polygon/detail/voronoi_predicates.hpp` |
| `src/sweep/event_order.hpp`, `src/sweep/event_order.cpp` | `include/boost/polygon/detail/voronoi_predicates.hpp` |
| `src/numeric/cross_product.hpp` | `include/boost/polygon/detail/voronoi_predicates.hpp`, `include/boost/polygon/detail/voronoi_robust_fpt.hpp` |
| `src/circle/circle_event.hpp` | `include/boost/polygon/detail/voronoi_structures.hpp` |
| `src/sweep/arc_boundary.hpp` | `include/boost/polygon/detail/voronoi_structures.hpp` |
| `src/sweep/event_queue.hpp` | `include/boost/polygon/detail/voronoi_structures.hpp` |
| `src/geometry/site.hpp` | `include/boost/polygon/detail/voronoi_structures.hpp`, `include/boost/polygon/voronoi_geometry_type.hpp` |
| `src/sweep/sweepline.hpp`, `src/sweep/sweepline_impl.hpp` | `include/boost/polygon/voronoi_builder.hpp` |
| `src/sweep/sweep_diagram.hpp`, `src/sweep/sweep_diagram.cpp` | `include/boost/polygon/voronoi_diagram.hpp` |
| `tests/small_inputs.hpp`, `tests/small_inputs_test.cpp` | `test/voronoi_builder_test.cpp` |
| `tests/numbers_test.cpp` | `test/voronoi_ctypes_test.cpp` |
| `tests/predicates_test.cpp` | `test/voronoi_predicates_test.cpp` |

Every original file began with this text, with its own name in the first line. In the tests that line ends with "file" instead of "header file".

```cpp
// Boost.Polygon library voronoi_builder.hpp header file

//          Copyright Andrii Sydorchuk 2010-2012.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          http://www.boost.org/LICENSE_1_0.txt)

// See http://www.boost.org for updates, documentation, and revision history.
```
