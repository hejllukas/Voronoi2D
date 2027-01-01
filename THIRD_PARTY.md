# Third-party code

## Boost.Polygon

Voronoi2D is derived from the Voronoi part of [Boost.Polygon](https://github.com/boostorg/polygon), commit
[`ddb9c8a`](https://github.com/boostorg/polygon/tree/ddb9c8adadbbb539fe52cb7f8ee0a446ba5ead04). That part was written by
Andrii Sydorchuk and published under the Boost Software License 1.0, see [LICENSE_1_0.txt](LICENSE_1_0.txt).

These files come from there. They are not changed, only moved.

| File | Original file |
|---|---|
| `src/numeric/big_integer.hpp` | `include/boost/polygon/detail/voronoi_ctypes.hpp` |
| `src/numeric/robust_fpt.hpp` | `include/boost/polygon/detail/voronoi_robust_fpt.hpp` |
| `src/geometry/geometry_type.hpp` | `include/boost/polygon/voronoi_geometry_type.hpp` |
| `src/geometry/site.hpp` | `include/boost/polygon/detail/voronoi_structures.hpp` |
| `src/predicates.hpp` | `include/boost/polygon/detail/voronoi_predicates.hpp` |
| `src/sweep/sweepline.hpp` | `include/boost/polygon/voronoi_builder.hpp` |
| `src/sweep/sweep_diagram.hpp` | `include/boost/polygon/voronoi_diagram.hpp` |
| `tests/small_inputs_test.cpp` | `test/voronoi_builder_test.cpp` |
| `tests/numbers_test.cpp` | `test/voronoi_ctypes_test.cpp` |
| `tests/predicates_test.cpp` | `test/voronoi_predicates_test.cpp` |
