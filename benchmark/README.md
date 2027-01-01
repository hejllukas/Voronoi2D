# Benchmark

Compares the speed of Voronoi2D with Boost.Polygon and with CGAL. Neither of them is needed for the library.

```sh
sudo apt install libboost-dev libcgal-dev        # Ubuntu
cmake -S benchmark -B build-benchmark -G Ninja
cmake --build build-benchmark
build-benchmark/benchmark                        # up to 100 000 points and segments
build-benchmark/benchmark 1000000 5              # up to a million, about 5 seconds per measurement
```

Do not run anything else on the computer during the benchmark.

| Input | What it is |
|---|---|
| random points | anywhere in the range of `int32`, as in the benchmark of Boost.Polygon |
| random segments | short ones anywhere in the range of `int32`, as in the benchmark of Boost.Polygon |
| outlines | closed wavy lines of 200 segments next to each other, similar to outlines of real shapes |

The libraries do not give exactly the same thing. Voronoi2D and Boost.Polygon build the Voronoi diagram. CGAL builds the
Delaunay graph, which says the same about neighbors, but the coordinates of the Voronoi vertices are not calculated.
CGAL also accepts input with `double` coordinates, and all its decisions are exact.

## Results

Medians from January 2027, on one thread of a Ryzen 9 5900X with GCC 13, Boost 1.83 and CGAL 5.6, in Ubuntu 24.04 under
WSL 2. The command was `benchmark 1000000 5`.

| Input | Size | Voronoi2D | Boost.Polygon | CGAL |
|---|---:|---:|---:|---:|
| random points | 100 | 0.126 ms | 0.049 ms | **0.015 ms** |
| random points | 1 000 | 1.6 ms | 0.885 ms | **0.306 ms** |
| random points | 10 000 | 16.5 ms | 9.0 ms | **3.8 ms** |
| random points | 100 000 | 194 ms | 109 ms | **43.1 ms** |
| random points | 1 000 000 | 2765 ms | 1600 ms | **508 ms** |
| random segments | 100 | **0.477 ms** | 0.783 ms | 1.1 ms |
| random segments | 1 000 | **5.6 ms** | 8.3 ms | 10.4 ms |
| random segments | 10 000 | **59.0 ms** | 82.5 ms | 118 ms |
| random segments | 100 000 | **856 ms** | 938 ms | 1290 ms |
| random segments | 1 000 000 | **9787 ms** | 10676 ms | 14832 ms |
| outlines | 1 000 | **4.4 ms** | 16.7 ms | 11.3 ms |
| outlines | 10 000 | **44.0 ms** | 154 ms | 115 ms |
| outlines | 100 000 | **544 ms** | 1727 ms | 1210 ms |
| outlines | 1 000 000 | **6161 ms** | 18194 ms | 13130 ms |
