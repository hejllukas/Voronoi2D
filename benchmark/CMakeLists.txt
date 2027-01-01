# Compares Voronoi2D with Boost.Polygon and CGAL. It is a project of its own, so the library never needs them.
cmake_minimum_required(VERSION 3.21)
project(voronoi2d_benchmark LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(Boost REQUIRED)
find_package(CGAL REQUIRED)
add_subdirectory(.. voronoi2d)

add_executable(benchmark benchmark.cpp)
target_link_libraries(benchmark PRIVATE voronoi2d::voronoi2d Boost::boost CGAL::CGAL)
