cmake_minimum_required(VERSION 3.21)
project(voronoi2d VERSION 0.1.0 LANGUAGES CXX)

option(VORONOI2D_BUILD_TESTS "Build the tests" ${PROJECT_IS_TOP_LEVEL})

add_library(voronoi2d STATIC
    src/sweep/sweep_diagram.cpp
    src/sweep/sweepline.cpp)
add_library(voronoi2d::voronoi2d ALIAS voronoi2d)
target_compile_features(voronoi2d PUBLIC cxx_std_20)
target_include_directories(voronoi2d
    PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
    PRIVATE src)

# The library needs floating-point operations that are neither joined nor reordered.
if(MSVC AND CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
  target_compile_options(voronoi2d PRIVATE /utf-8 /clang:-ffp-contract=off)
elseif(MSVC)
  target_compile_options(voronoi2d PRIVATE /utf-8 /fp:precise)
else()
  target_compile_options(voronoi2d PRIVATE -ffp-contract=off)
endif()

if(VORONOI2D_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
