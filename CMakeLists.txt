cmake_minimum_required(VERSION 3.21)
project(voronoi2d VERSION 0.1.0 LANGUAGES CXX)

option(VORONOI2D_BUILD_TESTS "Build the tests and examples" ${PROJECT_IS_TOP_LEVEL})
option(VORONOI2D_INSTALL "Install the library" ${PROJECT_IS_TOP_LEVEL})

add_library(voronoi2d STATIC
    src/build.cpp
    src/circle/circle_check.cpp
    src/circle/circle_decisions.cpp
    src/diagram_builder.cpp
    src/find_conflict.cpp
    src/sweep/arc_search.cpp
    src/sweep/event_order.cpp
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

if(VORONOI2D_INSTALL)
  include(CMakePackageConfigHelpers)
  include(GNUInstallDirs)
  set(package_dir ${CMAKE_INSTALL_LIBDIR}/cmake/voronoi2d)
  write_basic_package_version_file(voronoi2d-config-version.cmake COMPATIBILITY SameMinorVersion)
  install(TARGETS voronoi2d EXPORT voronoi2d INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  install(EXPORT voronoi2d NAMESPACE voronoi2d:: FILE voronoi2d-config.cmake DESTINATION ${package_dir})
  install(FILES ${PROJECT_BINARY_DIR}/voronoi2d-config-version.cmake DESTINATION ${package_dir})
  install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  install(FILES LICENSE LICENSE_1_0.txt THIRD_PARTY.md DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/voronoi2d)
endif()

if(VORONOI2D_BUILD_TESTS)
  enable_testing()
  add_subdirectory(examples)
  add_subdirectory(tests)
endif()
