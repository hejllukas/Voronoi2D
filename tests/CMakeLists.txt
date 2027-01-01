include(FetchContent)
FetchContent_Declare(googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG v1.17.0
    GIT_SHALLOW TRUE)
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE) # Windows: the same runtime as our code.
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)
include(GoogleTest)

add_executable(voronoi2d_tests
    diagram_test.cpp
    find_conflict_test.cpp
    numbers_test.cpp
    predicates_test.cpp
    small_inputs_test.cpp
    windows_macros_test.cpp)
target_link_libraries(voronoi2d_tests PRIVATE voronoi2d::voronoi2d GTest::gtest_main)
# Some tests use the headers of src/, so they need the options of the library too.
target_include_directories(voronoi2d_tests PRIVATE ../src)
target_compile_options(voronoi2d_tests PRIVATE $<TARGET_PROPERTY:voronoi2d,COMPILE_OPTIONS>)
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  # GCC does not see that the size of a short integer limits the loops and warns.
  set_source_files_properties(numbers_test.cpp PROPERTIES
      COMPILE_OPTIONS "-Wno-array-bounds;-Wno-aggressive-loop-optimizations;-Wno-maybe-uninitialized")
endif()
gtest_discover_tests(voronoi2d_tests)
