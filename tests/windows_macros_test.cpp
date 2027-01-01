// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

/**
 * @file
 * @brief The header has to work after windows.h, which defines the macros min and max.
 */

#include <gtest/gtest.h>

#ifdef _WIN32
#include <windows.h>
#else
// The standard library itself does not work with these macros, so it goes first.
#include <algorithm>
#include <compare>
#include <concepts>
#include <functional>
#include <iterator>
#include <limits>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>
#define min(a, b) (((a) < (b)) ? (a) : (b))
#define max(a, b) (((a) > (b)) ? (a) : (b))
#endif

#include "voronoi2d/voronoi2d.hpp"

TEST(WindowsMacros, HeaderCompiles)
{
    const voronoi2d::Diagram diagram = voronoi2d::build(std::vector<voronoi2d::Point>{{0, 0}, {4, 0}, {0, 4}});
    EXPECT_EQ(diagram.vertices().size(), 1u);
}
