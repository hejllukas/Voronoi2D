// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#pragma once

#include "voronoi2d/build.hpp"
#include "voronoi2d/geometry.hpp"

#include <optional>
#include <span>

namespace voronoi2d::detail {

/**
 * @brief Finds two parts of the input that break the rules of build(). All decisions are exact.
 */
std::optional<Conflict> find_conflict(std::span<const Point>   points,
                                      std::span<const Segment> segments,
                                      bool                     reports_same_segments);

/**
 * @brief Throws std::length_error when there is more input than the indices of a diagram can count.
 */
void require_32_bit_indices(std::span<const Point> points, std::span<const Segment> segments);

} // namespace voronoi2d::detail
