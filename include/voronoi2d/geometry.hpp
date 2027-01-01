// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#pragma once

#include <cstdint>

namespace voronoi2d {

struct Point
{
    std::int32_t x = 0;
    std::int32_t y = 0;

    bool operator==(const Point &) const = default;
};

/**
 * @brief A segment of zero length is allowed and acts as a point.
 */
struct Segment
{
    Point start;
    Point end;

    bool operator==(const Segment &) const = default;
};

/**
 * @brief Which part of the input a cell belongs to.
 */
enum class SiteType : std::uint8_t {
    InputPoint,   ///< Input point, even if a segment ends there.
    Segment,      ///< Interior of a segment, without its endpoints.
    SegmentStart, ///< Start of a segment.
    SegmentEnd    ///< End of a segment.
};

} // namespace voronoi2d
