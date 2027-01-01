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
 * @brief Voronoi vertex, a place equidistant from three or more sites.
 *
 * The coordinates are rounded, so two different vertices may have the same ones. Compare the ids to tell them apart.
 */
struct Vertex
{
    double x = 0.;
    double y = 0.;

    bool operator==(const Vertex &) const = default;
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

/**
 * @brief Owner of a cell.
 *
 * When several inputs share a place, it belongs to the input point with the lowest index. If there is no input point,
 * it belongs to the segment with the lowest index.
 */
struct Site
{
    SiteType type = SiteType::InputPoint;
    /// Index into the input points for SiteType::InputPoint, otherwise into the input segments.
    std::uint32_t input_index = 0;

    bool operator==(const Site &) const = default;
};

} // namespace voronoi2d
