// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include "voronoi2d/geometry.hpp"

#include <cstddef>
#include <cstdint>
#include <utility>

namespace voronoi2d::detail {

/**
 * @brief A vector between two points or the direction of a bisector.
 */
struct Direction
{
    std::int64_t x;
    std::int64_t y;
};

/**
 * @brief Returns the vector between two points. The coordinates have 32 bits, but their difference needs 33 of them.
 */
inline Direction operator-(const Point &to, const Point &from)
{
    return {static_cast<std::int64_t>(to.x) - from.x, static_cast<std::int64_t>(to.y) - from.y};
}

/**
 * @brief A point or a segment that the sweepline gets to.
 *
 * A segment gives three sites, one for each endpoint and one for its inside. When the sweepline passes it, both of its
 * sides get an arc of their own. A side goes from from() to to() and it has the diagram on its right. The library turns
 * segments, so from() does not have to be the start in the input. The other side has is_reversed().
 *
 * A point has the same place in from() and to().
 */
class SiteEvent
{
public:
    SiteEvent() : from_{0, 0}, to_{0, 0}, sorted_index_(0) {}

    SiteEvent(std::int32_t x, std::int32_t y) : from_{x, y}, to_{x, y}, sorted_index_(0) {}

    explicit SiteEvent(const Point &point) : from_(point), to_(point), sorted_index_(0) {}

    SiteEvent(std::int32_t x1, std::int32_t y1, std::int32_t x2, std::int32_t y2) :
        from_{x1, y1},
        to_{x2, y2},
        sorted_index_(0)
    {}

    SiteEvent(const Point &point1, const Point &point2) : from_(point1), to_(point2), sorted_index_(0) {}

    bool operator==(const SiteEvent &that) const
    {
        return (this->from_ == that.from_) && (this->to_ == that.to_);
    }

    const Point &from() const
    {
        return from_;
    }

    const Point &to() const
    {
        return to_;
    }

    /**
     * @brief Returns the index in the sorted list of all sites. Both sides of a segment have the same one.
     */
    std::size_t sorted_index() const
    {
        return sorted_index_;
    }

    SiteEvent &sorted_index(std::size_t index)
    {
        sorted_index_ = static_cast<std::uint32_t>(index);
        return *this;
    }

    /**
     * @brief Returns the index of the input point or segment, in the order in which they were inserted.
     */
    std::size_t insertion_index() const
    {
        return insertion_index_;
    }

    SiteEvent &insertion_index(std::size_t index)
    {
        insertion_index_ = static_cast<std::uint32_t>(index);
        return *this;
    }

    bool is_reversed() const
    {
        return is_reversed_;
    }

    /**
     * @brief Changes the site to the other side of the same segment.
     */
    SiteEvent &reverse()
    {
        std::swap(from_, to_);
        is_reversed_ = !is_reversed_;
        return *this;
    }

    SiteType type() const
    {
        return type_;
    }

    SiteEvent &type(SiteType type)
    {
        type_ = type;
        return *this;
    }

    bool is_segment() const
    {
        return from_ != to_;
    }

private:
    Point         from_;
    Point         to_;
    std::uint32_t sorted_index_;
    std::uint32_t insertion_index_ = 0;
    bool          is_reversed_     = false;
    SiteType      type_            = SiteType::InputPoint;
};
} // namespace voronoi2d::detail
