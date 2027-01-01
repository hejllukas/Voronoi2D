// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#include "voronoi2d/voronoi2d.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using voronoi2d::build;
using voronoi2d::Conflict;
using voronoi2d::find_conflict;
using voronoi2d::InvalidInput;
using voronoi2d::Point;
using voronoi2d::Segment;
using voronoi2d::SiteType;

namespace {

constexpr std::int32_t lowest  = std::numeric_limits<std::int32_t>::min();
constexpr std::int32_t highest = std::numeric_limits<std::int32_t>::max();

/**
 * @brief Tells whether the function finds a conflict of two segments, in any order of them.
 */
bool have_conflict(const Segment &first, const Segment &second)
{
    const bool result = find_conflict(std::vector<Segment>{first, second}).has_value();
    EXPECT_EQ(find_conflict(std::vector<Segment>{second, first}).has_value(), result);
    return result;
}

} // namespace

TEST(FindConflict, SegmentsThatCrossOrOverlap)
{
    EXPECT_TRUE(have_conflict({{0, 0}, {10, 10}}, {{0, 10}, {10, 0}}));
    EXPECT_TRUE(have_conflict({{0, 0}, {10, 0}}, {{5, 0}, {5, 9}}));
    EXPECT_TRUE(have_conflict({{0, 0}, {10, 0}}, {{5, 0}, {15, 0}}));
    EXPECT_TRUE(have_conflict({{0, 0}, {10, 0}}, {{0, 0}, {5, 0}}));
    EXPECT_TRUE(have_conflict({{0, 0}, {0, 10}}, {{0, 3}, {0, 3}}));
    EXPECT_TRUE(have_conflict({{0, 0}, {10, 0}}, {{0, 0}, {10, 0}}));
    EXPECT_TRUE(have_conflict({{0, 0}, {10, 0}}, {{10, 0}, {0, 0}}));
}

TEST(FindConflict, SegmentsThatOnlyMeet)
{
    EXPECT_FALSE(have_conflict({{0, 0}, {10, 0}}, {{10, 0}, {10, 10}}));
    EXPECT_FALSE(have_conflict({{0, 0}, {10, 0}}, {{10, 0}, {20, 0}}));
    EXPECT_FALSE(have_conflict({{0, 0}, {10, 0}}, {{11, 0}, {20, 0}}));
    EXPECT_FALSE(have_conflict({{0, 0}, {10, 0}}, {{0, 0}, {0, 0}}));
    EXPECT_FALSE(have_conflict({{3, 3}, {3, 3}}, {{3, 3}, {3, 3}}));
    EXPECT_FALSE(have_conflict({{0, 0}, {10, 10}}, {{1, 0}, {11, 10}}));
}

// The products need 66 bits and the point is only one unit away from the line.
TEST(FindConflict, WholeRangeOfCoordinates)
{
    const Segment diagonal = {{lowest, lowest}, {highest, highest}};
    EXPECT_TRUE(find_conflict(std::vector<Point>{{-1, -1}}, std::vector<Segment>{diagonal}));
    EXPECT_FALSE(find_conflict(std::vector<Point>{{-1, 0}}, std::vector<Segment>{diagonal}));
    EXPECT_TRUE(have_conflict(diagonal, {{lowest, highest}, {highest, lowest}}));
    EXPECT_TRUE(have_conflict(diagonal, {{lowest, lowest + 1}, {highest, highest - 1}}));
    EXPECT_FALSE(have_conflict(diagonal, {{lowest, lowest + 1}, {highest - 1, highest}}));
}

TEST(FindConflict, TellsWhichPartsAreWrong)
{
    const std::vector<Point>   points   = {{100, 100}, {5, 0}};
    const std::vector<Segment> segments = {{{0, 50}, {10, 50}}, {{0, 0}, {10, 0}}, {{20, 0}, {30, 0}}};
    const Conflict             expected = {{SiteType::Segment, 1}, {SiteType::InputPoint, 1}};
    EXPECT_EQ(find_conflict(points, segments), expected);
    EXPECT_EQ(find_conflict(segments), std::nullopt);
}

TEST(FindConflict, YourOwnTypes)
{
    using Place             = std::pair<int, int>;
    using Line              = std::pair<Place, Place>;
    const auto to_point     = [](const Place &place) { return Point{place.first, place.second}; };
    const auto to_segment   = [&](const Line &line) { return Segment{to_point(line.first), to_point(line.second)}; };
    const std::vector lines = {Line{{0, 0}, {10, 0}}, Line{{4, -4}, {4, 4}}};
    EXPECT_TRUE(find_conflict(lines, to_segment));
    EXPECT_TRUE(find_conflict(std::vector<Place>{{4, 0}}, to_point, std::vector<Line>{lines[0]}, to_segment));
}

// The next tests would take minutes if everything with the same x was compared.
TEST(FindConflict, ManyPointsInOnePlaceAndAboveEachOther)
{
    std::vector<Point> points(200000, Point{3, 3});
    for (std::int32_t i = 0; i < 200000; ++i) {
        points.push_back({3, 4 + i});
    }

    EXPECT_FALSE(find_conflict(points, std::vector<Segment>{{{3, 3}, {9, 9}}}));
    EXPECT_TRUE(find_conflict(points, std::vector<Segment>{{{2, 2}, {9, 9}}}));
}

TEST(FindConflict, ManyLongSegments)
{
    constexpr std::int32_t count = 50000;
    std::vector<Segment>   star;
    std::vector<Segment>   lines;
    for (std::int32_t i = 0; i < count; ++i) {
        star.push_back({{0, 0}, {1000000, (i - count / 2) * 30}});
        lines.push_back({{i % 7, i * 30}, {1000000 + i % 5, i * 30}});
    }

    EXPECT_FALSE(find_conflict(star));
    EXPECT_FALSE(find_conflict(lines));
    // Only the last two lines cross, and only at their end.
    lines.push_back({{0, count * 30}, {1000000, (count - 1) * 30 - 1}});
    EXPECT_EQ(find_conflict(lines), (Conflict{{SiteType::Segment, count - 1}, {SiteType::Segment, count}}));
}

// The segments become neighbors only after the one between them has ended.
TEST(FindConflict, NeighborsThatMeetLater)
{
    std::vector<Segment> segments = {{{0, 0}, {20, 10}}, {{0, 10}, {20, 0}}, {{1, 5}, {8, 5}}};
    EXPECT_EQ(find_conflict(segments), (Conflict{{SiteType::Segment, 0}, {SiteType::Segment, 1}}));
    segments[1] = {{0, 10}, {20, 11}};
    EXPECT_FALSE(find_conflict(segments));
}

// The places are never read, so they do not have to exist.
TEST(FindConflict, TooManyPartsAreRefused)
{
    const Point                    place;
    const std::span<const Point>   points(&place, std::size_t{1} << 32);
    const std::span<const Segment> no_segments;
    EXPECT_THROW(static_cast<void>(find_conflict(points, no_segments)), std::length_error);
    EXPECT_THROW(static_cast<void>(build(points, no_segments)), std::length_error);
}

TEST(FindConflict, ExceptionTellsWhichPartsAreWrong)
{
    const std::vector<Segment> segments = {{{-50, -50}, {-40, -50}},
                                           {{0, 0}, {100, 0}},
                                           {{100, 0}, {0, 100}},
                                           {{0, 100}, {100, 100}},
                                           {{100, 100}, {0, 0}}};
    try {
        static_cast<void>(build(segments));
        FAIL() << "There is no exception.";
    } catch (const InvalidInput &exception) {
        const Conflict &conflict = exception.conflict();
        EXPECT_EQ(conflict, (Conflict{{SiteType::Segment, 2}, {SiteType::Segment, 4}}));
        EXPECT_NE(std::string(exception.what()).find("segment 2 and segment 4"), std::string::npos) << exception.what();
    }
}
