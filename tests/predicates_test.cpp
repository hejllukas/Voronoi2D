// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file
 * @brief Answers of the predicates that were calculated by hand.
 */

#include "circle/circle_check.hpp"
#include "circle/circle_event.hpp"
#include "circle/circle_formation.hpp"
#include "geometry/site.hpp"
#include "geometry/turn.hpp"
#include "sweep/arc_boundary.hpp"
#include "sweep/arc_search.hpp"
#include "sweep/event_order.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace {

using voronoi2d::Point;
using voronoi2d::detail::CircleFormation;
using voronoi2d::detail::EventOrder;
using voronoi2d::detail::robust_cross_product;
using voronoi2d::detail::turn_of;
using voronoi2d::detail::TurnType;
using Site     = voronoi2d::detail::SiteEvent;
using Circle   = voronoi2d::detail::CircleEvent;
using Border   = voronoi2d::detail::ArcBoundary;
using Position = voronoi2d::detail::CircleCheck::CircleCenter;

constexpr std::int32_t lowest  = std::numeric_limits<std::int32_t>::min();
constexpr std::int32_t highest = std::numeric_limits<std::int32_t>::max();

/**
 * @brief Returns the site with the given place in the order of sites.
 */
Site site(Site result, std::size_t index)
{
    result.sorted_index(index);
    return result;
}

/**
 * @brief Returns the other side of a segment.
 */
Site reversed(Site result, std::size_t index)
{
    result.reverse();
    return site(result, index);
}

/**
 * @brief Never finds the center, so the circle is calculated with exact numbers.
 */
struct UncertainStart
{
    static Position calculate(const Circle &)
    {
        return {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN()};
    }
};

/**
 * @brief Checks both ways of the calculation, the second one never trusts double.
 */
void expect_circles(
    const Site &first, const Site &second, const Site &third, bool exists, double x, double y, double right_edge)
{
    Circle circle;
    Circle exact_circle;
    EXPECT_EQ(CircleFormation<>()(first, second, third, circle), exists);
    EXPECT_EQ((CircleFormation<UncertainStart, UncertainStart>()(first, second, third, exact_circle)), exists);
    if (exists) {
        for (const Circle &result : {circle, exact_circle}) {
            EXPECT_DOUBLE_EQ(result.x(), x);
            EXPECT_DOUBLE_EQ(result.y(), y);
            EXPECT_DOUBLE_EQ(result.rightmost_x(), right_edge);
        }
    }
}

void expect_circle(const Site &first, const Site &second, const Site &third, double x, double y, double right_edge)
{
    expect_circles(first, second, third, true, x, y, right_edge);
}

void expect_no_circle(const Site &first, const Site &second, const Site &third)
{
    expect_circles(first, second, third, false, 0., 0., 0.);
}

/**
 * @brief Checks from which arc the new sites are reached. True is the upper one, the border itself is false.
 */
void expect_side(const Site &below, const Site &above, const std::vector<std::pair<Point, bool>> &places)
{
    for (const auto &[place, is_above] : places) {
        EXPECT_EQ(voronoi2d::detail::HitsRightArc()(below, above, place), is_above) << place.x << ' ' << place.y;
    }
}

/**
 * @brief Checks which new sites are above the border between two arcs.
 */
void expect_places(const Border &border, const std::vector<std::pair<Site, bool>> &sites)
{
    for (const auto &[new_site, is_above] : sites) {
        EXPECT_EQ(voronoi2d::detail::IsBoundaryBelow()(border, new_site), is_above) << new_site.from().y;
    }
}

} // namespace

TEST(Predicates, CrossProductNeeds65Bits)
{
    constexpr std::int64_t most = 4294967295;
    EXPECT_EQ(robust_cross_product<double>(most, -most, most, most), 36893488130239234050.);
    EXPECT_EQ(robust_cross_product<double>(most, most, most, -most), -36893488130239234050.);
    // The first sum still fits into 64 bits, the second one does not.
    EXPECT_EQ(robust_cross_product<double>(most, -most, 2, most), 18446744073709551615.);
    EXPECT_EQ(robust_cross_product<double>(most, -most, 3, most), 18446744078004518910.);
    // 2^64 + 2^11 + 1 is closer to 2^64 + 2^12. Rounding both products first would lose the last bit.
    EXPECT_EQ(robust_cross_product<double>(most, -4194305, 2048, most), 18446744073709555712.);
}

TEST(Predicates, TurnAtTheEndsOfTheRange)
{
    const Point first = {lowest, lowest};
    const Point last  = {highest, highest};
    EXPECT_EQ(turn_of(first, Point{0, 0}, last), TurnType::Straight);
    EXPECT_EQ(turn_of(first, last, Point{0, 0}), TurnType::Straight);
    // The second place is one unit from the line.
    for (const Point &place : {Point{lowest, highest}, Point{highest - 1, highest}}) {
        EXPECT_EQ(turn_of(first, place, last), TurnType::Right);
        EXPECT_EQ(turn_of(place, last, first), TurnType::Right);
        EXPECT_EQ(turn_of(last, first, place), TurnType::Right);
        EXPECT_EQ(turn_of(first, last, place), TurnType::Left);
        EXPECT_EQ(turn_of(last, place, first), TurnType::Left);
        EXPECT_EQ(turn_of(place, first, last), TurnType::Left);
    }
}

// The sites are written from the first one to the last one.
TEST(Predicates, OrderOfSites)
{
    const std::vector<std::vector<Site>> orders = {{{0, 2}, {1, 2}, {1, 3}},
                                                   {{0, -2, 0, -1}, {0, 0}, {0, 0, 0, 2}, {0, 2}},
                                                   {{0, 0, 0, 2}, {0, -2, 1, 1}},
                                                   {{0, 0, 0, 2}, {0, 0, 1, 1}},
                                                   {{0, -10, 0, -1}, {0, 0, 10, 10}, {0, 0, 10, 9}},
                                                   {{0, -1}, {0, 0, 10, 10}},
                                                   {{0, 0}, {0, 0, 10, 10}},
                                                   {{0, 1}, {0, 0, 10, 10}},
                                                   {{0, 1, 0, 10}, {0, 0, 10, 10}},
                                                   {{0, 0, 9, 10}, {0, 0, 10, 10}}};
    const EventOrder                     is_before;
    for (const std::vector<Site> &order : orders) {
        for (std::size_t i = 0; i < order.size(); ++i) {
            for (std::size_t j = 0; j < order.size(); ++j) {
                EXPECT_EQ(is_before(order[i], order[j]), i < j) << i << ' ' << j;
            }
        }
    }
}

// The right edge decides, then the height of the center.
TEST(Predicates, OrderOfCircles)
{
    const EventOrder is_before;
    const Circle     circle(1., 2., 3.);
    for (const Circle &same : {Circle(1., 2., 3.), Circle(-1., 2., 3.)}) {
        EXPECT_FALSE(is_before(circle, same));
        EXPECT_FALSE(is_before(same, circle));
    }

    for (const Circle &later : {Circle(1., 3., 3.), Circle(1., 2., 4.)}) {
        EXPECT_TRUE(is_before(circle, later));
        EXPECT_FALSE(is_before(later, circle));
    }

    EXPECT_FALSE(is_before(circle, Circle(0., 2., 2.)));
    EXPECT_TRUE(is_before(Circle(0., 2., 2.), circle));
}

// The circle has its center in (1, 2) and its right edge in x = 3.
TEST(Predicates, OrderOfACircleAndASite)
{
    const Site first(1, 0);
    const Site second(-1, 2);
    const Site third(1, 4);
    Circle     circle(1., 2., 3.);
    circle.sites(&first, &second, &third);
    const EventOrder is_before;
    EXPECT_TRUE(is_before(Site(0, 100), circle));
    EXPECT_FALSE(is_before(circle, Site(0, 100)));
    for (const std::int32_t y : {0, 2, 3}) {
        EXPECT_FALSE(is_before(circle, Site(3, y)));
        EXPECT_FALSE(is_before(Site(3, y), circle));
    }

    EXPECT_TRUE(is_before(circle, Site(4, 2)));
    EXPECT_FALSE(is_before(Site(4, 2), circle));
}

TEST(Predicates, SideOfABorderOfTwoArcs)
{
    expect_side(site({-5, 0}, 1), site({-8, 9}, 0), {{{0, 5}, false}, {{0, 4}, false}, {{0, 6}, true}});
    expect_side(site({-2, 1}, 2), site({-5, 0}, 1), {{{0, 5}, false}, {{0, 4}, false}, {{0, 6}, true}});

    expect_side(site({-2, 10}, 1), site({-4, 0, -4, 20}, 0), {{{0, 11}, false}, {{0, 9}, false}});
    expect_side(site({-4, 0, -4, 20}, 0), site({-2, 10}, 1), {{{0, 11}, true}, {{0, 9}, true}});

    expect_side(reversed({-5, 5, 2, -2}, 0), site({-2, 4}, 1),
                {{{0, -1}, false}, {{0, 1}, false}, {{0, 4}, true}, {{0, 5}, true}});
    expect_side(site({-2, 4}, 1), reversed({-5, 5, 2, -2}, 0),
                {{{0, -1}, false}, {{0, 1}, false}, {{0, 4}, false}, {{0, 5}, false}});

    expect_side(site({-5, 5, 2, -2}, 0), site({-2, -4}, 2),
                {{{0, 1}, true}, {{0, -2}, true}, {{0, -8}, true}, {{0, -9}, true}});
    expect_side(site({-2, -4}, 2), site({-5, 5, 2, -2}, 0),
                {{{0, 1}, true}, {{0, -2}, false}, {{0, -8}, false}, {{0, -9}, false}});
    expect_side(site({-5, 5, 2, -2}, 0), site({-4, 1}, 1),
                {{{0, 1}, true}, {{0, -2}, true}, {{0, -8}, true}, {{0, -9}, true}});
    expect_side(site({-4, 1}, 1), site({-5, 5, 2, -2}, 0),
                {{{0, 1}, true}, {{0, -2}, false}, {{0, -8}, false}, {{0, -9}, false}});

    expect_side(site({-2, 4}, 3), reversed({-5, 5, 2, -2}, 0),
                {{{0, 1}, false}, {{0, 4}, false}, {{0, 5}, false}, {{0, 7}, true}});
    expect_side(site({-2, -4}, 2), site({-5, 5, 2, -2}, 0),
                {{{0, -2}, false}, {{0, -8}, false}, {{0, -9}, false}, {{0, -18}, false}, {{0, -1}, true}});
    expect_side(site({-4, 1}, 1), site({-5, 5, 2, -2}, 0),
                {{{0, -2}, false}, {{0, -8}, false}, {{0, -9}, false}, {{0, -18}, false}, {{0, -1}, true}});

    expect_side(site({-5, 0, 2, 7}, 0), reversed({-5, 0, 2, 7}, 0),
                {{{2, 7}, false}, {{1, 5}, false}, {{-1, 5}, true}});

    expect_side(reversed({-5, 5, 2, -2}, 1), site({-5, 5, 0, 6}, 0),
                {{{0, 2}, false}, {{0, 5}, true}, {{0, 6}, true}, {{0, 8}, true}});
    expect_side(reversed({-5, 5, 2, -2}, 1), site({-2, 4, 0, 4}, 2),
                {{{0, 2}, false}, {{0, 5}, true}, {{0, 6}, true}, {{0, 8}, true}});
    expect_side(reversed({-2, 4, 0, 4}, 2), reversed({-5, 5, 2, -2}, 1),
                {{{0, 2}, false}, {{0, 5}, false}, {{0, 6}, false}, {{0, 8}, true}});

    expect_side(reversed({-5, 3, -2, 2}, 0), site({-5, 5, -2, 2}, 1), {{{-4, 2}, false}});
}

TEST(Predicates, PlaceOfANewSite)
{
    expect_places({site({1, 0}, 1), site({0, 2}, 0)}, {{site({2, -10}, 2), false},
                                                       {site({2, -1}, 2), false},
                                                       {site({2, 0}, 2), false},
                                                       {site({2, 1}, 2), false},
                                                       {site({2, 2}, 2), true},
                                                       {site({2, 3}, 2), true}});
    expect_places({site({0, 1}, 0), site({1, 0}, 1)}, {{site({2, -3}, 2), false},
                                                       {site({2, -2}, 2), true},
                                                       {site({2, -1}, 2), true},
                                                       {site({2, 0}, 2), true},
                                                       {site({2, 1}, 2), true},
                                                       {site({2, 3}, 2), true}});
    expect_places({site({0, 0}, 0), site({1, 2}, 1)}, {{site({2, -10}, 2), false},
                                                       {site({2, 0}, 2), false},
                                                       {site({2, 1}, 2), true},
                                                       {site({2, 2}, 2), true},
                                                       {site({2, 5}, 2), true},
                                                       {site({2, 20}, 2), true}});
    expect_places({site({1, 1}, 1), site({0, 0}, 0)}, {{site({2, -3}, 2), false},
                                                       {site({2, -2}, 2), false},
                                                       {site({2, 0}, 2), false},
                                                       {site({2, 1}, 2), false},
                                                       {site({2, 2}, 2), false},
                                                       {site({2, 3}, 2), false},
                                                       {site({2, 5}, 2), true}});
    expect_places({site({0, 0}, 0), site({0, 2}, 1)},
                  {{site({1, 0}, 2), false}, {site({1, 1}, 2), false}, {site({1, 2}, 2), true}});
    expect_places({site({0, 0}, 0), site({1, 1}, 2)},
                  {{site({1, 0}, 1), false}, {site({1, 1}, 2), true}, {site({1, 2}, 3), true}});
}

TEST(Predicates, CirclesOfThreeSites)
{
    expect_circle(site({0, 0}, 1), site({-8, 0}, 0), site({0, 6}, 2), -4.0, 3.0, 1.0);
    // The center is (-0.5, -0.5).
    expect_circle(site({lowest, lowest}, 0), site({lowest, highest}, 1), site({highest, highest}, 3), -0.5, -0.5,
                  std::sqrt(2.) * 2147483647.5 - 0.5);
    expect_no_circle(site({lowest, lowest}, 0), site({highest - 1, highest - 1}, 2), site({highest, highest}, 3));
    expect_no_circle(site({-4, 0}, 0), site({-4, 0, 0, 4}, 1), site({0, 4}, 4));
    expect_no_circle(site({-4, 0, 0, 4}, 1), site({-2, 0}, 2), site({0, 2}, 3));
    expect_no_circle(site({-2, 0}, 2), site({0, 2}, 3), site({-4, 0, 0, 4}, 1));
    expect_circle(site({-4, 0, -4, 20}, 0), site({-2, 10}, 1), site({4, 10}, 2), 1.0, 6.0, 6.0);
    expect_circle(site({4, 10}, 2), site({-2, 10}, 1), site({-4, 0, -4, 20}, 0), 1.0, 14.0, 6.0);
    expect_circle(site({6, 2}, 3), reversed({1, 0, 7, 0}, 2), site({-2, 4, 10, 4}, 0), 4.0, 2.0, 6.0);
    expect_no_circle(site({1, 0}, 1), site({-2, 4, 10, 4}, 0), reversed({1, 0, 7, 0}, 2));
    expect_circle(reversed({1, 0, 7, 0}, 2), site({1, 0}, 1), site({-2, 4, 10, 4}, 0), 1.0, 2.0, 3.0);
    expect_no_circle(site({1, 1}, 2), site({-1, 0, 8, 12}, 0), reversed({-1, 2, 8, -10}, 1));
    expect_circle(reversed({-1, 2, 8, -10}, 1), site({1, 1}, 2), site({-1, 0, 8, 12}, 0), 6.0, 1.0, 11.0);
    expect_no_circle(site({1, 0}, 1), site({-6, 4, 0, 12}, 0), reversed({1, 0, 6, 0}, 2));
    expect_circle(reversed({1, 0, 6, 0}, 2), site({1, 0}, 1), site({-6, 4, 0, 12}, 0), 1.0, 5.0, 6.0);
    expect_no_circle(site({1, 0}, 1), site({0, 12, 8, 6}, 0), reversed({1, 0, 5, 0}, 2));
    expect_circle(reversed({1, 0, 5, 0}, 2), site({1, 0}, 1), site({0, 12, 8, 6}, 0), 1.0, 5.0, 6.0);
    expect_circle(reversed({0, 0, 4, 0}, 1), site({0, 0, 0, 4}, 0), site({0, 4, 4, 4}, 2), 2.0, 2.0, 4.0);
    expect_circle(reversed({1, 0, 41, 30}, 1), site({-39, 30, 1, 60}, 0), site({1, 60, 41, 30}, 2), 1.0, 30.0, 25.0);
    expect_circle(reversed({0, 0, 0, 10}, 2), site({-8, 10}, 0), site({-7, 14, -1, 14}, 1), -4.0, 10.0, 0.0);
    expect_no_circle(reversed({0, 0, 0, 10}, 2), site({-8, 10}, 0), site({-7, 15, -1, 15}, 1));
    expect_circle(reversed({0, 0, 0, 10}, 2), reversed({-7, -4, -1, -4}, 1), site({-8, 0}, 0), -4.0, 0.0, 0.0);
    expect_no_circle(reversed({0, 0, 0, 10}, 2), reversed({-7, -5, -1, -5}, 1), site({-8, 0}, 0));
}
