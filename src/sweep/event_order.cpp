// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "sweep/event_order.hpp"

#include "circle/circle_check.hpp"
#include "circle/circle_decisions.hpp"
#include "circle/circle_event.hpp"
#include "circle/exact_circle.hpp"
#include "geometry/site.hpp"
#include "geometry/turn.hpp"
#include "numeric/cross_product.hpp"

#include <cmath>
#include <cstdint>
#include <optional>

namespace voronoi2d::detail {

bool EventOrder::operator()(const SiteEvent &first, const SiteEvent &second) const
{
    if (first.from().x != second.from().x) {
        return first.from().x < second.from().x;
    }

    if (!first.is_segment()) {
        if (!second.is_segment()) {
            return first.from().y < second.from().y;
        }

        if (is_vertical(second)) {
            return first.from().y <= second.from().y;
        }

        return true;
    } else {
        if (is_vertical(second)) {
            if (is_vertical(first)) {
                return first.from().y < second.from().y;
            }

            return false;
        }

        if (is_vertical(first)) {
            return true;
        }

        if (first.from().y != second.from().y) {
            return first.from().y < second.from().y;
        }

        return turn_of(first.to(), first.from(), second.to()) == TurnType::Left;
    }
}

bool EventOrder::operator()(const CircleEvent &first, const CircleEvent &second) const
{
    if (is_exact_) {
        return compare(first, second) < 0;
    }

    if (first.rightmost_x() != second.rightmost_x()) {
        return first.rightmost_x() < second.rightmost_x();
    }

    if (first.rightmost_x_rest() != second.rightmost_x_rest()) {
        return first.rightmost_x_rest() < second.rightmost_x_rest();
    }

    return first.y() < second.y();
}

int EventOrder::compare(const CircleEvent &circle, std::int32_t x) const
{
    const int rounded_order = compare_ulps(circle.rightmost_x(), static_cast<double>(x), circle_ulps);
    if (circle.is_accurate() && rounded_order) {
        return rounded_order;
    }

    if (circle.has_exact_center()) {
        const double way = static_cast<double>(x) * exact_scale - circle.x() * exact_scale;
        if (is_neg(way)) {
            return 1;
        }

        if (way < 0x1p31) {
            const std::int64_t short_way = static_cast<std::int64_t>(way);
            return compare(square_of_radius(circle), short_way * short_way);
        }
    }

    // The circle touches a vertical segment from the left.
    for (int i = 0; i < 3; ++i) {
        const SiteEvent &site = circle.site(i);
        if (site.is_segment() && is_vertical(site) && site.is_reversed()) {
            return site.from().x < x ? -1 : site.from().x > x;
        }
    }

    return compare_exactly(circle, x);
}

int EventOrder::compare_exactly(const CircleEvent &circle, std::int32_t x)
{
    OneCircleNumbers numbers;
    return ExactCircle<OneCircleNumbers>(numbers, circle).sign(1, 0, 1, numbers.integer(-static_cast<std::int64_t>(x)));
}

int EventOrder::compare(const CircleEvent &first, const CircleEvent &second) const
{
    const int rounded_order = compare_ulps(first.rightmost_x(), second.rightmost_x(), 2 * circle_ulps);
    if (first.is_accurate() && second.is_accurate() && rounded_order) {
        return rounded_order;
    }

    if (first.has_exact_center() && second.has_exact_center()) {
        if (const std::optional<int> order = compare_exact_centers(first, second)) {
            if (*order) {
                return *order;
            }

            return first.y() != second.y() ? compare(first.y(), second.y()) : compare(second.x(), first.x());
        }
    }

    const int order = CircleCheck::compare_edges(first, second);
    if (order) {
        return order;
    }

    return compare_exactly(first, second);
}

int EventOrder::compare_exactly(const CircleEvent &first, const CircleEvent &second)
{
    TwoCirclesNumbers                    numbers;
    const ExactCircle<TwoCirclesNumbers> circle1(numbers, first);
    const ExactCircle<TwoCirclesNumbers> circle2(numbers, second);
    const int                            order_x = circle1.compare(circle2, 1, 0, 1);
    if (order_x) {
        return order_x;
    }

    const int order_y = circle1.compare(circle2, 0, 1, 0);
    return order_y ? order_y : circle2.compare(circle1, 1, 0, 0);
}

std::optional<int> EventOrder::compare_exact_centers(const CircleEvent &first, const CircleEvent &second)
{
    const double way = (second.x() - first.x()) * exact_scale;
    if (!(std::fabs(way) < 0x1p29)) {
        return std::nullopt;
    }

    const std::int64_t distance = static_cast<std::int64_t>(way);
    const std::int64_t square1  = square_of_radius(first);
    const std::int64_t square2  = square_of_radius(second);
    const std::int64_t radius1  = nearest_root(square1);
    const std::int64_t radius2  = nearest_root(square2);
    if (!distance) {
        return compare(square1, square2);
    }

    if (radius2 * radius2 == square2) {
        const std::int64_t sum = distance + radius2;
        return sum < 0 ? 1 : compare(square1, sum * sum);
    }

    if (radius1 * radius1 == square1) {
        const std::int64_t dif = radius1 - distance;
        return dif < 0 ? -1 : compare(dif * dif, square2);
    }

    return std::nullopt;
}

} // namespace voronoi2d::detail
