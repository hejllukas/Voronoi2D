// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#include "circle/circle_decisions.hpp"

#include "circle/circle_check.hpp"
#include "circle/circle_event.hpp"
#include "circle/exact_circle.hpp"
#include "geometry/site.hpp"
#include "geometry/turn.hpp"
#include "numeric/cross_product.hpp"
#include "numeric/double_double.hpp"

#include <cmath>
#include <cstdint>

namespace voronoi2d::detail {

ExactTouch::ExactTouch(double center_x, double center_y, const SiteEvent &site) : is_valid(false), x(0), y(0)
{
    const double way_x = static_cast<double>(site.from().x) * exact_scale - center_x;
    const double way_y = static_cast<double>(site.from().y) * exact_scale - center_y;
    const double limit = 0x1p29;
    if (!site.is_segment()) {
        if (std::fabs(way_x) < limit && std::fabs(way_y) < limit) {
            is_valid = true;
            x        = static_cast<std::int64_t>(way_x);
            y        = static_cast<std::int64_t>(way_y);
        }

        return;
    }

    const Direction    side = site.to() - site.from();
    const std::int64_t a    = side.y;
    const std::int64_t b    = -side.x;
    if (a && b && a != b && a != -b) {
        return;
    }

    // The shortest integer vector to the right side of the segment.
    const int    normal_x = is_pos(a) - is_neg(a);
    const int    normal_y = is_pos(b) - is_neg(b);
    const int    square   = normal_x * normal_x + normal_y * normal_y;
    const double way      = way_x * normal_x + way_y * normal_y;
    if (!(way <= 0 && way > -limit) || std::fmod(way, square) != 0) {
        return;
    }

    is_valid = true;
    x        = static_cast<std::int64_t>(way) / square * normal_x;
    y        = static_cast<std::int64_t>(way) / square * normal_y;
}

bool CirclePredicate::exists(const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3)
{
    if (site1.sorted_index() == site2.sorted_index() || site2.sorted_index() == site3.sorted_index() ||
        site1.sorted_index() == site3.sorted_index()) {
        return false;
    }

    if (!site1.is_segment() && !site2.is_segment() && !site3.is_segment()) {
        return turn_of(site1.from(), site2.from(), site3.from()) == TurnType::Right;
    }

    const SiteEvent *sites[] = {&site1, &site2, &site3};
    for (int i = 0; i < 3; ++i) {
        const SiteEvent &segment = *sites[i];
        if (!segment.is_segment()) {
            continue;
        }

        int points_on_line = 0;
        for (int j = 0; j < 3; ++j) {
            const SiteEvent &site = *sites[j];
            if (i == j) {
                continue;
            }

            if (site.is_segment()) {
                // Different lines with the same direction and the same side.
                const Direction way1 = segment.to() - segment.from();
                const Direction way2 = site.to() - site.from();
                if (turn_of(way1, way2) == TurnType::Straight && is_neg(way1.x) == is_neg(way2.x) &&
                    is_neg(way1.y) == is_neg(way2.y)) {
                    return false;
                }
            } else {
                const TurnType side = turn_of(segment.from(), segment.to(), site.from());
                if (side == TurnType::Left) {
                    return false;
                }

                if (side == TurnType::Straight) {
                    // The circle would touch the line outside of the segment.
                    if (site.from() != segment.from() && site.from() != segment.to()) {
                        return false;
                    }

                    ++points_on_line;
                }
            }
        }

        if (points_on_line == 2) {
            return false;
        }
    }

    return true;
}

bool CirclePredicate::set_exact_center(CircleEvent &circle)
{
    const double x     = std::floor(circle.x() * exact_scale + 0.5);
    const double y     = std::floor(circle.y() * exact_scale + 0.5);
    const double error = CircleCheck::expected_error(circle) * exact_scale;
    if (!(std::fabs(x - circle.x() * exact_scale) <= error && std::fabs(y - circle.y() * exact_scale) <= error &&
          std::fabs(x) <= 0x1p48 && std::fabs(y) <= 0x1p48)) {
        return false;
    }

    const ExactTouch   touch1(x, y, circle.site(0));
    const ExactTouch   touch2(x, y, circle.site(1));
    const ExactTouch   touch3(x, y, circle.site(2));
    const std::int64_t square = touch1.square();
    // Another circle may touch the sites in the opposite order.
    if (!touch1.is_valid || !touch2.is_valid || !touch3.is_valid || touch2.square() != square ||
        touch3.square() != square ||
        (touch2.x - touch1.x) * (touch3.y - touch1.y) - (touch2.y - touch1.y) * (touch3.x - touch1.x) > 0) {
        return false;
    }

    const DoubleDouble radius = get_sqrt(DoubleDouble(square));
    DoubleDouble       edge   = DoubleDouble(x) + radius;
    // The sum of numbers with different signs would be less accurate.
    if (is_neg(x) && x > -0x1p31) {
        const std::int64_t short_x = static_cast<std::int64_t>(x);
        edge                       = DoubleDouble(square - short_x * short_x) / (radius - DoubleDouble(x));
    }

    circle.x(x / exact_scale);
    circle.y(y / exact_scale);
    circle.rightmost_x(static_cast<double>(edge) / exact_scale, edge.rest() / exact_scale);
    circle.has_exact_center(true);
    return true;
}

void CirclePredicate::round_exactly(CircleEvent &circle)
{
    OneCircleNumbers numbers;
    ExactCircle<OneCircleNumbers>(numbers, circle).round(circle);
}

int CirclePredicate::corner_index(const CircleEvent &circle)
{
    for (int i = 0; i < 3; ++i) {
        const SiteEvent &corner = circle.site(i);
        if (ends_in(circle.site((i + 1) % 3), corner) && ends_in(circle.site((i + 2) % 3), corner)) {
            return i;
        }
    }

    return -1;
}

} // namespace voronoi2d::detail
