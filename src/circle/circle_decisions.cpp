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
#include "voronoi2d/geometry.hpp"

#include <cmath>
#include <cstdint>
#include <memory>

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

class CirclePredicate::LazyExactCircle
{
public:
    explicit LazyExactCircle(const CircleEvent &circle) : circle_(circle) {}

    const CircleEvent &rounded() const
    {
        return circle_;
    }

    /**
     * @brief Returns the sign of (2 * center - origin) * (x, y).
     */
    int sign(std::int64_t x, std::int64_t y, std::int64_t origin_x, std::int64_t origin_y)
    {
        if (!exact_) {
            exact_ = std::make_unique<ExactData>(circle_);
        }

        return exact_->circle.sign(2 * x, 2 * y, 0,
                                   OneCircleNumbers::Number(1, -(OneCircleInteger(origin_x) * OneCircleInteger(x) +
                                                                 OneCircleInteger(origin_y) * OneCircleInteger(y))));
    }

private:
    struct ExactData
    {
        explicit ExactData(const CircleEvent &circle) : circle(numbers, circle) {}

        OneCircleNumbers              numbers;
        ExactCircle<OneCircleNumbers> circle;
    };

    const CircleEvent         &circle_;
    std::unique_ptr<ExactData> exact_;
};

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

bool CirclePredicate::verify(CircleEvent &circle) const
{
    // An exact center never changes, also when only the right edge of the
    // circle is not accurate.
    if (circle.has_exact_center() || (circle.is_accurate() && CircleCheck::is_center_accurate(circle))) {
        return true;
    }

    circle.is_accurate(false);
    round_exactly(circle);
    return is_event(circle);
}

void CirclePredicate::round_exactly(CircleEvent &circle)
{
    OneCircleNumbers numbers;
    ExactCircle<OneCircleNumbers>(numbers, circle).round(circle);
}

bool CirclePredicate::is_event(const CircleEvent &circle) const
{
    LazyExactCircle  exact(circle);
    const SiteEvent &site1 = circle.site(0);
    const SiteEvent &site2 = circle.site(1);
    const SiteEvent &site3 = circle.site(2);
    if (!site1.is_segment() && !site2.is_segment() && !site3.is_segment()) {
        return is_ordered(exact, site1, site2, site3);
    }

    // The circle is a single point in the common endpoint of two segments.
    // Either the arc of the endpoint has no space between them, or the space
    // between the segments ends there.
    const int corner = corner_index(circle);
    if (corner == 1) {
        return site1.to() == site3.from() && turn_of(site1.from(), site2.from(), site3.to()) == TurnType::Right;
    }

    if (corner >= 0) {
        const SiteEvent &segment1 = corner == 0 ? site2 : site1;
        const SiteEvent &segment2 = corner == 0 ? site3 : site2;
        return segment1.from() == segment2.to();
    }

    for (int i = 0; i < 3; ++i) {
        if (circle.site(i).is_segment() && !touches(exact, circle.site(i))) {
            return false;
        }
    }

    return is_ordered(exact, site1, site2, site3);
}

int CirclePredicate::compare_on_bisector(const CircleEvent &circle1,
                                         const CircleEvent &circle2,
                                         const SiteEvent   &site1,
                                         const SiteEvent   &site2) const
{
    const Direction direction = direction_of(site1, site2);
    const double    x         = static_cast<double>(direction.x);
    const double    y         = static_cast<double>(direction.y);
    const double    value     = (circle1.x() - circle2.x()) * x + (circle1.y() - circle2.y()) * y;
    const double    size      = (std::fabs(circle1.x()) + std::fabs(circle2.x())) * std::fabs(x) +
                                (std::fabs(circle1.y()) + std::fabs(circle2.y())) * std::fabs(y);
    const double    error =
        (CircleCheck::expected_error(circle1) + CircleCheck::expected_error(circle2)) * (std::fabs(x) + std::fabs(y));
    if (circle1.is_accurate() && circle2.is_accurate() && is_certain(value, size, error)) {
        return is_neg(value) ? -1 : 1;
    }

    if (circle1.has_exact_center() && circle2.has_exact_center()) {
        const double way_x = (circle1.x() - circle2.x()) * exact_scale;
        const double way_y = (circle1.y() - circle2.y()) * exact_scale;
        if (is_short(way_x) && is_short(way_y)) {
            return sign_of_way(way_x, way_y, direction.x, direction.y);
        }
    }

    return compare_exactly(circle1, circle2, direction);
}

Direction CirclePredicate::direction_of(const SiteEvent &site1, const SiteEvent &site2)
{
    if (!site1.is_segment() && !site2.is_segment()) {
        const Direction way = site2.from() - site1.from();
        return {way.y, -way.x};
    }

    const SiteEvent &segment = site1.is_segment() ? site1 : site2;
    const Direction  way     = segment.to() - segment.from();
    if (ends_in(site1, site2) || ends_in(site2, site1)) {
        return {way.y, -way.x};
    }

    return site1.is_segment() ? Direction{-way.x, -way.y} : way;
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

int CirclePredicate::compare_exactly(const CircleEvent &circle1, const CircleEvent &circle2, const Direction &direction)
{
    BisectorNumbers                    numbers;
    const ExactCircle<BisectorNumbers> exact1(numbers, circle1);
    const ExactCircle<BisectorNumbers> exact2(numbers, circle2);
    return exact1.compare(exact2, direction.x, direction.y, 0);
}

bool CirclePredicate::touches(LazyExactCircle &exact, const SiteEvent &site) const
{
    const CircleEvent &circle = exact.rounded();
    const Direction    way    = site.to() - site.from();
    // The circle has to be on the right side of the segment.
    if (sign_along(exact, way.y, -way.x, sum(site.from().x, site.from().x), sum(site.from().y, site.from().y)) <= 0) {
        return false;
    }

    for (int i = 0; i < 3; ++i) {
        const SiteEvent &other = circle.site(i);
        if (!other.is_segment() && (other.from() == site.from() || other.from() == site.to())) {
            return true;
        }
    }

    return sign_from(exact, site.from(), site) >= 0 && sign_from(exact, site.to(), site) <= 0;
}

int CirclePredicate::part_of_circle(LazyExactCircle &exact, const SiteEvent &site) const
{
    const CircleEvent &circle = exact.rounded();
    if (site.is_segment()) {
        if (is_vertical(site)) {
            return site.is_reversed() ? 0 : 2;
        }

        return site.is_reversed() ? 1 : 3;
    }

    // The circle touches a segment in the same place as its endpoint.
    for (int i = 0; i < 3; ++i) {
        if (ends_in(circle.site(i), site)) {
            return part_of_circle(exact, circle.site(i));
        }
    }

    const double way = circle.y() - static_cast<double>(site.from().y);
    if (circle.is_accurate() && std::fabs(way) > 2 * CircleCheck::expected_error(circle)) {
        return is_neg(way) ? 3 : 1;
    }

    const std::int64_t x      = sum(site.from().x, site.from().x);
    const std::int64_t y      = sum(site.from().y, site.from().y);
    const int          sign_y = sign_along(exact, 0, 1, x, y);
    if (sign_y) {
        return 2 - sign_y;
    }

    return sign_along(exact, 1, 0, x, y) > 0 ? 2 : 0;
}

bool CirclePredicate::is_ordered(LazyExactCircle &exact,
                                 const SiteEvent &site1,
                                 const SiteEvent &site2,
                                 const SiteEvent &site3) const
{
    // A segment and its endpoint touch the circle in the same place, so there
    // is nothing between them.
    if (ends_in(site1, site3) || ends_in(site3, site1)) {
        return false;
    }

    const int part1 = part_of_circle(exact, site1);
    const int part2 = part_of_circle(exact, site2);
    const int part3 = part_of_circle(exact, site3);
    // For the last point, the right point is the end of the way.
    const int last_part = part3 || site3.is_segment() ? part3 : 4;
    return is_ordered(exact, site1, part1, site2, part2) && is_ordered(exact, site2, part2, site3, last_part);
}

bool CirclePredicate::is_ordered(
    LazyExactCircle &exact, const SiteEvent &site1, int part1, const SiteEvent &site2, int part2) const
{
    if (part1 != part2) {
        return part1 < part2;
    }

    // A segment and its endpoint touch the circle in the same place. The
    // first endpoint is before the segment and the second one is after it.
    if (ends_in(site1, site2)) {
        return site1.to() == site2.from();
    }

    if (ends_in(site2, site1)) {
        return site2.from() == site1.from();
    }

    if (part1 != 1 && part1 != 3) {
        return true;
    }

    if (site1.is_segment() && site2.is_segment()) {
        return turn_of(site1.to() - site1.from(), site2.to() - site2.from()) != TurnType::Left;
    }

    if (site2.is_segment()) {
        return sign_from(exact, site1.from(), site2) >= 0;
    }

    if (site1.is_segment()) {
        return sign_from(exact, site2.from(), site1) <= 0;
    }

    // The center has to be on the right side of the way between the points.
    const Direction way = site2.from() - site1.from();
    return sign_along(exact, way.y, -way.x, sum(site1.from().x, site1.from().x), sum(site1.from().y, site1.from().y)) >=
           0;
}

int CirclePredicate::sign_from(LazyExactCircle &exact, const Point &point, const SiteEvent &site) const
{
    const Direction way = site.to() - site.from();
    return sign_along(exact, way.x, way.y, sum(point.x, point.x), sum(point.y, point.y));
}

int CirclePredicate::sign_along(
    LazyExactCircle &exact, std::int64_t x, std::int64_t y, std::int64_t origin_x, std::int64_t origin_y) const
{
    const CircleEvent &circle = exact.rounded();
    const double       x1     = 2.0 * circle.x() * static_cast<double>(x);
    const double       x2     = static_cast<double>(origin_x) * static_cast<double>(x);
    const double       y1     = 2.0 * circle.y() * static_cast<double>(y);
    const double       y2     = static_cast<double>(origin_y) * static_cast<double>(y);
    const double       value  = (x1 - x2) + (y1 - y2);
    const double       error  = 2.0 * CircleCheck::expected_error(circle) *
                                (std::fabs(static_cast<double>(x)) + std::fabs(static_cast<double>(y)));
    if (circle.is_accurate() &&
        is_certain(value, std::fabs(x1) + std::fabs(x2) + std::fabs(y1) + std::fabs(y2), error)) {
        return is_neg(value) ? -1 : 1;
    }

    if (circle.has_exact_center()) {
        const double way_x = circle.x() * exact_scale - static_cast<double>(origin_x) * (exact_scale / 2);
        const double way_y = circle.y() * exact_scale - static_cast<double>(origin_y) * (exact_scale / 2);
        if (is_short(way_x) && is_short(way_y)) {
            return sign_of_way(way_x, way_y, x, y);
        }
    }

    return exact.sign(x, y, origin_x, origin_y);
}

} // namespace voronoi2d::detail
