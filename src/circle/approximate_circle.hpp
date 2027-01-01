// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#pragma once

#include "circle/circle_check.hpp"
#include "circle/circle_event.hpp"
#include "geometry/site.hpp"
#include "numeric/cross_product.hpp"
#include "numeric/double_double.hpp"

#include <cstdint>

namespace voronoi2d::detail {
/**
 * @brief Calculates the center of the circle that touches three sites clockwise.
 *
 * It is the formula of ExactCircle with rounded numbers. The origin is in one of the sites, so far coordinates do not
 * make the result worse. Nothing is promised about the error, CircleCheck makes the center accurate.
 */
template<typename T>
class ApproximateCircle
{
public:
    using CircleCenter = CircleCheck::CircleCenter;

    /**
     * @brief Returns the center. Only the sites of the circle are used, not its coordinates.
     */
    static CircleCenter calculate(const CircleEvent &circle)
    {
        int point = -1;
        for (int i = 0; i < 3; ++i) {
            if (!circle.site(i).is_segment()) {
                point = i;
            }
        }

        const SiteEvent &origin = circle.site(point < 0 ? 0 : point);
        // The next sites clockwise.
        const Line u(circle.site((point + 1) % 3), origin);
        const Line v(circle.site((point + 2) % 3), origin);
        Fraction   center;
        if (point < 0) {
            center = touch_segments(u, v, Line(circle.site(2), origin));
        } else if (u.is_point && v.is_point) {
            center = touch_points(u, v);
        } else if (u.is_point) {
            center = touch_point_and_segment(u, v, false);
        } else if (v.is_point) {
            center = touch_point_and_segment(v, u, true);
        } else {
            center = touch_two_segments(u, v);
        }

        return {DoubleDouble(static_cast<double>(origin.from().x)) + DoubleDouble(center.x / center.denominator),
                DoubleDouble(static_cast<double>(origin.from().y)) + DoubleDouble(center.y / center.denominator)};
    }

private:
    /**
     * @brief A center before the division, relative to the origin.
     */
    struct Fraction
    {
        T x, y, denominator;
    };

    /**
     * @brief The circle satisfies a * x + b * y - s * r = c.
     */
    struct Line
    {
        Line(const SiteEvent &site, const SiteEvent &origin) : is_point(!site.is_segment())
        {
            const Direction place = site.from() - origin.from();
            const Direction way   = site.to() - site.from();
            way_x                 = is_point ? place.x : way.y;
            way_y                 = is_point ? place.y : -way.x;
            a                     = T(static_cast<double>(way_x));
            b                     = T(static_cast<double>(way_y));
            square                = a * a + b * b;
            s                     = is_point ? T(0.) : get_sqrt(square);
            c = is_point ? square * T(0.5) : robust_cross_product<T>(way_x, -way_y, place.y, place.x);
        }

        bool         is_point;
        std::int64_t way_x, way_y;
        T            a, b, s, c, square;
    };

    static T cross(const Line &u, const Line &v)
    {
        return robust_cross_product<T>(u.way_x, u.way_y, v.way_x, v.way_y);
    }

    static T dot(const Line &u, const Line &v)
    {
        return robust_cross_product<T>(u.way_x, -u.way_y, v.way_y, v.way_x);
    }

    /**
     * @brief Returns the square root, and zero for a number that only rounding moved below it.
     */
    static T root_of(const T &value)
    {
        return is_neg(static_cast<double>(value)) ? T(0.) : get_sqrt(value);
    }

    /**
     * @brief Three segments, by Cramer's rule. The first one starts in the origin.
     */
    static Fraction touch_segments(const Line &u, const Line &v, const Line &w)
    {
        return {v.c * (w.s * u.b - u.s * w.b) + w.c * (u.s * v.b - v.s * u.b),
                v.c * (u.s * w.a - w.s * u.a) + w.c * (v.s * u.a - u.s * v.a),
                -(u.s * cross(v, w) + v.s * cross(w, u) + w.s * cross(u, v))};
    }

    /**
     * @brief Three points, the third one is the origin.
     */
    static Fraction touch_points(const Line &u, const Line &v)
    {
        return {u.c * v.b - v.c * u.b, v.c * u.a - u.c * v.a, cross(u, v)};
    }

    /**
     * @brief Two segments, the point is the origin.
     */
    static Fraction touch_two_segments(const Line &u, const Line &v)
    {
        T uv = dot(u, v);
        if (is_neg(static_cast<double>(uv))) {
            uv = uv - u.s * v.s;
        } else {
            // The same number without subtracting two similar ones.
            const T area = cross(u, v);
            uv           = -(area * area) / (uv + u.s * v.s);
        }

        const T root = root_of(T(-2.) * uv * u.c * v.c);
        return {uv * (v.c * u.a + u.c * v.a) + root * (u.s * v.b - v.s * u.b),
                uv * (v.c * u.b + u.c * v.b) + root * (v.s * u.a - u.s * v.a), uv * uv};
    }

    /**
     * @brief Two points and a segment, one of the points is the origin.
     */
    static Fraction touch_point_and_segment(const Line &point, const Line &segment, bool is_segment_first)
    {
        const T  uv = dot(point, segment);
        const T &c  = segment.c;
        if (is_zero(static_cast<double>(uv))) {
            // The middle of both points moved along the normal of the segment.
            const T middle = T(4.) * c * segment.square;
            const T way    = T(4.) * c * c - segment.square * point.square;
            return {middle * point.a + way * segment.a, middle * point.b + way * segment.b, T(8.) * c * segment.square};
        }

        T root = segment.s * root_of(point.square * c * (c - uv));
        if (is_segment_first) {
            root = -root;
        }

        const T way = uv * point.c - point.square * c;
        return {uv * c * point.a + way * segment.a + root * point.b,
                uv * c * point.b + way * segment.b - root * point.a, uv * uv};
    }
};
} // namespace voronoi2d::detail
