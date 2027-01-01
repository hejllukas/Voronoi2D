// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#pragma once

#include "numeric/big_integer.hpp"
#include "numeric/exact_numbers.hpp"
#include "numeric/wide_exponent_double.hpp"
#include "voronoi2d/geometry.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace voronoi2d::detail {

/**
 * @brief Numbers for exact questions about one circle, about two circles on the same bisector and about any two
 * circles.
 *
 * They have at most 3, 5 and 6 roots and need 44, 172 and 617 chunks.
 */
using OneCircleInteger  = BigInteger<48>;
using OneCircleNumbers  = ExactNumbers<ShortVector<OneCircleInteger, 4>>;
using BisectorNumbers   = ExactNumbers<ShortVector<BigInteger<176>, 2>>;
using TwoCirclesNumbers = ExactNumbers<std::vector<BigInteger<624>>>;

/**
 * @brief The circle that touches three sites, with exact coordinates.
 *
 * The circle has to exist, see CirclePredicate::exists().
 *
 * A site is touched when a * x + b * y - s * r = c. For a segment it is the distance of its line, for a point it is the
 * distance of the point minus the distance of the origin, which is then another point of the circle.
 */
template<typename Numbers>
class ExactCircle
{
public:
    using Number  = typename Numbers::Number;
    using Integer = typename Numbers::Integer;

    /**
     * @brief The sites have to be clockwise on the circle.
     */
    template<typename Circle>
    ExactCircle(Numbers &numbers, const Circle &circle) : numbers_(numbers)
    {
        int point = -1;
        for (int i = 0; i < 3; ++i) {
            if (!circle.site(i).is_segment()) {
                point = i;
            }
        }

        has_point_ = point >= 0;
        root_ = radius_ = numbers_.integer(0);
        origin_x_       = circle.site(has_point_ ? point : 0).from().x;
        origin_y_       = circle.site(has_point_ ? point : 0).from().y;
        // The next sites clockwise.
        for (int i = 0; i < 3; ++i) {
            lines_[i] = line_of(circle.site((point + 1 + i) % 3));
        }

        if (has_point_) {
            touch_point();
        } else {
            touch_segments();
        }
    }

    /**
     * @brief Returns the sign of a * x + b * y + c * r + d.
     */
    int sign(std::int64_t a, std::int64_t b, std::int64_t c, const Number &d) const
    {
        return numbers_.sign(denominator_) *
               numbers_.sign(numbers_.add(expression(a, b, c), numbers_.multiply(denominator_, d)));
    }

    template<typename Circle>
    void round(Circle &circle) const
    {
        const WideExponentDouble denominator = numbers_.evaluate(denominator_);
        circle.x((numbers_.evaluate(expression(1, 0, 0)) / denominator).to_double());
        circle.y((numbers_.evaluate(expression(0, 1, 0)) / denominator).to_double());
        circle.rightmost_x((numbers_.evaluate(expression(1, 0, 1)) / denominator).to_double());
    }

    /**
     * @brief Compares the values of a * x + b * y + c * r.
     */
    int compare(const ExactCircle &that, std::int64_t a, std::int64_t b, std::int64_t c) const
    {
        return numbers_.sign(denominator_) * numbers_.sign(that.denominator_) *
               numbers_.sign(numbers_.subtract(numbers_.multiply(expression(a, b, c), that.denominator_),
                                               numbers_.multiply(that.expression(a, b, c), denominator_)));
    }

private:
    /**
     * @brief The equation of one site, see the class.
     */
    struct Line
    {
        std::int64_t a, b;
        Number       s, c;
        bool         is_point;
    };

    /**
     * @brief Returns a * x + b * y + c * r, multiplied by the denominator.
     */
    Number expression(std::int64_t a, std::int64_t b, std::int64_t c) const
    {
        const Line way    = {a, b, numbers_.integer(c), Number(), false};
        Number     result = numbers_.multiply(denominator_, product(a, b, origin_x_, origin_y_));
        if (!has_point_) {
            // Cramer's rule, developed along the column of the constants.
            for (int i = 0; i < 3; ++i) {
                result = numbers_.add(
                    result, numbers_.multiply(lines_[i].c, determinant(way, lines_[(i + 1) % 3], lines_[(i + 2) % 3])));
            }

            return result;
        }

        for (int i = 0; i < 2; ++i) {
            result = numbers_.add(result,
                                  numbers_.multiply(factors_[i], numbers_.add(product(a, b, lines_[i].a, lines_[i].b),
                                                                              numbers_.multiply(way.s, lines_[i].s))));
        }

        return numbers_.subtract(numbers_.add(result, numbers_.multiply(way.s, radius_)),
                                 numbers_.multiply(root_, determinant(way, lines_[0], lines_[1])));
    }

    template<typename Site>
    Line line_of(const Site &site)
    {
        const std::int64_t x = site.from().x - origin_x_;
        const std::int64_t y = site.from().y - origin_y_;
        if (!site.is_segment()) {
            return {2 * x, 2 * y, numbers_.integer(0), product(x, y, x, y), true};
        }

        const std::int64_t a = static_cast<std::int64_t>(site.to().y) - site.from().y;
        const std::int64_t b = static_cast<std::int64_t>(site.from().x) - site.to().x;
        return {a, b, numbers_.length(a, b), product(a, b, x, y), false};
    }

    /**
     * @brief Returns x1 * x2 + y1 * y2.
     */
    Number product(std::int64_t x1, std::int64_t y1, std::int64_t x2, std::int64_t y2) const
    {
        return Number(1, Integer(x1) * Integer(x2) + Integer(y1) * Integer(y2));
    }

    /**
     * @brief Returns the determinant of the rows (a, b, s) of the first line and (a, b, -s) of the other two.
     */
    Number determinant(const Line &way, const Line &u, const Line &v) const
    {
        return numbers_.add(numbers_.multiply(way.s, product(u.a, u.b, v.b, -v.a)),
                            numbers_.subtract(numbers_.multiply(u.s, product(way.a, way.b, v.b, -v.a)),
                                              numbers_.multiply(v.s, product(way.a, way.b, u.b, -u.a))));
    }

    /**
     * @brief Calculates the denominator for a circle that touches three segments.
     */
    void touch_segments()
    {
        denominator_ = numbers_.integer(0);
        for (int i = 0; i < 3; ++i) {
            const Line &u = lines_[(i + 1) % 3];
            const Line &v = lines_[(i + 2) % 3];
            denominator_ =
                numbers_.subtract(denominator_, numbers_.multiply(lines_[i].s, product(u.a, u.b, v.b, -v.a)));
        }
    }

    /**
     * @brief The origin is on the circle, so x * x + y * y = r * r.
     *
     * The solution is a combination of both lines and of the vector that is perpendicular to them, where the product of
     * two vectors is x1 * x2 + y1 * y2 - r1 * r2.
     */
    void touch_point()
    {
        const Line  &u    = lines_[0];
        const Line  &v    = lines_[1];
        const Number zero = numbers_.integer(0);
        const Number uu   = u.is_point ? product(u.a, u.b, u.a, u.b) : zero;
        const Number vv   = v.is_point ? product(v.a, v.b, v.a, v.b) : zero;
        const Number uv   = numbers_.subtract(product(u.a, u.b, v.a, v.b), numbers_.multiply(u.s, v.s));
        denominator_      = numbers_.subtract(numbers_.multiply(uu, vv), numbers_.multiply(uv, uv));
        if (!numbers_.sign(denominator_)) {
            touch_parallel(u.is_point ? 0 : 1);
            return;
        }

        factors_[0] = numbers_.subtract(numbers_.multiply(vv, u.c), numbers_.multiply(uv, v.c));
        factors_[1] = numbers_.subtract(numbers_.multiply(uu, v.c), numbers_.multiply(uv, u.c));
        // The sign of the root tells the order of the sites on the circle.
        root_ = numbers_.root(numbers_.add(numbers_.multiply(factors_[0], u.c), numbers_.multiply(factors_[1], v.c)));
        if (u.is_point != v.is_point) {
            root_ = numbers_.negate(root_);
        }
    }

    /**
     * @brief The segment is parallel to the way from the origin to the point.
     *
     * The center is the middle of the way moved by a multiple of the normal of the segment.
     */
    void touch_parallel(int point)
    {
        const Line  &u      = lines_[point];
        const Line  &v      = lines_[1 - point];
        const Number square = product(v.a, v.b, v.a, v.b);
        const Number c4     = numbers_.multiply(numbers_.integer(4), numbers_.multiply(v.c, v.c));
        factors_[point]     = numbers_.multiply(numbers_.integer(2), numbers_.multiply(v.c, square));
        factors_[1 - point] = numbers_.subtract(c4, numbers_.multiply(square, u.c));
        denominator_        = numbers_.multiply(numbers_.integer(4), factors_[point]);
        // The radius is not the same combination as the center.
        radius_ = numbers_.multiply(numbers_.integer(-2), numbers_.multiply(c4, v.s));
    }

    Numbers            &numbers_;
    bool                has_point_;
    std::int64_t        origin_x_, origin_y_;
    std::array<Line, 3> lines_;
    Number              denominator_;
    /// The solution for a circle through a point.
    std::array<Number, 2> factors_;
    Number                root_, radius_;
};
} // namespace voronoi2d::detail
