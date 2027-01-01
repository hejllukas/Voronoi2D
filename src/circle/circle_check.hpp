// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#pragma once

#include "circle/circle_event.hpp"
#include "geometry/site.hpp"
#include "numeric/cross_product.hpp"
#include "numeric/double_double.hpp"

#include <cmath>
#include <limits>
#include <type_traits>

namespace voronoi2d::detail {
/**
 * @brief Makes a circle more accurate and checks it, no matter how it was calculated.
 *
 * The center is the solution of two equations, for example that all three sites are equally far. One step of the Newton
 * method tells how far the exact solution is, and the contraction theorem proves that it is really there.
 */
class CircleCheck
{
public:
    struct CircleCenter
    {
        DoubleDouble x, y;
    };

    /**
     * @brief Moves the center to the exact one and rounds it into the circle, also with the right edge.
     *
     * One step of the Newton method is usually enough. More of them are needed when a coordinate is almost zero or when
     * two sites are almost parallel. Returns false if a rounded number may be inaccurate.
     */
    [[nodiscard]] static bool refine(CircleCenter center, CircleEvent &circle);

    /**
     * @brief Rounds a center that was calculated in double-double.
     *
     * That is needed for huge circles, where the error of both coordinates together says too little about the smaller
     * one. Returns false if the center is not accurate.
     */
    [[nodiscard]] static bool round_precise(CircleCenter center, CircleEvent &circle);

    /**
     * @brief The filters expect that the error of both coordinates is not larger.
     */
    static double expected_error(const CircleEvent &circle)
    {
        return 0x1p-46 * (std::fabs(circle.x()) + std::fabs(circle.y())) + 0x1p-60;
    }

    /**
     * @brief Returns true if the center is as accurate as the filters expect.
     *
     * The result is false also when it is not possible to tell.
     */
    static bool is_center_accurate(const CircleEvent &circle)
    {
        return circle.has_exact_center() || center_error<double>(circle) <= expected_error(circle) ||
               center_error<DoubleDouble>(circle) <= expected_error(circle);
    }

    /**
     * @brief The same for the right edge, its relative error has to be below 2^-47.
     */
    static bool is_edge_accurate(const CircleEvent &circle);

    /**
     * @brief Calculates the right edge with about 30 digits from the sites and the largest error of it.
     *
     * When the Newton method can't tell the error, the edge stays as it is. The formation of the circle left it
     * accurate enough for the larger error, also when the center comes from exact numbers.
     */
    static void refine_edge(CircleEvent &circle);

    /**
     * @brief Compares the right edges of two circles.
     *
     * The result is zero when their digits are not enough or when refine_edge() was not used.
     */
    static int compare_edges(const CircleEvent &circle1, const CircleEvent &circle2);

private:
    /**
     * @brief One step of the Newton method and the largest error after it.
     */
    struct Correction
    {
        double x = 0, y = 0, error = std::numeric_limits<double>::infinity();
    };

    /**
     * @brief Returns the sum of the absolute values of both coordinates.
     */
    static double size_of(const CircleCenter &center)
    {
        return std::fabs(static_cast<double>(center.x)) + std::fabs(static_cast<double>(center.y));
    }

    /**
     * @brief A coordinate that can't be told from zero is zero.
     */
    static DoubleDouble without_noise(const DoubleDouble &value, double error, double size)
    {
        return std::fabs(static_cast<double>(value)) <= error && error <= 0x1p-90 * size ? DoubleDouble(0.) : value;
    }

    /**
     * @brief Returns true if the relative error is small enough for a rounded coordinate.
     */
    static bool is_accurate(const DoubleDouble &value, double error, double size);

    /**
     * @brief Returns false if the right edge is not accurate.
     */
    [[nodiscard]] static bool round(const CircleCenter &center, double error, CircleEvent &circle);

    static constexpr double error_of(const double &)
    {
        return 0x1p-53;
    }

    static constexpr double error_of(const DoubleDouble &)
    {
        return 0x1p-102;
    }

    /**
     * @brief A function of the center with its gradient.
     *
     * The gradient changes at most by the curvature multiplied by the way, if the way is short enough.
     */
    template<typename T>
    struct Equation
    {
        T      value;
        double error;
        double x, y;
        double curvature;

        Equation operator-(const Equation &that) const
        {
            return {value - that.value, error + that.error, x - that.x, y - that.y, curvature + that.curvature};
        }
    };

    /**
     * @brief Returns the distance of the site.
     *
     * For a segment it is the distance of its line, and it is positive on the right side.
     */
    template<typename T, typename Position>
    static Equation<T> distance_of(const Position &center, const SiteEvent &site)
    {
        const T way_x = center.x - T(static_cast<double>(site.from().x));
        const T way_y = center.y - T(static_cast<double>(site.from().y));
        if (site.is_segment()) {
            return projection(way_x, way_y, static_cast<double>(site.to().y) - static_cast<double>(site.from().y),
                              static_cast<double>(site.from().x) - static_cast<double>(site.to().x));
        }

        const T      distance = get_sqrt(way_x * way_x + way_y * way_y);
        const double value    = static_cast<double>(distance);
        return {distance, 4 * error_of(T()) * value, static_cast<double>(way_x) / value,
                static_cast<double>(way_y) / value, 2 / value};
    }

    /**
     * @brief The way along the direction (a, b).
     */
    template<typename T>
    static Equation<T> projection(const T &way_x, const T &way_y, double a, double b)
    {
        const T      part_x         = way_x * T(a);
        const T      part_y         = way_y * T(b);
        const T      length         = get_sqrt(T(a) * T(a) + T(b) * T(b));
        const double rounded_length = static_cast<double>(length);
        return {(part_x + part_y) / length,
                8 * error_of(T()) * (std::fabs(static_cast<double>(part_x)) + std::fabs(static_cast<double>(part_y))) /
                    rounded_length,
                a / rounded_length, b / rounded_length, 0};
    }

    /**
     * @brief Returns the largest distance of the exact center from the rounded one, or infinity.
     */
    template<typename T>
    static double center_error(const CircleEvent &circle)
    {
        const struct
        {
            T x, y;
        } center = {T(circle.x()), T(circle.y())};

        return center_error(circle, center, nullptr);
    }

    /**
     * @brief The same for any center.
     *
     * It also calculates the step to the exact one.
     */
    template<typename Position>
    static double center_error(const CircleEvent &circle, const Position &center, Correction *step)
    {
        using T = std::remove_cvref_t<decltype(center.x)>;
        // A segment and its endpoint are equally far only on one line. There both
        // distances have the same gradient, so the line is the first equation.
        for (int i = 0; i < 3; ++i) {
            const SiteEvent &point = circle.site(i);
            if (point.is_segment()) {
                continue;
            }

            for (int j = 0; j < 3; ++j) {
                const SiteEvent &segment = circle.site(j);
                if (!segment.is_segment() || (segment.from() != point.from() && segment.to() != point.from())) {
                    continue;
                }

                const Equation<T> along =
                    projection(center.x - T(static_cast<double>(point.from().x)),
                               center.y - T(static_cast<double>(point.from().y)),
                               static_cast<double>(segment.to().x) - static_cast<double>(segment.from().x),
                               static_cast<double>(segment.to().y) - static_cast<double>(segment.from().y));
                const Equation<T> distance1 = distance_of<T>(center, segment);
                const Equation<T> distance2 = distance_of<T>(center, circle.site(3 - i - j));
                return solution_error(along, distance1 - distance2, false, step);
            }
        }

        const Equation<T> distance1 = distance_of<T>(center, circle.site(0));
        const Equation<T> distance2 = distance_of<T>(center, circle.site(1));
        const Equation<T> distance3 = distance_of<T>(center, circle.site(2));
        return solution_error(distance1 - distance2, distance2 - distance3, true, step);
    }

    /**
     * @brief Another circle may touch the sites in the opposite order.
     *
     * The sign of the determinant is the order of the sites on the circle.
     */
    template<typename T>
    static double solution_error(const Equation<T> &f, const Equation<T> &g, bool is_clockwise, Correction *correct)
    {
        const double determinant = f.x * g.y - f.y * g.x;
        if (!(is_clockwise ? determinant < 0 : determinant != 0)) {
            return std::numeric_limits<double>::infinity();
        }

        // The rounding error of the determinant is below 1.2 %, because the norm is
        // below 2^46 when the result is not infinity.
        const double inverse = 1.05 / std::fabs(determinant);
        const double norm    = inverse * (std::fabs(f.x) + std::fabs(f.y) + std::fabs(g.x) + std::fabs(g.y));
        const double f_value = static_cast<double>(f.value);
        const double g_value = static_cast<double>(g.value);
        const double step =
            inverse * (std::fabs(g.y * f_value - f.y * g_value) + std::fabs(f.x * g_value - g.x * f_value)) +
            norm * (f.error + g.error + 0x1p-50 * (std::fabs(f_value) + std::fabs(g_value)));
        const double error = 2.01 * step;
        // The gradients may change only a little, so that a step halves the way.
        const double change = 2 * norm * ((f.curvature + g.curvature) * error + 0x1p-48);
        if (!(change <= 0.5)) {
            return std::numeric_limits<double>::infinity();
        }

        if (correct) {
            correct->x = (g.y * f_value - f.y * g_value) / determinant;
            correct->y = (f.x * g_value - g.x * f_value) / determinant;
            // The step makes the distance from the exact center this times shorter.
            correct->error = 1.01 * (change * error + norm * (f.error + g.error));
        }

        return error;
    }
};
} // namespace voronoi2d::detail
