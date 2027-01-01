// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#include "circle/circle_check.hpp"

#include "circle/circle_event.hpp"
#include "numeric/double_double.hpp"

#include <cmath>
#include <limits>

namespace voronoi2d::detail {

bool CircleCheck::refine(CircleCenter center, CircleEvent &circle)
{
    for (int i = 0; i < 3; ++i) {
        Correction step;
        center_error(circle, center, &step);
        if (!(step.error < std::numeric_limits<double>::infinity())) {
            return false;
        }

        center.x          = center.x - DoubleDouble(step.x);
        center.y          = center.y - DoubleDouble(step.y);
        const double size = size_of(center);
        center.x          = without_noise(center.x, step.error, size);
        center.y          = without_noise(center.y, step.error, size);
        if (is_accurate(center.x, step.error, size) && is_accurate(center.y, step.error, size)) {
            return round(center, step.error, circle);
        }
    }

    return false;
}

bool CircleCheck::round_precise(CircleCenter center, CircleEvent &circle)
{
    const double size = size_of(center);
    center.x          = without_noise(center.x, 0x1p-90 * size, size);
    center.y          = without_noise(center.y, 0x1p-90 * size, size);
    return round(center, 0, circle) && is_center_accurate(circle);
}

bool CircleCheck::is_edge_accurate(const CircleEvent &circle)
{
    const double                 error  = circle.has_exact_center() ? 0 : center_error<DoubleDouble>(circle);
    const CircleCenter           center = {DoubleDouble(circle.x()), DoubleDouble(circle.y())};
    const Equation<DoubleDouble> radius = distance_of<DoubleDouble>(center, circle.site(0));
    const double                 difference =
        static_cast<double>(DoubleDouble(circle.x()) + radius.value - DoubleDouble(circle.rightmost_x()));
    return 1.01 * std::fabs(difference) + 2 * error + radius.error <= 0x1p-47 * std::fabs(circle.rightmost_x());
}

void CircleCheck::refine_edge(CircleEvent &circle)
{
    circle.rightmost_x_error(
        static_cast<float>(1.01 * (2 * expected_error(circle) + 0x1p-46 * std::fabs(circle.rightmost_x()))));
    CircleCenter center = {DoubleDouble(circle.x()), DoubleDouble(circle.y())};
    double       error  = 0;
    for (int i = 0; i < 2 && !circle.has_exact_center(); ++i) {
        Correction step;
        center_error(circle, center, &step);
        if (!(step.error < std::numeric_limits<double>::infinity())) {
            return;
        }

        center.x = center.x - DoubleDouble(step.x);
        center.y = center.y - DoubleDouble(step.y);
        error    = step.error;
    }

    const Equation<DoubleDouble> radius = distance_of<DoubleDouble>(center, circle.site(0));
    const DoubleDouble           edge   = center.x + radius.value;
    error = 2 * error + radius.error + 0x1p-100 * (size_of(center) + static_cast<double>(radius.value));
    circle.rightmost_x(static_cast<double>(edge), edge.rest());
    // The constant is for errors that are too small for the type.
    circle.rightmost_x_error(static_cast<float>(1.01 * error + 0x1p-110));
}

int CircleCheck::compare_edges(const CircleEvent &circle1, const CircleEvent &circle2)
{
    const double difference =
        (circle1.rightmost_x() - circle2.rightmost_x()) + (circle1.rightmost_x_rest() - circle2.rightmost_x_rest());
    if (!(std::fabs(difference) >
          static_cast<double>(circle1.rightmost_x_error()) + static_cast<double>(circle2.rightmost_x_error()))) {
        return 0;
    }

    return difference < 0 ? -1 : 1;
}

bool CircleCheck::is_accurate(const DoubleDouble &value, double error, double size)
{
    const double rounded = static_cast<double>(value);
    return error <= 0x1p-48 * std::fabs(rounded) || (rounded == 0 && error <= 0x1p-90 * size);
}

bool CircleCheck::round(const CircleCenter &center, double error, CircleEvent &circle)
{
    const Equation<DoubleDouble> radius = distance_of<DoubleDouble>(center, circle.site(0));
    circle.x(static_cast<double>(center.x));
    circle.y(static_cast<double>(center.y));
    const DoubleDouble edge = center.x + radius.value;
    circle.rightmost_x(static_cast<double>(edge), edge.rest());
    return 2 * error + radius.error <= 0x1p-48 * std::fabs(circle.rightmost_x());
}

} // namespace voronoi2d::detail
