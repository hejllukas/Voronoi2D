// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include "circle/circle_event.hpp"
#include "geometry/site.hpp"
#include "numeric/big_integer.hpp"
#include "numeric/robust_fpt.hpp"
#include "numeric/ulp_comparison.hpp"
#include "numeric/wide_exponent_double.hpp"
#include "sweep/arc_boundary.hpp"
#include "voronoi2d/geometry.hpp"

#include <cstddef>
#include <cstdint>
#include <utility>

namespace voronoi2d::detail {

/// Rounded numbers that are at most so many steps apart count as equal.
inline constexpr unsigned int max_ulps = 64;

inline double to_double(double that)
{
    return that;
}

inline double to_double(const WideExponentDouble &that)
{
    return that.to_double();
}

template<std::size_t N>
double to_double(const BigInteger<N> &that)
{
    return that.to_double();
}

struct ToWideExponentDouble
{
    template<std::size_t N>
    WideExponentDouble operator()(const BigInteger<N> &that) const
    {
        const auto [mantissa, exponent] = that.mantissa_and_exponent();
        return WideExponentDouble(mantissa, exponent);
    }
};

// Compute robust cross_product: a1 * b2 - b1 * a2.
// It was mathematically proven that the result is correct
// with epsilon relative error equal to 1EPS.
inline double robust_cross_product(std::int64_t a1_, std::int64_t b1_, std::int64_t a2_, std::int64_t b2_)
{
    std::uint64_t a1 = static_cast<std::uint64_t>(is_neg(a1_) ? -a1_ : a1_);
    std::uint64_t b1 = static_cast<std::uint64_t>(is_neg(b1_) ? -b1_ : b1_);
    std::uint64_t a2 = static_cast<std::uint64_t>(is_neg(a2_) ? -a2_ : a2_);
    std::uint64_t b2 = static_cast<std::uint64_t>(is_neg(b2_) ? -b2_ : b2_);

    std::uint64_t l = a1 * b2;
    std::uint64_t r = b1 * a2;

    if (is_neg(a1_) ^ is_neg(b2_)) {
        if (is_neg(a2_) ^ is_neg(b1_)) {
            return (l > r) ? -static_cast<double>(l - r) : static_cast<double>(r - l);
        } else {
            return -static_cast<double>(l + r);
        }
    } else {
        if (is_neg(a2_) ^ is_neg(b1_)) {
            return static_cast<double>(l + r);
        } else {
            return (l < r) ? -static_cast<double>(r - l) : static_cast<double>(l - r);
        }
    }
}

/**
 * @brief The way from the first vector to the second one.
 *
 * Right is clockwise.
 */
enum class TurnType {
    Right    = -1,
    Straight = 0,
    Left     = 1
};

inline bool is_vertical(const Point &point1, const Point &point2)
{
    return point1.x == point2.x;
}

/**
 * @brief Tells whether the site is a vertical segment or a point.
 */
inline bool is_vertical(const SiteEvent &site)
{
    return is_vertical(site.from(), site.to());
}

/**
 * @brief Returns the turn for the cross product of two vectors.
 */
template<typename T>
TurnType turn_of(T value)
{
    if (is_zero(value)) {
        return TurnType::Straight;
    }

    return is_neg(value) ? TurnType::Right : TurnType::Left;
}

/**
 * @brief Returns the turn from the vector (x1, y1) to (x2, y2).
 */
inline TurnType turn_of(std::int64_t x1, std::int64_t y1, std::int64_t x2, std::int64_t y2)
{
    return turn_of(robust_cross_product(x1, y1, x2, y2));
}

/**
 * @brief Returns the turn in the middle point on the way through three points.
 */
inline TurnType turn_of(const Point &point1, const Point &point2, const Point &point3)
{
    return turn_of(static_cast<std::int64_t>(point1.x) - point2.x, static_cast<std::int64_t>(point1.y) - point2.y,
                   static_cast<std::int64_t>(point2.x) - point3.x, static_cast<std::int64_t>(point2.y) - point3.y);
}

/**
 * @brief The order in which the sweepline gets to points, from the left and for the same x from below.
 */
class PointOrder
{
public:
    bool operator()(const Point &first, const Point &second) const
    {
        if (first.x == second.x) {
            return first.y < second.y;
        }

        return first.x < second.x;
    }
};

// The order in which the sweepline gets to the sites and circles.
class EventOrder
{
public:
    bool operator()(const SiteEvent &lhs, const SiteEvent &rhs) const
    {
        if (lhs.from().x != rhs.from().x) {
            return lhs.from().x < rhs.from().x;
        }
        if (!lhs.is_segment()) {
            if (!rhs.is_segment()) {
                return lhs.from().y < rhs.from().y;
            }
            if (is_vertical(rhs)) {
                return lhs.from().y <= rhs.from().y;
            }
            return true;
        } else {
            if (is_vertical(rhs)) {
                if (is_vertical(lhs)) {
                    return lhs.from().y < rhs.from().y;
                }
                return false;
            }
            if (is_vertical(lhs)) {
                return true;
            }
            if (lhs.from().y != rhs.from().y) {
                return lhs.from().y < rhs.from().y;
            }
            return turn_of(lhs.to(), lhs.from(), rhs.to()) == TurnType::Left;
        }
    }

    bool operator()(const SiteEvent &lhs, const CircleEvent &rhs) const
    {
        int xCmp = compare_ulps(to_double(lhs.from().x), to_double(rhs.rightmost_x()), max_ulps);
        return xCmp < 0;
    }

    bool operator()(const CircleEvent &lhs, const SiteEvent &rhs) const
    {
        int xCmp = compare_ulps(to_double(lhs.rightmost_x()), to_double(rhs.from().x), max_ulps);
        return xCmp < 0;
    }

    bool operator()(const CircleEvent &lhs, const CircleEvent &rhs) const
    {
        if (lhs.rightmost_x() != rhs.rightmost_x()) {
            return lhs.rightmost_x() < rhs.rightmost_x();
        }
        return lhs.y() < rhs.y();
    }

private:
    UlpComparison compare_ulps;
};

// Decides which of two neighboring arcs a horizontal ray from a new site hits.
class HitsRightArc
{
public:
    // Returns true if a horizontal line going through a new site intersects
    // right arc at first, else returns false. If horizontal line goes
    // through intersection point of the given two arcs returns false also.
    bool operator()(const SiteEvent &left_site, const SiteEvent &right_site, const Point &new_point) const
    {
        if (!left_site.is_segment()) {
            if (!right_site.is_segment()) {
                return pp(left_site, right_site, new_point);
            } else {
                return ps(left_site, right_site, new_point, false);
            }
        } else {
            if (!right_site.is_segment()) {
                return ps(right_site, left_site, new_point, true);
            } else {
                return ss(left_site, right_site, new_point);
            }
        }
    }

private:
    // Represents the result of the epsilon robust predicate. If the
    // result is undefined some further processing is usually required.
    enum Answer {
        LESS      = -1,
        UNDEFINED = 0,
        MORE      = 1
    };

    // Robust predicate, avoids using high-precision libraries.
    // Returns true if a horizontal line going through the new point site
    // intersects right arc at first, else returns false. If horizontal line
    // goes through intersection point of the given two arcs returns false.
    bool pp(const SiteEvent &left_site, const SiteEvent &right_site, const Point &new_point) const
    {
        const Point &left_point  = left_site.from();
        const Point &right_point = right_site.from();
        if (left_point.x > right_point.x) {
            if (new_point.y <= left_point.y) {
                return false;
            }
        } else if (left_point.x < right_point.x) {
            if (new_point.y >= right_point.y) {
                return true;
            }
        } else {
            return static_cast<std::int64_t>(left_point.y) + static_cast<std::int64_t>(right_point.y) <
                   static_cast<std::int64_t>(new_point.y) * 2;
        }

        double dist1 = find_distance_to_point_arc(left_site, new_point);
        double dist2 = find_distance_to_point_arc(right_site, new_point);

        // The undefined ulp range is equal to 3EPS + 3EPS <= 6ULP.
        return dist1 < dist2;
    }

    bool ps(const SiteEvent &left_site, const SiteEvent &right_site, const Point &new_point, bool reverse_order) const
    {
        Answer fast_res = fast_ps(left_site, right_site, new_point, reverse_order);
        if (fast_res != UNDEFINED) {
            return fast_res == LESS;
        }

        double dist1 = find_distance_to_point_arc(left_site, new_point);
        double dist2 = find_distance_to_segment_arc(right_site, new_point);

        // The undefined ulp range is equal to 3EPS + 7EPS <= 10ULP.
        return reverse_order ^ (dist1 < dist2);
    }

    bool ss(const SiteEvent &left_site, const SiteEvent &right_site, const Point &new_point) const
    {
        // Handle temporary segment sites.
        if (left_site.sorted_index() == right_site.sorted_index()) {
            return turn_of(left_site.from(), left_site.to(), new_point) == TurnType::Left;
        }

        double dist1 = find_distance_to_segment_arc(left_site, new_point);
        double dist2 = find_distance_to_segment_arc(right_site, new_point);

        // The undefined ulp range is equal to 7EPS + 7EPS <= 14ULP.
        return dist1 < dist2;
    }

    double find_distance_to_point_arc(const SiteEvent &site, const Point &point) const
    {
        double dx = to_double(site.from().x) - to_double(point.x);
        double dy = to_double(site.from().y) - to_double(point.y);
        // The relative error is at most 3EPS.
        return (dx * dx + dy * dy) / (2.0 * dx);
    }

    double find_distance_to_segment_arc(const SiteEvent &site, const Point &point) const
    {
        if (is_vertical(site)) {
            return (to_double(site.from().x) - to_double(point.x)) * 0.5;
        } else {
            const Point &segment0 = site.from();
            const Point &segment1 = site.to();
            double       a1       = to_double(segment1.x) - to_double(segment0.x);
            double       b1       = to_double(segment1.y) - to_double(segment0.y);
            double       k        = get_sqrt(a1 * a1 + b1 * b1);
            // Avoid subtraction while computing k.
            if (!is_neg(b1)) {
                k = 1.0 / (b1 + k);
            } else {
                k = (k - b1) / (a1 * a1);
            }
            // The relative error is at most 7EPS.
            return k *
                   robust_cross_product(static_cast<std::int64_t>(segment1.x) - static_cast<std::int64_t>(segment0.x),
                                        static_cast<std::int64_t>(segment1.y) - static_cast<std::int64_t>(segment0.y),
                                        static_cast<std::int64_t>(point.x) - static_cast<std::int64_t>(segment0.x),
                                        static_cast<std::int64_t>(point.y) - static_cast<std::int64_t>(segment0.y));
        }
    }

    Answer fast_ps(const SiteEvent &left_site,
                   const SiteEvent &right_site,
                   const Point     &new_point,
                   bool             reverse_order) const
    {
        const Point &site_point    = left_site.from();
        const Point &segment_start = right_site.from();
        const Point &segment_end   = right_site.to();

        if (turn_of(segment_start, segment_end, new_point) != TurnType::Right) {
            return (!right_site.is_reversed()) ? LESS : MORE;
        }

        double dif_x = to_double(new_point.x) - to_double(site_point.x);
        double dif_y = to_double(new_point.y) - to_double(site_point.y);
        double a     = to_double(segment_end.x) - to_double(segment_start.x);
        double b     = to_double(segment_end.y) - to_double(segment_start.y);

        if (is_vertical(right_site)) {
            if (new_point.y < site_point.y && !reverse_order) {
                return MORE;
            } else if (new_point.y > site_point.y && reverse_order) {
                return LESS;
            }
            return UNDEFINED;
        } else {
            TurnType orientation =
                turn_of(static_cast<std::int64_t>(segment_end.x) - static_cast<std::int64_t>(segment_start.x),
                        static_cast<std::int64_t>(segment_end.y) - static_cast<std::int64_t>(segment_start.y),
                        static_cast<std::int64_t>(new_point.x) - static_cast<std::int64_t>(site_point.x),
                        static_cast<std::int64_t>(new_point.y) - static_cast<std::int64_t>(site_point.y));
            if (orientation == TurnType::Left) {
                if (!right_site.is_reversed()) {
                    return reverse_order ? LESS : UNDEFINED;
                }
                return reverse_order ? UNDEFINED : MORE;
            }
        }

        double fast_left_expr  = a * (dif_y + dif_x) * (dif_y - dif_x);
        double fast_right_expr = (2.0 * b) * dif_x * dif_y;
        int    expr_cmp        = compare_ulps(fast_left_expr, fast_right_expr, 4);
        if (expr_cmp != 0) {
            if ((expr_cmp > 0) ^ reverse_order) {
                return reverse_order ? LESS : MORE;
            }
            return UNDEFINED;
        }
        return UNDEFINED;
    }

private:
    UlpComparison compare_ulps;
};

// The order of two places in the beach line where neighboring arcs meet.
class BoundaryOrder
{
public:
    // Compares nodes in the balanced binary search tree. Nodes are
    // compared based on the y coordinates of the arcs intersection points.
    // Nodes with less y coordinate of the intersection point go first.
    // Comparison is only called during the new site events processing.
    // That's why one of the nodes will always lie on the sweepline and may
    // be represented as a straight horizontal line.
    bool operator()(const ArcBoundary &node1, const ArcBoundary &node2) const
    {
        // Get x coordinate of the rightmost site from both nodes.
        const SiteEvent &site1  = get_comparison_site(node1);
        const SiteEvent &site2  = get_comparison_site(node2);
        const Point     &point1 = get_comparison_point(site1);
        const Point     &point2 = get_comparison_point(site2);

        if (point1.x < point2.x) {
            // The second node contains a new site.
            return hits_right_arc_(node1.left_site(), node1.right_site(), point2);
        } else if (point1.x > point2.x) {
            // The first node contains a new site.
            return !hits_right_arc_(node2.left_site(), node2.right_site(), point1);
        } else {
            // This checks were evaluated experimentally.
            if (site1.sorted_index() == site2.sorted_index()) {
                // Both nodes are new (inserted during same site event processing).
                return get_comparison_y(node1) < get_comparison_y(node2);
            } else if (site1.sorted_index() < site2.sorted_index()) {
                std::pair<std::int32_t, int> y1 = get_comparison_y(node1, false);
                std::pair<std::int32_t, int> y2 = get_comparison_y(node2, true);
                if (y1.first != y2.first) {
                    return y1.first < y2.first;
                }
                return (!site1.is_segment()) ? (y1.second < 0) : false;
            } else {
                std::pair<std::int32_t, int> y1 = get_comparison_y(node1, true);
                std::pair<std::int32_t, int> y2 = get_comparison_y(node2, false);
                if (y1.first != y2.first) {
                    return y1.first < y2.first;
                }
                return (!site2.is_segment()) ? (y2.second > 0) : true;
            }
        }
    }

private:
    // Get the newer site.
    const SiteEvent &get_comparison_site(const ArcBoundary &node) const
    {
        if (node.left_site().sorted_index() > node.right_site().sorted_index()) {
            return node.left_site();
        }
        return node.right_site();
    }

    const Point &get_comparison_point(const SiteEvent &site) const
    {
        return point_order_(site.from(), site.to()) ? site.from() : site.to();
    }

    // Get comparison pair: y coordinate and direction of the newer site.
    std::pair<std::int32_t, int> get_comparison_y(const ArcBoundary &node, bool is_new_node = true) const
    {
        if (node.left_site().sorted_index() == node.right_site().sorted_index()) {
            return std::make_pair(node.left_site().from().y, 0);
        }
        if (node.left_site().sorted_index() > node.right_site().sorted_index()) {
            if (!is_new_node && node.left_site().is_segment() && is_vertical(node.left_site())) {
                return std::make_pair(node.left_site().from().y, 1);
            }
            return std::make_pair(node.left_site().to().y, 1);
        }
        return std::make_pair(node.right_site().from().y, -1);
    }

    PointOrder   point_order_;
    HitsRightArc hits_right_arc_;
};

// Tells whether there is a circle that touches the sites.
class CircleExistence
{
public:
    bool ppp(const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3) const
    {
        return turn_of(site1.from(), site2.from(), site3.from()) == TurnType::Right;
    }

    bool pps(const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3, int segment_index) const
    {
        if (segment_index != 2) {
            TurnType orient1 = turn_of(site1.from(), site2.from(), site3.from());
            TurnType orient2 = turn_of(site1.from(), site2.from(), site3.to());
            if (segment_index == 1 && site1.from().x >= site2.from().x) {
                if (orient1 != TurnType::Right) {
                    return false;
                }
            } else if (segment_index == 3 && site2.from().x >= site1.from().x) {
                if (orient2 != TurnType::Right) {
                    return false;
                }
            } else if (orient1 != TurnType::Right && orient2 != TurnType::Right) {
                return false;
            }
        } else {
            return (site3.from() != site1.from()) || (site3.to() != site2.from());
        }
        return true;
    }

    bool pss(const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3, int point_index) const
    {
        if (site2.sorted_index() == site3.sorted_index()) {
            return false;
        }
        if (point_index == 2) {
            if (!site2.is_reversed() && site3.is_reversed()) {
                return false;
            }
            if (site2.is_reversed() == site3.is_reversed() &&
                turn_of(site2.from(), site1.from(), site3.to()) != TurnType::Right) {
                return false;
            }
        }
        return true;
    }

    bool sss(const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3) const
    {
        return (site1.sorted_index() != site2.sorted_index()) && (site2.sorted_index() != site3.sorted_index());
    }
};

// Calculates the circle with long integers.
class ExactCircle
{
public:
    void ppp(const SiteEvent &site1,
             const SiteEvent &site2,
             const SiteEvent &site3,
             CircleEvent     &circle,
             bool             recompute_c_x         = true,
             bool             recompute_c_y         = true,
             bool             recompute_rightmost_x = true)
    {
        BigInteger<64> dif_x[3], dif_y[3], sum_x[2], sum_y[2];
        dif_x[0]              = static_cast<std::int64_t>(site1.from().x) - static_cast<std::int64_t>(site2.from().x);
        dif_x[1]              = static_cast<std::int64_t>(site2.from().x) - static_cast<std::int64_t>(site3.from().x);
        dif_x[2]              = static_cast<std::int64_t>(site1.from().x) - static_cast<std::int64_t>(site3.from().x);
        dif_y[0]              = static_cast<std::int64_t>(site1.from().y) - static_cast<std::int64_t>(site2.from().y);
        dif_y[1]              = static_cast<std::int64_t>(site2.from().y) - static_cast<std::int64_t>(site3.from().y);
        dif_y[2]              = static_cast<std::int64_t>(site1.from().y) - static_cast<std::int64_t>(site3.from().y);
        sum_x[0]              = static_cast<std::int64_t>(site1.from().x) + static_cast<std::int64_t>(site2.from().x);
        sum_x[1]              = static_cast<std::int64_t>(site2.from().x) + static_cast<std::int64_t>(site3.from().x);
        sum_y[0]              = static_cast<std::int64_t>(site1.from().y) + static_cast<std::int64_t>(site2.from().y);
        sum_y[1]              = static_cast<std::int64_t>(site2.from().y) + static_cast<std::int64_t>(site3.from().y);
        double inv_denom      = 0.5 / to_double(static_cast<BigInteger<64>>(dif_x[0] * dif_y[1] - dif_x[1] * dif_y[0]));
        BigInteger<64> numer1 = dif_x[0] * sum_x[0] + dif_y[0] * sum_y[0];
        BigInteger<64> numer2 = dif_x[1] * sum_x[1] + dif_y[1] * sum_y[1];

        if (recompute_c_x || recompute_rightmost_x) {
            BigInteger<64> c_x = numer1 * dif_y[1] - numer2 * dif_y[0];
            circle.x(to_double(c_x) * inv_denom);

            if (recompute_rightmost_x) {
                // Evaluate radius of the circle.
                BigInteger<64> sqr_r = (dif_x[0] * dif_x[0] + dif_y[0] * dif_y[0]) *
                                       (dif_x[1] * dif_x[1] + dif_y[1] * dif_y[1]) *
                                       (dif_x[2] * dif_x[2] + dif_y[2] * dif_y[2]);
                double         r     = get_sqrt(to_double(sqr_r));

                // If c_x >= 0 then rightmost_x = c_x + r,
                // else rightmost_x = (c_x * c_x - r * r) / (c_x - r).
                // To guarantee epsilon relative error.
                if (!is_neg(circle.x())) {
                    if (!is_neg(inv_denom)) {
                        circle.rightmost_x(circle.x() + r * inv_denom);
                    } else {
                        circle.rightmost_x(circle.x() - r * inv_denom);
                    }
                } else {
                    BigInteger<64> numer       = c_x * c_x - sqr_r;
                    double         rightmost_x = to_double(numer) * inv_denom / (to_double(c_x) + r);
                    circle.rightmost_x(rightmost_x);
                }
            }
        }

        if (recompute_c_y) {
            BigInteger<64> c_y = numer2 * dif_x[0] - numer1 * dif_x[1];
            circle.y(to_double(c_y) * inv_denom);
        }
    }

    // Recompute parameters of the circle event using high-precision library.
    void pps(const SiteEvent &site1,
             const SiteEvent &site2,
             const SiteEvent &site3,
             int              segment_index,
             CircleEvent     &c_event,
             bool             recompute_c_x         = true,
             bool             recompute_c_y         = true,
             bool             recompute_rightmost_x = true)
    {
        BigInteger<64> cA[4], cB[4];
        BigInteger<64> line_a   = static_cast<std::int64_t>(site3.to().y) - static_cast<std::int64_t>(site3.from().y);
        BigInteger<64> line_b   = static_cast<std::int64_t>(site3.from().x) - static_cast<std::int64_t>(site3.to().x);
        BigInteger<64> segm_len = line_a * line_a + line_b * line_b;
        BigInteger<64> vec_x    = static_cast<std::int64_t>(site2.from().y) - static_cast<std::int64_t>(site1.from().y);
        BigInteger<64> vec_y    = static_cast<std::int64_t>(site1.from().x) - static_cast<std::int64_t>(site2.from().x);
        BigInteger<64> sum_x    = static_cast<std::int64_t>(site1.from().x) + static_cast<std::int64_t>(site2.from().x);
        BigInteger<64> sum_y    = static_cast<std::int64_t>(site1.from().y) + static_cast<std::int64_t>(site2.from().y);
        BigInteger<64> teta     = line_a * vec_x + line_b * vec_y;
        BigInteger<64> denom    = vec_x * line_b - vec_y * line_a;

        BigInteger<64> dif0   = static_cast<std::int64_t>(site3.to().y) - static_cast<std::int64_t>(site1.from().y);
        BigInteger<64> dif1   = static_cast<std::int64_t>(site1.from().x) - static_cast<std::int64_t>(site3.to().x);
        BigInteger<64> A      = line_a * dif1 - line_b * dif0;
        dif0                  = static_cast<std::int64_t>(site3.to().y) - static_cast<std::int64_t>(site2.from().y);
        dif1                  = static_cast<std::int64_t>(site2.from().x) - static_cast<std::int64_t>(site3.to().x);
        BigInteger<64> B      = line_a * dif1 - line_b * dif0;
        BigInteger<64> sum_AB = A + B;

        if (is_zero(denom)) {
            BigInteger<64> numer = teta * teta - sum_AB * sum_AB;
            denom                = teta * sum_AB;
            cA[0]                = denom * sum_x * 2 + numer * vec_x;
            cB[0]                = segm_len;
            cA[1]                = denom * sum_AB * 2 + numer * teta;
            cB[1]                = 1;
            cA[2]                = denom * sum_y * 2 + numer * vec_y;
            double inv_denom     = 1.0 / to_double(denom);
            if (recompute_c_x) {
                c_event.x(0.25 * to_double(cA[0]) * inv_denom);
            }
            if (recompute_c_y) {
                c_event.y(0.25 * to_double(cA[2]) * inv_denom);
            }
            if (recompute_rightmost_x) {
                c_event.rightmost_x(0.25 * to_double(sqrt_expr_.eval2(cA, cB)) * inv_denom /
                                    get_sqrt(to_double(segm_len)));
            }
            return;
        }

        BigInteger<64> det           = (teta * teta + denom * denom) * A * B * 4;
        double         inv_denom_sqr = 1.0 / to_double(denom);
        inv_denom_sqr *= inv_denom_sqr;

        if (recompute_c_x || recompute_rightmost_x) {
            cA[0] = sum_x * denom * denom + teta * sum_AB * vec_x;
            cB[0] = 1;
            cA[1] = (segment_index == 2) ? -vec_x : vec_x;
            cB[1] = det;
            if (recompute_c_x) {
                c_event.x(0.5 * to_double(sqrt_expr_.eval2(cA, cB)) * inv_denom_sqr);
            }
        }

        if (recompute_c_y || recompute_rightmost_x) {
            cA[2] = sum_y * denom * denom + teta * sum_AB * vec_y;
            cB[2] = 1;
            cA[3] = (segment_index == 2) ? -vec_y : vec_y;
            cB[3] = det;
            if (recompute_c_y) {
                c_event.y(0.5 * to_double(sqrt_expr_.eval2(&cA[2], &cB[2])) * inv_denom_sqr);
            }
        }

        if (recompute_rightmost_x) {
            cB[0] = cB[0] * segm_len;
            cB[1] = cB[1] * segm_len;
            cA[2] = sum_AB * (denom * denom + teta * teta);
            cB[2] = 1;
            cA[3] = (segment_index == 2) ? -teta : teta;
            cB[3] = det;
            c_event.rightmost_x(0.5 * to_double(sqrt_expr_.eval4(cA, cB)) * inv_denom_sqr /
                                get_sqrt(to_double(segm_len)));
        }
    }

    // Recompute parameters of the circle event using high-precision library.
    void pss(const SiteEvent &site1,
             const SiteEvent &site2,
             const SiteEvent &site3,
             int              point_index,
             CircleEvent     &c_event,
             bool             recompute_c_x         = true,
             bool             recompute_c_y         = true,
             bool             recompute_rightmost_x = true)
    {
        BigInteger<64> a[2], b[2], c[2], cA[4], cB[4];
        const Point   &segm_start1 = site2.to();
        const Point   &segm_end1   = site2.from();
        const Point   &segm_start2 = site3.from();
        const Point   &segm_end2   = site3.to();
        a[0]                       = static_cast<std::int64_t>(segm_end1.x) - static_cast<std::int64_t>(segm_start1.x);
        b[0]                       = static_cast<std::int64_t>(segm_end1.y) - static_cast<std::int64_t>(segm_start1.y);
        a[1]                       = static_cast<std::int64_t>(segm_end2.x) - static_cast<std::int64_t>(segm_start2.x);
        b[1]                       = static_cast<std::int64_t>(segm_end2.y) - static_cast<std::int64_t>(segm_start2.y);
        BigInteger<64> orientation = a[1] * b[0] - a[0] * b[1];
        if (is_zero(orientation)) {
            double denom = 2.0 * to_double(static_cast<BigInteger<64>>(a[0] * a[0] + b[0] * b[0]));
            c[0] = b[0] * (static_cast<std::int64_t>(segm_start2.x) - static_cast<std::int64_t>(segm_start1.x)) -
                   a[0] * (static_cast<std::int64_t>(segm_start2.y) - static_cast<std::int64_t>(segm_start1.y));
            BigInteger<64> dx =
                a[0] * (static_cast<std::int64_t>(site1.from().y) - static_cast<std::int64_t>(segm_start1.y)) -
                b[0] * (static_cast<std::int64_t>(site1.from().x) - static_cast<std::int64_t>(segm_start1.x));
            BigInteger<64> dy =
                b[0] * (static_cast<std::int64_t>(site1.from().x) - static_cast<std::int64_t>(segm_start2.x)) -
                a[0] * (static_cast<std::int64_t>(site1.from().y) - static_cast<std::int64_t>(segm_start2.y));
            cB[0] = dx * dy;
            cB[1] = 1;

            if (recompute_c_y) {
                cA[0]      = b[0] * ((point_index == 2) ? 2 : -2);
                cA[1]      = a[0] * a[0] *
                                 (static_cast<std::int64_t>(segm_start1.y) + static_cast<std::int64_t>(segm_start2.y)) -
                             a[0] * b[0] *
                                 (static_cast<std::int64_t>(segm_start1.x) + static_cast<std::int64_t>(segm_start2.x) -
                                  static_cast<std::int64_t>(site1.from().x) * 2) +
                             b[0] * b[0] * (static_cast<std::int64_t>(site1.from().y) * 2);
                double c_y = to_double(sqrt_expr_.eval2(cA, cB));
                c_event.y(c_y / denom);
            }

            if (recompute_c_x || recompute_rightmost_x) {
                cA[0] = a[0] * ((point_index == 2) ? 2 : -2);
                cA[1] = b[0] * b[0] *
                            (static_cast<std::int64_t>(segm_start1.x) + static_cast<std::int64_t>(segm_start2.x)) -
                        a[0] * b[0] *
                            (static_cast<std::int64_t>(segm_start1.y) + static_cast<std::int64_t>(segm_start2.y) -
                             static_cast<std::int64_t>(site1.from().y) * 2) +
                        a[0] * a[0] * (static_cast<std::int64_t>(site1.from().x) * 2);

                if (recompute_c_x) {
                    double c_x = to_double(sqrt_expr_.eval2(cA, cB));
                    c_event.x(c_x / denom);
                }

                if (recompute_rightmost_x) {
                    cA[2]              = is_neg(c[0]) ? -c[0] : c[0];
                    cB[2]              = a[0] * a[0] + b[0] * b[0];
                    double rightmost_x = to_double(sqrt_expr_.eval3(cA, cB));
                    c_event.rightmost_x(rightmost_x / denom);
                }
            }
            return;
        }
        c[0]              = b[0] * segm_end1.x - a[0] * segm_end1.y;
        c[1]              = a[1] * segm_end2.y - b[1] * segm_end2.x;
        BigInteger<64> ix = a[0] * c[1] + a[1] * c[0];
        BigInteger<64> iy = b[0] * c[1] + b[1] * c[0];
        BigInteger<64> dx = ix - orientation * site1.from().x;
        BigInteger<64> dy = iy - orientation * site1.from().y;
        if (is_zero(dx) && is_zero(dy)) {
            double denom = to_double(orientation);
            double c_x   = to_double(ix) / denom;
            double c_y   = to_double(iy) / denom;
            c_event      = CircleEvent(c_x, c_y, c_x);
            return;
        }

        BigInteger<64> sign = ((point_index == 2) ? 1 : -1) * (is_neg(orientation) ? 1 : -1);
        cA[0]               = a[1] * -dx + b[1] * -dy;
        cA[1]               = a[0] * -dx + b[0] * -dy;
        cA[2]               = sign;
        cA[3]               = 0;
        cB[0]               = a[0] * a[0] + b[0] * b[0];
        cB[1]               = a[1] * a[1] + b[1] * b[1];
        cB[2]               = a[0] * a[1] + b[0] * b[1];
        cB[3]               = (a[0] * dy - b[0] * dx) * (a[1] * dy - b[1] * dx) * -2;
        double temp         = to_double(sqrt_expr_evaluator_pss4<BigInteger<64>, WideExponentDouble>(cA, cB));
        double denom        = temp * to_double(orientation);

        if (recompute_c_y) {
            cA[0]     = b[1] * (dx * dx + dy * dy) - iy * (dx * a[1] + dy * b[1]);
            cA[1]     = b[0] * (dx * dx + dy * dy) - iy * (dx * a[0] + dy * b[0]);
            cA[2]     = iy * sign;
            double cy = to_double(sqrt_expr_evaluator_pss4<BigInteger<64>, WideExponentDouble>(cA, cB));
            c_event.y(cy / denom);
        }

        if (recompute_c_x || recompute_rightmost_x) {
            cA[0] = a[1] * (dx * dx + dy * dy) - ix * (dx * a[1] + dy * b[1]);
            cA[1] = a[0] * (dx * dx + dy * dy) - ix * (dx * a[0] + dy * b[0]);
            cA[2] = ix * sign;

            if (recompute_c_x) {
                double cx = to_double(sqrt_expr_evaluator_pss4<BigInteger<64>, WideExponentDouble>(cA, cB));
                c_event.x(cx / denom);
            }

            if (recompute_rightmost_x) {
                cA[3]              = orientation * (dx * dx + dy * dy) * (is_neg(temp) ? -1 : 1);
                double rightmost_x = to_double(sqrt_expr_evaluator_pss4<BigInteger<64>, WideExponentDouble>(cA, cB));
                c_event.rightmost_x(rightmost_x / denom);
            }
        }
    }

    // Recompute parameters of the circle event using high-precision library.
    void sss(const SiteEvent &site1,
             const SiteEvent &site2,
             const SiteEvent &site3,
             CircleEvent     &c_event,
             bool             recompute_c_x         = true,
             bool             recompute_c_y         = true,
             bool             recompute_rightmost_x = true)
    {
        BigInteger<64> a[3], b[3], c[3], cA[4], cB[4];
        // cA - corresponds to the cross product.
        // cB - corresponds to the squared length.
        a[0] = static_cast<std::int64_t>(site1.to().x) - static_cast<std::int64_t>(site1.from().x);
        a[1] = static_cast<std::int64_t>(site2.to().x) - static_cast<std::int64_t>(site2.from().x);
        a[2] = static_cast<std::int64_t>(site3.to().x) - static_cast<std::int64_t>(site3.from().x);

        b[0] = static_cast<std::int64_t>(site1.to().y) - static_cast<std::int64_t>(site1.from().y);
        b[1] = static_cast<std::int64_t>(site2.to().y) - static_cast<std::int64_t>(site2.from().y);
        b[2] = static_cast<std::int64_t>(site3.to().y) - static_cast<std::int64_t>(site3.from().y);

        c[0] = static_cast<std::int64_t>(site1.from().x) * static_cast<std::int64_t>(site1.to().y) -
               static_cast<std::int64_t>(site1.from().y) * static_cast<std::int64_t>(site1.to().x);
        c[1] = static_cast<std::int64_t>(site2.from().x) * static_cast<std::int64_t>(site2.to().y) -
               static_cast<std::int64_t>(site2.from().y) * static_cast<std::int64_t>(site2.to().x);
        c[2] = static_cast<std::int64_t>(site3.from().x) * static_cast<std::int64_t>(site3.to().y) -
               static_cast<std::int64_t>(site3.from().y) * static_cast<std::int64_t>(site3.to().x);

        for (int i = 0; i < 3; ++i) {
            cB[i] = a[i] * a[i] + b[i] * b[i];
        }

        for (int i = 0; i < 3; ++i) {
            int j = (i + 1) % 3;
            int k = (i + 2) % 3;
            cA[i] = a[j] * b[k] - a[k] * b[j];
        }
        double denom = to_double(sqrt_expr_.eval3(cA, cB));

        if (recompute_c_y) {
            for (int i = 0; i < 3; ++i) {
                int j = (i + 1) % 3;
                int k = (i + 2) % 3;
                cA[i] = b[j] * c[k] - b[k] * c[j];
            }
            double c_y = to_double(sqrt_expr_.eval3(cA, cB));
            c_event.y(c_y / denom);
        }

        if (recompute_c_x || recompute_rightmost_x) {
            cA[3] = 0;
            for (int i = 0; i < 3; ++i) {
                int j = (i + 1) % 3;
                int k = (i + 2) % 3;
                cA[i] = a[j] * c[k] - a[k] * c[j];
                if (recompute_rightmost_x) {
                    cA[3] = cA[3] + cA[i] * b[i];
                }
            }

            if (recompute_c_x) {
                double c_x = to_double(sqrt_expr_.eval3(cA, cB));
                c_event.x(c_x / denom);
            }

            if (recompute_rightmost_x) {
                cB[3]              = 1;
                double rightmost_x = to_double(sqrt_expr_.eval4(cA, cB));
                c_event.rightmost_x(rightmost_x / denom);
            }
        }
    }

private:
    // Evaluates A[3] + A[0] * sqrt(B[0]) + A[1] * sqrt(B[1]) +
    //           A[2] * sqrt(B[3] * (sqrt(B[0] * B[1]) + B[2])).
    template<typename _int, typename _fpt>
    _fpt sqrt_expr_evaluator_pss4(_int *A, _int *B)
    {
        _int cA[4], cB[4];
        if (is_zero(A[3])) {
            _fpt lh = sqrt_expr_.eval2(A, B);
            cA[0]   = 1;
            cB[0]   = B[0] * B[1];
            cA[1]   = B[2];
            cB[1]   = 1;
            _fpt rh = sqrt_expr_.eval1(A + 2, B + 3) * get_sqrt(sqrt_expr_.eval2(cA, cB));
            if ((!is_neg(lh) && !is_neg(rh)) || (!is_pos(lh) && !is_pos(rh))) {
                return lh + rh;
            }
            cA[0]      = A[0] * A[0] * B[0] + A[1] * A[1] * B[1] - A[2] * A[2] * B[3] * B[2];
            cB[0]      = 1;
            cA[1]      = A[0] * A[1] * 2 - A[2] * A[2] * B[3];
            cB[1]      = B[0] * B[1];
            _fpt numer = sqrt_expr_.eval2(cA, cB);
            return numer / (lh - rh);
        }
        cA[0]   = 1;
        cB[0]   = B[0] * B[1];
        cA[1]   = B[2];
        cB[1]   = 1;
        _fpt rh = sqrt_expr_.eval1(A + 2, B + 3) * get_sqrt(sqrt_expr_.eval2(cA, cB));
        cA[0]   = A[0];
        cB[0]   = B[0];
        cA[1]   = A[1];
        cB[1]   = B[1];
        cA[2]   = A[3];
        cB[2]   = 1;
        _fpt lh = sqrt_expr_.eval3(cA, cB);
        if ((!is_neg(lh) && !is_neg(rh)) || (!is_pos(lh) && !is_pos(rh))) {
            return lh + rh;
        }
        cA[0]      = A[3] * A[0] * 2;
        cA[1]      = A[3] * A[1] * 2;
        cA[2]      = A[0] * A[0] * B[0] + A[1] * A[1] * B[1] + A[3] * A[3] - A[2] * A[2] * B[2] * B[3];
        cA[3]      = A[0] * A[1] * 2 - A[2] * A[2] * B[3];
        cB[3]      = B[0] * B[1];
        _fpt numer = sqrt_expr_evaluator_pss3<_int, _fpt>(cA, cB);
        return numer / (lh - rh);
    }

    template<typename _int, typename _fpt>
    // Evaluates A[0] * sqrt(B[0]) + A[1] * sqrt(B[1]) +
    //           A[2] + A[3] * sqrt(B[0] * B[1]).
    // B[3] = B[0] * B[1].
    _fpt sqrt_expr_evaluator_pss3(_int *A, _int *B)
    {
        _int cA[2], cB[2];
        _fpt lh = sqrt_expr_.eval2(A, B);
        _fpt rh = sqrt_expr_.eval2(A + 2, B + 2);
        if ((!is_neg(lh) && !is_neg(rh)) || (!is_pos(lh) && !is_pos(rh))) {
            return lh + rh;
        }
        cA[0]      = A[0] * A[0] * B[0] + A[1] * A[1] * B[1] - A[2] * A[2] - A[3] * A[3] * B[0] * B[1];
        cB[0]      = 1;
        cA[1]      = (A[0] * A[1] - A[2] * A[3]) * 2;
        cB[1]      = B[3];
        _fpt numer = sqrt_expr_.eval2(cA, cB);
        return numer / (lh - rh);
    }

    robust_sqrt_expr<BigInteger<64>, WideExponentDouble, ToWideExponentDouble> sqrt_expr_;
};

// Calculates the circle with rounded numbers, and uses the long integers only when the estimated error is large.
class RoundedCircle
{
public:
    void ppp(const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3, CircleEvent &c_event)
    {
        double dif_x1 = to_double(site1.from().x) - to_double(site2.from().x);
        double dif_x2 = to_double(site2.from().x) - to_double(site3.from().x);
        double dif_y1 = to_double(site1.from().y) - to_double(site2.from().y);
        double dif_y2 = to_double(site2.from().y) - to_double(site3.from().y);
        double orientation =
            robust_cross_product(static_cast<std::int64_t>(site1.from().x) - static_cast<std::int64_t>(site2.from().x),
                                 static_cast<std::int64_t>(site2.from().x) - static_cast<std::int64_t>(site3.from().x),
                                 static_cast<std::int64_t>(site1.from().y) - static_cast<std::int64_t>(site2.from().y),
                                 static_cast<std::int64_t>(site2.from().y) - static_cast<std::int64_t>(site3.from().y));
        robust_fpt<double>             inv_orientation(0.5 / orientation, 2.0);
        double                         sum_x1 = to_double(site1.from().x) + to_double(site2.from().x);
        double                         sum_x2 = to_double(site2.from().x) + to_double(site3.from().x);
        double                         sum_y1 = to_double(site1.from().y) + to_double(site2.from().y);
        double                         sum_y2 = to_double(site2.from().y) + to_double(site3.from().y);
        double                         dif_x3 = to_double(site1.from().x) - to_double(site3.from().x);
        double                         dif_y3 = to_double(site1.from().y) - to_double(site3.from().y);
        robust_dif<robust_fpt<double>> c_x, c_y;
        c_x += robust_fpt<double>(dif_x1 * sum_x1 * dif_y2, 2.0);
        c_x += robust_fpt<double>(dif_y1 * sum_y1 * dif_y2, 2.0);
        c_x -= robust_fpt<double>(dif_x2 * sum_x2 * dif_y1, 2.0);
        c_x -= robust_fpt<double>(dif_y2 * sum_y2 * dif_y1, 2.0);
        c_y += robust_fpt<double>(dif_x2 * sum_x2 * dif_x1, 2.0);
        c_y += robust_fpt<double>(dif_y2 * sum_y2 * dif_x1, 2.0);
        c_y -= robust_fpt<double>(dif_x1 * sum_x1 * dif_x2, 2.0);
        c_y -= robust_fpt<double>(dif_y1 * sum_y1 * dif_x2, 2.0);
        robust_dif<robust_fpt<double>> rightmost_x(c_x);
        rightmost_x -=
            robust_fpt<double>(get_sqrt((dif_x1 * dif_x1 + dif_y1 * dif_y1) * (dif_x2 * dif_x2 + dif_y2 * dif_y2) *
                                        (dif_x3 * dif_x3 + dif_y3 * dif_y3)),
                               5.0);
        c_event = CircleEvent(c_x.dif().fpv() * inv_orientation.fpv(), c_y.dif().fpv() * inv_orientation.fpv(),
                              rightmost_x.dif().fpv() * inv_orientation.fpv());
        bool recompute_c_x         = c_x.dif().ulp() > max_ulps;
        bool recompute_c_y         = c_y.dif().ulp() > max_ulps;
        bool recompute_rightmost_x = rightmost_x.dif().ulp() > max_ulps;
        if (recompute_c_x || recompute_c_y || recompute_rightmost_x) {
            exact_circle_.ppp(site1, site2, site3, c_event, recompute_c_x, recompute_c_y, recompute_rightmost_x);
        }
    }

    void pps(
        const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3, int segment_index, CircleEvent &c_event)
    {
        double             line_a = to_double(site3.to().y) - to_double(site3.from().y);
        double             line_b = to_double(site3.from().x) - to_double(site3.to().x);
        double             vec_x  = to_double(site2.from().y) - to_double(site1.from().y);
        double             vec_y  = to_double(site1.from().x) - to_double(site2.from().x);
        robust_fpt<double> teta(
            robust_cross_product(static_cast<std::int64_t>(site3.to().y) - static_cast<std::int64_t>(site3.from().y),
                                 static_cast<std::int64_t>(site3.from().x) - static_cast<std::int64_t>(site3.to().x),
                                 static_cast<std::int64_t>(site2.from().x) - static_cast<std::int64_t>(site1.from().x),
                                 static_cast<std::int64_t>(site2.from().y) - static_cast<std::int64_t>(site1.from().y)),
            1.0);
        robust_fpt<double> A(
            robust_cross_product(static_cast<std::int64_t>(site3.from().y) - static_cast<std::int64_t>(site3.to().y),
                                 static_cast<std::int64_t>(site3.from().x) - static_cast<std::int64_t>(site3.to().x),
                                 static_cast<std::int64_t>(site3.to().y) - static_cast<std::int64_t>(site1.from().y),
                                 static_cast<std::int64_t>(site3.to().x) - static_cast<std::int64_t>(site1.from().x)),
            1.0);
        robust_fpt<double> B(
            robust_cross_product(static_cast<std::int64_t>(site3.from().y) - static_cast<std::int64_t>(site3.to().y),
                                 static_cast<std::int64_t>(site3.from().x) - static_cast<std::int64_t>(site3.to().x),
                                 static_cast<std::int64_t>(site3.to().y) - static_cast<std::int64_t>(site2.from().y),
                                 static_cast<std::int64_t>(site3.to().x) - static_cast<std::int64_t>(site2.from().x)),
            1.0);
        robust_fpt<double> denom(
            robust_cross_product(static_cast<std::int64_t>(site1.from().y) - static_cast<std::int64_t>(site2.from().y),
                                 static_cast<std::int64_t>(site1.from().x) - static_cast<std::int64_t>(site2.from().x),
                                 static_cast<std::int64_t>(site3.to().y) - static_cast<std::int64_t>(site3.from().y),
                                 static_cast<std::int64_t>(site3.to().x) - static_cast<std::int64_t>(site3.from().x)),
            1.0);
        robust_fpt<double>             inv_segm_len(1.0 / get_sqrt(line_a * line_a + line_b * line_b), 3.0);
        robust_dif<robust_fpt<double>> t;
        if (turn_of(denom) == TurnType::Straight) {
            t += teta / (robust_fpt<double>(8.0) * A);
            t -= A / (robust_fpt<double>(2.0) * teta);
        } else {
            robust_fpt<double> det = ((teta * teta + denom * denom) * A * B).sqrt();
            if (segment_index == 2) {
                t -= det / (denom * denom);
            } else {
                t += det / (denom * denom);
            }
            t += teta * (A + B) / (robust_fpt<double>(2.0) * denom * denom);
        }
        robust_dif<robust_fpt<double>> c_x, c_y;
        c_x += robust_fpt<double>(0.5 * (to_double(site1.from().x) + to_double(site2.from().x)));
        c_x += robust_fpt<double>(vec_x) * t;
        c_y += robust_fpt<double>(0.5 * (to_double(site1.from().y) + to_double(site2.from().y)));
        c_y += robust_fpt<double>(vec_y) * t;
        robust_dif<robust_fpt<double>> r, rightmost_x(c_x);
        r -= robust_fpt<double>(line_a) * robust_fpt<double>(site3.from().x);
        r -= robust_fpt<double>(line_b) * robust_fpt<double>(site3.from().y);
        r += robust_fpt<double>(line_a) * c_x;
        r += robust_fpt<double>(line_b) * c_y;
        if (r.pos().fpv() < r.neg().fpv()) {
            r = -r;
        }
        rightmost_x += r * inv_segm_len;
        c_event                    = CircleEvent(c_x.dif().fpv(), c_y.dif().fpv(), rightmost_x.dif().fpv());
        bool recompute_c_x         = c_x.dif().ulp() > max_ulps;
        bool recompute_c_y         = c_y.dif().ulp() > max_ulps;
        bool recompute_rightmost_x = rightmost_x.dif().ulp() > max_ulps;
        if (recompute_c_x || recompute_c_y || recompute_rightmost_x) {
            exact_circle_.pps(site1, site2, site3, segment_index, c_event, recompute_c_x, recompute_c_y,
                              recompute_rightmost_x);
        }
    }

    void pss(
        const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3, int point_index, CircleEvent &c_event)
    {
        const Point       &segm_start1 = site2.to();
        const Point       &segm_end1   = site2.from();
        const Point       &segm_start2 = site3.from();
        const Point       &segm_end2   = site3.to();
        double             a1          = to_double(segm_end1.x) - to_double(segm_start1.x);
        double             b1          = to_double(segm_end1.y) - to_double(segm_start1.y);
        double             a2          = to_double(segm_end2.x) - to_double(segm_start2.x);
        double             b2          = to_double(segm_end2.y) - to_double(segm_start2.y);
        bool               recompute_c_x, recompute_c_y, recompute_rightmost_x;
        robust_fpt<double> orientation(
            robust_cross_product(static_cast<std::int64_t>(segm_end1.y) - static_cast<std::int64_t>(segm_start1.y),
                                 static_cast<std::int64_t>(segm_end1.x) - static_cast<std::int64_t>(segm_start1.x),
                                 static_cast<std::int64_t>(segm_end2.y) - static_cast<std::int64_t>(segm_start2.y),
                                 static_cast<std::int64_t>(segm_end2.x) - static_cast<std::int64_t>(segm_start2.x)),
            1.0);
        if (turn_of(orientation) == TurnType::Straight) {
            robust_fpt<double> a(a1 * a1 + b1 * b1, 2.0);
            robust_fpt<double> c(
                robust_cross_product(
                    static_cast<std::int64_t>(segm_end1.y) - static_cast<std::int64_t>(segm_start1.y),
                    static_cast<std::int64_t>(segm_end1.x) - static_cast<std::int64_t>(segm_start1.x),
                    static_cast<std::int64_t>(segm_start2.y) - static_cast<std::int64_t>(segm_start1.y),
                    static_cast<std::int64_t>(segm_start2.x) - static_cast<std::int64_t>(segm_start1.x)),
                1.0);
            robust_fpt<double> det(
                robust_cross_product(
                    static_cast<std::int64_t>(segm_end1.x) - static_cast<std::int64_t>(segm_start1.x),
                    static_cast<std::int64_t>(segm_end1.y) - static_cast<std::int64_t>(segm_start1.y),
                    static_cast<std::int64_t>(site1.from().x) - static_cast<std::int64_t>(segm_start1.x),
                    static_cast<std::int64_t>(site1.from().y) - static_cast<std::int64_t>(segm_start1.y)) *
                    robust_cross_product(
                        static_cast<std::int64_t>(segm_end1.y) - static_cast<std::int64_t>(segm_start1.y),
                        static_cast<std::int64_t>(segm_end1.x) - static_cast<std::int64_t>(segm_start1.x),
                        static_cast<std::int64_t>(site1.from().y) - static_cast<std::int64_t>(segm_start2.y),
                        static_cast<std::int64_t>(site1.from().x) - static_cast<std::int64_t>(segm_start2.x)),
                3.0);
            robust_dif<robust_fpt<double>> t;
            t -= robust_fpt<double>(a1) *
                 robust_fpt<double>((to_double(segm_start1.x) + to_double(segm_start2.x)) * 0.5 -
                                    to_double(site1.from().x));
            t -= robust_fpt<double>(b1) *
                 robust_fpt<double>((to_double(segm_start1.y) + to_double(segm_start2.y)) * 0.5 -
                                    to_double(site1.from().y));
            if (point_index == 2) {
                t += det.sqrt();
            } else {
                t -= det.sqrt();
            }
            t /= a;
            robust_dif<robust_fpt<double>> c_x, c_y;
            c_x += robust_fpt<double>(0.5 * (to_double(segm_start1.x) + to_double(segm_start2.x)));
            c_x += robust_fpt<double>(a1) * t;
            c_y += robust_fpt<double>(0.5 * (to_double(segm_start1.y) + to_double(segm_start2.y)));
            c_y += robust_fpt<double>(b1) * t;
            robust_dif<robust_fpt<double>> rightmost_x(c_x);
            if (is_neg(c)) {
                rightmost_x -= robust_fpt<double>(0.5) * c / a.sqrt();
            } else {
                rightmost_x += robust_fpt<double>(0.5) * c / a.sqrt();
            }
            recompute_c_x         = c_x.dif().ulp() > max_ulps;
            recompute_c_y         = c_y.dif().ulp() > max_ulps;
            recompute_rightmost_x = rightmost_x.dif().ulp() > max_ulps;
            c_event               = CircleEvent(c_x.dif().fpv(), c_y.dif().fpv(), rightmost_x.dif().fpv());
        } else {
            robust_fpt<double> sqr_sum1(get_sqrt(a1 * a1 + b1 * b1), 2.0);
            robust_fpt<double> sqr_sum2(get_sqrt(a2 * a2 + b2 * b2), 2.0);
            robust_fpt<double> a(
                robust_cross_product(static_cast<std::int64_t>(segm_end1.x) - static_cast<std::int64_t>(segm_start1.x),
                                     static_cast<std::int64_t>(segm_end1.y) - static_cast<std::int64_t>(segm_start1.y),
                                     static_cast<std::int64_t>(segm_start2.y) - static_cast<std::int64_t>(segm_end2.y),
                                     static_cast<std::int64_t>(segm_end2.x) - static_cast<std::int64_t>(segm_start2.x)),
                1.0);
            if (!is_neg(a)) {
                a += sqr_sum1 * sqr_sum2;
            } else {
                a = (orientation * orientation) / (sqr_sum1 * sqr_sum2 - a);
            }
            robust_fpt<double> or1(
                robust_cross_product(static_cast<std::int64_t>(segm_end1.y) - static_cast<std::int64_t>(segm_start1.y),
                                     static_cast<std::int64_t>(segm_end1.x) - static_cast<std::int64_t>(segm_start1.x),
                                     static_cast<std::int64_t>(segm_end1.y) - static_cast<std::int64_t>(site1.from().y),
                                     static_cast<std::int64_t>(segm_end1.x) -
                                         static_cast<std::int64_t>(site1.from().x)),
                1.0);
            robust_fpt<double> or2(
                robust_cross_product(static_cast<std::int64_t>(segm_end2.x) - static_cast<std::int64_t>(segm_start2.x),
                                     static_cast<std::int64_t>(segm_end2.y) - static_cast<std::int64_t>(segm_start2.y),
                                     static_cast<std::int64_t>(segm_end2.x) - static_cast<std::int64_t>(site1.from().x),
                                     static_cast<std::int64_t>(segm_end2.y) -
                                         static_cast<std::int64_t>(site1.from().y)),
                1.0);
            robust_fpt<double> det = robust_fpt<double>(2.0) * a * or1 * or2;
            robust_fpt<double> c1(
                robust_cross_product(static_cast<std::int64_t>(segm_end1.y) - static_cast<std::int64_t>(segm_start1.y),
                                     static_cast<std::int64_t>(segm_end1.x) - static_cast<std::int64_t>(segm_start1.x),
                                     static_cast<std::int64_t>(segm_end1.y), static_cast<std::int64_t>(segm_end1.x)),
                1.0);
            robust_fpt<double> c2(
                robust_cross_product(static_cast<std::int64_t>(segm_end2.x) - static_cast<std::int64_t>(segm_start2.x),
                                     static_cast<std::int64_t>(segm_end2.y) - static_cast<std::int64_t>(segm_start2.y),
                                     static_cast<std::int64_t>(segm_end2.x), static_cast<std::int64_t>(segm_end2.y)),
                1.0);
            robust_fpt<double>             inv_orientation = robust_fpt<double>(1.0) / orientation;
            robust_dif<robust_fpt<double>> t, b, ix, iy;
            ix += robust_fpt<double>(a2) * c1 * inv_orientation;
            ix += robust_fpt<double>(a1) * c2 * inv_orientation;
            iy += robust_fpt<double>(b1) * c2 * inv_orientation;
            iy += robust_fpt<double>(b2) * c1 * inv_orientation;

            b += ix * (robust_fpt<double>(a1) * sqr_sum2);
            b += ix * (robust_fpt<double>(a2) * sqr_sum1);
            b += iy * (robust_fpt<double>(b1) * sqr_sum2);
            b += iy * (robust_fpt<double>(b2) * sqr_sum1);
            b -= sqr_sum1 *
                 robust_fpt<double>(
                     robust_cross_product(
                         static_cast<std::int64_t>(segm_end2.x) - static_cast<std::int64_t>(segm_start2.x),
                         static_cast<std::int64_t>(segm_end2.y) - static_cast<std::int64_t>(segm_start2.y),
                         static_cast<std::int64_t>(-site1.from().y), static_cast<std::int64_t>(site1.from().x)),
                     1.0);
            b -= sqr_sum2 *
                 robust_fpt<double>(
                     robust_cross_product(
                         static_cast<std::int64_t>(segm_end1.x) - static_cast<std::int64_t>(segm_start1.x),
                         static_cast<std::int64_t>(segm_end1.y) - static_cast<std::int64_t>(segm_start1.y),
                         static_cast<std::int64_t>(-site1.from().y), static_cast<std::int64_t>(site1.from().x)),
                     1.0);
            t -= b;
            if (point_index == 2) {
                t += det.sqrt();
            } else {
                t -= det.sqrt();
            }
            t /= (a * a);
            robust_dif<robust_fpt<double>> c_x(ix), c_y(iy);
            c_x += t * (robust_fpt<double>(a1) * sqr_sum2);
            c_x += t * (robust_fpt<double>(a2) * sqr_sum1);
            c_y += t * (robust_fpt<double>(b1) * sqr_sum2);
            c_y += t * (robust_fpt<double>(b2) * sqr_sum1);
            if (t.pos().fpv() < t.neg().fpv()) {
                t = -t;
            }
            robust_dif<robust_fpt<double>> rightmost_x(c_x);
            if (is_neg(orientation)) {
                rightmost_x -= t * orientation;
            } else {
                rightmost_x += t * orientation;
            }
            recompute_c_x         = c_x.dif().ulp() > max_ulps;
            recompute_c_y         = c_y.dif().ulp() > max_ulps;
            recompute_rightmost_x = rightmost_x.dif().ulp() > max_ulps;
            c_event               = CircleEvent(c_x.dif().fpv(), c_y.dif().fpv(), rightmost_x.dif().fpv());
        }
        if (recompute_c_x || recompute_c_y || recompute_rightmost_x) {
            exact_circle_.pss(site1, site2, site3, point_index, c_event, recompute_c_x, recompute_c_y,
                              recompute_rightmost_x);
        }
    }

    void sss(const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3, CircleEvent &c_event)
    {
        robust_fpt<double> a1(to_double(site1.to().x) - to_double(site1.from().x));
        robust_fpt<double> b1(to_double(site1.to().y) - to_double(site1.from().y));
        robust_fpt<double> c1(robust_cross_product(site1.from().x, site1.from().y, site1.to().x, site1.to().y), 1.0);

        robust_fpt<double> a2(to_double(site2.to().x) - to_double(site2.from().x));
        robust_fpt<double> b2(to_double(site2.to().y) - to_double(site2.from().y));
        robust_fpt<double> c2(robust_cross_product(site2.from().x, site2.from().y, site2.to().x, site2.to().y), 1.0);

        robust_fpt<double> a3(to_double(site3.to().x) - to_double(site3.from().x));
        robust_fpt<double> b3(to_double(site3.to().y) - to_double(site3.from().y));
        robust_fpt<double> c3(robust_cross_product(site3.from().x, site3.from().y, site3.to().x, site3.to().y), 1.0);

        robust_fpt<double> len1 = (a1 * a1 + b1 * b1).sqrt();
        robust_fpt<double> len2 = (a2 * a2 + b2 * b2).sqrt();
        robust_fpt<double> len3 = (a3 * a3 + b3 * b3).sqrt();
        robust_fpt<double> cross_12(
            robust_cross_product(static_cast<std::int64_t>(site1.to().x) - static_cast<std::int64_t>(site1.from().x),
                                 static_cast<std::int64_t>(site1.to().y) - static_cast<std::int64_t>(site1.from().y),
                                 static_cast<std::int64_t>(site2.to().x) - static_cast<std::int64_t>(site2.from().x),
                                 static_cast<std::int64_t>(site2.to().y) - static_cast<std::int64_t>(site2.from().y)),
            1.0);
        robust_fpt<double> cross_23(
            robust_cross_product(static_cast<std::int64_t>(site2.to().x) - static_cast<std::int64_t>(site2.from().x),
                                 static_cast<std::int64_t>(site2.to().y) - static_cast<std::int64_t>(site2.from().y),
                                 static_cast<std::int64_t>(site3.to().x) - static_cast<std::int64_t>(site3.from().x),
                                 static_cast<std::int64_t>(site3.to().y) - static_cast<std::int64_t>(site3.from().y)),
            1.0);
        robust_fpt<double> cross_31(
            robust_cross_product(static_cast<std::int64_t>(site3.to().x) - static_cast<std::int64_t>(site3.from().x),
                                 static_cast<std::int64_t>(site3.to().y) - static_cast<std::int64_t>(site3.from().y),
                                 static_cast<std::int64_t>(site1.to().x) - static_cast<std::int64_t>(site1.from().x),
                                 static_cast<std::int64_t>(site1.to().y) - static_cast<std::int64_t>(site1.from().y)),
            1.0);

        // denom = cross_12 * len3 + cross_23 * len1 + cross_31 * len2.
        robust_dif<robust_fpt<double>> denom;
        denom += cross_12 * len3;
        denom += cross_23 * len1;
        denom += cross_31 * len2;

        // denom * r = (b2 * c_x - a2 * c_y - c2 * denom) / len2.
        robust_dif<robust_fpt<double>> r;
        r -= cross_12 * c3;
        r -= cross_23 * c1;
        r -= cross_31 * c2;

        robust_dif<robust_fpt<double>> c_x;
        c_x += a1 * c2 * len3;
        c_x -= a2 * c1 * len3;
        c_x += a2 * c3 * len1;
        c_x -= a3 * c2 * len1;
        c_x += a3 * c1 * len2;
        c_x -= a1 * c3 * len2;

        robust_dif<robust_fpt<double>> c_y;
        c_y += b1 * c2 * len3;
        c_y -= b2 * c1 * len3;
        c_y += b2 * c3 * len1;
        c_y -= b3 * c2 * len1;
        c_y += b3 * c1 * len2;
        c_y -= b1 * c3 * len2;

        robust_dif<robust_fpt<double>> rightmost_x = c_x + r;

        robust_fpt<double> denom_dif       = denom.dif();
        robust_fpt<double> c_x_dif         = c_x.dif() / denom_dif;
        robust_fpt<double> c_y_dif         = c_y.dif() / denom_dif;
        robust_fpt<double> rightmost_x_dif = rightmost_x.dif() / denom_dif;

        bool recompute_c_x         = c_x_dif.ulp() > max_ulps;
        bool recompute_c_y         = c_y_dif.ulp() > max_ulps;
        bool recompute_rightmost_x = rightmost_x_dif.ulp() > max_ulps;
        c_event                    = CircleEvent(c_x_dif.fpv(), c_y_dif.fpv(), rightmost_x_dif.fpv());
        if (recompute_c_x || recompute_c_y || recompute_rightmost_x) {
            exact_circle_.sss(site1, site2, site3, c_event, recompute_c_x, recompute_c_y, recompute_rightmost_x);
        }
    }

private:
    ExactCircle exact_circle_;
};

template<typename Calculation = RoundedCircle>
class CircleFormation
{
public:
    // Create a circle event from the given three sites.
    // Returns true if the circle event exists, else false.
    // If exists circle event is saved into the c_event variable.
    bool operator()(const SiteEvent &site1, const SiteEvent &site2, const SiteEvent &site3, CircleEvent &circle)
    {
        if (!site1.is_segment()) {
            if (!site2.is_segment()) {
                if (!site3.is_segment()) {
                    // (point, point, point) sites.
                    if (!circle_existence_.ppp(site1, site2, site3)) {
                        return false;
                    }
                    calculation_.ppp(site1, site2, site3, circle);
                } else {
                    // (point, point, segment) sites.
                    if (!circle_existence_.pps(site1, site2, site3, 3)) {
                        return false;
                    }
                    calculation_.pps(site1, site2, site3, 3, circle);
                }
            } else {
                if (!site3.is_segment()) {
                    // (point, segment, point) sites.
                    if (!circle_existence_.pps(site1, site3, site2, 2)) {
                        return false;
                    }
                    calculation_.pps(site1, site3, site2, 2, circle);
                } else {
                    // (point, segment, segment) sites.
                    if (!circle_existence_.pss(site1, site2, site3, 1)) {
                        return false;
                    }
                    calculation_.pss(site1, site2, site3, 1, circle);
                }
            }
        } else {
            if (!site2.is_segment()) {
                if (!site3.is_segment()) {
                    // (segment, point, point) sites.
                    if (!circle_existence_.pps(site2, site3, site1, 1)) {
                        return false;
                    }
                    calculation_.pps(site2, site3, site1, 1, circle);
                } else {
                    // (segment, point, segment) sites.
                    if (!circle_existence_.pss(site2, site1, site3, 2)) {
                        return false;
                    }
                    calculation_.pss(site2, site1, site3, 2, circle);
                }
            } else {
                if (!site3.is_segment()) {
                    // (segment, segment, point) sites.
                    if (!circle_existence_.pss(site3, site1, site2, 3)) {
                        return false;
                    }
                    calculation_.pss(site3, site1, site2, 3, circle);
                } else {
                    // (segment, segment, segment) sites.
                    if (!circle_existence_.sss(site1, site2, site3)) {
                        return false;
                    }
                    calculation_.sss(site1, site2, site3, circle);
                }
            }
        }
        if (lies_outside_vertical_segment(circle, site1) || lies_outside_vertical_segment(circle, site2) ||
            lies_outside_vertical_segment(circle, site3)) {
            return false;
        }
        return true;
    }

private:
    bool lies_outside_vertical_segment(const CircleEvent &c, const SiteEvent &s)
    {
        if (!s.is_segment() || !is_vertical(s)) {
            return false;
        }
        double y0 = to_double(s.is_reversed() ? s.to().y : s.from().y);
        double y1 = to_double(s.is_reversed() ? s.from().y : s.to().y);
        return compare_ulps(c.y(), y0, max_ulps) < 0 || compare_ulps(c.y(), y1, max_ulps) > 0;
    }

private:
    UlpComparison   compare_ulps;
    CircleExistence circle_existence_;
    Calculation     calculation_;
};

} // namespace voronoi2d::detail
