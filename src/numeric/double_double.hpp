// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#pragma once

#include "numeric/cross_product.hpp"

#include <cmath>
#include <cstdint>

namespace voronoi2d::detail {
/**
 * @brief Sum of two doubles that do not overlap, it has 106 bits. The relative error of every operation is below
 * 2^-102.
 *
 * The algorithms are from Joldes, Muller, Popescu, Tight and rigorous error bounds for basic building blocks of
 * double-word arithmetic, and the square root is from Lefevre, Louvet, Muller, Picot, Rideau, Accurate calculation of
 * Euclidean norms using double-word arithmetic. They need rounding to nearest and no contraction of operations.
 */
class DoubleDouble
{
public:
    DoubleDouble() : high_(0), low_(0) {}

    DoubleDouble(double value) : high_(value), low_(0) {}

    /**
     * @brief Converts the integer exactly.
     */
    explicit DoubleDouble(std::int64_t value)
    {
        const std::int64_t low = value & 0xFFFFFFFFLL;
        *this                  = sum(static_cast<double>(value - low), static_cast<double>(low));
    }

    /**
     * @brief Converts the integer exactly.
     */
    explicit DoubleDouble(std::uint64_t value)
    {
        const std::uint64_t low = value & 0xFFFFFFFFULL;
        *this                   = sum(static_cast<double>(value - low), static_cast<double>(low));
    }

    /**
     * @brief Returns the nearest double.
     */
    explicit operator double() const
    {
        return high_;
    }

    /**
     * @brief The part of the number that does not fit into the nearest double.
     */
    double rest() const
    {
        return low_;
    }

    DoubleDouble operator-() const
    {
        return DoubleDouble(-high_, -low_);
    }

    DoubleDouble operator+(const DoubleDouble &that) const
    {
        const DoubleDouble high   = sum(high_, that.high_);
        const DoubleDouble low    = sum(low_, that.low_);
        const DoubleDouble result = ordered_sum(high.high_, high.low_ + low.high_);
        return ordered_sum(result.high_, low.low_ + result.low_);
    }

    DoubleDouble operator-(const DoubleDouble &that) const
    {
        return *this + (-that);
    }

    DoubleDouble operator*(const DoubleDouble &that) const
    {
        const DoubleDouble result = product(high_, that.high_);
        return ordered_sum(result.high_, result.low_ + (high_ * that.low_ + low_ * that.high_));
    }

    DoubleDouble operator/(const DoubleDouble &that) const
    {
        const double       ratio = high_ / that.high_;
        const DoubleDouble full  = product(that.high_, ratio);
        const DoubleDouble part  = ordered_sum(full.high_, that.low_ * ratio);
        const DoubleDouble rest  = ordered_sum(part.high_, part.low_ + full.low_);
        return ordered_sum(ratio, ((high_ - rest.high_) + (low_ - rest.low_)) / that.high_);
    }

    friend DoubleDouble get_sqrt(const DoubleDouble &that)
    {
        const double root = std::sqrt(that.high_);
        if (!(root > 0)) {
            return DoubleDouble(root);
        }

        const DoubleDouble square = product(root, root);
        const double       rest   = (that.high_ - square.high_) - square.low_;
        return ordered_sum(root, (that.low_ + rest) / (2 * root));
    }

private:
    DoubleDouble(double high, double low) : high_(high), low_(low) {}

    /**
     * @brief Returns the exact sum of two doubles.
     */
    static DoubleDouble sum(double a, double b)
    {
        const double high    = a + b;
        const double rounded = high - a;
        return DoubleDouble(high, (a - (high - rounded)) + (b - rounded));
    }

    /**
     * @brief The first number has to be larger or zero.
     */
    static DoubleDouble ordered_sum(double a, double b)
    {
        const double high = a + b;
        return DoubleDouble(high, b - (high - a));
    }

    /**
     * @brief Returns the exact product of two doubles.
     */
    static DoubleDouble product(double a, double b)
    {
        const double       high = a * b;
        const DoubleDouble x = split(a), y = split(b);
        return DoubleDouble(high, ((x.high_ * y.high_ - high) + x.high_ * y.low_ + x.low_ * y.high_) + x.low_ * y.low_);
    }

    /**
     * @brief Splits the number into two halves with at most 26 bits.
     */
    static DoubleDouble split(double value)
    {
        const double scaled = 134217729.0 * value;
        const double high   = scaled - (scaled - value);
        return DoubleDouble(high, value - high);
    }

    double high_;
    double low_;
};
} // namespace voronoi2d::detail
