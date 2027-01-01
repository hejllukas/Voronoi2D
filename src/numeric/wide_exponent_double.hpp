// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include "numeric/cross_product.hpp"

#include <cmath>

namespace voronoi2d::detail {

/**
 * @brief A double with a separate exponent, so that products of very long integers do not overflow.
 *
 * It can't divide by zero and it does not know subnormal numbers, infinities and NaN.
 */
class WideExponentDouble
{
public:
    static constexpr int largest_exponent_difference = 54;

    /**
     * @brief Creates the number value * 2^exponent.
     */
    WideExponentDouble(double value, int exponent)
    {
        mantissa_ = std::frexp(value, &exponent_);
        exponent_ += exponent;
    }

    bool is_pos() const
    {
        return mantissa_ > 0;
    }

    bool is_neg() const
    {
        return mantissa_ < 0;
    }

    bool is_zero() const
    {
        return mantissa_ == 0;
    }

    WideExponentDouble operator+(const WideExponentDouble &that) const
    {
        // The exponent of zero means nothing, so zeros have to be tested first.
        if (that.mantissa_ == 0.0) {
            return *this;
        }

        if (this->mantissa_ == 0.0 || that.exponent_ > this->exponent_ + largest_exponent_difference) {
            return that;
        }

        if (this->exponent_ > that.exponent_ + largest_exponent_difference) {
            return *this;
        }

        if (this->exponent_ >= that.exponent_) {
            int    difference = this->exponent_ - that.exponent_;
            double value      = std::ldexp(this->mantissa_, difference) + that.mantissa_;
            return WideExponentDouble(value, that.exponent_);
        } else {
            int    difference = that.exponent_ - this->exponent_;
            double value      = std::ldexp(that.mantissa_, difference) + this->mantissa_;
            return WideExponentDouble(value, this->exponent_);
        }
    }

    WideExponentDouble operator-() const
    {
        return WideExponentDouble(-mantissa_, exponent_);
    }

    WideExponentDouble operator-(const WideExponentDouble &that) const
    {
        return *this + -that;
    }

    WideExponentDouble operator*(const WideExponentDouble &that) const
    {
        double value    = this->mantissa_ * that.mantissa_;
        int    exponent = this->exponent_ + that.exponent_;
        return WideExponentDouble(value, exponent);
    }

    WideExponentDouble operator/(const WideExponentDouble &that) const
    {
        double value    = this->mantissa_ / that.mantissa_;
        int    exponent = this->exponent_ - that.exponent_;
        return WideExponentDouble(value, exponent);
    }

    /**
     * @brief Returns the square root of a number that is not negative.
     */
    WideExponentDouble sqrt() const
    {
        double value    = mantissa_;
        int    exponent = exponent_;
        if (exponent & 1) {
            value *= 2.0;
            --exponent;
        }

        return WideExponentDouble(std::sqrt(value), exponent >> 1);
    }

    double to_double() const
    {
        return std::ldexp(mantissa_, exponent_);
    }

private:
    double mantissa_;
    int    exponent_;
};

inline WideExponentDouble get_sqrt(const WideExponentDouble &that)
{
    return that.sqrt();
}

inline bool is_pos(const WideExponentDouble &that)
{
    return that.is_pos();
}

inline bool is_neg(const WideExponentDouble &that)
{
    return that.is_neg();
}

inline bool is_zero(const WideExponentDouble &that)
{
    return that.is_zero();
}
} // namespace voronoi2d::detail
