// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file
 * @brief Basic calculations with rounded numbers.
 *
 * Rounded numbers decide a question only when their difference is larger than the possible error, otherwise exact
 * numbers decide it. The errors are counted in EPS, which is 2^-53, or in ULPs, which are the steps between neighboring
 * numbers. One EPS is at least half of an ULP and at most one ULP.
 */

#include <cmath>
#include <cstdint>

namespace voronoi2d::detail {

/**
 * @brief Returns the square root. DoubleDouble has its own version.
 */
template<typename T>
T get_sqrt(const T &that)
{
    return std::sqrt(that);
}

template<typename T>
bool is_pos(const T &that)
{
    return that > 0;
}

template<typename T>
bool is_neg(const T &that)
{
    return that < 0;
}

template<typename T>
bool is_zero(const T &that)
{
    return that == 0;
}

/**
 * @brief Adds two products of coordinate differences.
 *
 * The sum may need 65 bits.
 */
template<typename T>
T add_products(std::uint64_t first, std::uint64_t second)
{
    const std::uint64_t sum = first + second;
    if (sum >= first) {
        return static_cast<T>(sum);
    }

    // Both parts are exact in any floating point type, so only their sum may be
    // rounded.
    const std::uint64_t high = (sum >> 32) + 0x100000000;
    const std::uint64_t low  = sum & 0xFFFFFFFF;
    return static_cast<T>(high) * static_cast<T>(4294967296.0) + static_cast<T>(low);
}

/**
 * @brief Returns a1 * b2 - b1 * a2 with a relative error of at most 2^-53. The differences of int32 coordinates may be
 * used.
 */
template<typename T>
T robust_cross_product(std::int64_t a1, std::int64_t b1, std::int64_t a2, std::int64_t b2)
{
    std::uint64_t size_a1 = static_cast<std::uint64_t>(is_neg(a1) ? -a1 : a1);
    std::uint64_t size_b1 = static_cast<std::uint64_t>(is_neg(b1) ? -b1 : b1);
    std::uint64_t size_a2 = static_cast<std::uint64_t>(is_neg(a2) ? -a2 : a2);
    std::uint64_t size_b2 = static_cast<std::uint64_t>(is_neg(b2) ? -b2 : b2);

    std::uint64_t product1 = size_a1 * size_b2;
    std::uint64_t product2 = size_b1 * size_a2;

    if (is_neg(a1) ^ is_neg(b2)) {
        if (is_neg(a2) ^ is_neg(b1)) {
            return (product1 > product2) ? -static_cast<T>(product1 - product2) : static_cast<T>(product2 - product1);
        } else {
            return -add_products<T>(product1, product2);
        }
    } else {
        if (is_neg(a2) ^ is_neg(b1)) {
            return add_products<T>(product1, product2);
        } else {
            return (product1 < product2) ? -static_cast<T>(product2 - product1) : static_cast<T>(product1 - product2);
        }
    }
}
} // namespace voronoi2d::detail
