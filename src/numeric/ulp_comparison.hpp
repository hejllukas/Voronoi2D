// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include <bit>
#include <cstdint>

namespace voronoi2d::detail {

/**
 * @brief Compares two numbers and takes them as equal when only a few steps between neighboring doubles separate them.
 */
struct UlpComparison
{
    /**
     * @brief Returns a negative number for a < b, a positive one for a > b and zero when they are at most max_ulps
     * steps apart.
     */
    int operator()(double a, double b, unsigned int max_ulps) const
    {
        std::uint64_t bits_a = std::bit_cast<std::uint64_t>(a);
        std::uint64_t bits_b = std::bit_cast<std::uint64_t>(b);

        // Bits of positive numbers grow with the number, those of negative ones grow with its size. Turning the
        // positive ones around the bits of -0.0 gives keys that only fall when the number grows, and both zeros have
        // the same one.
        if (bits_a < 0x8000000000000000ULL) {
            bits_a = 0x8000000000000000ULL - bits_a;
        }

        if (bits_b < 0x8000000000000000ULL) {
            bits_b = 0x8000000000000000ULL - bits_b;
        }

        // The larger key belongs to the smaller number.
        if (bits_a > bits_b) {
            return (bits_a - bits_b <= max_ulps) ? 0 : -1;
        }

        return (bits_b - bits_a <= max_ulps) ? 0 : 1;
    }
};
} // namespace voronoi2d::detail
