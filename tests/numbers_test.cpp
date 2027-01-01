// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file
 * @brief Long integers and numbers with a large exponent, compared with the same calculation in built-in types.
 */

#include "numeric/big_integer.hpp"
#include "numeric/ulp_comparison.hpp"
#include "numeric/wide_exponent_double.hpp"

#include <gtest/gtest.h>

#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>

namespace {

using voronoi2d::detail::UlpComparison;
using Number = voronoi2d::detail::WideExponentDouble;
template<std::size_t Chunks>
using Integer = voronoi2d::detail::BigInteger<Chunks>;

/**
 * @brief Checks all four operations. The numbers have to be exact in double.
 */
void expect_same_as_double(double first, double second)
{
    const Number a(first, 0);
    const Number b(second, 0);
    EXPECT_EQ((a + b).to_double(), first + second);
    EXPECT_EQ((a - b).to_double(), first - second);
    EXPECT_EQ((a * b).to_double(), first * second);
    if (second != 0.) {
        EXPECT_EQ((a / b).to_double(), first / second);
    }
}

} // namespace

TEST(UlpComparison, CountsTheDoublesBetween)
{
    const auto          from_bits = [](std::uint64_t bits) { return std::bit_cast<double>(bits); };
    const UlpComparison compare;
    EXPECT_EQ(compare(from_bits(22), from_bits(27), 4), -1);
    EXPECT_EQ(compare(from_bits(27), from_bits(22), 4), 1);
    EXPECT_EQ(compare(from_bits(22), from_bits(27), 5), 0);
    // Zero and the second double below it.
    EXPECT_EQ(compare(0., from_bits(0x8000000000000002), 1), 1);
    EXPECT_EQ(compare(from_bits(0x8000000000000002), 0., 1), -1);
    EXPECT_EQ(compare(0., from_bits(0x8000000000000002), 2), 0);
}

TEST(NumberWithExponent, CalculatesLikeDouble)
{
    std::mt19937_64 generator(1);
    const auto      random = [&] { return static_cast<double>(static_cast<std::int64_t>(generator())); };
    for (int i = 0; i < 1000; ++i) {
        expect_same_as_double(random(), random());
        expect_same_as_double(random(), 0.);
        expect_same_as_double(0., random());
    }

    for (int exponent = 0; exponent < 64; ++exponent) {
        for (int i = 1; i < 100; ++i) {
            expect_same_as_double(i, std::ldexp(1., exponent));
        }
    }
}

TEST(NumberWithExponent, RootAndSign)
{
    for (int i = -10; i <= 100; ++i) {
        const Number number(i, 0);
        EXPECT_EQ(number.is_neg(), i < 0);
        EXPECT_EQ(number.is_zero(), i == 0);
        if (i >= 0) {
            EXPECT_EQ((number * number).sqrt().to_double(), i);
        }
    }
}

TEST(NumberWithExponent, AddsZeroWithALargeExponent)
{
    const Number three(3., 0);
    const Number zero(0., 200);
    EXPECT_EQ((three + zero).to_double(), 3.);
    EXPECT_EQ((zero + three).to_double(), 3.);
    EXPECT_EQ((three - zero).to_double(), 3.);
    EXPECT_EQ((zero - three).to_double(), -3.);
    EXPECT_EQ((zero + zero).to_double(), 0.);
    EXPECT_EQ((zero - zero).to_double(), 0.);
}

TEST(LongInteger, KeepsItsSignInTheCount)
{
    constexpr std::int64_t highest = std::numeric_limits<std::int64_t>::max();
    EXPECT_EQ(Integer<1>(0).count(), 0);
    for (const int sign : {1, -1}) {
        const Integer<1> small(sign * 32);
        EXPECT_EQ(small.count(), sign);
        EXPECT_EQ(small.size(), 1u);
        EXPECT_EQ(small.chunks()[0], 32u);
        EXPECT_EQ((-small).count(), -sign);
        const Integer<2> large(sign * highest);
        EXPECT_EQ(large.count(), sign * 2);
        EXPECT_EQ(large.chunks()[0], 0xffffffff);
        EXPECT_EQ(large.chunks()[1], 0x7fffffffu);
    }
}

// The old code overflowed here with the correct result, only UBSan can see it.
TEST(LongInteger, LowestInt32)
{
    const Integer<1> lowest(std::numeric_limits<std::int32_t>::min());
    EXPECT_EQ(lowest.count(), -1);
    EXPECT_EQ(lowest.chunks()[0], 0x80000000u);
}

TEST(LongInteger, CalculatesLikeInt64)
{
    for (int i = -10; i <= 10; ++i) {
        for (int j = -10; j <= 10; ++j) {
            const Integer<1> a(i);
            const Integer<1> b(j);
            EXPECT_TRUE(a + b == Integer<1>(i + j));
            EXPECT_TRUE(a - b == Integer<1>(i - j));
            EXPECT_TRUE(a * b == Integer<1>(i * j));
            EXPECT_EQ(a == b, i == j);
        }
    }

    std::mt19937_64 generator(1);
    for (int i = 0; i < 1000; ++i) {
        const std::int64_t first  = static_cast<std::int64_t>(generator()) >> 2;
        const std::int64_t second = static_cast<std::int64_t>(generator()) >> 2;
        EXPECT_TRUE(Integer<2>(first) + Integer<2>(second) == Integer<2>(first + second));
        EXPECT_TRUE(Integer<2>(first) - Integer<2>(second) == Integer<2>(first - second));
        const std::int64_t short_first  = first >> 31;
        const std::int64_t short_second = second >> 31;
        EXPECT_TRUE(Integer<2>(short_first) * Integer<2>(short_second) == Integer<2>(short_first * short_second));
        EXPECT_EQ(Integer<2>(first >> 10).to_double(), static_cast<double>(first >> 10));
        EXPECT_EQ(Integer<2>(short_first).to_double(), static_cast<double>(short_first));
    }
}

TEST(LongInteger, DifferenceLosesMoreChunks)
{
    const Integer<8> one(1);
    const Integer<8> five(5);
    Integer<8>       power(1);
    for (int i = 0; i < 4; ++i) {
        power = power * Integer<8>(std::int64_t{1} << 32);
    }

    EXPECT_EQ(power.count(), 5);
    EXPECT_TRUE(power - (power - five) == five);
    EXPECT_TRUE((power - five) - power == -five);
    EXPECT_TRUE((power + five) + (-power) == five);
    EXPECT_EQ((power - one).count(), 4);
    EXPECT_TRUE(power - (power - one) == one);
}

TEST(LongInteger, PowerOfTwo)
{
    Integer<64> value(1);
    for (int i = 0; i < 1024; ++i) {
        value = value * Integer<64>(2);
    }

    ASSERT_EQ(value.count(), 33);
    for (int i = 0; i < 32; ++i) {
        EXPECT_EQ(value.chunks()[i], 0u);
    }

    EXPECT_EQ(value.chunks()[32], 1u);
}
