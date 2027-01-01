// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace voronoi2d::detail {

/**
 * @brief An integer with at most N chunks of 32 bits that is stored without allocating memory.
 *
 * The caller has to choose N so that no result is longer.
 */
template<std::size_t N>
class BigInteger
{
public:
    BigInteger() {}

    /**
     * @brief Copies only the chunks that are used, the others are not initialized.
     */
    BigInteger(const BigInteger &that)
    {
        *this = that;
    }

    BigInteger &operator=(const BigInteger &that)
    {
        this->count_ = that.count_;
        std::copy_n(that.chunks_.begin(), that.size(), this->chunks_.begin());
        return *this;
    }

    BigInteger(std::int32_t that)
    {
        if (that > 0) {
            this->chunks_[0] = that;
            this->count_     = 1;
        } else if (that < 0) {
            this->chunks_[0] = static_cast<std::uint32_t>(-static_cast<std::int64_t>(that));
            this->count_     = -1;
        } else {
            this->count_ = 0;
        }
    }

    BigInteger(std::int64_t that)
    {
        if (that > 0) {
            this->chunks_[0] = static_cast<std::uint32_t>(that);
            this->chunks_[1] = that >> 32;
            this->count_     = this->chunks_[1] ? 2 : 1;
        } else if (that < 0) {
            that             = -that;
            this->chunks_[0] = static_cast<std::uint32_t>(that);
            this->chunks_[1] = that >> 32;
            this->count_     = this->chunks_[1] ? -2 : -1;
        } else {
            this->count_ = 0;
        }
    }

    /**
     * @brief Creates a number from its chunks, the highest one is the first.
     */
    BigInteger(const std::vector<std::uint32_t> &chunks, bool plus = true)
    {
        this->count_ = static_cast<std::int32_t>(std::min(N, chunks.size()));
        for (int i = 0; i < this->count_; ++i) {
            this->chunks_[i] = chunks[chunks.size() - i - 1];
        }

        if (!plus) {
            this->count_ = -this->count_;
        }
    }

    bool operator==(const BigInteger &that) const
    {
        return this->count_ == that.count_ && std::ranges::equal(this->chunks(), that.chunks());
    }

    BigInteger operator-() const
    {
        BigInteger result = *this;
        result.negate();
        return result;
    }

    void negate()
    {
        this->count_ = -this->count_;
    }

    BigInteger operator+(const BigInteger &that) const
    {
        BigInteger result;
        result.add(*this, that);
        return result;
    }

    /**
     * @brief Stores the sum of both numbers into this one.
     */
    void add(const BigInteger &first, const BigInteger &second)
    {
        if (!first.count()) {
            *this = second;
            return;
        }

        if (!second.count()) {
            *this = first;
            return;
        }

        if ((first.count() > 0) ^ (second.count() > 0)) {
            subtract(first.chunks(), second.chunks());
        } else {
            add(first.chunks(), second.chunks());
        }

        if (first.count() < 0) {
            this->count_ = -this->count_;
        }
    }

    BigInteger operator-(const BigInteger &that) const
    {
        BigInteger result;
        result.subtract(*this, that);
        return result;
    }

    /**
     * @brief Stores the difference of both numbers into this one.
     */
    void subtract(const BigInteger &first, const BigInteger &second)
    {
        if (!first.count()) {
            *this        = second;
            this->count_ = -this->count_;
            return;
        }

        if (!second.count()) {
            *this = first;
            return;
        }

        if ((first.count() > 0) ^ (second.count() > 0)) {
            add(first.chunks(), second.chunks());
        } else {
            subtract(first.chunks(), second.chunks());
        }

        if (first.count() < 0) {
            this->count_ = -this->count_;
        }
    }

    BigInteger operator*(std::int32_t that) const
    {
        BigInteger factor(that);
        return (*this) * factor;
    }

    BigInteger operator*(std::int64_t that) const
    {
        BigInteger factor(that);
        return (*this) * factor;
    }

    BigInteger operator*(const BigInteger &that) const
    {
        BigInteger result;
        result.multiply(*this, that);
        return result;
    }

    /**
     * @brief Stores the product of both numbers into this one.
     */
    void multiply(const BigInteger &first, const BigInteger &second)
    {
        if (!first.count() || !second.count()) {
            this->count_ = 0;
            return;
        }

        multiply(first.chunks(), second.chunks());
        if ((first.count() > 0) ^ (second.count() > 0)) {
            this->count_ = -this->count_;
        }
    }

    /**
     * @brief Returns the used chunks of the absolute value, the lowest one is the first.
     */
    std::span<const std::uint32_t> chunks() const
    {
        return std::span(chunks_).first(size());
    }

    /**
     * @brief Returns the number of the used chunks, it is negative for a negative number.
     */
    std::int32_t count() const
    {
        return count_;
    }

    std::size_t size() const
    {
        return std::abs(count_);
    }

    /**
     * @brief The value mantissa * 2^exponent.
     */
    struct MantissaAndExponent
    {
        double mantissa;
        int    exponent;
    };

    /**
     * @brief Returns the rounded value. Only the three highest chunks are used.
     */
    MantissaAndExponent mantissa_and_exponent() const
    {
        MantissaAndExponent result = {0, 0};
        std::size_t         length = this->size();
        if (!length) {
            return result;
        } else {
            if (length == 1) {
                result.mantissa = static_cast<double>(this->chunks_[0]);
            } else if (length == 2) {
                result.mantissa = static_cast<double>(this->chunks_[1]) * static_cast<double>(0x100000000LL) +
                                  static_cast<double>(this->chunks_[0]);
            } else {
                for (std::size_t i = 1; i <= 3; ++i) {
                    result.mantissa *= static_cast<double>(0x100000000LL);
                    result.mantissa += static_cast<double>(this->chunks_[length - i]);
                }

                result.exponent = static_cast<int>((length - 3) << 5);
            }
        }

        if (this->count_ < 0) {
            result.mantissa = -result.mantissa;
        }

        return result;
    }

    double to_double() const
    {
        const MantissaAndExponent p = mantissa_and_exponent();
        return std::ldexp(p.mantissa, p.exponent);
    }

private:
    using ChunkSpan = std::span<const std::uint32_t>;

    /**
     * @brief Adds the absolute values.
     */
    void add(ChunkSpan first, ChunkSpan second)
    {
        if (first.size() < second.size()) {
            std::swap(first, second);
        }

        this->count_      = static_cast<std::int32_t>(first.size());
        std::uint64_t sum = 0;
        for (std::size_t i = 0; i < first.size(); ++i) {
            sum += first[i];
            if (i < second.size()) {
                sum += second[i];
            }

            this->chunks_[i] = static_cast<std::uint32_t>(sum);
            sum >>= 32;
        }

        add_chunk(sum);
    }

    /**
     * @brief Subtracts the absolute values. The result is negative when the first one is smaller.
     */
    void subtract(ChunkSpan first, ChunkSpan second)
    {
        if (first.size() == second.size()) {
            // The highest chunks that are equal are not in the result.
            while (!first.empty() && first.back() == second.back()) {
                first  = first.first(first.size() - 1);
                second = second.first(second.size() - 1);
            }

            if (first.empty()) {
                this->count_ = 0;
                return;
            }
        }

        const bool is_neg =
            first.size() < second.size() || (first.size() == second.size() && first.back() < second.back());
        if (is_neg) {
            std::swap(first, second);
        }

        this->count_ = static_cast<std::int32_t>(first.size());
        bool borrow  = false;
        for (std::size_t i = 0; i < first.size(); ++i) {
            const std::uint32_t chunk = i < second.size() ? second[i] : 0;
            this->chunks_[i]          = first[i] - chunk - borrow;
            borrow                    = first[i] < chunk || (first[i] == chunk && borrow);
        }

        // Any number of the highest chunks may become zero.
        while (this->count_ && !this->chunks_[this->count_ - 1]) {
            --this->count_;
        }

        if (is_neg) {
            this->count_ = -this->count_;
        }
    }

    /**
     * @brief Multiplies the absolute values.
     */
    void multiply(ChunkSpan first, ChunkSpan second)
    {
        assert(first.size() + second.size() - 1 <= N);
        this->count_          = static_cast<std::int32_t>(std::min(N, first.size() + second.size() - 1));
        std::uint64_t current = 0;
        for (std::size_t shift = 0; shift < this->size(); ++shift) {
            std::uint64_t     next  = 0;
            const std::size_t start = shift < second.size() ? 0 : shift - second.size() + 1;
            for (std::size_t i = start; i <= shift && i < first.size(); ++i) {
                const std::uint64_t product = std::uint64_t{first[i]} * second[shift - i];
                current += static_cast<std::uint32_t>(product);
                next += product >> 32;
            }

            this->chunks_[shift] = static_cast<std::uint32_t>(current);
            current              = next + (current >> 32);
        }

        add_chunk(current);
    }

    /**
     * @brief Adds the rest of the last addition as the highest chunk, usually it is zero.
     */
    void add_chunk(std::uint64_t chunk)
    {
        assert(!chunk || this->size() < N);
        if (chunk && this->size() < N) {
            this->chunks_[this->count_] = static_cast<std::uint32_t>(chunk);
            ++this->count_;
        }
    }

    std::array<std::uint32_t, N> chunks_;
    std::int32_t                 count_;
};

template<std::size_t N>
bool is_neg(const BigInteger<N> &that)
{
    return that.count() < 0;
}

template<std::size_t N>
bool is_zero(const BigInteger<N> &that)
{
    return !that.count();
}
} // namespace voronoi2d::detail
