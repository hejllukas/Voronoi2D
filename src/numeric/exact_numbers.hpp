// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#pragma once

#include "numeric/cross_product.hpp"
#include "numeric/wide_exponent_double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

namespace voronoi2d::detail {

/**
 * @brief A vector that allocates memory only when it has more than N items.
 */
template<typename T, std::size_t N>
class ShortVector
{
public:
    ShortVector() : size_(0) {}

    ShortVector(std::size_t size, const T &value)
    {
        resize(size);
        std::fill(begin(), end(), value);
    }

    ShortVector(const ShortVector &that)
    {
        *this = that;
    }

    ShortVector &operator=(const ShortVector &that)
    {
        if (this != &that) {
            resize(that.size_);
            std::copy(that.begin(), that.end(), begin());
        }

        return *this;
    }

    std::size_t size() const
    {
        return size_;
    }

    T *begin()
    {
        return size_ <= N ? items_.data() : more_items_.get();
    }

    const T *begin() const
    {
        return size_ <= N ? items_.data() : more_items_.get();
    }

    T *end()
    {
        return begin() + size_;
    }

    const T *end() const
    {
        return begin() + size_;
    }

    T &operator[](std::size_t index)
    {
        return begin()[index];
    }

    const T &operator[](std::size_t index) const
    {
        return begin()[index];
    }

private:
    /**
     * @brief Changes the size, the items are not kept.
     */
    void resize(std::size_t size)
    {
        if (size > N) {
            more_items_.reset(new T[size]);
        }

        size_ = size;
    }

    std::size_t          size_;
    std::array<T, N>     items_;
    std::unique_ptr<T[]> more_items_;
};

/**
 * @brief Exact numbers made of integers and square roots.
 *
 * Every root adds one level and a number with n levels is a + b * sqrt(w), where a, b and w are numbers with fewer
 * levels. It is stored as 2^n integers, first a and then b.
 *
 * The vector stores the integers, it has to be long enough for all levels.
 */
template<typename Vector>
class ExactNumbers
{
public:
    using Number  = Vector;
    using Integer = std::decay_t<decltype(std::declval<Vector>()[0])>;

    static Number integer(std::int64_t value)
    {
        return Number(1, Integer(value));
    }

    /**
     * @brief Returns the square root of a number that is not negative.
     */
    Number root(const Number &radicand)
    {
        if (!sign(radicand)) {
            return integer(0);
        }

        // A root less makes all calculations much shorter.
        if (radicand.size() == 1 && radicand[0].size() <= 3) {
            const std::int64_t nearest = static_cast<std::int64_t>(std::sqrt(radicand[0].to_double()) + 0.5);
            if (Integer(nearest) * Integer(nearest) == radicand[0]) {
                return integer(nearest);
            }
        }

        std::size_t level = 0;
        while (level < radicands_.size() && !is_same(radicands_[level], radicand)) {
            ++level;
        }

        if (level == radicands_.size()) {
            radicands_.push_back(radicand);
        }

        Number result(std::size_t{2} << level, Integer(std::int32_t{0}));
        result[std::size_t{1} << level] = Integer(std::int32_t{1});
        return result;
    }

    /**
     * @brief Returns the length of the vector.
     */
    Number length(std::int64_t x, std::int64_t y)
    {
        if (!x || !y) {
            return integer(x + y < 0 ? -(x + y) : x + y);
        }

        return root(add(multiply(integer(x), integer(x)), multiply(integer(y), integer(y))));
    }

    static Number add(const Number &first, const Number &second)
    {
        if (first.size() < second.size()) {
            return add(second, first);
        }

        Number result(first);
        for (std::size_t i = 0; i < second.size(); ++i) {
            if (!is_zero(second[i])) {
                result[i] = result[i] + second[i];
            }
        }

        return result;
    }

    static Number negate(Number value)
    {
        for (Integer &part : value) {
            part = -part;
        }

        return value;
    }

    static Number subtract(const Number &first, const Number &second)
    {
        return add(first, negate(second));
    }

    Number multiply(const Number &first, const Number &second) const
    {
        Number result(std::max(first.size(), second.size()), Integer(std::int32_t{0}));
        add_product(Part(first), Part(second), result);
        return result;
    }

    /**
     * @brief Returns the exact sign.
     *
     * The sign of a + b * sqrt(w) is known when both parts have the same sign. Otherwise the squares tell which one is
     * larger.
     */
    int sign(const Number &value) const
    {
        return sign(Part(value));
    }

    /**
     * @brief Returns the rounded value.
     *
     * Numbers with different signs are never added, so the relative error is small.
     */
    WideExponentDouble evaluate(const Number &value) const
    {
        return evaluate(Part(value));
    }

private:
    /**
     * @brief A number or one of its halves, without a copy.
     */
    using Part = std::span<const Integer>;

    /**
     * @brief Returns the part a of a + b * sqrt(w).
     */
    static Part low(const Part &value)
    {
        return value.first(value.size() / 2);
    }

    /**
     * @brief Returns the part b of a + b * sqrt(w).
     */
    static Part high(const Part &value)
    {
        return value.last(value.size() / 2);
    }

    static bool is_zero(const Part &value)
    {
        return std::ranges::all_of(value, [](const Integer &item) { return is_zero(item); });
    }

    /**
     * @brief Leaves out the last roots when they are multiplied by zero.
     */
    static Part shorten(Part value)
    {
        while (value.size() > 1 && is_zero(high(value))) {
            value = low(value);
        }

        return value;
    }

    /**
     * @brief Adds the product to the result, which is at least as long as both parts.
     */
    void add_product(Part first, Part second, std::span<Integer> result) const
    {
        first  = shorten(first);
        second = shorten(second);
        if (first.size() < second.size()) {
            std::swap(first, second);
        }

        if (first.size() == 1) {
            if (!is_zero(first[0]) && !is_zero(second[0])) {
                result[0] = result[0] + first[0] * second[0];
            }

            return;
        }

        const std::size_t half = first.size() / 2;
        if (second.size() < first.size()) {
            add_product(low(first), second, result);
            add_product(high(first), second, result.subspan(half));
            return;
        }

        Number last(half, Integer(std::int32_t{0}));
        add_product(high(first), high(second), last);
        add_product(Part(last), Part(radicand_of(first)), result);
        add_product(low(first), low(second), result);
        add_product(low(first), high(second), result.subspan(half));
        add_product(high(first), low(second), result.subspan(half));
    }

    int sign(const Part &value) const
    {
        if (value.size() == 1) {
            if (is_zero(value[0])) {
                return 0;
            }

            return is_neg(value[0]) ? -1 : 1;
        }

        const int sign_a = sign(low(value)), sign_b = sign(high(value));
        if (!sign_b) {
            return sign_a;
        }

        if (!sign_a || sign_a == sign_b) {
            return sign_b;
        }

        return sign_a * sign(difference_of_squares(value));
    }

    WideExponentDouble evaluate(const Part &value) const
    {
        if (value.size() == 1) {
            const typename Integer::MantissaAndExponent result = value[0].mantissa_and_exponent();
            return WideExponentDouble(result.mantissa, result.exponent);
        }

        const WideExponentDouble x = evaluate(low(value));
        if (is_zero(high(value))) {
            return x;
        }

        const WideExponentDouble y = evaluate(high(value)) * evaluate(radicand_of(value)).sqrt();
        if (x.is_zero() || y.is_zero() || x.is_neg() == y.is_neg()) {
            return x + y;
        }

        return evaluate(difference_of_squares(value)) / (x - y);
    }

    static bool is_zero(const Integer &value)
    {
        return detail::is_zero(value);
    }

    /**
     * @brief Tells whether both numbers are written in the same way. Different ones may still have the same value.
     */
    static bool is_same(const Number &first, const Number &second)
    {
        return first.size() == second.size() && std::equal(first.begin(), first.end(), second.begin());
    }

    /**
     * @brief Returns a * a - b * b * w for the value a + b * sqrt(w).
     */
    Number difference_of_squares(const Part &value) const
    {
        const Integer zero(std::int32_t{0});
        Number        result(value.size() / 2, zero), square(value.size() / 2, zero);
        add_product(high(value), high(value), square);
        square = negate(square);
        add_product(Part(square), Part(radicand_of(value)), result);
        add_product(low(value), low(value), result);
        return result;
    }

    /**
     * @brief Returns the number under the last root of the value.
     */
    const Number &radicand_of(const Part &value) const
    {
        std::size_t level = 0;
        while ((std::size_t{2} << level) < value.size()) {
            ++level;
        }

        return radicands_[level];
    }

    std::vector<Number> radicands_;
};
} // namespace voronoi2d::detail
