// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#pragma once

#include "voronoi2d/diagram.hpp"
#include "voronoi2d/geometry.hpp"

#include <algorithm>
#include <concepts>
#include <cstddef>
#include <functional>
#include <iterator>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace voronoi2d {

/**
 * @brief Two input points or segments that conflict with each other.
 *
 * The segments cross, overlap or are the same, or something touches a segment between its endpoints.
 */
struct Conflict
{
    Site first;
    Site second;

    bool operator==(const Conflict &) const = default;
};

/**
 * @brief Thrown when the diagram could not be calculated, because the input breaks the rules of build().
 */
class InvalidInput : public std::invalid_argument
{
public:
    InvalidInput(const std::string &message, const Conflict &conflict) :
        std::invalid_argument(message),
        conflict_(conflict)
    {}

    /**
     * @brief Returns the parts of the input that break the rules. There may be more of them.
     */
    const Conflict &conflict() const noexcept
    {
        return conflict_;
    }

private:
    Conflict conflict_;
};

/**
 * @brief Builds the Voronoi diagram of the given points and segments.
 *
 * Segments may touch only at their endpoints, no segment may be there twice, not even in the opposite direction, and no
 * point may lie inside a segment. Otherwise the result is an exception or a wrong diagram; find_conflict() tells
 * whether the input is valid. The same input always gives the same diagram.
 *
 * The calculation expects the default behavior of floating-point numbers. They are rounded to nearest and a division by
 * zero does not stop the program, it happens on the way to some correct diagrams.
 *
 * When exactly two segments end at one place and continue each other in a straight line, the place has a vertex, like
 * any other corner. On the left side of the way from the first segment to the second one their cells touch directly. On
 * the right side the cell of the endpoint, which is only a line there, stays between them. The segment that ends in the
 * corner is the first one. If both of them do, or neither does, it is the one with the lower index.
 *
 * For n points and segments it takes O(n log n) time and O(n) memory. When the fast calculation can't confirm its own
 * result, which is rare, find_conflict() checks the input and everything is calculated once more, exactly and slowly.
 *
 * @throws InvalidInput when the diagram could not be calculated correctly. The exception tells which parts of the input
 *     are wrong. A wrong diagram may also be returned without an exception.
 * @throws std::length_error when there are more than about 500 million points, or a third of that many segments.
 * @throws std::logic_error when the library was compiled with flags that change the results of floating-point
 * operations, or when the input is valid and the diagram is not correct. That is an error of the library, please report
 * it.
 */
[[nodiscard]] Diagram build(std::span<const Point> points, std::span<const Segment> segments);

[[nodiscard]] inline Diagram build(std::span<const Point> points)
{
    return build(points, std::span<const Segment>());
}

[[nodiscard]] inline Diagram build(std::span<const Segment> segments)
{
    return build(std::span<const Point>(), segments);
}

/**
 * @brief Finds two parts of the input that break the rules of build(), or nothing when the input is valid.
 *
 * For n points and segments it takes O(n log n) time and O(n) memory.
 *
 * @throws std::length_error for the same sizes as build().
 */
[[nodiscard]] std::optional<Conflict> find_conflict(std::span<const Point> points, std::span<const Segment> segments);

[[nodiscard]] inline std::optional<Conflict> find_conflict(std::span<const Segment> segments)
{
    return find_conflict(std::span<const Point>(), segments);
}

/**
 * @brief Function that converts one element of the range to the given type.
 */
template<typename Function, typename Range, typename Result>
concept ConvertsElements =
    std::ranges::input_range<Range> && std::regular_invocable<Function &, std::ranges::range_reference_t<Range>> &&
    std::same_as<std::remove_cvref_t<std::invoke_result_t<Function &, std::ranges::range_reference_t<Range>>>, Result>;

namespace detail {

template<typename Result, typename Range, typename Function>
std::vector<Result> convert(Range &&range, Function &convert_element)
{
    std::vector<Result> result;
    if constexpr (std::ranges::sized_range<Range>) {
        result.reserve(static_cast<std::size_t>(std::ranges::size(range)));
    }

    std::ranges::transform(range, std::back_inserter(result), std::ref(convert_element));
    return result;
}

} // namespace detail

/**
 * @brief Builds the Voronoi diagram of your own points. The function converts each of them to Point.
 */
template<std::ranges::input_range Points, ConvertsElements<Points, Point> ToPoint>
[[nodiscard]] Diagram build(Points &&points, ToPoint to_point)
{
    return build(std::span<const Point>(detail::convert<Point>(points, to_point)));
}

/**
 * @brief Builds the Voronoi diagram of your own segments. The function converts each of them to Segment.
 */
template<std::ranges::input_range Segments, ConvertsElements<Segments, Segment> ToSegment>
[[nodiscard]] Diagram build(Segments &&segments, ToSegment to_segment)
{
    return build(std::span<const Segment>(detail::convert<Segment>(segments, to_segment)));
}

/**
 * @brief Builds the Voronoi diagram of your own points and segments. All points are converted before the segments.
 */
template<std::ranges::input_range            Points,
         ConvertsElements<Points, Point>     ToPoint,
         std::ranges::input_range            Segments,
         ConvertsElements<Segments, Segment> ToSegment>
[[nodiscard]] Diagram build(Points &&points, ToPoint to_point, Segments &&segments, ToSegment to_segment)
{
    // Two arguments of one call may be calculated in any order.
    const std::vector<Point>   converted_points   = detail::convert<Point>(points, to_point);
    const std::vector<Segment> converted_segments = detail::convert<Segment>(segments, to_segment);
    return build(std::span<const Point>(converted_points), std::span<const Segment>(converted_segments));
}

/**
 * @brief Finds two of your own segments that break the rules of build(). The function converts each segment to Segment.
 */
template<std::ranges::input_range Segments, ConvertsElements<Segments, Segment> ToSegment>
[[nodiscard]] std::optional<Conflict> find_conflict(Segments &&segments, ToSegment to_segment)
{
    return find_conflict(std::span<const Segment>(detail::convert<Segment>(segments, to_segment)));
}

template<std::ranges::input_range            Points,
         ConvertsElements<Points, Point>     ToPoint,
         std::ranges::input_range            Segments,
         ConvertsElements<Segments, Segment> ToSegment>
[[nodiscard]] std::optional<Conflict> find_conflict(Points   &&points,
                                                    ToPoint    to_point,
                                                    Segments &&segments,
                                                    ToSegment  to_segment)
{
    const std::vector<Point>   converted_points   = detail::convert<Point>(points, to_point);
    const std::vector<Segment> converted_segments = detail::convert<Segment>(segments, to_segment);
    return find_conflict(std::span<const Point>(converted_points), std::span<const Segment>(converted_segments));
}

} // namespace voronoi2d
