// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#pragma once

#include "voronoi2d/geometry.hpp"

#include <compare>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <optional>
#include <ranges>
#include <span>
#include <vector>

namespace voronoi2d {

/**
 * @brief Internal parts of the library. They may change at any time.
 */
namespace detail {
class DiagramBuilder;
}

enum class CellId : std::uint32_t {
};

/**
 * @brief The two halves of an edge differ only in the lowest bit.
 */
enum class EdgeId : std::uint32_t {
};

enum class VertexId : std::uint32_t {
};

/**
 * @brief Converts the id to an index, e.g. into your own array with one item per cell.
 */
constexpr std::size_t index(CellId id) noexcept
{
    return static_cast<std::size_t>(id);
}

constexpr std::size_t index(EdgeId id) noexcept
{
    return static_cast<std::size_t>(id);
}

constexpr std::size_t index(VertexId id) noexcept
{
    return static_cast<std::size_t>(id);
}

/**
 * @brief Which kinds of sites an edge separates.
 *
 * A segment has three cells, one for its interior and one for each endpoint. A separator is the border between the
 * interior and an endpoint of the same segment, and it is perpendicular to the segment. The cell of a shared endpoint
 * may belong to another segment or to a point, so ask for the type and do not compare the sites. Lines and parabolas
 * lie between two different parts of the input. Programs that look for the middle between them, for example for a
 * medial axis, skip the separators.
 *
 * Boost.Polygon calls lines and parabolas primary edges, and separators secondary edges.
 */
enum class EdgeType : std::uint8_t {
    Line,     ///< Straight edge between two points or two segments. Endpoints of segments are points here.
    Parabola, ///< Part of a parabola between a point and a segment that does not end at it.
    Separator ///< Straight edge between a segment and its own endpoint.
};

/**
 * @brief Voronoi diagram made of cells, half-edges and vertices.
 *
 * Every edge is stored as two half-edges with opposite directions, one for each of the two cells it separates.
 * Cell, Edge, ranges and iterators only refer to the diagram, so they must not outlive it and they stop working when it
 * is moved or when another diagram is assigned to it. Ids go with the data, they are valid in every copy and in the
 * diagram that the data moved to.
 */
class Diagram
{
    struct CellData;
    struct EdgeData;
    struct AroundCell;
    struct AroundVertex;

public:
    Diagram()                               = default;
    Diagram(const Diagram &)                = default;
    Diagram(Diagram &&) noexcept            = default;
    Diagram &operator=(Diagram &&) noexcept = default;
    ~Diagram()                              = default;

    /**
     * @brief Copies the other diagram first, so this one stays as it was when there is not enough memory.
     */
    Diagram &operator=(const Diagram &other);

    class Edge;
    template<typename Way>
    class EdgeRange;
    template<typename Item, typename Id>
    class ItemIterator;
    using CellEdges   = EdgeRange<AroundCell>;
    using VertexEdges = EdgeRange<AroundVertex>;

    /**
     * @brief Region of places that are closer to its site than to any other site.
     */
    class Cell
    {
    public:
        [[nodiscard]] CellId id() const noexcept
        {
            return id_;
        }

        [[nodiscard]] Site site() const noexcept
        {
            return diagram_->cells_[index(id_)].site;
        }

        /**
         * @brief Half-edges around the cell, counter-clockwise.
         *
         * The range is empty when the site is the only one, or when it is a corner where all angles between
         * the segments are below 180 degrees.
         */
        [[nodiscard]] CellEdges edges() const noexcept;

        bool operator==(const Cell &) const = default;

    private:
        friend class Diagram;
        template<typename Item, typename Id>
        friend class ItemIterator;

        Cell(const Diagram *diagram, CellId id) : diagram_(diagram), id_(id) {}

        const Diagram *diagram_;
        CellId         id_;
    };

    /**
     * @brief Half-edge with the cell on its left side.
     *
     * It may start and end in the same place, because the coordinates are rounded. Such an edge has no direction.
     */
    class Edge
    {
    public:
        [[nodiscard]] EdgeId id() const noexcept
        {
            return id_;
        }

        /**
         * @brief The same edge in the opposite direction, it belongs to the cell on the other side.
         */
        [[nodiscard]] Edge twin() const noexcept
        {
            return {diagram_, static_cast<EdgeId>(static_cast<std::uint32_t>(id_) ^ 1u)};
        }

        /**
         * @brief Next half-edge around the cell, counter-clockwise.
         */
        [[nodiscard]] Edge next() const noexcept
        {
            return {diagram_, static_cast<EdgeId>(data().next)};
        }

        /**
         * @brief Previous half-edge around the cell, counter-clockwise.
         */
        [[nodiscard]] Edge prev() const noexcept
        {
            return {diagram_, static_cast<EdgeId>(data().prev)};
        }

        /**
         * @brief Next half-edge that starts at the same vertex, counter-clockwise.
         */
        [[nodiscard]] Edge next_around_start() const noexcept
        {
            return prev().twin();
        }

        [[nodiscard]] Cell cell() const noexcept
        {
            return {diagram_, static_cast<CellId>(data().cell)};
        }

        /**
         * @brief Id of the vertex where the half-edge starts, or nothing when it comes from infinity.
         */
        [[nodiscard]] std::optional<VertexId> start_id() const noexcept
        {
            return data().start == none ? std::nullopt : std::optional(static_cast<VertexId>(data().start));
        }

        /**
         * @brief Id of the vertex where the half-edge ends, or nothing when it goes to infinity.
         */
        [[nodiscard]] std::optional<VertexId> end_id() const noexcept
        {
            return twin().start_id();
        }

        /**
         * @brief Vertex where the half-edge starts, or nothing when it comes from infinity.
         */
        [[nodiscard]] std::optional<Vertex> start() const noexcept
        {
            return data().start == none ? std::nullopt : std::optional(diagram_->vertices_[data().start]);
        }

        /**
         * @brief Vertex where the half-edge ends, or nothing when it goes to infinity.
         */
        [[nodiscard]] std::optional<Vertex> end() const noexcept
        {
            return twin().start();
        }

        [[nodiscard]] bool is_finite() const noexcept
        {
            return data().start != none && twin().data().start != none;
        }

        [[nodiscard]] EdgeType type() const noexcept
        {
            return diagram_->edge_types_[index(id_) / 2];
        }

        bool operator==(const Edge &) const = default;

    private:
        friend class Diagram;
        template<typename Item, typename Id>
        friend class ItemIterator;

        Edge(const Diagram *diagram, EdgeId id) : diagram_(diagram), id_(id) {}

        const EdgeData &data() const noexcept
        {
            return diagram_->edges_[index(id_)];
        }

        const Diagram *diagram_;
        EdgeId         id_;
    };

    /**
     * @brief Range of the half-edges around one cell or one vertex. Use it as CellEdges or VertexEdges.
     */
    template<typename Way>
    class EdgeRange : public std::ranges::view_interface<EdgeRange<Way>>
    {
    public:
        class Iterator
        {
        public:
            using value_type       = Edge;
            using difference_type  = std::ptrdiff_t;
            using iterator_concept = std::forward_iterator_tag;

            Iterator() = default;

            Edge operator*() const noexcept
            {
                return {diagram_, static_cast<EdgeId>(current_)};
            }

            Iterator &operator++() noexcept
            {
                current_ = Way::next(*diagram_, current_);
                if (current_ == first_) {
                    current_ = none;
                }

                return *this;
            }

            Iterator operator++(int) noexcept
            {
                const Iterator before = *this;
                ++*this;
                return before;
            }

            bool operator==(const Iterator &) const = default;

        private:
            friend class EdgeRange;

            Iterator(const Diagram *diagram, std::uint32_t first, std::uint32_t current) :
                diagram_(diagram),
                first_(first),
                current_(current)
            {}

            const Diagram *diagram_ = nullptr;
            std::uint32_t  first_   = none;
            std::uint32_t  current_ = none;
        };

        Iterator begin() const noexcept
        {
            return {diagram_, first_, first_};
        }

        Iterator end() const noexcept
        {
            return {diagram_, first_, none};
        }

    private:
        friend class Diagram;

        EdgeRange(const Diagram *diagram, std::uint32_t first) : diagram_(diagram), first_(first) {}

        const Diagram *diagram_;
        std::uint32_t  first_;
    };

    /**
     * @brief Iterator over all cells or all half-edges. It refers to the diagram, so it stays valid as long as Cell
     * does.
     */
    template<typename Item, typename Id>
    class ItemIterator
    {
    public:
        using value_type       = Item;
        using difference_type  = std::ptrdiff_t;
        using iterator_concept = std::random_access_iterator_tag;

        /**
         * @brief The members have no default values, because Cells needs this type before Diagram is complete.
         */
        ItemIterator() : diagram_(nullptr), index_(0) {}

        Item operator*() const noexcept
        {
            return {diagram_, static_cast<Id>(index_)};
        }

        Item operator[](difference_type offset) const noexcept
        {
            return *(*this + offset);
        }

        ItemIterator &operator+=(difference_type offset) noexcept
        {
            index_ = static_cast<std::uint32_t>(index_ + offset);
            return *this;
        }

        ItemIterator &operator-=(difference_type offset) noexcept
        {
            return *this += -offset;
        }

        ItemIterator &operator++() noexcept
        {
            return *this += 1;
        }

        ItemIterator &operator--() noexcept
        {
            return *this += -1;
        }

        ItemIterator operator++(int) noexcept
        {
            const ItemIterator before = *this;
            ++*this;
            return before;
        }

        ItemIterator operator--(int) noexcept
        {
            const ItemIterator before = *this;
            --*this;
            return before;
        }

        friend ItemIterator operator+(ItemIterator it, difference_type offset) noexcept
        {
            return it += offset;
        }

        friend ItemIterator operator+(difference_type offset, ItemIterator it) noexcept
        {
            return it += offset;
        }

        friend ItemIterator operator-(ItemIterator it, difference_type offset) noexcept
        {
            return it -= offset;
        }

        friend difference_type operator-(const ItemIterator &first, const ItemIterator &second) noexcept
        {
            return static_cast<difference_type>(first.index_) - static_cast<difference_type>(second.index_);
        }

        bool operator==(const ItemIterator &that) const noexcept
        {
            return index_ == that.index_;
        }

        std::strong_ordering operator<=>(const ItemIterator &that) const noexcept
        {
            return index_ <=> that.index_;
        }

    private:
        friend class Diagram;

        ItemIterator(const Diagram *diagram, std::size_t index) :
            diagram_(diagram),
            index_(static_cast<std::uint32_t>(index))
        {}

        const Diagram *diagram_;
        std::uint32_t  index_;
    };

    using Cells = std::ranges::subrange<ItemIterator<Cell, CellId>>;
    using Edges = std::ranges::subrange<ItemIterator<Edge, EdgeId>>;

    /**
     * @brief All cells, in the order of their ids.
     */
    [[nodiscard]] Cells cells() const & noexcept
    {
        using Iterator = ItemIterator<Cell, CellId>;
        return {Iterator(this, 0), Iterator(this, cells_.size())};
    }

    /**
     * @brief All half-edges, in the order of their ids. The twins are next to each other.
     */
    [[nodiscard]] Edges edges() const & noexcept
    {
        using Iterator = ItemIterator<Edge, EdgeId>;
        return {Iterator(this, 0), Iterator(this, edges_.size())};
    }

    /**
     * @brief All vertices, in the order of their ids.
     */
    [[nodiscard]] std::span<const Vertex> vertices() const & noexcept
    {
        return vertices_;
    }

    /**
     * @brief Half-edges that start at the vertex, counter-clockwise. There are at least three of them.
     */
    [[nodiscard]] VertexEdges edges_around(VertexId id) const & noexcept;

    [[nodiscard]] Cell operator[](CellId id) const & noexcept
    {
        return {this, id};
    }

    [[nodiscard]] Edge operator[](EdgeId id) const & noexcept
    {
        return {this, id};
    }

    [[nodiscard]] const Vertex &operator[](VertexId id) const & noexcept
    {
        return vertices_[index(id)];
    }

    // The results would refer to a diagram that no longer exists.
    void cells() const &&                = delete;
    void edges() const &&                = delete;
    void vertices() const &&             = delete;
    void edges_around(VertexId) const && = delete;
    void operator[](CellId) const &&     = delete;
    void operator[](EdgeId) const &&     = delete;
    void operator[](VertexId) const &&   = delete;

    bool operator==(const Diagram &) const = default;

private:
    friend class detail::DiagramBuilder;

    /// Index of an edge or a vertex that does not exist. The parentheses are there because of the macro max in
    /// windows.h.
    static constexpr std::uint32_t none = (std::numeric_limits<std::uint32_t>::max)();

    struct CellData
    {
        Site          site;
        std::uint32_t first_edge = none;

        bool operator==(const CellData &) const = default;
    };

    /**
     * @brief The twin of a half-edge differs from it only in the lowest bit of the index.
     */
    struct EdgeData
    {
        std::uint32_t start = none;
        std::uint32_t cell  = none;
        std::uint32_t next  = none;
        std::uint32_t prev  = none;

        bool operator==(const EdgeData &) const = default;
    };

    std::vector<CellData>      cells_;
    std::vector<EdgeData>      edges_;
    std::vector<EdgeType>      edge_types_; ///< Common to both twins.
    std::vector<Vertex>        vertices_;
    std::vector<std::uint32_t> vertex_edges_; ///< For each vertex the first half-edge that starts there.
};

struct Diagram::AroundCell
{
    static std::uint32_t next(const Diagram &diagram, std::uint32_t edge) noexcept
    {
        return diagram.edges_[edge].next;
    }
};

struct Diagram::AroundVertex
{
    static std::uint32_t next(const Diagram &diagram, std::uint32_t edge) noexcept
    {
        return diagram.edges_[edge].prev ^ 1u;
    }
};

inline Diagram &Diagram::operator=(const Diagram &other)
{
    if (this != &other) {
        *this = Diagram(other);
    }

    return *this;
}

inline Diagram::CellEdges Diagram::Cell::edges() const noexcept
{
    return {diagram_, diagram_->cells_[index(id_)].first_edge};
}

inline Diagram::VertexEdges Diagram::edges_around(VertexId id) const & noexcept
{
    return {this, vertex_edges_[index(id)]};
}

} // namespace voronoi2d

// The iterators refer to the diagram and not to the range, so algorithms may return them from a temporary range.
template<>
inline constexpr bool std::ranges::enable_borrowed_range<voronoi2d::Diagram::CellEdges> = true;
template<>
inline constexpr bool std::ranges::enable_borrowed_range<voronoi2d::Diagram::VertexEdges> = true;
