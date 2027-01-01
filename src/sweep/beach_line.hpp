// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#pragma once

#include <algorithm>
#include <array>
#include <deque>
#include <vector>

namespace voronoi2d::detail {

/**
 * @brief The nodes of the beach line from the lowest one to the highest one.
 *
 * It is a balanced binary tree (AVL), but the nodes are inserted by their position and they are never compared with
 * each other. There is no order that two nodes would always have. They only answer whether they are below a new site,
 * that is how the place for the site is found. The shape of the tree does not depend on the standard library, so the
 * answer never does either.
 *
 * The nodes do not move, so iterators stay valid until their node is erased. Finding a place, inserting and erasing
 * take O(log n) time for n nodes.
 */
template<typename T>
class BeachLine
{
private:
    /**
     * @brief The end of the line is a link without a value.
     *
     * Its neighbors are the last node and the first one.
     */
    struct Link
    {
        std::array<Link *, 2> sides = {this, this};
    };

    /**
     * @brief A value with its place in the line and in the tree.
     */
    struct Node : public Link
    {
        explicit Node(const T &new_value) : value(new_value) {}

        T     value;
        Node *parent = nullptr;
        /// The lower child and the higher one.
        std::array<Node *, 2> children = {};
        int                   height   = 1;
    };

public:
    /**
     * @brief Position in the line. It stays valid until its node is erased.
     */
    class Iterator
    {
    public:
        Iterator() : link_(nullptr) {}

        T &operator*() const
        {
            return static_cast<Node *>(link_)->value;
        }

        T *operator->() const
        {
            return &**this;
        }

        Iterator &operator++()
        {
            link_ = link_->sides[1];
            return *this;
        }

        Iterator &operator--()
        {
            link_ = link_->sides[0];
            return *this;
        }

        bool operator==(const Iterator &that) const = default;

    private:
        friend class BeachLine;

        explicit Iterator(Link *link) : link_(link) {}

        Link *link_;
    };

    BeachLine() : root_(nullptr) {}

    BeachLine(const BeachLine &)            = delete;
    BeachLine &operator=(const BeachLine &) = delete;

    Iterator begin()
    {
        return Iterator(end_.sides[1]);
    }

    Iterator end()
    {
        return Iterator(&end_);
    }

    /**
     * @brief Returns the first node for which the function returns false.
     *
     * The function tells whether the node is below the place that is searched for.
     */
    template<typename Function>
    Iterator find_first_above(const Function &is_below)
    {
        Link *result = &end_;
        Node *node   = root_;
        while (node) {
            const bool is_node_below = is_below(node->value);
            if (!is_node_below) {
                result = node;
            }

            node = node->children[is_node_below];
        }

        return Iterator(result);
    }

    /**
     * @brief Inserts the value before the position and returns its node.
     */
    Iterator insert(Iterator position, const T &value)
    {
        Node       *node     = new_node(value);
        Link *const next     = position.link_;
        Link *const previous = next->sides[0];
        node->sides[0]       = previous;
        node->sides[1]       = next;
        previous->sides[1] = next->sides[0] = node;
        // One of two neighbors never has a child on the side of the other one.
        if (!root_) {
            root_ = node;
        } else if (next != &end_ && !static_cast<Node *>(next)->children[0]) {
            set_child(static_cast<Node *>(next), 0, node);
        } else {
            set_child(static_cast<Node *>(previous), 1, node);
        }

        balance(node->parent);
        return Iterator(node);
    }

    void erase(Iterator position)
    {
        Node *const node         = static_cast<Node *>(position.link_);
        node->sides[0]->sides[1] = node->sides[1];
        node->sides[1]->sides[0] = node->sides[0];
        Node *changed            = node->parent;
        if (!node->children[0] || !node->children[1]) {
            replace(node, node->children[node->children[0] == nullptr]);
        } else {
            // The next node takes the place, it has no lower child.
            Node *const next = static_cast<Node *>(node->sides[1]);
            changed          = next;
            if (next->parent != node) {
                changed = next->parent;
                replace(next, next->children[1]);
                set_child(next, 1, node->children[1]);
            }

            replace(node, next);
            set_child(next, 0, node->children[0]);
            next->height = node->height;
        }

        balance(changed);
        free_nodes_.push_back(node);
    }

    void clear()
    {
        end_.sides[0] = end_.sides[1] = &end_;
        root_                         = nullptr;
        nodes_.clear();
        free_nodes_.clear();
    }

private:
    /**
     * @brief Returns a node with the value that is not connected yet.
     */
    Node *new_node(const T &value)
    {
        if (free_nodes_.empty()) {
            return &nodes_.emplace_back(value);
        }

        Node *const node = free_nodes_.back();
        free_nodes_.pop_back();
        *node = Node(value);
        return node;
    }

    /**
     * @brief Returns the height of the tree below the node, zero for none.
     */
    static int height_of(const Node *node)
    {
        return node ? node->height : 0;
    }

    /**
     * @brief Connects the node, or none, with its new parent.
     */
    static void set_child(Node *parent, int side, Node *child)
    {
        parent->children[side] = child;
        if (child) {
            child->parent = parent;
        }
    }

    /**
     * @brief Puts another node, or none, under the parent of the node.
     */
    void replace(Node *node, Node *that)
    {
        if (node->parent) {
            set_child(node->parent, node->parent->children[1] == node, that);
        } else {
            root_ = that;
            if (that) {
                that->parent = nullptr;
            }
        }
    }

    /**
     * @brief The child on the given side becomes the parent of the node.
     */
    Node *rotate(Node *node, int side)
    {
        Node *const child = node->children[side];
        replace(node, child);
        set_child(node, side, child->children[1 - side]);
        set_child(child, 1 - side, node);
        update_height(node);
        update_height(child);
        return child;
    }

    static void update_height(Node *node)
    {
        node->height = 1 + std::max(height_of(node->children[0]), height_of(node->children[1]));
    }

    /**
     * @brief Restores the balance of the node and of everything above it.
     */
    void balance(Node *node)
    {
        for (; node; node = node->parent) {
            const int difference = height_of(node->children[1]) - height_of(node->children[0]);
            if (difference < -1 || difference > 1) {
                const int   side  = difference > 0;
                Node *const child = node->children[side];
                if (height_of(child->children[side]) < height_of(child->children[1 - side])) {
                    rotate(child, 1 - side);
                }

                node = rotate(node, side);
            } else {
                const int old_height = node->height;
                update_height(node);
                if (node->height == old_height) {
                    return;
                }
            }
        }
    }

    Link  end_;
    Node *root_;
    /// Places of erased nodes are used again.
    std::deque<Node>    nodes_;
    std::vector<Node *> free_nodes_;
};

} // namespace voronoi2d::detail
