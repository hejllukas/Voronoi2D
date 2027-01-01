// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include <cstddef>
#include <deque>
#include <functional>
#include <queue>
#include <vector>

namespace voronoi2d::detail {

/**
 * @brief The queue of circle events.
 *
 * Some of them become inactive while they wait, and a priority queue can't change its elements. So the events stay in
 * one place and the priority queue only orders pointers to them. Adding and removing an event takes O(log n) time for n
 * events.
 */
template<typename T, typename Predicate>
class EventQueue
{
public:
    /**
     * @brief The queue refers to its own members.
     */
    EventQueue() : queue_(comparison_) {}

    EventQueue(const EventQueue &)            = delete;
    EventQueue &operator=(const EventQueue &) = delete;

    bool empty() const
    {
        return queue_.empty();
    }

    const T &top() const
    {
        return *queue_.top().event;
    }

    void pop()
    {
        free_events_.push_back(queue_.top().event);
        queue_.pop();
    }

    /**
     * @brief Copies the event into the queue. The reference is valid until the event is removed.
     */
    T &push(const T &new_event)
    {
        T *event;
        if (free_events_.empty()) {
            event = &events_.emplace_back(new_event);
        } else {
            event = free_events_.back();
            free_events_.pop_back();
            *event = new_event;
        }

        queue_.push(Item{event, pushed_++});
        return *event;
    }

    /**
     * @brief Removes everything and sets the order of the next events.
     */
    void clear(const Predicate &predicate = Predicate())
    {
        while (!queue_.empty()) {
            queue_.pop();
        }

        events_.clear();
        free_events_.clear();
        comparison_.is_later_ = predicate;
    }

private:
    /**
     * @brief Event with the order in which it came, that decides between equal events.
     */
    struct Item
    {
        T          *event;
        std::size_t push_order;
    };

    /**
     * @brief The order of a priority queue, which has the largest item first.
     */
    struct Comparison
    {
        bool operator()(const Item &item1, const Item &item2) const
        {
            if (is_later_(*item1.event, *item2.event)) {
                return true;
            }

            return !is_later_(*item2.event, *item1.event) && item1.push_order > item2.push_order;
        }

        Predicate is_later_;
    };

    /// The queue copies its comparison often, so it gets only a reference.
    Comparison                                                                             comparison_;
    std::priority_queue<Item, std::vector<Item>, std::reference_wrapper<const Comparison>> queue_;
    /// The events do not move, the queue refers to them. Places of removed events are used again.
    std::deque<T>    events_;
    std::vector<T *> free_events_;
    std::size_t      pushed_ = 0;
};
} // namespace voronoi2d::detail
