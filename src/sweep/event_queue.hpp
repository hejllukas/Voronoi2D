// Copyright 2026 Lukáš Hejl
// Modified in 2026 from Boost.Polygon, see THIRD_PARTY.md.
// SPDX-License-Identifier: AGPL-3.0-or-later AND BSL-1.0

// Copyright Andrii Sydorchuk 2010-2012. Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

#include <list>
#include <queue>
#include <vector>

namespace voronoi2d::detail {

/**
 * @brief The queue of circle events.
 *
 * Some of them become inactive while they wait, and a priority queue can't change its elements. So the events stay in
 * a list and the priority queue only orders their places in it.
 */
template<typename T, typename Predicate>
class EventQueue
{
public:
    EventQueue() {}

    EventQueue(const EventQueue &)            = delete;
    EventQueue &operator=(const EventQueue &) = delete;

    bool empty() const
    {
        return queue_.empty();
    }

    const T &top() const
    {
        return *queue_.top();
    }

    void pop()
    {
        const Iterator event = queue_.top();
        queue_.pop();
        events_.erase(event);
    }

    /**
     * @brief Copies the event into the queue. The reference is valid until the event is removed.
     */
    T &push(const T &new_event)
    {
        events_.push_front(new_event);
        queue_.push(events_.begin());
        return events_.front();
    }

private:
    using Iterator = typename std::list<T>::iterator;

    struct Comparison
    {
        bool operator()(const Iterator &event1, const Iterator &event2) const
        {
            return is_later_(*event1, *event2);
        }

        Predicate is_later_;
    };

    std::priority_queue<Iterator, std::vector<Iterator>, Comparison> queue_;
    std::list<T>                                                     events_;
};
} // namespace voronoi2d::detail
