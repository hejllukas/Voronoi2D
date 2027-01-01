// Copyright 2026 Lukáš Hejl
// SPDX-License-Identifier: AGPL-3.0-or-later

#include "sweep/sweepline.hpp"

#include "sweep/sweepline_impl.hpp"

namespace voronoi2d::detail {

// The only version that the library uses. The tests make others, with decisions that are wrong on purpose.
template class Sweepline<>;

} // namespace voronoi2d::detail
