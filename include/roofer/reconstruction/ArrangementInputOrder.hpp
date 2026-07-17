// Copyright (c) 2018-2024 TU Delft 3D geoinformation group, Ravi Peters (3DGI),
// and Balazs Dukai (3DGI)

// This file is part of roofer (https://github.com/3DBAG/roofer)

// roofer is free software: you can redistribute it and/or modify it under the
// terms of the GNU General Public License as published by the Free Software
// Foundation, either version 3 of the License, or (at your option) any later
// version.

#pragma once

#include <CGAL/Kernel/global_functions_2.h>

#include <algorithm>
#include <vector>

#include <roofer/reconstruction/cgal_shared_definitions.hpp>

namespace roofer::reconstruction {

  inline std::vector<EPECK::Segment_2> canonicalize_arrangement_input(
      const std::vector<EPECK::Segment_2>& input_edges) {
    auto canonical_edges = input_edges;
    for (auto& edge : canonical_edges) {
      if (CGAL::compare_xy(edge.target(), edge.source()) == CGAL::SMALLER) {
        edge = EPECK::Segment_2(edge.target(), edge.source());
      }
    }
    std::sort(canonical_edges.begin(), canonical_edges.end(),
              [](const EPECK::Segment_2& lhs,
                 const EPECK::Segment_2& rhs) {
                const auto source_order =
                    CGAL::compare_xy(lhs.source(), rhs.source());
                if (source_order != CGAL::EQUAL) {
                  return source_order == CGAL::SMALLER;
                }
                return CGAL::compare_xy(lhs.target(), rhs.target()) ==
                       CGAL::SMALLER;
              });
    return canonical_edges;
  }

}  // namespace roofer::reconstruction
