// Copyright (c) 2018-2024 TU Delft 3D geoinformation group, Ravi Peters (3DGI),
// and Balazs Dukai (3DGI)

// This file is part of roofer (https://github.com/3DBAG/roofer)

// roofer is free software: you can redistribute it and/or modify it under the
// terms of the GNU General Public License as published by the Free Software
// Foundation, either version 3 of the License, or (at your option) any later
// version.

#pragma once

#include <CGAL/Kernel/global_functions_2.h>
#include <CGAL/number_utils.h>

#include <algorithm>
#include <utility>
#include <vector>

#include <roofer/reconstruction/cgal_shared_definitions.hpp>

namespace roofer::reconstruction {

  template <typename>
  inline constexpr bool unsupported_exact_rational_v = false;

  template <typename ExactRational>
  inline void canonicalize_exact_rational(ExactRational& value) {
    if constexpr (requires { value.canonicalize(); }) {
      value.canonicalize();
    } else if constexpr (requires { value.backend().data(); }) {
      mpq_canonicalize(value.backend().data());
    } else {
      static_assert(unsupported_exact_rational_v<ExactRational>,
                    "Unsupported EPECK exact-rational backend");
    }
  }

  inline EPECK::FT materialize_exact_coordinate(const EPECK::FT& coordinate) {
    // EPECK::FT is a Lazy_exact_nt. Preserve the exact rational value while
    // replacing its construction DAG and cached interval with a canonical
    // exact leaf. Equal GMP rationals can otherwise retain representation-
    // distinct numerator/denominator pairs (for example 1 and 2/2).
    auto exact_coordinate = CGAL::exact(coordinate);
    canonicalize_exact_rational(exact_coordinate);
    return EPECK::FT(std::move(exact_coordinate));
  }

  inline EPECK::Point_2 materialize_exact_point(
      const EPECK::Point_2& point) {
    return EPECK::Point_2(materialize_exact_coordinate(point.x()),
                          materialize_exact_coordinate(point.y()));
  }

  inline std::vector<EPECK::Segment_2> canonicalize_arrangement_input(
      const std::vector<EPECK::Segment_2>& input_edges) {
    std::vector<EPECK::Segment_2> canonical_edges;
    canonical_edges.reserve(input_edges.size());
    for (const auto& edge : input_edges) {
      auto source = materialize_exact_point(edge.source());
      auto target = materialize_exact_point(edge.target());
      if (CGAL::compare_xy(target, source) == CGAL::SMALLER) {
        std::swap(source, target);
      }
      canonical_edges.emplace_back(std::move(source), std::move(target));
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
