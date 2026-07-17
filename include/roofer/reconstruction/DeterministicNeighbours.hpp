// Copyright (c) 2018-2024 TU Delft 3D geoinformation group, Ravi Peters
// (3DGI), and Balazs Dukai (3DGI)

// This file is part of roofer (https://github.com/3DBAG/roofer)

#pragma once

#include <CGAL/Orthogonal_k_neighbor_search.h>
#include <CGAL/Search_traits_3.h>
#include <CGAL/Search_traits_adapter.h>
#include <CGAL/property_map.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <roofer/common/common.hpp>
#include <roofer/reconstruction/cgal_shared_definitions.hpp>
#include <stdexcept>
#include <tuple>
#include <unordered_set>
#include <utility>
#include <vector>

namespace roofer::regiongrower {

  using PointIndex = std::pair<Point, size_t>;
  using NeighbourGraph = std::vector<std::vector<size_t>>;
  using SearchTraitsBase = CGAL::Search_traits_3<EPICK>;
  using SearchTraits = CGAL::Search_traits_adapter<
      PointIndex, CGAL::First_of_pair_property_map<PointIndex>,
      SearchTraitsBase>;
  using NeighbourSearch = CGAL::Orthogonal_k_neighbor_search<SearchTraits>;
  using SearchTree = NeighbourSearch::Tree;

  struct NeighbourCandidate {
    size_t index;
    double squared_distance;
  };

  struct Coordinate {
    float x;
    float y;
    float z;

    bool operator==(const Coordinate&) const = default;
  };

  struct CoordinateHash {
    size_t operator()(const Coordinate& coordinate) const noexcept {
      size_t hash = std::hash<float>{}(coordinate.x);
      hash ^= std::hash<float>{}(coordinate.y) + 0x9e3779b9U + (hash << 6U) +
              (hash >> 2U);
      hash ^= std::hash<float>{}(coordinate.z) + 0x9e3779b9U + (hash << 6U) +
              (hash >> 2U);
      return hash;
    }
  };

  inline void validate_coordinates(const roofer::PointCollection& points) {
    std::unordered_set<Coordinate, CoordinateHash> seen;
    seen.reserve(points.size());
    for (const auto& point : points) {
      if (!std::isfinite(point[0]) || !std::isfinite(point[1]) ||
          !std::isfinite(point[2])) {
        throw std::invalid_argument(
            "deterministic neighbours require finite XYZ coordinates");
      }
      if (!seen.insert({point[0], point[1], point[2]}).second) {
        throw std::invalid_argument(
            "deterministic neighbours reject duplicate XYZ coordinates");
      }
    }
  }

  inline auto geometry_key(const roofer::PointCollection& points,
                           size_t index) {
    const auto& point = points[index];
    return std::tuple(point[0], point[1], point[2]);
  }

  // CGAL may return an arbitrary subset when multiple points share the kth
  // distance. Expand through that complete distance shell, then use geometry
  // as the tie breaker. The query is removed by identity, not by assuming it is
  // the first zero-distance result.
  inline NeighbourGraph deterministic_neighbours(
    const roofer::PointCollection& points, size_t requested_count) {
    const size_t size = points.size();
    NeighbourGraph neighbours(size);
    validate_coordinates(points);
    if (size < 2 || requested_count == 0) return neighbours;

    std::vector<PointIndex> indexed_points;
    indexed_points.reserve(size);
    for (size_t index = 0; index < size; ++index) {
      const auto& point = points[index];
      indexed_points.emplace_back(Point(point[0], point[1], point[2]), index);
    }
    SearchTree tree;
    tree.insert(indexed_points.begin(), indexed_points.end());

    const size_t target = std::min(requested_count, size - 1);
    for (const auto& query : indexed_points) {
      size_t search_count = std::min(size, target + 1);
      std::vector<NeighbourCandidate> candidates;
      while (true) {
        candidates.clear();
        NeighbourSearch search(tree, query.first, search_count);
        size_t returned_count = 0;
        double farthest_distance = 0.0;
        for (auto candidate = search.begin(); candidate != search.end();
             ++candidate) {
          ++returned_count;
          const double squared_distance = CGAL::to_double(candidate->second);
          farthest_distance = std::max(farthest_distance, squared_distance);
          if (candidate->first.second != query.second) {
            candidates.push_back(
                {candidate->first.second, squared_distance});
          }
        }
        std::sort(candidates.begin(), candidates.end(),
                  [&](const auto& lhs, const auto& rhs) {
                    if (lhs.squared_distance != rhs.squared_distance)
                      return lhs.squared_distance < rhs.squared_distance;
                    return geometry_key(points, lhs.index) <
                           geometry_key(points, rhs.index);
                  });

        const bool exhausted =
            returned_count < search_count || search_count == size;
        if (candidates.size() >= target) {
          const double cutoff = candidates[target - 1].squared_distance;
          if (exhausted || farthest_distance > cutoff) break;
        } else if (exhausted) {
          break;
        }
        search_count = std::min(size, search_count * 2);
      }

      auto& row = neighbours[query.second];
      row.reserve(target);
      for (size_t index = 0; index < std::min(target, candidates.size());
           ++index) {
        row.push_back(candidates[index].index);
      }
    }
    return neighbours;
  }

}  // namespace roofer::regiongrower
