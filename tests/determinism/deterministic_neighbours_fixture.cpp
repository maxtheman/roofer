#include <roofer/reconstruction/RegionGrower_DS_CGAL.hpp>

#include <algorithm>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <vector>

namespace {
  using roofer::PointCollection;
  using roofer::arr3f;

  PointCollection make_points(std::initializer_list<arr3f> values) {
    PointCollection points;
    points.insert(points.end(), values.begin(), values.end());
    return points;
  }

  size_t find_point(const PointCollection& points, const arr3f& target) {
    const auto found = std::find(points.begin(), points.end(), target);
    return static_cast<size_t>(std::distance(points.begin(), found));
  }

  roofer::regiongrower::CGAL_RegionGrowerDS::vecvecui neighbour_graph(
      PointCollection& points, size_t count) {
    return roofer::regiongrower::CGAL_RegionGrowerDS(points, count).neighbours;
  }

  std::vector<arr3f> selected_points(const PointCollection& points,
                                     const std::vector<size_t>& indices) {
    std::vector<arr3f> selected;
    for (const auto index : indices) selected.push_back(points[index]);
    std::sort(selected.begin(), selected.end());
    return selected;
  }

  roofer::regiongrower::NeighbourGraph legacy_neighbours(
      const PointCollection& points, size_t requested_count) {
    using namespace roofer::regiongrower;
    std::vector<PointIndex> indexed_points;
    for (size_t index = 0; index < points.size(); ++index) {
      const auto& point = points[index];
      indexed_points.emplace_back(
          roofer::Point(point[0], point[1], point[2]), index);
    }
    SearchTree tree;
    tree.insert(indexed_points.begin(), indexed_points.end());
    NeighbourGraph graph(points.size());
    for (const auto& query : indexed_points) {
      NeighbourSearch search(tree, query.first, requested_count + 1);
      for (auto neighbour = search.begin() + 1; neighbour != search.end();
           ++neighbour) {
        graph[query.second].push_back(neighbour->first.second);
      }
    }
    return graph;
  }
}  // namespace

int main() {
  PointCollection points = make_points(
      {{0.0F, 0.0F, 0.0F},  {-1.0F, 0.0F, 0.0F},
       {1.0F, 0.0F, 0.0F},  {0.0F, -1.0F, 0.0F},
       {0.0F, 1.0F, 0.0F},  {-2.0F, 0.0F, 0.0F},
       {2.0F, 0.0F, 0.0F}});
  const std::vector<arr3f> expected{{-1.0F, 0.0F, 0.0F},
                                    {0.0F, -1.0F, 0.0F},
                                    {0.0F, 1.0F, 0.0F}};
  PointCollection boundary_points(points.begin() + 1, points.end());
  std::sort(boundary_points.begin(), boundary_points.end());
  do {
    PointCollection permutation{{0.0F, 0.0F, 0.0F}};
    permutation.insert(permutation.end(), boundary_points.begin(),
                       boundary_points.end());
    const auto graph = neighbour_graph(permutation, 3);
    const size_t centre = find_point(permutation, {0.0F, 0.0F, 0.0F});
    if (selected_points(permutation, graph[centre]) != expected) {
      std::cerr << "equal-distance selection changed under permutation\n";
      return 1;
    }
  } while (std::next_permutation(boundary_points.begin(),
                                 boundary_points.end()));

  PointCollection duplicates = make_points(
      {{0.0F, 0.0F, 0.0F}, {0.0F, 0.0F, 0.0F}, {1.0F, 0.0F, 0.0F}});
  try {
    static_cast<void>(neighbour_graph(duplicates, 1));
    std::cerr << "ambiguous duplicate coordinates were accepted\n";
    return 1;
  } catch (const std::invalid_argument&) {
  }

  PointCollection nonfinite = make_points(
      {{std::numeric_limits<float>::quiet_NaN(), 1.0F, 0.0F}});
  try {
    static_cast<void>(neighbour_graph(nonfinite, 1));
    std::cerr << "nonfinite coordinates were accepted\n";
    return 1;
  } catch (const std::invalid_argument&) {
  }

  PointCollection unique_distances = make_points(
      {{0.0F, 0.0F, 0.0F}, {1.0F, 0.0F, 0.0F},
       {3.0F, 0.0F, 0.0F}, {7.0F, 0.0F, 0.0F},
       {15.0F, 0.0F, 0.0F}, {31.0F, 0.0F, 0.0F}});
  if (roofer::regiongrower::deterministic_neighbours(unique_distances, 2) !=
      legacy_neighbours(unique_distances, 2)) {
    std::cerr << "non-tie neighbourhood changed from the baseline\n";
    return 1;
  }
  return 0;
}
