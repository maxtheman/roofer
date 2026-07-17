#include <roofer/reconstruction/RegionGrower_DS_CGAL.hpp>

#include <algorithm>
#include <initializer_list>
#include <iostream>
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
  const auto duplicate_graph = neighbour_graph(duplicates, 1);
  if (duplicate_graph[0] != std::vector<size_t>{1} ||
      duplicate_graph[1] != std::vector<size_t>{0}) {
    std::cerr << "query identity was not removed exactly\n";
    return 1;
  }
  return 0;
}
