// Copyright (c) 2018-2024 TU Delft 3D geoinformation group, Ravi Peters (3DGI),
// and Balazs Dukai (3DGI)

// This file is part of roofer (https://github.com/3DBAG/roofer)

// geoflow-roofer was created as part of the 3DBAG project by the TU Delft 3D
// geoinformation group (3d.bk.tudelf.nl) and 3DGI (3dgi.nl)

// geoflow-roofer is free software: you can redistribute it and/or modify it
// under the terms of the GNU General Public License as published by the Free
// Software Foundation, either version 3 of the License, or (at your option) any
// later version. geoflow-roofer is distributed in the hope that it will be
// useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General
// Public License for more details. You should have received a copy of the GNU
// General Public License along with geoflow-roofer. If not, see
// <https://www.gnu.org/licenses/>.

// Author(s):
// Ravi Peters

#pragma once

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Plane_3.h>
#include <CGAL/linear_least_squares_fitting_3.h>

#include <algorithm>
#include <cmath>
#include <deque>
#include <roofer/common/datastructures.hpp>
#include <roofer/reconstruction/RegionGrower.hpp>
#include <roofer/reconstruction/RegionGrower_DS_CGAL.hpp>
#include <roofer/reconstruction/cgal_shared_definitions.hpp>
#include <stdexcept>
#include <tuple>

namespace roofer {

  namespace planedect {

    class PlaneDS : public regiongrower::CGAL_RegionGrowerDS {
     public:
      roofer::vec3f& normals;
      std::vector<Plane> seed_planes;

      PlaneDS(roofer::PointCollection& points, roofer::vec3f& normals,
              size_t N = 15)
          : CGAL_RegionGrowerDS(points, N), normals(normals){};

      // Note this crashes when idx.size()==1;
      inline double fit_plane(std::vector<size_t>& idx, Plane& plane) {
        std::vector<Point> neighbor_points;
        for (auto i : idx)
          neighbor_points.push_back(
              Point(points[i][0], points[i][1], points[i][2]));
        double quality = linear_least_squares_fitting_3(
            neighbor_points.begin(), neighbor_points.end(), plane,
            CGAL::Dimension_tag<0>());
        return quality;
      }

      inline auto seed_geometry_key(size_t index) const {
        const auto& point = points[index];
        const auto& normal = normals[index];
        return std::tuple(point[0], point[1], point[2], normal[0], normal[1],
                          normal[2]);
      }

      virtual std::deque<size_t> get_seeds() override {
        if (normals.size() != size) {
          throw std::invalid_argument(
              "plane seed ordering requires one normal per point");
        }
        for (const auto& normal : normals) {
          if (!std::isfinite(normal[0]) || !std::isfinite(normal[1]) ||
              !std::isfinite(normal[2])) {
            throw std::invalid_argument(
                "plane seed ordering requires finite normals");
          }
        }
        struct Seed {
          size_t index;
          double quality;
        };

        std::vector<Seed> seeds;
        seeds.reserve(size);
        Plane plane;
        for (size_t index = 0; index < size; ++index) {
          auto neighbours = get_neighbours(index);
          auto quality = fit_plane(neighbours, plane);
          seeds.push_back({index, quality});
        }
        std::sort(seeds.begin(), seeds.end(), [&](const auto& lhs,
                                                  const auto& rhs) {
          if (std::isnan(lhs.quality) != std::isnan(rhs.quality))
            return !std::isnan(lhs.quality);
          if (lhs.quality != rhs.quality) return lhs.quality > rhs.quality;
          return seed_geometry_key(lhs.index) < seed_geometry_key(rhs.index);
        });

        std::deque<size_t> seed_order;
        for (const auto& seed : seeds) seed_order.push_back(seed.index);
        return seed_order;
      }
    };

    class PlaneRegion : public regiongrower::Region {
     public:
      using regiongrower::Region::Region;
      Plane plane;
      std::vector<size_t> inliers;
    };

    class DistAndNormalTester {
     public:
      float dist_thres;
      float normal_thres;
      size_t n_refit, refit_counter = 0;

      DistAndNormalTester(float dist_thres = 0.04, float normal_thres = 0.9,
                          size_t n_refit = 5)
          : dist_thres(dist_thres),
            normal_thres(normal_thres),
            n_refit(n_refit){};

      bool is_valid(PlaneDS& cds, size_t candidate, size_t neighbour,
                    PlaneRegion& shape) {
        Point p_c = Point(cds.points[candidate][0], cds.points[candidate][1],
                          cds.points[candidate][2]);
        Vector n_c =
            Vector(cds.normals[candidate][0], cds.normals[candidate][1],
                   cds.normals[candidate][2]);
        Point p = Point(cds.points[neighbour][0], cds.points[neighbour][1],
                        cds.points[neighbour][2]);
        Vector n = Vector(cds.normals[neighbour][0], cds.normals[neighbour][1],
                          cds.normals[neighbour][2]);

        if (shape.inliers.size() == 0) {
          shape.plane = Plane(p_c, n_c);
          shape.inliers.push_back(candidate);
        }

        bool valid =
            (CGAL::squared_distance(shape.plane, p) < dist_thres) &&
            (std::abs(shape.plane.orthogonal_vector() * n) > normal_thres);
        if (valid) {
          shape.inliers.push_back(neighbour);
          if (shape.inliers.size() % n_refit == 0) {
            cds.fit_plane(shape.inliers, shape.plane);
          }
        }
        return valid;
      }
    };

  }  // namespace planedect

}  // namespace roofer
