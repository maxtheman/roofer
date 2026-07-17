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
#include <algorithm>
#include <deque>
#include <random>
#include <roofer/common/common.hpp>
#include <roofer/reconstruction/DeterministicNeighbours.hpp>
#include <roofer/reconstruction/cgal_shared_definitions.hpp>
#include <vector>

namespace roofer {

  namespace regiongrower {

    class CGAL_RegionGrowerDS {
     public:
      using vecvecui = NeighbourGraph;

      roofer::PointCollection& points;
      vecvecui neighbours;
      size_t size;

      CGAL_RegionGrowerDS(roofer::PointCollection& points, size_t N = 15)
          : points(points) {
        size = points.size();

        neighbours = deterministic_neighbours(points, N);
      };
      virtual std::deque<size_t> get_seeds() {
        std::deque<size_t> seeds;
        for (size_t i = 0; i < size; ++i) {
          seeds.push_back(i);
        }
        std::random_device rd;
        std::mt19937 g(rd());
        std::shuffle(seeds.begin(), seeds.end(), g);
        return seeds;
      }
      std::vector<size_t> get_neighbours(size_t idx) { return neighbours[idx]; }
    };

  }  // namespace regiongrower

}  // namespace roofer
