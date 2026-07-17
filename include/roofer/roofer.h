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
// Ivan Paden
// Ravi Peters
#pragma once

#include <roofer/reconstruction/AlphaShaper.hpp>
#include <roofer/reconstruction/ArrangementBuilder.hpp>
#include <roofer/reconstruction/ArrangementDissolver.hpp>
#include <roofer/reconstruction/ArrangementExtruder.hpp>
#include <roofer/reconstruction/ArrangementInputOrder.hpp>
#include <roofer/reconstruction/ArrangementOptimiser.hpp>
#include <roofer/reconstruction/ArrangementSnapper.hpp>
#include <roofer/reconstruction/DiagnosticHashes.hpp>
#include <roofer/reconstruction/ElevationProvider.hpp>
#include <roofer/reconstruction/LineDetector.hpp>
#include <roofer/reconstruction/LineRegulariser.hpp>
#include <roofer/reconstruction/MeshTriangulator.hpp>
#include <roofer/reconstruction/PlaneDetector.hpp>
#include <roofer/reconstruction/PlaneIntersector.hpp>
#include <roofer/reconstruction/SegmentRasteriser.hpp>
#include <roofer/reconstruction/cdt_util.hpp>

#include "CGAL/Polygon_with_holes_2.h"

#include <bit>
#include <chrono>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <string_view>
namespace roofer {

  namespace detail {
    class ReconstructionStageTrace {
     public:
      ReconstructionStageTrace()
          : enabled_(std::getenv("ROOFER_STAGE_DIAGNOSTICS") != nullptr),
            started_(Clock::now()),
            previous_(started_) {}

      void mark(std::string_view stage, std::string_view count_a_name = {},
                size_t count_a = 0, std::string_view count_b_name = {},
                size_t count_b = 0) {
        if (!enabled_) return;
        const auto now = Clock::now();
        const auto elapsed = std::chrono::duration<double, std::milli>(
                                 now - previous_)
                                 .count();
        const auto total =
            std::chrono::duration<double, std::milli>(now - started_).count();
        std::cerr << "ROOFER_STAGE stage=" << stage << " elapsed_ms=" << elapsed
                  << " total_ms=" << total;
        if (!count_a_name.empty())
          std::cerr << " " << count_a_name << "=" << count_a;
        if (!count_b_name.empty())
          std::cerr << " " << count_b_name << "=" << count_b;
        std::cerr << std::endl;
        previous_ = now;
      }

     private:
      using Clock = std::chrono::steady_clock;
      bool enabled_;
      Clock::time_point started_;
      Clock::time_point previous_;
    };
  }  // namespace detail

  /**
   * @brief Configuration parameters for the roofer building
   * reconstruction algorithm. Coordinate units are assumed to be in meters.
   */
  struct ReconstructionConfig {
    /**
     * @brief Complexity factor for building model geometry.
     *
     * A number between `0.0` and `1.0`. Higher values lead to
     * more detailed building models, lower values to simpler models.
     */
    float complexity_factor = 0.888;
    /**
     * @brief Set to true to activate the procedure that
     * clips parts from the input footprint wherever patches of ground points
     * are detected. May cause irregular outlines in reconstruction result.
     */
    bool clip_ground = true;
    /**
     * @brief Requested Level of Detail
     * - 12: LoD 1.2
     * - 13: LoD 1.3
     * - 22: LoD 2.2
     */
    int lod = 22;
    /**
     * @brief Step height used for LoD13 generalisation, i.e. roofparts with a
     * height discontinuity that is smaller than this value are merged. Only
     * affects LoD 1.3 reconstructions. Unit: meters.
     */
    float lod13_step_height = 3.;
    /**
     * @brief Floor elevation in case it is not provided by the
     * footprint (API only).
     */
    float floor_elevation = 0.;
    /**
     * @brief Force flat floor instead of using the
     * elevation of the footprint (API only).
     */
    bool override_with_floor_elevation = false;

    /**
     * @brief Number of points used in nearest neighbour queries
     * during plane detection.
     */
    int plane_detect_k = 15;

    /**
     * @brief Minimum number of points required for detecting a plane.
     */
    int plane_detect_min_points = 20;

    /**
     * @brief # Maximum distance from candidate points to plane during
     * plane fitting procedure. Higher values offer more robustness against
     * oversegmentation in plane detection, lower values give more planes that
     * are closer to the point cloud. Unit: meters.
     */
    float plane_detect_epsilon = 0.200000;

    /**
     * @brief Maximum allowed angle between points inside the same
     * detected plane. This value is compared to the dot product between two
     * unit normals. Eg. 0 means 90 degrees (orthogonal normals), and 1.0 means
     * 0 degrees (parallel normals)
     */
    float plane_detect_normal_angle = 0.750000;

    /**
     * @brief Maximum distance from candidate points to line during line
     * fitting procedure. Higher values offer more robustness against irregular
     * lines, lower values give more accurate lines (ie. more closely wrapping
     * around point cloud). Unit: meters.
     */
    float line_detect_epsilon = 1.000000;

    /**
     * @brief Distance used in computing alpha-shape of detected plane
     * segments prior to line detection. Higher values offer more robustness
     * against irregular lines, lower values give more accurate lines (ie. more
     * closely wrapping around point cloud). Unit: meters.
     */
    float thres_alpha = 0.250000;

    /**
     * @brief Maximum distance to merge lines during line regularisation
     * (after line detection). Approximately parallel lines that are closer to
     * each other than this threshold are merged. Higher values yield more
     * regularisation, lower values preserve more finer details. Unit: meters.
     */
    float thres_reg_line_dist = 0.800000;

    /**
     * @brief Extension of regularised lines prior to optimisation. Used
     * to compensate for undetected parts in the roofpart boundaries. Use higher
     * values when the input pointcloud is less dense. However, setting this too
     * high can lead to unrealistic reconstruction results. Unit: meters.
     */
    float thres_reg_line_ext = 3.000000;
    // lod1_extrude_to_max=false

    bool is_valid() {
      return complexity_factor >= 0 && complexity_factor <= 1.0 &&
             (lod == 12 || lod == 13 || lod == 22) &&
             (lod != 13 || lod13_step_height > 0);
    }
  };

  /**
   * @brief Reconstructs a single instance of a building from a point cloud
   *
   * @tparam Footprint Type of the footprint, either a `LinearRing` or a
   * `CGAL::Polygon_with_holes_2<Epick>`
   *
   * @param points_roof Point cloud representing the roof points
   * @param points_ground Point cloud representing the ground points
   * @param footprint Footprint of the building
   * @param cfg Configuration parameters
   *
   * @return std::vector<Mesh> Building geometry meshes. The number of meshes is
   * equal to the number of building parts.
   */
  template <typename Footprint>
  std::vector<Mesh> reconstruct(
      const PointCollection& points_roof, const PointCollection& points_ground,
      Footprint& footprint, ReconstructionConfig cfg = ReconstructionConfig()) {
    try {
      detail::ReconstructionStageTrace trace;
      // check if configuration is valid
      if (!cfg.is_valid()) {
        throw rooferException("Invalid roofer configuration.");
      }

      // prepare footprint data type
      // template deduction will fail if not convertible to LinearRing
      roofer::LinearRing linear_ring;
      if constexpr (std::is_same_v<Footprint,
                                   CGAL::Polygon_with_holes_2<EPICK>>) {
        // convert 2D footprint to LinearRing
        for (auto& p : footprint.outer_boundary()) {
          float x = p.x();
          float y = p.y();
          linear_ring.push_back({x, y, 0.});
        }
        for (auto& hole : footprint.holes()) {
          vec3f iring;
          for (auto& p : hole) {
            float x = p.x();
            float y = p.y();
            iring.push_back({x, y, 0.});
          }
          linear_ring.interior_rings().push_back(iring);
        }
        cfg.override_with_floor_elevation = true;
      } else {
        // Footprint is already a LinearRing
        linear_ring = footprint;
      }
      pop_back_if_equal_to_front(linear_ring);

      std::unique_ptr<roofer::reconstruction::ElevationProvider>
          elevation_provider = nullptr;
      if (!cfg.override_with_floor_elevation) {
        proj_tri_util::DT base_cdt =
            proj_tri_util::cdt_from_linearing(linear_ring);
        auto base_cdt_ptr = std::make_unique<proj_tri_util::DT>(base_cdt);
        elevation_provider =
            roofer::reconstruction::createElevationProvider(*base_cdt_ptr);
      } else {
        elevation_provider = roofer::reconstruction::createElevationProvider(
            cfg.floor_elevation);
      }
      trace.mark("elevation_provider");

      auto PlaneDetector = roofer::reconstruction::createPlaneDetector();
      auto PlaneDetectorCfg =
          roofer::reconstruction::PlaneDetectorConfig();
      if (std::getenv("ROOFER_STAGE_DIAGNOSTICS") != nullptr) {
        std::cerr << "ROOFER_DIAGNOSTIC caller_plane_cfg stage=constructed"
                  << " use_ransac_byte="
                  << static_cast<unsigned int>(
                         std::bit_cast<unsigned char>(
                             PlaneDetectorCfg.use_ransac))
                  << " sizeof=" << sizeof(PlaneDetectorCfg)
                  << " alignof=" << alignof(decltype(PlaneDetectorCfg))
                  << " use_ransac_offset="
                  << offsetof(roofer::reconstruction::PlaneDetectorConfig,
                              use_ransac)
                  << std::endl;
      }
      PlaneDetectorCfg.metrics_plane_k = cfg.plane_detect_k;
      PlaneDetectorCfg.metrics_plane_min_points = cfg.plane_detect_min_points;
      PlaneDetectorCfg.metrics_plane_epsilon = cfg.plane_detect_epsilon;
      PlaneDetectorCfg.metrics_plane_normal_threshold =
          cfg.plane_detect_normal_angle;
      if (std::getenv("ROOFER_STAGE_DIAGNOSTICS") != nullptr) {
        std::cerr << "ROOFER_DIAGNOSTIC caller_plane_cfg stage=before_detect"
                  << " use_ransac_byte="
                  << static_cast<unsigned int>(
                         std::bit_cast<unsigned char>(
                             PlaneDetectorCfg.use_ransac))
                  << " sizeof=" << sizeof(PlaneDetectorCfg)
                  << " alignof=" << alignof(decltype(PlaneDetectorCfg))
                  << " use_ransac_offset="
                  << offsetof(roofer::reconstruction::PlaneDetectorConfig,
                              use_ransac)
                  << std::endl;
      }
      PlaneDetector->detect(points_roof, PlaneDetectorCfg);
      trace.mark("plane_detector_roof", "planes",
                 PlaneDetector->pts_per_roofplane.size(), "points",
                 points_roof.size());
      if (PlaneDetector->roof_type == "no points" ||
          PlaneDetector->roof_type == "no planes") {
        throw rooferException(
            "Pointcloud insufficient; unable to detect planes");
      }
      auto PlaneDetector_ground = roofer::reconstruction::createPlaneDetector();
      if (!points_ground.empty()) {
        PlaneDetector_ground->detect(points_ground, PlaneDetectorCfg);
      }
      trace.mark("plane_detector_ground", "planes",
                 PlaneDetector_ground->pts_per_roofplane.size(), "points",
                 points_ground.size());

      auto AlphaShaper = roofer::reconstruction::createAlphaShaper();
      auto AlphaShaperCfg = roofer::reconstruction::AlphaShaperConfig();
      AlphaShaperCfg.thres_alpha = cfg.thres_alpha;
      AlphaShaper->compute(PlaneDetector->pts_per_roofplane, AlphaShaperCfg);
      trace.mark("alpha_shaper_roof", "rings", AlphaShaper->alpha_rings.size(),
                 "triangles", AlphaShaper->alpha_triangles.size());
      if (AlphaShaper->alpha_rings.size() == 0) {
        throw rooferException(
            "Pointcloud insufficient; unable to extract boundary lines");
      }
      auto AlphaShaper_ground = roofer::reconstruction::createAlphaShaper();
      AlphaShaper_ground->compute(PlaneDetector_ground->pts_per_roofplane,
                                  AlphaShaperCfg);
      trace.mark("alpha_shaper_ground", "rings",
                 AlphaShaper_ground->alpha_rings.size(), "triangles",
                 AlphaShaper_ground->alpha_triangles.size());

      auto LineDetector = roofer::reconstruction::createLineDetector();
      auto LineDetectorCfg = roofer::reconstruction::LineDetectorConfig();
      LineDetectorCfg.dist_thres = cfg.line_detect_epsilon;
      LineDetector->detect(AlphaShaper->alpha_rings, AlphaShaper->roofplane_ids,
                           PlaneDetector->pts_per_roofplane, LineDetectorCfg);
      trace.mark("line_detector", "segments",
                 LineDetector->edge_segments.size());

      auto PlaneIntersector = roofer::reconstruction::createPlaneIntersector();
      PlaneIntersector->compute(PlaneDetector->pts_per_roofplane,
                                PlaneDetector->plane_adjacencies);
      trace.mark("plane_intersector", "segments",
                 PlaneIntersector->segments.size());

      auto LineRegulariser = roofer::reconstruction::createLineRegulariser();
      auto LineRegulariserCfg =
          roofer::reconstruction::LineRegulariserConfig();
      LineRegulariserCfg.dist_threshold = cfg.thres_reg_line_dist;
      LineRegulariserCfg.extension = cfg.thres_reg_line_ext;
      LineRegulariser->compute(LineDetector->edge_segments,
                               PlaneIntersector->segments,
                               LineRegulariserCfg);
      trace.mark("line_regulariser", "segments",
                 LineRegulariser->exact_regularised_edges.size());

      auto SegmentRasteriser =
          roofer::reconstruction::createSegmentRasteriser();
      auto SegmentRasterizerCfg =
          roofer::reconstruction::SegmentRasteriserConfig();
      if (points_ground.empty()) {
        SegmentRasterizerCfg.use_ground = false;
        cfg.clip_ground = false;
      }
      SegmentRasteriser->compute(AlphaShaper->alpha_triangles,
                                 AlphaShaper_ground->alpha_triangles,
                                 SegmentRasterizerCfg);
      trace.mark("segment_rasteriser");

      Arrangement_2 arrangement;
      auto ArrangementBuilder =
          roofer::reconstruction::createArrangementBuilder();
      auto arrangement_input =
          roofer::reconstruction::canonicalize_arrangement_input(
              LineRegulariser->exact_regularised_edges);
      ArrangementBuilder->compute(arrangement, linear_ring,
                                  arrangement_input);
      trace.mark("arrangement_builder", "vertices",
                 arrangement.number_of_vertices(), "faces",
                 arrangement.number_of_faces());
      if (std::getenv("ROOFER_STAGE_DIAGNOSTICS") != nullptr) {
        // Defer every content hash until the arrangement is built. Hashing and
        // canonical sorting allocate memory; running them between native stages
        // would perturb the allocator and confound pointer-order diagnostics.
        const auto line_detector_hashes =
            diagnostics::hash_segments(LineDetector->edge_segments);
        const auto plane_intersector_hashes =
            diagnostics::hash_segments(PlaneIntersector->segments);
        const auto line_regulariser_hashes = diagnostics::hash_exact_segments(
            LineRegulariser->exact_regularised_edges);
        const auto arrangement_input_hashes =
            diagnostics::hash_exact_segments(arrangement_input);
        const auto arrangement_hashes =
            diagnostics::hash_arrangement(arrangement);
        std::cerr << "ROOFER_STAGE_TRACE {\"stage\":\"line_detector\","
                  << "\"segments\":{\"count\":"
                  << LineDetector->edge_segments.size()
                  << ",\"ordered_fnv64\":" << line_detector_hashes.ordered
                  << ",\"canonical_fnv64\":"
                  << line_detector_hashes.canonical << "}}" << std::endl;
        std::cerr << "ROOFER_STAGE_TRACE {\"stage\":\"plane_intersector\","
                  << "\"segments\":{\"count\":"
                  << PlaneIntersector->segments.size()
                  << ",\"ordered_fnv64\":" << plane_intersector_hashes.ordered
                  << ",\"canonical_fnv64\":"
                  << plane_intersector_hashes.canonical << "}}" << std::endl;
        std::cerr << "ROOFER_STAGE_TRACE {\"stage\":\"line_regulariser\","
                  << "\"segments\":{\"count\":"
                  << LineRegulariser->exact_regularised_edges.size()
                  << ",\"canonical_fnv64\":"
                  << line_regulariser_hashes.canonical << "}}" << std::endl;
        std::cerr << "ROOFER_DIAGNOSTIC stage=line_regulariser_raw"
                  << " ordered_fnv64=" << line_regulariser_hashes.ordered
                  << std::endl;
        std::cerr << "ROOFER_STAGE_TRACE {\"stage\":\"arrangement_input\","
                  << "\"segments\":{\"count\":" << arrangement_input.size()
                  << ",\"ordered_fnv64\":" << arrangement_input_hashes.ordered
                  << ",\"canonical_fnv64\":"
                  << arrangement_input_hashes.canonical << "}}" << std::endl;
        std::cerr << "ROOFER_STAGE_TRACE {\"stage\":\"arrangement_builder\","
                  << "\"vertices\":{\"count\":"
                  << arrangement.number_of_vertices()
                  << ",\"ordered_fnv64\":"
                  << arrangement_hashes.vertices.ordered
                  << ",\"canonical_fnv64\":"
                  << arrangement_hashes.vertices.canonical
                  << "},\"edges\":{\"count\":"
                  << arrangement.number_of_edges()
                  << ",\"ordered_fnv64\":" << arrangement_hashes.edges.ordered
                  << ",\"canonical_fnv64\":"
                  << arrangement_hashes.edges.canonical
                  << "},\"faces\":{\"count\":"
                  << arrangement.number_of_faces()
                  << ",\"ordered_fnv64\":" << arrangement_hashes.faces.ordered
                  << ",\"canonical_fnv64\":"
                  << arrangement_hashes.faces.canonical
                  << "}}" << std::endl;
      }

      auto ArrangementOptimiser =
          roofer::reconstruction::createArrangementOptimiser();
      ArrangementOptimiser->compute(
          arrangement, SegmentRasteriser->heightfield,
          PlaneDetector->pts_per_roofplane,
          PlaneDetector_ground->pts_per_roofplane,
          {.data_multiplier = cfg.complexity_factor,
           .smoothness_multiplier = (1 - cfg.complexity_factor),
           .use_ground = cfg.clip_ground});
      trace.mark("arrangement_optimiser", "vertices",
                 arrangement.number_of_vertices(), "faces",
                 arrangement.number_of_faces());

      auto ArrangementDissolver =
          roofer::reconstruction::createArrangementDissolver();
      ArrangementDissolver->compute(
          arrangement, SegmentRasteriser->heightfield,
          {.dissolve_step_edges = cfg.lod == 13,
           .dissolve_all_interior = cfg.lod == 12,
           .step_height_threshold = cfg.lod13_step_height});
      trace.mark("arrangement_dissolver", "vertices",
                 arrangement.number_of_vertices(), "faces",
                 arrangement.number_of_faces());

      auto ArrangementSnapper =
          roofer::reconstruction::createArrangementSnapper();
      ArrangementSnapper->compute(arrangement);
      trace.mark("arrangement_snapper", "vertices",
                 arrangement.number_of_vertices(), "faces",
                 arrangement.number_of_faces());

      auto ArrangementExtruder =
          roofer::reconstruction::createArrangementExtruder();
      ArrangementExtruder->compute(arrangement, *elevation_provider,
                                   {.LoD2 = cfg.lod == 22});
      trace.mark("arrangement_extruder", "meshes",
                 ArrangementExtruder->meshes.size(), "faces",
                 ArrangementExtruder->faces.size());

      return ArrangementExtruder->meshes;

    } catch (const std::exception& e) {
#ifdef ROOFER_VERBOSE
      std::cout << "Reconstruction failed, exception thrown: " << e.what()
                << std::endl;
#endif
      throw rooferException(e.what());
    }
  }

  /**
   * @brief Reconstructs a single instance of a building from a point cloud
   * Overload for when the ground points are not available
   *
   * @tparam Footprint Type of the footprint, either a `LinearRing` or a
   * `CGAL::Polygon_with_holes_2<Epick>`
   *
   * @param points_roof Point cloud representing the roof points
   * @param footprint Footprint of the building
   * @param cfg Configuration parameters
   *
   * @return std::vector<Mesh> Building geometry meshes. The number of meshes is
   * equal to the number of building parts. This number is equal to one if no
   * ground points are available.
   */
  template <typename Footprint>
  std::vector<Mesh> reconstruct(
      const PointCollection& points_roof, Footprint& footprint,
      ReconstructionConfig cfg = ReconstructionConfig()) {
    PointCollection points_ground = PointCollection();
    return reconstruct(points_roof, points_ground, footprint, cfg);
  }

  /**
   * @brief Triangulates a mesh using
   * `roofer::reconstruction::MeshTriangulatorLegacy`
   *
   * @param mesh Mesh to triangulate
   *
   * @return TriangleCollection Triangulated mesh
   */
  TriangleCollection triangulate_mesh(const Mesh& mesh) {
    auto MeshTriangulator =
        roofer::reconstruction::createMeshTriangulatorLegacy();
    MeshTriangulator->compute({mesh});

    return MeshTriangulator->triangles;
  }

}  // namespace roofer
