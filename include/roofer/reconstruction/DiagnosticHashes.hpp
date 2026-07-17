// Diagnostic-only content hashes for native reconstruction stages.
#pragma once

#include <CGAL/number_utils.h>

#include <algorithm>
#include <array>
#include <bit>
#include <compare>
#include <cstdint>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <roofer/common/common.hpp>
#include <roofer/reconstruction/cgal_shared_definitions.hpp>

namespace roofer::diagnostics {

  struct ContentHashes {
    std::uint64_t ordered;
    std::uint64_t canonical;
  };

  struct ArrangementContentHashes {
    ContentHashes vertices;
    ContentHashes edges;
    ContentHashes faces;
  };

  inline constexpr std::uint64_t fnv_offset = 1469598103934665603ULL;
  inline constexpr std::uint64_t fnv_prime = 1099511628211ULL;

  inline void append_byte(std::uint64_t& hash, std::uint8_t value) {
    hash ^= value;
    hash *= fnv_prime;
  }

  inline void append_u64(std::uint64_t& hash, std::uint64_t value) {
    for (size_t byte = 0; byte < sizeof(value); ++byte) {
      append_byte(hash, static_cast<std::uint8_t>(value & 0xffU));
      value >>= 8U;
    }
  }

  inline void append_i64(std::uint64_t& hash, std::int64_t value) {
    append_u64(hash, std::bit_cast<std::uint64_t>(value));
  }

  inline void append_float(std::uint64_t& hash, float value) {
    append_u64(hash, std::bit_cast<std::uint32_t>(value));
  }

  inline void append_string(std::uint64_t& hash, const std::string& value) {
    append_u64(hash, value.size());
    for (const unsigned char byte : value) append_byte(hash, byte);
  }

  using FloatPointKey = std::array<float, 3>;
  using FloatSegmentKey = std::array<FloatPointKey, 2>;

  inline void append_float_point(std::uint64_t& hash,
                                 const FloatPointKey& point) {
    for (const float coordinate : point) append_float(hash, coordinate);
  }

  inline void append_float_segment(std::uint64_t& hash,
                                   const FloatSegmentKey& segment) {
    append_float_point(hash, segment[0]);
    append_float_point(hash, segment[1]);
  }

  inline ContentHashes hash_segments(const SegmentCollection& segments) {
    std::uint64_t ordered = fnv_offset;
    append_u64(ordered, segments.size());
    std::vector<FloatSegmentKey> canonical_segments;
    canonical_segments.reserve(segments.size());
    for (const auto& segment : segments) {
      const FloatSegmentKey ordered_segment{segment[0], segment[1]};
      append_float_segment(ordered, ordered_segment);
      auto canonical_segment = ordered_segment;
      if (canonical_segment[1] < canonical_segment[0]) {
        std::swap(canonical_segment[0], canonical_segment[1]);
      }
      canonical_segments.push_back(std::move(canonical_segment));
    }
    std::sort(canonical_segments.begin(), canonical_segments.end());
    std::uint64_t canonical = fnv_offset;
    append_u64(canonical, canonical_segments.size());
    for (const auto& segment : canonical_segments) {
      append_float_segment(canonical, segment);
    }
    return {ordered, canonical};
  }

  template <typename Number>
  inline std::string exact_text(const Number& number) {
    std::ostringstream stream;
    stream << CGAL::exact(number);
    return stream.str();
  }

  using ExactPointKey = std::array<std::string, 2>;
  using ExactSegmentKey = std::array<ExactPointKey, 2>;
  using ExactCycleKey = std::vector<ExactPointKey>;

  template <typename Point>
  inline ExactPointKey exact_point_key(const Point& point) {
    return {exact_text(point.x()), exact_text(point.y())};
  }

  inline void append_exact_point(std::uint64_t& hash,
                                 const ExactPointKey& point) {
    append_string(hash, point[0]);
    append_string(hash, point[1]);
  }

  inline void append_exact_segment(std::uint64_t& hash,
                                   const ExactSegmentKey& segment) {
    append_exact_point(hash, segment[0]);
    append_exact_point(hash, segment[1]);
  }

  inline ContentHashes hash_exact_segments(
      const std::vector<EPECK::Segment_2>& segments) {
    std::uint64_t ordered = fnv_offset;
    append_u64(ordered, segments.size());
    std::vector<ExactSegmentKey> canonical_segments;
    canonical_segments.reserve(segments.size());
    for (const auto& segment : segments) {
      ExactSegmentKey key{exact_point_key(segment.source()),
                          exact_point_key(segment.target())};
      append_exact_segment(ordered, key);
      if (key[1] < key[0]) std::swap(key[0], key[1]);
      canonical_segments.push_back(std::move(key));
    }
    std::sort(canonical_segments.begin(), canonical_segments.end());
    std::uint64_t canonical = fnv_offset;
    append_u64(canonical, canonical_segments.size());
    for (const auto& segment : canonical_segments) {
      append_exact_segment(canonical, segment);
    }
    return {ordered, canonical};
  }

  template <typename Circulator>
  inline ExactCycleKey ordered_cycle(Circulator first) {
    ExactCycleKey cycle;
    auto current = first;
    do {
      cycle.push_back(exact_point_key(current->source()->point()));
      ++current;
    } while (current != first);
    return cycle;
  }

  inline ExactCycleKey canonical_cycle(const ExactCycleKey& cycle) {
    if (cycle.size() < 2) return cycle;
    ExactCycleKey best;
    for (size_t start = 0; start < cycle.size(); ++start) {
      for (const bool reverse : {false, true}) {
        ExactCycleKey candidate;
        candidate.reserve(cycle.size());
        for (size_t offset = 0; offset < cycle.size(); ++offset) {
          const size_t index = reverse
                                   ? (start + cycle.size() - offset) %
                                         cycle.size()
                                   : (start + offset) % cycle.size();
          candidate.push_back(cycle[index]);
        }
        if (best.empty() || candidate < best) best = std::move(candidate);
      }
    }
    return best;
  }

  using FaceFlagsKey =
      std::tuple<bool, bool, bool, bool, std::int64_t, std::int64_t>;

  struct FaceKey {
    bool unbounded;
    FaceFlagsKey flags;
    ExactCycleKey outer;
    std::vector<ExactCycleKey> holes;

    auto operator<=>(const FaceKey&) const = default;
  };

  inline void append_cycle(std::uint64_t& hash, const ExactCycleKey& cycle) {
    append_u64(hash, cycle.size());
    for (const auto& point : cycle) append_exact_point(hash, point);
  }

  inline void append_face(std::uint64_t& hash, const FaceKey& face) {
    append_u64(hash, face.unbounded);
    append_u64(hash, std::get<0>(face.flags));
    append_u64(hash, std::get<1>(face.flags));
    append_u64(hash, std::get<2>(face.flags));
    append_u64(hash, std::get<3>(face.flags));
    append_i64(hash, std::get<4>(face.flags));
    append_i64(hash, std::get<5>(face.flags));
    append_cycle(hash, face.outer);
    append_u64(hash, face.holes.size());
    for (const auto& hole : face.holes) append_cycle(hash, hole);
  }

  inline ArrangementContentHashes hash_arrangement(Arrangement_2& arrangement) {
    std::uint64_t vertices_ordered = fnv_offset;
    append_u64(vertices_ordered, arrangement.number_of_vertices());
    std::vector<ExactPointKey> vertices_canonical;
    vertices_canonical.reserve(arrangement.number_of_vertices());
    for (const auto vertex : arrangement.vertex_handles()) {
      auto key = exact_point_key(vertex->point());
      append_exact_point(vertices_ordered, key);
      vertices_canonical.push_back(std::move(key));
    }
    std::sort(vertices_canonical.begin(), vertices_canonical.end());
    std::uint64_t vertices_canonical_hash = fnv_offset;
    append_u64(vertices_canonical_hash, vertices_canonical.size());
    for (const auto& point : vertices_canonical) {
      append_exact_point(vertices_canonical_hash, point);
    }

    std::uint64_t edges_ordered = fnv_offset;
    append_u64(edges_ordered, arrangement.number_of_edges());
    std::vector<ExactSegmentKey> edges_canonical;
    edges_canonical.reserve(arrangement.number_of_edges());
    for (const auto edge : arrangement.edge_handles()) {
      ExactSegmentKey key{exact_point_key(edge->source()->point()),
                          exact_point_key(edge->target()->point())};
      append_exact_segment(edges_ordered, key);
      if (key[1] < key[0]) std::swap(key[0], key[1]);
      edges_canonical.push_back(std::move(key));
    }
    std::sort(edges_canonical.begin(), edges_canonical.end());
    std::uint64_t edges_canonical_hash = fnv_offset;
    append_u64(edges_canonical_hash, edges_canonical.size());
    for (const auto& edge : edges_canonical) {
      append_exact_segment(edges_canonical_hash, edge);
    }

    std::uint64_t faces_ordered = fnv_offset;
    append_u64(faces_ordered, arrangement.number_of_faces());
    std::vector<FaceKey> faces_canonical;
    faces_canonical.reserve(arrangement.number_of_faces());
    for (const auto face : arrangement.face_handles()) {
      const auto& data = face->data();
      FaceKey ordered_key{
          face->is_unbounded(),
          {data.is_finite, data.is_ground, data.in_footprint,
           data.is_footprint_hole, data.segid, data.part_id},
          {},
          {}};
      if (!face->is_unbounded()) {
        ordered_key.outer = ordered_cycle(face->outer_ccb());
      }
      for (auto hole = face->holes_begin(); hole != face->holes_end(); ++hole) {
        ordered_key.holes.push_back(ordered_cycle(*hole));
      }
      append_face(faces_ordered, ordered_key);
      FaceKey canonical_key = ordered_key;
      canonical_key.outer = canonical_cycle(canonical_key.outer);
      for (auto& hole : canonical_key.holes) {
        hole = canonical_cycle(hole);
      }
      std::sort(canonical_key.holes.begin(), canonical_key.holes.end());
      faces_canonical.push_back(std::move(canonical_key));
    }
    std::sort(faces_canonical.begin(), faces_canonical.end());
    std::uint64_t faces_canonical_hash = fnv_offset;
    append_u64(faces_canonical_hash, faces_canonical.size());
    for (const auto& face : faces_canonical) {
      append_face(faces_canonical_hash, face);
    }

    return {{vertices_ordered, vertices_canonical_hash},
            {edges_ordered, edges_canonical_hash},
            {faces_ordered, faces_canonical_hash}};
  }

}  // namespace roofer::diagnostics
