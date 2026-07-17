// Native regression for deterministic ArrangementBuilder input ordering.

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>

#include <roofer/reconstruction/ArrangementBuilder.hpp>
#include <roofer/reconstruction/ArrangementInputOrder.hpp>
#include <roofer/reconstruction/DiagnosticHashes.hpp>

namespace {

  using Segment = roofer::EPECK::Segment_2;
  using Point = roofer::EPECK::Point_2;

  struct Topology {
    std::size_t vertices;
    std::size_t edges;
    std::size_t faces;
    std::uint64_t vertices_hash;
    std::uint64_t edges_hash;
    std::uint64_t faces_hash;

    bool operator==(const Topology&) const = default;
  };

  roofer::LinearRing footprint() {
    roofer::LinearRing ring;
    ring.push_back({0.0F, 0.0F, 0.0F});
    ring.push_back({10.0F, 0.0F, 0.0F});
    ring.push_back({10.0F, 10.0F, 0.0F});
    ring.push_back({0.0F, 10.0F, 0.0F});
    return ring;
  }

  Segment reversed(const Segment& segment) {
    return {segment.target(), segment.source()};
  }

  bool segment_less(const Segment& lhs, const Segment& rhs) {
    const auto source_order = CGAL::compare_xy(lhs.source(), rhs.source());
    if (source_order != CGAL::EQUAL) return source_order == CGAL::SMALLER;
    return CGAL::compare_xy(lhs.target(), rhs.target()) == CGAL::SMALLER;
  }

  bool endpoints_normalized(const std::vector<Segment>& segments) {
    return std::all_of(
        segments.begin(), segments.end(), [](const auto& segment) {
          return CGAL::compare_xy(segment.source(), segment.target()) !=
                 CGAL::LARGER;
        });
  }

  bool same_oriented_segment(const Segment& lhs, const Segment& rhs) {
    return lhs.source() == rhs.source() && lhs.target() == rhs.target();
  }

  std::size_t multiplicity(const std::vector<Segment>& segments,
                           const Segment& expected) {
    return static_cast<std::size_t>(
        std::count_if(segments.begin(), segments.end(),
                      [&expected](const auto& segment) {
                        return same_oriented_segment(segment, expected);
                      }));
  }

  Topology build(std::vector<Segment> input) {
    auto ring = footprint();
    roofer::Arrangement_2 arrangement;
    auto builder = roofer::reconstruction::createArrangementBuilder();
    builder->compute(arrangement, ring, input);
    const auto hashes = roofer::diagnostics::hash_arrangement(arrangement);
    return {
        arrangement.number_of_vertices(),
        arrangement.number_of_edges(),
        arrangement.number_of_faces(),
        hashes.vertices.canonical,
        hashes.edges.canonical,
        hashes.faces.canonical,
    };
  }

}  // namespace

int main() {
  const Segment horizontal{Point(-1, 5), Point(11, 5)};
  const Segment vertical{Point(5, -1), Point(5, 11)};
  const Segment diagonal{Point(-1, -1), Point(11, 11)};
  const Segment overlap{Point(-2, 5), Point(12, 5)};
  const std::vector<Segment> base{
      horizontal, reversed(vertical), diagonal, horizontal,
      reversed(horizontal), overlap, reversed(overlap),
  };

  std::vector<std::vector<Segment>> variants;
  variants.push_back(base);
  variants.emplace_back(base.rbegin(), base.rend());
  variants.push_back(base);
  std::rotate(variants.back().begin(), variants.back().begin() + 3,
              variants.back().end());
  variants.push_back(
      {base[4], base[1], base[6], base[0], base[3], base[5], base[2]});
  variants.push_back(base);
  for (auto& segment : variants.back()) segment = reversed(segment);

  const auto expected_input =
      roofer::reconstruction::canonicalize_arrangement_input(base);
  const auto expected_topology = build(expected_input);
  bool permutation_invariance = true;
  bool endpoint_normalization = true;
  bool lexicographic_order = true;
  bool duplicate_multiplicity = true;
  bool input_nonmutation = true;
  for (const auto& variant : variants) {
    const auto original = variant;
    const auto canonical =
        roofer::reconstruction::canonicalize_arrangement_input(variant);
    input_nonmutation = input_nonmutation && variant == original;
    endpoint_normalization =
        endpoint_normalization && endpoints_normalized(canonical);
    lexicographic_order =
        lexicographic_order &&
        std::is_sorted(canonical.begin(), canonical.end(), segment_less);
    duplicate_multiplicity =
        duplicate_multiplicity && canonical.size() == base.size() &&
        multiplicity(canonical, horizontal) == 3 &&
        multiplicity(canonical, overlap) == 2;
    permutation_invariance =
        permutation_invariance && canonical == expected_input &&
        build(canonical) == expected_topology;
  }
  const bool nontrivial_topology =
      expected_topology.vertices > 4 && expected_topology.faces > 2;
  const bool passed =
      permutation_invariance && endpoint_normalization &&
      lexicographic_order && duplicate_multiplicity && input_nonmutation &&
      nontrivial_topology;
  std::cout << std::boolalpha
            << "{\"schema_version\":\"roofer-arrangement-input-fixture.v1\","
            << "\"passed\":" << passed
            << ",\"checks\":{\"permutation_invariance\":"
            << permutation_invariance << ",\"endpoint_normalization\":"
            << endpoint_normalization << ",\"lexicographic_order\":"
            << lexicographic_order << ",\"duplicate_multiplicity\":"
            << duplicate_multiplicity << ",\"input_nonmutation\":"
            << input_nonmutation << ",\"nontrivial_topology\":"
            << nontrivial_topology << "},\"permutations\":"
            << variants.size() << ",\"input_segments\":" << base.size()
            << ",\"canonical_segments\":" << expected_input.size()
            << ",\"duplicate_counts\":{\"horizontal\":"
            << multiplicity(expected_input, horizontal)
            << ",\"overlap\":" << multiplicity(expected_input, overlap)
            << "},\"topology\":{\"vertices\":"
            << expected_topology.vertices << ",\"edges\":"
            << expected_topology.edges << ",\"faces\":"
            << expected_topology.faces << ",\"vertices_canonical_fnv64\":"
            << expected_topology.vertices_hash
            << ",\"edges_canonical_fnv64\":" << expected_topology.edges_hash
            << ",\"faces_canonical_fnv64\":" << expected_topology.faces_hash
            << "}}" << '\n';
  return passed ? 0 : 1;
}
