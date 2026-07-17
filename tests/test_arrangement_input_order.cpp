// Native regression for deterministic ArrangementBuilder input ordering.

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <type_traits>
#include <utility>
#include <vector>

#include <roofer/reconstruction/ArrangementBuilder.hpp>
#include <roofer/reconstruction/ArrangementInputOrder.hpp>
#include <roofer/reconstruction/DiagnosticHashes.hpp>

namespace {

  using Segment = roofer::EPECK::Segment_2;
  using Point = roofer::EPECK::Point_2;
  using FT = roofer::EPECK::FT;
  using ExactCoordinate = std::remove_cvref_t<
      decltype(CGAL::exact(std::declval<const FT&>()))>;
  using SerializedSegments =
      std::vector<roofer::diagnostics::ExactSegmentKey>;

  template <typename Value>
  concept GmpxxBackend = requires(Value& value) {
    value.canonicalize();
    value.get_mpq_t();
  };

  template <typename Value>
  concept BoostGmpBackend = requires(Value& value) {
    value.backend().data();
  };
  constexpr bool gmpxx_backend = GmpxxBackend<ExactCoordinate>;
  constexpr bool boost_gmp_backend = BoostGmpBackend<ExactCoordinate>;
  static_assert(gmpxx_backend || boost_gmp_backend,
                "Pinned Roofer builds require a supported GMP backend");

  constexpr const char* exact_backend_name() {
    if constexpr (gmpxx_backend) return "gmpxx_mpq_class";
    if constexpr (boost_gmp_backend) {
      return "boost_multiprecision_gmp_rational";
    }
    return "unsupported";
  }

  template <typename ExactRational>
  void make_noncanonical(ExactRational& value) {
    if constexpr (requires { value.get_mpq_t(); }) {
      auto raw = value.get_mpq_t();
      mpz_mul_ui(mpq_numref(raw), mpq_numref(raw), 2);
      mpz_mul_ui(mpq_denref(raw), mpq_denref(raw), 2);
    } else if constexpr (requires { value.backend().data(); }) {
      auto& raw = value.backend().data();
      mpz_mul_ui(mpq_numref(raw), mpq_numref(raw), 2);
      mpz_mul_ui(mpq_denref(raw), mpq_denref(raw), 2);
    }
  }

  enum class ConstructionHistory {
    direct,
    thirds,
    sevenths,
    cancellation,
    noncanonical_exact
  };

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

  FT coordinate(int value, ConstructionHistory history) {
    switch (history) {
      case ConstructionHistory::direct:
        return FT(value);
      case ConstructionHistory::thirds:
        return FT(value * 3) / FT(3);
      case ConstructionHistory::sevenths:
        return FT(value * 7) / FT(7);
      case ConstructionHistory::cancellation: {
        // 2^53 is exactly representable as a double. The expression is still
        // exactly `value`, but starts with a wider lazy interval than FT(value).
        const FT large_exact_integer(9007199254740992.0);
        return (large_exact_integer + FT(value)) - large_exact_integer;
      }
      case ConstructionHistory::noncanonical_exact: {
        auto exact_value = CGAL::exact(FT(value));
        make_noncanonical(exact_value);
        return FT(std::move(exact_value));
      }
    }
    return FT(value);
  }

  Point point(int x, int y, ConstructionHistory history) {
    return {coordinate(x, history), coordinate(y, history)};
  }

  Segment segment(int x1, int y1, int x2, int y2,
                  ConstructionHistory history) {
    return {point(x1, y1, history), point(x2, y2, history)};
  }

  std::vector<Segment> history_segments(ConstructionHistory history) {
    const auto horizontal = segment(-1, 5, 11, 5, history);
    const auto vertical = segment(5, -1, 5, 11, history);
    const auto diagonal = segment(-1, -1, 11, 11, history);
    const auto overlap = segment(-2, 5, 12, 5, history);
    return {horizontal, reversed(vertical), diagonal, horizontal,
            reversed(horizontal), overlap, reversed(overlap)};
  }

  SerializedSegments serialize(const std::vector<Segment>& segments) {
    SerializedSegments result;
    result.reserve(segments.size());
    for (const auto& item : segments) {
      result.push_back({roofer::diagnostics::exact_point_key(item.source()),
                        roofer::diagnostics::exact_point_key(item.target())});
    }
    return result;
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
  const auto base = history_segments(ConstructionHistory::direct);
  const auto horizontal = base[0];
  const auto overlap = base[5];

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

  const auto thirds = history_segments(ConstructionHistory::thirds);
  const auto sevenths = history_segments(ConstructionHistory::sevenths);
  const auto cancellation =
      history_segments(ConstructionHistory::cancellation);
  const auto noncanonical =
      history_segments(ConstructionHistory::noncanonical_exact);
  std::vector<std::vector<Segment>> history_variants{
      base, thirds, sevenths, cancellation, noncanonical};
  history_variants.emplace_back(thirds.rbegin(), thirds.rend());
  history_variants.push_back(sevenths);
  std::rotate(history_variants.back().begin(),
              history_variants.back().begin() + 4,
              history_variants.back().end());
  history_variants.push_back(
      {base[0], thirds[1], sevenths[2], thirds[3], base[4],
       noncanonical[5], cancellation[6]});
  history_variants.push_back(thirds);
  for (auto& item : history_variants.back()) item = reversed(item);

  const auto direct_coordinate = coordinate(11, ConstructionHistory::direct);
  const auto thirds_coordinate = coordinate(11, ConstructionHistory::thirds);
  const auto sevenths_coordinate =
      coordinate(11, ConstructionHistory::sevenths);
  const auto cancellation_coordinate =
      coordinate(11, ConstructionHistory::cancellation);
  const auto noncanonical_coordinate =
      coordinate(11, ConstructionHistory::noncanonical_exact);
  const auto direct_interval = direct_coordinate.interval();
  const auto cancellation_interval = cancellation_coordinate.interval();
  const bool distinct_approximation_intervals =
      direct_interval.inf() != cancellation_interval.inf() ||
      direct_interval.sup() != cancellation_interval.sup();
  const auto materialized_coordinate =
      roofer::reconstruction::materialize_exact_coordinate(
          cancellation_coordinate);
  const auto materialized_interval = materialized_coordinate.interval();
  const auto materialized_noncanonical_coordinate =
      roofer::reconstruction::materialize_exact_coordinate(
          noncanonical_coordinate);
  const bool noncanonical_exact_fixture =
      noncanonical_coordinate == direct_coordinate &&
      roofer::diagnostics::exact_text(noncanonical_coordinate) !=
          roofer::diagnostics::exact_text(direct_coordinate);
  const bool canonical_exact_output =
      materialized_noncanonical_coordinate == direct_coordinate &&
      roofer::diagnostics::exact_text(materialized_noncanonical_coordinate) ==
          roofer::diagnostics::exact_text(direct_coordinate);
  const bool exact_materialization =
      materialized_coordinate == direct_coordinate &&
      materialized_interval.inf() == direct_interval.inf() &&
      materialized_interval.sup() == direct_interval.sup();
  const bool distinct_construction_histories =
      !direct_coordinate.identical(thirds_coordinate) &&
      !direct_coordinate.identical(sevenths_coordinate) &&
      !direct_coordinate.identical(cancellation_coordinate) &&
      !direct_coordinate.identical(noncanonical_coordinate) &&
      direct_coordinate == thirds_coordinate &&
      direct_coordinate == sevenths_coordinate &&
      direct_coordinate == cancellation_coordinate &&
      direct_coordinate == noncanonical_coordinate;

  const auto expected_input =
      roofer::reconstruction::canonicalize_arrangement_input(base);
  const auto expected_serialized = serialize(expected_input);
  const auto expected_input_hashes =
      roofer::diagnostics::hash_exact_segments(expected_input);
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
  bool construction_history_serialization = true;
  bool construction_history_topology = true;
  for (const auto& variant : history_variants) {
    const auto canonical =
        roofer::reconstruction::canonicalize_arrangement_input(variant);
    construction_history_serialization =
        construction_history_serialization &&
        serialize(canonical) == expected_serialized;
    construction_history_topology =
        construction_history_topology &&
        build(canonical) == expected_topology;
  }
  const bool nontrivial_topology =
      expected_topology.vertices > 4 && expected_topology.faces > 2;
  const bool passed =
      permutation_invariance && endpoint_normalization &&
      lexicographic_order && duplicate_multiplicity && input_nonmutation &&
      distinct_construction_histories && distinct_approximation_intervals &&
      exact_materialization && noncanonical_exact_fixture &&
      canonical_exact_output &&
      construction_history_serialization &&
      construction_history_topology && nontrivial_topology;
  std::cout << std::boolalpha
            << "{\"schema_version\":\"roofer-arrangement-input-fixture.v1\","
            << "\"exact_backend\":\"" << exact_backend_name() << "\","
            << "\"passed\":" << passed
            << ",\"checks\":{\"permutation_invariance\":"
            << permutation_invariance << ",\"endpoint_normalization\":"
            << endpoint_normalization << ",\"lexicographic_order\":"
            << lexicographic_order << ",\"duplicate_multiplicity\":"
            << duplicate_multiplicity << ",\"input_nonmutation\":"
            << input_nonmutation
            << ",\"distinct_construction_histories\":"
            << distinct_construction_histories
            << ",\"distinct_approximation_intervals\":"
            << distinct_approximation_intervals
            << ",\"exact_materialization\":"
            << exact_materialization
            << ",\"noncanonical_exact_fixture\":"
            << noncanonical_exact_fixture
            << ",\"canonical_exact_output\":"
            << canonical_exact_output
            << ",\"construction_history_serialization\":"
            << construction_history_serialization
            << ",\"construction_history_topology\":"
            << construction_history_topology
            << ",\"nontrivial_topology\":"
            << nontrivial_topology << "},\"permutations\":"
            << variants.size() << ",\"input_segments\":" << base.size()
            << ",\"construction_history_variants\":"
            << history_variants.size()
            << ",\"canonical_segments\":" << expected_input.size()
            << ",\"ordered_input_fnv64\":"
            << expected_input_hashes.ordered
            << ",\"canonical_input_fnv64\":"
            << expected_input_hashes.canonical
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
