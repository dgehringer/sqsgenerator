
#include <catch2/catch_test_macros.hpp>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include "helpers.h"
#include "sqsgen/configuration.h"
#include "sqsgen/optimization/kernel_data.h"
#include "sqsgen/optimization/optimization.h"
#include "sqsgen/optimization/result.h"
#include "sqsgen/optimization/result_set.h"
#include "sqsgen/types.h"

namespace sqsgen::testing {

  namespace {
    std::string load_asset(std::string_view name) {
      const auto path = std::filesystem::current_path() / "assets" / name;
      std::ifstream file{path};
      if (!file) throw std::runtime_error("could not open asset");
      std::stringstream buffer;
      buffer << file.rdbuf();
      return buffer.str();
    }
  }  // namespace

  TEST_CASE("split result: structure() combines sublattices, structure(i) returns each",
            "[result_set]") {
    using sqsgen::sublattice_mode;
    using cfg_t = configuration::configuration<double, sublattice_mode::split>;

    const auto doc = load_asset("case_split.json");
    const auto input = configuration::read_input(doc, io::wire_format::json);
    REQUIRE(input.has_value());
    auto parsed = configuration::parse_configuration(input.value());
    if (!parsed.has_value())
      UNSCOPED_INFO("parse error: key='" << parsed.error().key << "' msg='" << parsed.error().msg
                                         << "'");
    REQUIRE(parsed.has_value());
    const auto cfg = std::get<cfg_t>(std::move(parsed).value());
    REQUIRE(cfg.composition.size() == 2);

    // species[site] = 1 + site (distinct, valid Z), grouped per sublattice in site order
    std::vector<configuration_t> species_per_sub;
    species_per_sub.reserve(cfg.composition.size());
    for (const auto& sl : cfg.composition) {
      configuration_t sub;
      for (const auto site : sl.sites) sub.push_back(static_cast<specie_t>(1 + site));
      species_per_sub.push_back(std::move(sub));
    }

    const optimization::sqs_result<double, sublattice_mode::split> result{
        species_per_sub, std::nullopt, std::nullopt};
    optimization::result_snapshot<double, sublattice_mode::split> snapshot;
    snapshot.push_back({optimization::objective_key<double>{}, {result}});
    const optimization::sqs_result_set<double, sublattice_mode::split> set{
        cfg.to_input(), cfg, std::move(snapshot), optimization::statistics{}};

    SECTION("structure() scatters each sublattice's species back to its global site") {
      const auto full = set.structure(result);
      for (const auto& sl : cfg.composition)
        for (const auto site : sl.sites)
          CHECK(full.species[static_cast<std::size_t>(site)] == static_cast<specie_t>(1 + site));
    }

    SECTION("structure(i) returns the i-th sublattice's species in site order") {
      for (std::size_t s = 0; s < cfg.composition.size(); ++s) {
        const auto sub = set.structure(result, s);
        helpers::assert_vector_equal(sub.species, species_per_sub[s]);
      }
    }
  }

}  // namespace sqsgen::testing
