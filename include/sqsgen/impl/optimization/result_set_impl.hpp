//
// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Dominik Gehringer
//
// This file is part of sqsgenerator, distributed under the MIT License.
// See the LICENSE file in the project root for full license information.
//

#ifndef SQSGEN_IMPL_OPTIMIZATION_RESULT_SET_IMPL_HPP
#define SQSGEN_IMPL_OPTIMIZATION_RESULT_SET_IMPL_HPP

#include <cstddef>
#include <utility>
#include <variant>
#include <vector>

#include "sqsgen/optimization/result_set.h"

namespace sqsgen::optimization {

  template <class T, sublattice_mode Mode>
  sqs_result_set<T, Mode>::sqs_result_set(cfg::configuration_input<T, Mode> input,
                                          cfg::configuration<T, Mode> configuration,
                                          result_snapshot<T, Mode> results, statistics stats)
      : input_(std::move(input)),
        configuration_(std::move(configuration)),
        results_(std::move(results)),
        stats_(std::move(stats)) {}

  template <class T, sublattice_mode Mode>
  const cfg::configuration_input<T, Mode>& sqs_result_set<T, Mode>::input() const {
    return input_;
  }

  template <class T, sublattice_mode Mode>
  const cfg::configuration<T, Mode>& sqs_result_set<T, Mode>::configuration() const {
    return configuration_;
  }

  template <class T, sublattice_mode Mode>
  const cfg::configuration_input<T, Mode>& sqs_result_set<T, Mode>::canonical() const {
    if (!canonical_) canonical_ = configuration_.to_input();
    return *canonical_;
  }

  template <class T, sublattice_mode Mode>
  const statistics& sqs_result_set<T, Mode>::stats() const {
    return stats_;
  }

  template <class T, sublattice_mode Mode>
  const result_snapshot<T, Mode>& sqs_result_set<T, Mode>::results() const {
    return results_;
  }

  template <class T, sublattice_mode Mode> std::size_t sqs_result_set<T, Mode>::size() const {
    std::size_t n = 0;
    for (const auto& [objective, group] : results_) n += group.size();
    return n;
  }

  template <class T, sublattice_mode Mode>
  const sqs_result<T, Mode>& sqs_result_set<T, Mode>::at(std::size_t i) const {
    for (const auto& [objective, group] : results_) {
      if (i < group.size()) return group[i];
      i -= group.size();
    }
    // out of range: mirror std::vector's UB rather than throw across the module boundary
    return results_.back().second.back();
  }

  template <class T, sublattice_mode Mode>
  const sqs_result<T, Mode>& sqs_result_set<T, Mode>::best() const {
    return results_.front().second.front();
  }

  template <class T, sublattice_mode Mode>
  result_structure_t<T, Mode> sqs_result_set<T, Mode>::structure(
      const sqs_result<T, Mode>& r) const {
    if constexpr (Mode == sublattice_mode::interact) {
      const core::structure<T> applied
          = configuration_.structure.make_structure().apply_composition(configuration_.composition);
      return core::structure<T>{applied.lattice, applied.frac_coords, r.configuration, applied.pbc};
    } else {
      const std::vector<core::structure<T>> subs
          = configuration_.structure.template for_mode<Mode>(configuration_.composition);
      std::vector<core::structure<T>> out;
      out.reserve(subs.size());
      for (std::size_t i = 0; i < subs.size(); ++i)
        out.push_back(core::structure<T>{subs[i].lattice, subs[i].frac_coords, r.configuration[i],
                                         subs[i].pbc});
      return out;
    }
  }

  template <class T, sublattice_mode Mode>
  sqs_result_set<T, Mode> run(const cfg::configuration<T, Mode>& configuration,
                              const run_context& context) {
    optimization_output<T, Mode> out = optimize(configuration, context);
    return sqs_result_set<T, Mode>{configuration.to_input(), configuration, std::move(out.results),
                                   out.stats};
  }

  template <class T, sublattice_mode Mode>
  sqs_result_set_dto<T, Mode> to_dto(const sqs_result_set<T, Mode>& set) {
    sqs_result_set_dto<T, Mode> dto;
    dto.configuration = set.canonical();
    dto.stats = set.stats();
    dto.results.reserve(set.results().size());
    for (const auto& [objective, group] : set.results()) {
      result_group_dto<T, Mode> encoded;
      encoded.objective = objective;
      encoded.results.reserve(group.size());
      for (const auto& result : group) encoded.results.push_back(to_dto(result));
      dto.results.push_back(std::move(encoded));
    }
    return dto;
  }

  template <class T, sublattice_mode Mode>
  cfg::result_t<sqs_result_set<T, Mode>> from_dto(const sqs_result_set_dto<T, Mode>& dto) {
    auto parsed = cfg::parse_configuration(cfg::configuration_input_variant_t{dto.configuration});
    if (!parsed) return std::unexpected(std::move(parsed).error());

    result_snapshot<T, Mode> results;
    results.reserve(dto.results.size());
    for (const auto& group : dto.results) {
      std::vector<sqs_result<T, Mode>> decoded;
      decoded.reserve(group.results.size());
      for (const auto& result : group.results) decoded.push_back(from_dto(result));
      results.emplace_back(group.objective, std::move(decoded));
    }

    return sqs_result_set<T, Mode>{dto.configuration,
                                   std::get<cfg::configuration<T, Mode>>(std::move(parsed).value()),
                                   std::move(results), dto.stats};
  }

}  // namespace sqsgen::optimization

#endif  // SQSGEN_IMPL_OPTIMIZATION_RESULT_SET_IMPL_HPP
