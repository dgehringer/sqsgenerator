//
// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Dominik Gehringer
//
// This file is part of sqsgenerator, distributed under the MIT License.
// See the LICENSE file in the project root for full license information.
//

#ifndef SQSGEN_IMPL_OPTIMIZATION_RESULT_SET_IMPL_HPP
#define SQSGEN_IMPL_OPTIMIZATION_RESULT_SET_IMPL_HPP

#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>

#include "sqsgen/optimization/result_set.h"

namespace sqsgen::optimization {

  template <class T, sublattice_mode Mode>
  sqs_result_set<T, Mode>::sqs_result_set(configuration::configuration_input<T, Mode> input,
                                          configuration::configuration<T, Mode> config,
                                          result_snapshot<T, Mode> results, statistics stats)
      : input_(std::move(input)),
        configuration_(std::move(config)),
        results_(std::move(results)),
        stats_(std::move(stats)) {}

  template <class T, sublattice_mode Mode>
  const configuration::configuration_input<T, Mode>& sqs_result_set<T, Mode>::input() const {
    return input_;
  }

  template <class T, sublattice_mode Mode>
  const configuration::configuration<T, Mode>& sqs_result_set<T, Mode>::configuration() const {
    return configuration_;
  }

  template <class T, sublattice_mode Mode>
  const configuration::configuration_input<T, Mode>& sqs_result_set<T, Mode>::canonical() const {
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
    return results_.back().second.back();
  }

  template <class T, sublattice_mode Mode>
  const objective_key<T>& sqs_result_set<T, Mode>::objective_at(std::size_t i) const {
    for (const auto& [objective, group] : results_) {
      if (i < group.size()) return objective;
      i -= group.size();
    }
    return results_.back().first;
  }

  template <class T, sublattice_mode Mode>
  const sqs_result<T, Mode>& sqs_result_set<T, Mode>::best() const {
    return results_.front().second.front();
  }

  template <class T, sublattice_mode Mode>
  core::structure<T> sqs_result_set<T, Mode>::structure(const sqs_result<T, Mode>& r) const {
    if constexpr (Mode == sublattice_mode::interact) {
      const core::structure<T> applied
          = configuration_.structure.make_structure().apply_composition(configuration_.composition);
      return core::structure<T>{applied.lattice, applied.frac_coords, r.configuration, applied.pbc};
    } else {
      const core::structure<T> base = configuration_.structure.make_structure();
      configuration_t species = base.species;
      const auto& composition = configuration_.composition;
      for (std::size_t s = 0; s < composition.size(); ++s) {
        std::size_t k = 0;
        for (const auto site : composition[s].sites)
          species[static_cast<std::size_t>(site)] = r.configuration[s][k++];
      }
      return core::structure<T>{base.lattice, base.frac_coords, species, base.pbc};
    }
  }

  template <class T, sublattice_mode Mode>
  core::structure<T> sqs_result_set<T, Mode>::structure(const sqs_result<T, Mode>& r,
                                                        std::size_t index) const {
    if constexpr (Mode == sublattice_mode::interact) {
      assert(index == 0);
      return structure(r);
    } else {
      const std::vector<core::structure<T>> subs
          = configuration_.structure.template for_mode<Mode>(configuration_.composition);
      const core::structure<T>& sub = subs[index];
      return core::structure<T>{sub.lattice, sub.frac_coords, r.configuration[index], sub.pbc};
    }
  }

  template <class T, sublattice_mode Mode>
  sqs_result_set<T, Mode> run(const configuration::configuration<T, Mode>& config,
                              const run_context& context) {
    optimization_output<T, Mode> out = optimize(config, context);
    return sqs_result_set<T, Mode>{config.to_input(), config, std::move(out.results), out.stats};
  }

}  // namespace sqsgen::optimization

#endif  // SQSGEN_IMPL_OPTIMIZATION_RESULT_SET_IMPL_HPP
