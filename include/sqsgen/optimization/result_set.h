//
// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Dominik Gehringer
//
// This file is part of sqsgenerator, distributed under the MIT License.
// See the LICENSE file in the project root for full license information.
//

#ifndef SQSGEN_OPTIMIZATION_RESULT_SET_H
#define SQSGEN_OPTIMIZATION_RESULT_SET_H

#include <cstddef>
#include <optional>
#include <vector>

#include "sqsgen/configuration.h"
#include "sqsgen/core/structure.h"
#include "sqsgen/optimization/kernel_data.h"
#include "sqsgen/optimization/optimization.h"
#include "sqsgen/optimization/result.h"
#include "sqsgen/optimization/runner.h"
#include "sqsgen/types.h"

/**
 * @file
 * @brief The whole outcome of a run, bundled for the frontends.
 *
 * optimize() returns only results + statistics; a frontend (Python, WASM, CLI) also wants the
 * configuration the run came from, so it can turn a result back into a structure and report what
 * it ran. sqs_result_set carries three views of that configuration: the submitted
 * configuration_input, the validated configuration, and the canonical input (configuration ->
 * to_input(), computed lazily). It is the common, serializable result type the frontends bind;
 * optimize() itself stays free of it.
 */

namespace sqsgen::optimization {

  namespace cfg = sqsgen::configuration;
  namespace core = sqsgen::core;

  // structure(s) a result expands to: one lattice (interact) or one per sublattice (split)
  template <class T, sublattice_mode Mode> using result_structure_t
      = sublattice_mode_nesting<core::structure<T>, Mode>;

  template <class T, sublattice_mode Mode> class sqs_result_set {
  public:
    sqs_result_set(cfg::configuration_input<T, Mode> input,
                   cfg::configuration<T, Mode> configuration, result_snapshot<T, Mode> results,
                   statistics stats);

    /// The configuration_input the run was built from.
    const cfg::configuration_input<T, Mode>& input() const;

    /// The validated configuration the kernel actually ran.
    const cfg::configuration<T, Mode>& configuration() const;

    /// The canonical input, configuration().to_input(); computed once on first use.
    const cfg::configuration_input<T, Mode>& canonical() const;

    const statistics& stats() const;

    /// Results grouped by objective, best (lowest) objective first.
    const result_snapshot<T, Mode>& results() const;

    /// Total number of kept results across all objectives.
    [[nodiscard]] std::size_t size() const;

    /// The i-th result in ascending-objective order (0 = best). No bounds check.
    const sqs_result<T, Mode>& at(std::size_t i) const;

    /// The best result (lowest objective). Precondition: size() > 0.
    const sqs_result<T, Mode>& best() const;

    /**
     * @brief The structure(s) of one result.
     *
     * The result's species are in input-site order (finalize_results), so they drop straight onto
     * the base structure the run used: interact -> make_structure().apply_composition(...); split
     * -> one structure per sublattice (for_mode<split>). @p r must belong to this set.
     */
    result_structure_t<T, Mode> structure(const sqs_result<T, Mode>& r) const;

  private:
    cfg::configuration_input<T, Mode> input_;
    cfg::configuration<T, Mode> configuration_;
    result_snapshot<T, Mode> results_;
    statistics stats_;
    mutable std::optional<cfg::configuration_input<T, Mode>> canonical_;
  };

  /**
   * @brief Run the optimization and bundle its outcome with the configuration.
   *
   * Thin wrapper over optimize(): the input slot is configuration.to_input(), so input() and
   * canonical() coincide. @p context carries the role, threads, stop token and progress callback.
   */
  template <class T, sublattice_mode Mode>
  sqs_result_set<T, Mode> run(const cfg::configuration<T, Mode>& configuration,
                              const run_context& context);

  // ---------------------------------------------------------------- serialization
  // Serializable form: the canonical input (glaze-serializable) plus the result DTOs and stats.
  // from_dto re-parses the input to recover the validated configuration, so it is fallible.

  // One objective's kept results. A struct, not std::pair: glaze reads a vector-of-pairs as a map,
  // which its msgpack/json paths cannot do for a non-string key, while a vector of aggregates
  // serializes in every wire format.
  template <class T, sublattice_mode Mode> struct result_group_dto {
    T objective{};
    std::vector<sqs_result_dto<T, Mode>> results{};
  };

  template <class T, sublattice_mode Mode> struct sqs_result_set_dto {
    cfg::configuration_input<T, Mode> configuration{};
    std::vector<result_group_dto<T, Mode>> results{};
    statistics stats{};
  };

  template <class T, sublattice_mode Mode>
  sqs_result_set_dto<T, Mode> to_dto(const sqs_result_set<T, Mode>& set);

  template <class T, sublattice_mode Mode>
  cfg::result_t<sqs_result_set<T, Mode>> from_dto(const sqs_result_set_dto<T, Mode>& dto);

}  // namespace sqsgen::optimization

#include "sqsgen/impl/optimization/result_set_impl.hpp"

#endif  // SQSGEN_OPTIMIZATION_RESULT_SET_H
