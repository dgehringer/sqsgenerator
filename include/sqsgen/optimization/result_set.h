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
 * optimize() returns only results and statistics; a frontend (Python, WASM, CLI) also wants the
 * configuration the run came from, so it can turn a result back into a structure. sqs_result_set
 * carries three views of that configuration: the submitted configuration_input, the validated
 * configuration, and the validated configuration's to_input() form, computed lazily. optimize()
 * itself stays free of it.
 */

namespace sqsgen::optimization {

  namespace configuration = sqsgen::configuration;
  namespace core = sqsgen::core;

  template <class T, sublattice_mode Mode> class sqs_result_set {
  public:
    sqs_result_set(configuration::configuration_input<T, Mode> input,
                   configuration::configuration<T, Mode> config, result_snapshot<T, Mode> results,
                   statistics stats);

    /// The configuration_input the run was built from.
    const configuration::configuration_input<T, Mode>& input() const;

    /// The validated configuration the kernel actually ran.
    const configuration::configuration<T, Mode>& configuration() const;

    /// configuration().to_input(), computed once on first use.
    const configuration::configuration_input<T, Mode>& canonical() const;

    const statistics& stats() const;

    /// Results grouped by objective, best (lowest) objective first.
    const result_snapshot<T, Mode>& results() const;

    [[nodiscard]] std::size_t size() const;

    /// The i-th result in ascending-objective order (0 = best). No bounds check.
    const sqs_result<T, Mode>& at(std::size_t i) const;

    /// The ranking key of the i-th result (same order as at()). No bounds check.
    const objective_key<T>& objective_at(std::size_t i) const;

    /// The best result (lowest objective). Precondition: size() > 0.
    const sqs_result<T, Mode>& best() const;

    /**
     * @brief The full combined structure of one result: all sublattices merged into the base cell.
     *
     * The result's species are in input-site order and drop onto the base structure the run used.
     * In interact mode this is make_structure().apply_composition(...); in split mode each
     * sublattice's optimized species are scattered back to their sites, and any site owned by no
     * sublattice keeps its base species. @p r must belong to this set.
     */
    core::structure<T> structure(const sqs_result<T, Mode>& r) const;

    /**
     * @brief The structure of a single sublattice of one result (0-based @p index).
     *
     * Interact mode has one sublattice (@p index must be 0); split mode has composition().size().
     * @p r must belong to this set; @p index must be in range (no bounds check).
     */
    core::structure<T> structure(const sqs_result<T, Mode>& r, std::size_t index) const;

  private:
    configuration::configuration_input<T, Mode> input_;
    configuration::configuration<T, Mode> configuration_;
    result_snapshot<T, Mode> results_;
    statistics stats_;
    mutable std::optional<configuration::configuration_input<T, Mode>> canonical_;
  };

  /**
   * @brief Run the optimization and bundle its outcome with the configuration.
   *
   * The input slot is config.to_input(), so input() and canonical() coincide. @p context carries
   * the role, threads, stop token and progress callback.
   */
  template <class T, sublattice_mode Mode>
  sqs_result_set<T, Mode> run(const configuration::configuration<T, Mode>& config,
                              const run_context& context);

  // A struct, not std::pair: glaze reads a vector of pairs as a map, which its msgpack/json paths
  // cannot do for a non-string key.
  template <class T, sublattice_mode Mode> struct result_group_dto {
    objective_key<T> objective{};
    std::vector<sqs_result_dto<T, Mode>> results{};
  };

  template <class T, sublattice_mode Mode> struct sqs_result_set_dto {
    configuration::configuration_input<T, Mode> configuration{};
    std::vector<result_group_dto<T, Mode>> results{};
    statistics stats{};
  };

  template <class T, sublattice_mode Mode>
  sqs_result_set_dto<T, Mode> to_dto(const sqs_result_set<T, Mode>& set);

  template <class T, sublattice_mode Mode>
  configuration::result_t<sqs_result_set<T, Mode>> from_dto(const sqs_result_set_dto<T, Mode>& dto);

}  // namespace sqsgen::optimization

#include "sqsgen/impl/optimization/result_set_dto_impl.hpp"
#include "sqsgen/impl/optimization/result_set_impl.hpp"

#endif  // SQSGEN_OPTIMIZATION_RESULT_SET_H
