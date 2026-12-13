//
// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Dominik Gehringer
//
// This file is part of sqsgenerator, distributed under the MIT License.
// See the LICENSE file in the project root for full license information.
//

#ifndef SQSGEN_IO_SCHEMA_H
#define SQSGEN_IO_SCHEMA_H

#include <expected>
#include <glaze/json/schema.hpp>
#include <string>

#include "sqsgen/configuration.h"
#include "sqsgen/types.h"

/**
 * @file
 * @brief JSON Schema for the input configuration.
 *
 * The schema describes the JSON/YAML representation of
 * `configuration::configuration_input<T, Mode>` — the document users write. The
 * per-field documentation lives in the `glz::json_schema` specializations below so
 * that it travels with the generated schema. Where the historical parameter
 * documentation (readthedocs) disagrees with the current input layout, the layout
 * in the code is authoritative.
 */

namespace sqsgen::io {

  /**
   * @brief Generate the JSON Schema (draft 2020-12) for a configuration input.
   * @tparam T    Floating-point precision of the input (float/double).
   * @tparam Mode Sublattice mode the input is parsed in.
   * @return The pretty-printed schema, or a parser_error if generation fails.
   */
  template <class T, sqsgen::sublattice_mode Mode>
  std::expected<std::string, parser_error> configuration_input_schema();

}  // namespace sqsgen::io

namespace glz {

  template <class T, sqsgen::sublattice_mode Mode>
  struct json_schema<sqsgen::configuration::configuration_input<T, Mode>> {
    schema sublattice_mode{
        .description
        = "How sublattices are treated. 'interact' optimizes the whole structure as "
          "one coupled species set; 'split' optimizes each sublattice independently. "
          "Default: 'interact'. 'systematic' iteration requires 'interact'."};
    schema prec{.description
                = "Floating-point precision of the optimization: 'single' or 'double'. Default: "
                  "'single'."};
    schema atol{.description
                = "Absolute tolerance for grouping interatomic distances into coordination shells. "
                  "Default: 1e-3."};
    schema rtol{.description
                = "Relative tolerance for grouping interatomic distances into coordination shells. "
                  "Default: 1e-5."};
    schema pairs{.description
                 = "Include the pair (two-body) term in the objective. Default: true."};
    schema triplets{.description
                    = "Include the triplet (three-body) term in the objective. Default: false. At "
                      "least one of 'pairs' or 'triplets' must be enabled."};
    schema bin_width{.description
                     = "Width in Angstrom of the pair-distance histogram used to auto-detect "
                       "coordination shells. Default: 0.05."};
    schema peak_isolation{
        .description
        = "Peak-isolation threshold in [0, 1] for shell detection: a histogram bin "
          "becomes its own shell when both neighbours fall below this fraction of its "
          "height. Default: 0.25."};
    schema structure{.description
                     = "The input structure: either an explicit cell ('lattice', 'coords', "
                       "'species') or a file reference ('path'). Lattice rows are the lattice "
                       "vectors and coordinates are fractional. Required."};
    schema composition{
        .description
        = "Target composition: a mapping from chemical symbol to atom count (key '0' "
          "denotes vacancies), or a list of per-sublattice mappings that each select "
          "their sites. Counts must sum to the number of sites they fill. Required."};
    schema shell_radii{.description
                       = "Coordination-shell boundaries in Angstrom: either a detection strategy "
                         "('naive' or 'peak') or an explicit ascending list of radii (one list per "
                         "sublattice in 'split' mode). Default: automatic 'peak' detection."};
    schema iteration{.description
                     = "Iteration scheme, tagged by 'mode'. 'random'/'monte_carlo' draw random "
                       "configurations and accept 'iterations' and 'seed'; 'systematic' enumerates "
                       "the whole configuration space and ignores 'iterations'. Default: random."};
    schema objective{.description
                     = "Objective to minimize, tagged by 'mode'. 'sro' targets short-range-order "
                       "parameters (sub-objectives 'pairs', 'triplets', 'mixing'); 'energy' "
                       "minimizes a model energy from interaction parameters. Default: sro."};
    schema chunk_size{.description
                      = "Number of configurations handed to a worker per work item (dynamic "
                        "scheduling granularity). Default: 100000."};
    schema keep{.description = "Number of best-ranked results to retain. Default: 1."};
    schema thread_config{
        .description
        = "Worker threads per process (per MPI rank when distributed). Omit or null "
          "to use all physical cores. Default: automatic."};
    schema max_results_per_objective{
        .description
        = "Maximum number of distinct configurations stored per objective value. "
          "Default: 10."};
    schema seed{.description
                = "Random seeds, one per sublattice (entries may be null to leave a sublattice "
                  "unseeded). Used only for random/monte_carlo iteration. Seeded runs require "
                  "'thread_config' = 1, as the shuffler is not thread-safe. Default: system RNG."};
  };

  template <class T> struct json_schema<sqsgen::configuration::stucture_definition_input<T>> {
    schema lattice{.description
                   = "3x3 lattice matrix; each row is a lattice vector a, b, c (pymatgen/ASE "
                     "convention)."};
    schema coords{.description = "Fractional coordinates, one [x, y, z] row per atom."};
    schema species{.description
                   = "Species for each coordinate row, as chemical symbols or atomic numbers."};
    schema supercell{.description
                     = "Optional [na, nb, nc] replication of the cell along each lattice vector."};
  };

  template <> struct json_schema<sqsgen::configuration::structure_file_input> {
    schema path{.description = "Path to a structure file to read (ase or pymatgen readers)."};
    schema format{.description = "Explicit file format; inferred from the extension when omitted."};
    schema supercell{.description
                     = "Optional [na, nb, nc] replication of the cell along each lattice vector."};
  };

  template <> struct json_schema<sqsgen::configuration::random_input> {
    schema iterations{.description
                      = "Number of random configurations to evaluate. Default: 500000."};
    schema seed{.description
                = "Random seeds, one per sublattice (entries may be null). Default: "
                  "system RNG."};
  };

  template <> struct json_schema<sqsgen::configuration::monte_carlo_input> {
    schema iterations{.description
                      = "Number of random configurations to evaluate. Default: 500000."};
    schema seed{.description
                = "Random seeds, one per sublattice (entries may be null). Default: "
                  "system RNG."};
  };

  template <class T, sqsgen::sublattice_mode Mode>
  struct json_schema<sqsgen::configuration::sro_objective_input<T, Mode>> {
    schema pairs{.description
                 = "Pair (two-body) SRO sub-objective: 'weights' per shell and 'targets' per "
                   "species pair. Defaults are filled in when omitted."};
    schema triplets{.description
                    = "Triplet (three-body) SRO sub-objective: 'weights' per triplet class and "
                      "'targets' per species triple."};
    schema mixing{.description
                  = "How the pair and triplet terms combine when both are present; ignored "
                    "otherwise."};
  };

  template <class T> struct json_schema<sqsgen::configuration::sro_mixing_input<T>> {
    schema mode{.description
                = "'linear' combines the terms as (1 - lambda) * pairs + lambda * triplets "
                  "(requires both terms); 'tie_breaker' ranks lexicographically by pairs, then "
                  "triplets. Default: 'tie_breaker'."};
    schema lambda{.description
                  = "Mixing weight for 'linear' mode. Default: W_t / (W_p + W_t), from "
                    "the pair and triplet weight sums."};
  };

  template <class T, sqsgen::sublattice_mode Mode>
  struct json_schema<sqsgen::configuration::sro_pairs_input<T, Mode>> {
    schema weights{.description
                   = "Per-shell weights selecting which coordination shells enter the pair "
                     "objective. Default: 1/i over all detected shells."};
    schema targets{.description
                   = "Target SRO parameters per species pair (and optional shell); a scalar "
                     "broadcasts to all pairs. Default: 0 (ideal random mixing)."};
  };

  template <class T, sqsgen::sublattice_mode Mode>
  struct json_schema<sqsgen::configuration::sro_triplets_input<T, Mode>> {
    schema weights{.description
                   = "Per-class weights selecting which triplet classes enter the triplet "
                     "objective. Default: all classes."};
    schema targets{.description
                   = "Target triplet SRO parameters per species triple (and optional shell); a "
                     "scalar broadcasts. Default: 0."};
  };

  template <class T, sqsgen::sublattice_mode Mode>
  struct json_schema<sqsgen::configuration::energy_objective_input<T, Mode>> {
    schema pairs{.description = "Pair interaction parameters per shell and species pair."};
    schema triplets{.description = "Triplet interaction parameters per class and species triple."};
  };

  template <class T> struct json_schema<sqsgen::configuration::pair_weight_input<T>> {
    schema shell{.description = "Coordination-shell index."};
    schema weight{.description = "Weight applied to this shell in the objective."};
  };

  template <class T> struct json_schema<sqsgen::configuration::pair_target_input<T>> {
    schema shell{.description = "Shell index this target applies to; omit to apply to all shells."};
    schema species{.description = "The species pair [A, B] as symbols or atomic numbers."};
    schema alpha{.description = "Target Warren-Cowley SRO parameter for this pair."};
  };

}  // namespace glz

#include "sqsgen/impl/io/schema_impl.hpp"

#endif  // SQSGEN_IO_SCHEMA_H
