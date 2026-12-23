//
// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Dominik Gehringer
//
// This file is part of sqsgenerator, distributed under the MIT License.
// See the LICENSE file in the project root for full license information.
//

#ifndef SQSGEN_OPTIMIZATION_KERNEL_DATA_H
#define SQSGEN_OPTIMIZATION_KERNEL_DATA_H

#include <cstdint>
#include <optional>
#include <span>
#include <vector>

#include "sqsgen/optimization/objective.h"
#include "sqsgen/optimization/permutation.h"
#include "sqsgen/types.h"

/**
 * @file
 * @brief What the kernel reads (kernel_data, shared and const) and writes (kernel_scratch, one
 * per thread), plus the conversions between sparse maps and the dense tensors the kernel uses.
 *
 * Neither the sublattice mode nor the objective type appears in the data layout:
 *   sublattice mode  interact = one lattice with one range per sublattice,
 *                    split    = one lattice per sublattice with one range
 *   objective type   only changes how A, B, s are computed (sro_terms / energy_terms) and
 *                    which evaluator the kernel calls (objective_kind)
 * Both are resolved by make_kernel_data (sqsgen/optimization/make_kernel_data.h).
 */

namespace sqsgen::optimization {

  // pairs of one lattice
  template <class T> struct pair_data {
    core::pair_list_t pairs;                  // (site, site, compact shell), each pair once
    std::vector<shell_t> shells;              // compact shell index -> real shell number
    pair_tensor_t<T> prefactors;              // f, to recompute alpha = 1 - N f on a hit
    objective_terms<pair_tensor_t<T>> terms;  // (shell, xi, eta)
  };

  // triplets of one lattice
  template <class T> struct triplet_data {
    core::triplet_list_t triplets;               // (sites in canonical order, compact class)
    core::triplet_class_mapping_t classes;       // compact class index -> (s1, s2, s3)
    triplet_tensor_t<T> prefactors;              // f, to recompute beta = 1 - N f on a hit
    objective_terms<triplet_tensor_t<T>> terms;  // (class, xi, eta, zeta)
  };

  // one lattice that is shuffled and evaluated on its own
  template <class T> struct lattice_data {
    configuration_t species_packed;           // initial configuration, sorted layout
    std::vector<specie_t> species;            // packed index -> atomic number
    std::vector<site_t> order;                // layout position -> input site
    std::vector<site_range> ranges;           // shuffled ranges of species_packed
    std::vector<std::uint64_t> seeds;         // one per range (random, monte carlo)
    std::optional<pair_data<T>> pairs;        // nullopt: no pairs
    std::optional<triplet_data<T>> triplets;  // nullopt: no triplets
  };

  enum class objective_mixing { aggregate, tie_breaker };

  template <class T, sublattice_mode Mode> struct kernel_data {
    sublattice_mode_nesting<lattice_data<T>, Mode> lattices;
    std::uint64_t block_size;  // random: reseed every block_size iterations
    objective_kind objective;  // sro or energy
    objective_mixing mixing{objective_mixing::aggregate};
  };

  struct statistics {
    std::uint64_t iterations{0};
    std::uint64_t hits{0};
    double seconds{0.0};
  };

  // what one thread writes for one lattice; allocated once, reused every iteration
  struct lattice_scratch {
    configuration_t configuration;
    std::vector<rng> generators;               // one per range
    pair_tensor_t<count_t> pair_counts;        // N(shell, xi, eta), unsymmetrized
    triplet_tensor_t<count_t> triplet_counts;  // N(class, xi, eta, zeta), unsymmetrized
  };

  template <sublattice_mode Mode> struct kernel_scratch {
    sublattice_mode_nesting<lattice_scratch, Mode> lattices;
    statistics stats;
  };

  // Uniform view over the per-lattice storage of kernel_data / kernel_scratch: one element in
  // interact mode (the single lattice), all of them in split mode. Lets the kernel iterate without
  // branching on the sublattice mode.
  template <class L> std::span<L> lattice_span(std::vector<L>& v) { return std::span<L>(v); }
  template <class L> std::span<const L> lattice_span(const std::vector<L>& v) {
    return std::span<const L>(v);
  }
  template <class L> std::span<L> lattice_span(L& one) { return std::span<L>(&one, 1); }
  template <class L> std::span<const L> lattice_span(const L& one) {
    return std::span<const L>(&one, 1);
  }

  // allocates every buffer with the shapes of `data`
  template <class T, sublattice_mode Mode>
  kernel_scratch<Mode> make_scratch(const kernel_data<T, Mode>& data);

  // sro: omega = scale * weights,  A = omega (target - 1),  B = omega f,  s = 1 (0 if omega = 0)
  // scale = 1 / W (per-term normalization)
  template <class Tensor, class T> objective_terms<Tensor> sro_terms(const Tensor& prefactors,
                                                                     const Tensor& weights,
                                                                     const Tensor& target, T scale);

  // energy: A = 0,  B = |J|,  s = sign(J)   =>   s B N = J N  (N >= 0)
  template <class Tensor> objective_terms<Tensor> energy_terms(const Tensor& interactions);

  // Sparse map -> dense tensor (shell, xi, eta). Every cell is looked up by its canonical key,
  // so both (xi, eta) and (eta, xi) get the value. Cells without an entry get `missing`.
  template <class T>
  pair_tensor_t<T> to_pair_tensor(const pair_sro_t<T>& values, const std::vector<shell_t>& shells,
                                  const std::vector<specie_t>& species, T missing);

  // Sparse map -> dense tensor (class, xi, eta, zeta). Every cell is looked up by its canonical
  // key, so all orderings of interchangeable corners get the same value.
  template <class T>
  triplet_tensor_t<T> to_triplet_tensor(const triplet_sro_t<T>& values,
                                        const core::triplet_class_mapping_t& classes,
                                        const std::vector<specie_t>& species, T missing);

  // Dense -> sparse, for the results (alpha, beta of a hit); canonical cells only.
  template <class T> pair_sro_t<T> to_pair_sro(const pair_tensor_t<T>& tensor,
                                               const std::vector<shell_t>& shells,
                                               const std::vector<specie_t>& species);

  template <class T> triplet_sro_t<T> to_triplet_sro(const triplet_tensor_t<T>& tensor,
                                                     const core::triplet_class_mapping_t& classes,
                                                     const std::vector<specie_t>& species);

}  // namespace sqsgen::optimization

#include "sqsgen/impl/optimization/kernel_data_impl.hpp"

#endif  // SQSGEN_OPTIMIZATION_KERNEL_DATA_H
