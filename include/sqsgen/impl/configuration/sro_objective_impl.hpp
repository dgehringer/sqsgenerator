//
// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Dominik Gehringer
//
// This file is part of sqsgenerator, distributed under the MIT License.
// See the LICENSE file in the project root for full license information.
//

#ifndef SQSGEN_IMPL_CONFIGURATION_SRO_OBJECTIVE_IMPL_HPP
#define SQSGEN_IMPL_CONFIGURATION_SRO_OBJECTIVE_IMPL_HPP

#include <cstddef>
#include <expected>
#include <map>
#include <optional>

#include "sqsgen/configuration/pair_targets.h"
#include "sqsgen/configuration/pair_weights.h"
#include "sqsgen/configuration/sro_objective.h"
#include "sqsgen/configuration/triplet_targets.h"
#include "sqsgen/configuration/triplet_weights.h"
#include "sqsgen/core/helpers/expected.h"

namespace sqsgen::configuration {

  namespace core = sqsgen::core;

  namespace detail {
    // Total weight mass of one sublattice: each target cell contributes its shell's weight, so
    // the sum is sum_shell w(shell) * (number of target cells at that shell).
    template <class T>
    T pair_mass(const std::map<shell_t, T>& weights, const pair_sro_t<T>& targets) {
      T mass{0};
      for (const auto& [key, value] : targets)
        if (const auto it = weights.find(key.shell); it != weights.end()) mass += it->second;
      return mass;
    }

    template <class T>
    T triplet_mass(const std::map<shell_triple, T>& weights, const triplet_sro_t<T>& targets) {
      T mass{0};
      for (const auto& [key, value] : targets)
        if (const auto it = weights.find(key.shells); it != weights.end()) mass += it->second;
      return mass;
    }

    template <class T, sublattice_mode Mode> T pair_mass(const sro_pairs<T, Mode>& pairs) {
      if constexpr (Mode == sublattice_mode::interact)
        return pair_mass<T>(pairs.weights, pairs.targets);
      else {
        T mass{0};
        for (std::size_t i = 0; i < pairs.weights.size(); ++i)
          mass += pair_mass<T>(pairs.weights[i], pairs.targets[i]);
        return mass;
      }
    }

    template <class T, sublattice_mode Mode> T triplet_mass(const sro_triplets<T, Mode>& triplets) {
      if constexpr (Mode == sublattice_mode::interact)
        return triplet_mass<T>(triplets.weights, triplets.targets);
      else {
        T mass{0};
        for (std::size_t i = 0; i < triplets.weights.size(); ++i)
          mass += triplet_mass<T>(triplets.weights[i], triplets.targets[i]);
        return mass;
      }
    }

    // W_t / (W_p + W_t): balances the two terms by their total weight mass.
    template <class T, sublattice_mode Mode>
    T default_lambda(const sro_pairs<T, Mode>& pairs, const sro_triplets<T, Mode>& triplets) {
      const T wp = pair_mass<T, Mode>(pairs);
      const T wt = triplet_mass<T, Mode>(triplets);
      const T total = wp + wt;
      return total > T{0} ? wt / total : T{0};
    }
  }  // namespace detail

  template <class T, sublattice_mode Mode> result_t<sro_pairs<T, Mode>> validate_sro_pairs_input(
      const sro_pairs_input<T, Mode>& input,
      const sublattice_mode_nesting<core::structure<T>, Mode>& structure,
      const shell_radii_t<T, Mode>& shell_radii) {
    const auto weights = validate_pair_weights_input<T, Mode>(input.weights, shell_radii);
    if (!weights) return std::unexpected(std::move(weights).error());
    const auto targets
        = validate_pair_targets_input<T, Mode>(input.targets, structure, weights.value());
    if (!targets) return std::unexpected(std::move(targets).error());
    return sro_pairs<T, Mode>{.weights = std::move(weights).value(),
                              .targets = std::move(targets).value()};
  }

  template <class T, sublattice_mode Mode>
  result_t<sro_triplets<T, Mode>> validate_sro_triplets_input(
      const sro_triplets_input<T, Mode>& input,
      const sublattice_mode_nesting<core::structure<T>, Mode>& structure,
      const sublattice_mode_nesting<core::triplet_class_mapping_t, Mode>& triplet_classes,
      const shell_radii_t<T, Mode>& shell_radii) {
    const auto weights
        = validate_triplet_weights_input<T, Mode>(input.weights, triplet_classes, shell_radii);
    if (!weights) return std::unexpected(std::move(weights).error());
    const auto targets
        = validate_triplet_targets_input<T, Mode>(input.targets, structure, weights.value());
    if (!targets) return std::unexpected(std::move(targets).error());
    return sro_triplets<T, Mode>{.weights = std::move(weights).value(),
                                 .targets = std::move(targets).value()};
  }

  template <class T, sublattice_mode Mode>
  result_t<sro_objective<T, Mode>> validate_sro_objective_input(
      const sro_objective_input<T, Mode>& input,
      const sublattice_mode_nesting<core::structure<T>, Mode>& structure,
      const sublattice_mode_nesting<core::triplet_class_mapping_t, Mode>& triplet_classes,
      const shell_radii_t<T, Mode>& shell_radii, bool pairs, bool triplets) {
    std::optional<sro_pairs<T, Mode>> _pairs;
    if (pairs) {
      auto p = validate_sro_pairs_input<T, Mode>(
          input.pairs.value_or(sro_pairs_input<T, Mode>::empty()), structure, shell_radii);
      if (p)
        _pairs = std::make_optional(std::move(p).value());
      else
        return std::unexpected(std::move(p).error());
    } else
      _pairs = std::nullopt;
    std::optional<sro_triplets<T, Mode>> _triplets;
    if (triplets) {
      auto p = validate_sro_triplets_input(
          input.triplets.value_or(sro_triplets_input<T, Mode>::empty()), structure, triplet_classes,
          shell_radii);
      if (p)
        _triplets = std::make_optional(std::move(p).value());
      else
        return std::unexpected(std::move(p).error());
    } else
      _triplets = std::nullopt;

    const sro_mixing_mode mode
        = input.mixing.and_then([](const sro_mixing_input<T>& m) { return m.mode; })
              .value_or(sro_mixing_mode::tie_breaker);

    std::optional<sro_mixing<T>> mixing;
    if (_pairs.has_value() && _triplets.has_value()) {
      if (mode == sro_mixing_mode::linear) {
        const T lambda = input.mixing->lambda.value_or(
            detail::default_lambda<T, Mode>(_pairs.value(), _triplets.value()));
        mixing = sro_mixing<T>{.mode = mode, .lambda = std::make_optional(lambda)};
      } else
        mixing = sro_mixing<T>{.mode = mode, .lambda = std::nullopt};
    } else if (mode == sro_mixing_mode::linear)
      return std::unexpected(configuration_error{"mixing", error_code::bad_argument,
                                                 "linear mixing requires both pairs and triplets"});

    return sro_objective<T, Mode>{
        .pairs = std::move(_pairs), .triplets = std::move(_triplets), .mixing = std::move(mixing)};
  }

  template <class T, sublattice_mode Mode>
  sro_pairs_input<T, Mode> to_sro_pairs_input(const sro_pairs<T, Mode>& pairs) {
    return sro_pairs_input<T, Mode>{.weights = to_pair_weights_input<T, Mode>(pairs.weights),
                                    .targets = to_pair_targets_input<T, Mode>(pairs.targets)};
  }

  template <class T, sublattice_mode Mode>
  sro_triplets_input<T, Mode> to_sro_triplets_input(const sro_triplets<T, Mode>& triplets) {
    return sro_triplets_input<T, Mode>{
        .weights = to_triplet_weights_input<T, Mode>(triplets.weights),
        .targets = to_triplet_targets_input<T, Mode>(triplets.targets)};
  }

  template <class T, sublattice_mode Mode>
  sro_objective_input<T, Mode> to_sro_objective_input(const sro_objective<T, Mode>& objective) {
    return sro_objective_input<T, Mode>{
        .pairs = objective.pairs.transform(
            [](const sro_pairs<T, Mode>& p) { return to_sro_pairs_input<T, Mode>(p); }),
        .triplets = objective.triplets.transform(
            [](const sro_triplets<T, Mode>& t) { return to_sro_triplets_input<T, Mode>(t); }),
        .mixing = objective.mixing.transform([](const sro_mixing<T>& m) {
          return sro_mixing_input<T>{.mode = std::make_optional(m.mode), .lambda = m.lambda};
        })};
  }

}  // namespace sqsgen::configuration

#endif  // SQSGEN_IMPL_CONFIGURATION_SRO_OBJECTIVE_IMPL_HPP
