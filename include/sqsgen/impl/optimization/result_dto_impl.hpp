//
// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Dominik Gehringer
//
// This file is part of sqsgenerator, distributed under the MIT License.
// See the LICENSE file in the project root for full license information.
//

#ifndef SQSGEN_IMPL_OPTIMIZATION_RESULT_DTO_IMPL_HPP
#define SQSGEN_IMPL_OPTIMIZATION_RESULT_DTO_IMPL_HPP

#include <vector>

#include "sqsgen/optimization/result.h"
#include "sqsgen/types.h"

// Serialization glue only: sqs_result <-> sqs_result_dto. Kept apart from result_impl.hpp so the
// result module's logic does not mix with the DTO shape forced by our wire format (see result.h).

namespace sqsgen::optimization {

  namespace core = sqsgen::core;

  namespace detail {
    // SRO map <-> flat entry list; the key fields become plain members (glaze-friendly)
    template <class T> std::vector<pair_sro_entry<T>> pair_entries(const pair_sro_t<T>& m) {
      std::vector<pair_sro_entry<T>> out;
      out.reserve(m.size());
      for (const auto& [key, value] : m) out.push_back({key.shell, key.species, value});
      return out;
    }
    template <class T> pair_sro_t<T> pair_map(const std::vector<pair_sro_entry<T>>& entries) {
      pair_sro_t<T> out;
      for (const auto& e : entries) out.emplace(core::pair_key{e.shell, e.species}, e.value);
      return out;
    }
    template <class T>
    std::vector<triplet_sro_entry<T>> triplet_entries(const triplet_sro_t<T>& m) {
      std::vector<triplet_sro_entry<T>> out;
      out.reserve(m.size());
      for (const auto& [key, value] : m) out.push_back({key.shells, key.species, value});
      return out;
    }
    template <class T>
    triplet_sro_t<T> triplet_map(const std::vector<triplet_sro_entry<T>>& entries) {
      triplet_sro_t<T> out;
      for (const auto& e : entries) out.emplace(core::triplet_key{e.shells, e.species}, e.value);
      return out;
    }
  }  // namespace detail

  template <class T, sublattice_mode Mode>
  sqs_result_dto<T, Mode> to_dto(const sqs_result<T, Mode>& result) {
    sqs_result_dto<T, Mode> dto;
    dto.configuration = result.configuration;
    if (result.pairs) {
      auto& dst = dto.pairs.emplace();
      const auto& src = *result.pairs;
      dst.objective = src.objective;
      if constexpr (Mode == sublattice_mode::interact) {
        dst.sro = detail::pair_entries(src.sro);
      } else {
        dst.sro.reserve(src.sro.size());
        for (const auto& m : src.sro) dst.sro.push_back(detail::pair_entries(m));
      }
    }
    if (result.triplets) {
      auto& dst = dto.triplets.emplace();
      const auto& src = *result.triplets;
      dst.objective = src.objective;
      if constexpr (Mode == sublattice_mode::interact) {
        dst.sro = detail::triplet_entries(src.sro);
      } else {
        dst.sro.reserve(src.sro.size());
        for (const auto& m : src.sro) dst.sro.push_back(detail::triplet_entries(m));
      }
    }
    return dto;
  }

  template <class T, sublattice_mode Mode>
  sqs_result<T, Mode> from_dto(const sqs_result_dto<T, Mode>& dto) {
    sqs_result<T, Mode> result;
    result.configuration = dto.configuration;
    if (dto.pairs) {
      auto& dst = result.pairs.emplace();
      const auto& src = *dto.pairs;
      dst.objective = src.objective;
      if constexpr (Mode == sublattice_mode::interact) {
        dst.sro = detail::pair_map(src.sro);
      } else {
        dst.sro.reserve(src.sro.size());
        for (const auto& e : src.sro) dst.sro.push_back(detail::pair_map(e));
      }
    }
    if (dto.triplets) {
      auto& dst = result.triplets.emplace();
      const auto& src = *dto.triplets;
      dst.objective = src.objective;
      if constexpr (Mode == sublattice_mode::interact) {
        dst.sro = detail::triplet_map(src.sro);
      } else {
        dst.sro.reserve(src.sro.size());
        for (const auto& e : src.sro) dst.sro.push_back(detail::triplet_map(e));
      }
    }
    return result;
  }

}  // namespace sqsgen::optimization

#endif  // SQSGEN_IMPL_OPTIMIZATION_RESULT_DTO_IMPL_HPP
