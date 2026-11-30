//
// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Dominik Gehringer
//
// This file is part of sqsgenerator, distributed under the MIT License.
// See the LICENSE file in the project root for full license information.
//

#ifndef SQSGEN_IMPL_OPTIMIZATION_RESULT_SET_DTO_IMPL_HPP
#define SQSGEN_IMPL_OPTIMIZATION_RESULT_SET_DTO_IMPL_HPP

#include <utility>
#include <variant>
#include <vector>

#include "sqsgen/optimization/result_set.h"

namespace sqsgen::optimization {

  namespace configuration = sqsgen::configuration;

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
  configuration::result_t<sqs_result_set<T, Mode>> from_dto(
      const sqs_result_set_dto<T, Mode>& dto) {
    auto parsed = configuration::parse_configuration(
        configuration::configuration_input_variant_t{dto.configuration});
    if (!parsed) return std::unexpected(std::move(parsed).error());

    result_snapshot<T, Mode> results;
    results.reserve(dto.results.size());
    for (const auto& group : dto.results) {
      std::vector<sqs_result<T, Mode>> decoded;
      decoded.reserve(group.results.size());
      for (const auto& result : group.results) decoded.push_back(from_dto(result));
      results.emplace_back(group.objective, std::move(decoded));
    }

    return sqs_result_set<T, Mode>{
        dto.configuration,
        std::get<configuration::configuration<T, Mode>>(std::move(parsed).value()),
        std::move(results), dto.stats};
  }

}  // namespace sqsgen::optimization

#endif  // SQSGEN_IMPL_OPTIMIZATION_RESULT_SET_DTO_IMPL_HPP
