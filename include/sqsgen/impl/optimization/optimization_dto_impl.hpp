//
// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Dominik Gehringer
//
// This file is part of sqsgenerator, distributed under the MIT License.
// See the LICENSE file in the project root for full license information.
//

#ifndef SQSGEN_IMPL_OPTIMIZATION_OPTIMIZATION_DTO_IMPL_HPP
#define SQSGEN_IMPL_OPTIMIZATION_OPTIMIZATION_DTO_IMPL_HPP

#include <utility>
#include <vector>

#include "sqsgen/optimization/optimization.h"
#include "sqsgen/optimization/result.h"

// Serialization glue: optimization_output <-> optimization_output_dto, kept out of the optimizer.

namespace sqsgen::optimization {

  template <class T, sublattice_mode Mode>
  optimization_output_dto<T, Mode> to_dto(const optimization_output<T, Mode>& output) {
    optimization_output_dto<T, Mode> dto;
    dto.stats = output.stats;
    dto.results.reserve(output.results.size());
    for (const auto& [objective, group] : output.results) {
      optimization_group_dto<T, Mode> encoded;
      encoded.objective = objective;
      encoded.results.reserve(group.size());
      for (const auto& result : group) encoded.results.push_back(to_dto(result));
      dto.results.push_back(std::move(encoded));
    }
    return dto;
  }

  template <class T, sublattice_mode Mode>
  optimization_output<T, Mode> from_dto(const optimization_output_dto<T, Mode>& dto) {
    optimization_output<T, Mode> output;
    output.stats = dto.stats;
    output.results.reserve(dto.results.size());
    for (const auto& [objective, group] : dto.results) {
      std::vector<sqs_result<T, Mode>> decoded;
      decoded.reserve(group.size());
      for (const auto& result : group) decoded.push_back(from_dto(result));
      output.results.emplace_back(objective, std::move(decoded));
    }
    return output;
  }

}  // namespace sqsgen::optimization

#endif  // SQSGEN_IMPL_OPTIMIZATION_OPTIMIZATION_DTO_IMPL_HPP
