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

// Serialization glue only: optimization_output <-> optimization_output_dto. Kept apart from
// optimization_impl.hpp so the optimizer's logic does not mix with the DTO shape forced by our
// wire format; each sqs_result is encoded through result_dto_impl.hpp.

namespace sqsgen::optimization {

  template <class T, sublattice_mode Mode>
  optimization_output_dto<T, Mode> to_dto(const optimization_output<T, Mode>& output) {
    optimization_output_dto<T, Mode> dto;
    dto.stats = output.stats;
    dto.results.reserve(output.results.size());
    for (const auto& [objective, group] : output.results) {
      std::vector<sqs_result_dto<T, Mode>> encoded;
      encoded.reserve(group.size());
      for (const auto& result : group) encoded.push_back(to_dto(result));
      dto.results.emplace_back(objective, std::move(encoded));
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
