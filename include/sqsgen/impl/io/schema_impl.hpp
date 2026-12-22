//
// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Dominik Gehringer
//
// This file is part of sqsgenerator, distributed under the MIT License.
// See the LICENSE file in the project root for full license information.
//

#ifndef SQSGEN_IMPL_IO_SCHEMA_IMPL_HPP
#define SQSGEN_IMPL_IO_SCHEMA_IMPL_HPP

#include <expected>
#include <glaze/json/schema.hpp>
#include <string>

#include "sqsgen/io/schema.h"
#include "sqsgen/types.h"

namespace sqsgen::io {

  template <class T, sqsgen::sublattice_mode Mode>
  std::expected<std::string, parser_error> configuration_input_schema() {
    auto schema = glz::write_json_schema<sqsgen::configuration::configuration_input<T, Mode>,
                                         glz::opts{.prettify = true}>();
    if (!schema.has_value())
      return std::unexpected(parser_error{error_code::parsing, "failed to generate JSON schema"});
    return schema.value();
  }

}  // namespace sqsgen::io

#endif  // SQSGEN_IMPL_IO_SCHEMA_IMPL_HPP
