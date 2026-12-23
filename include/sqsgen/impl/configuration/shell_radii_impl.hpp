//
// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Dominik Gehringer
//
// This file is part of sqsgenerator, distributed under the MIT License.
// See the LICENSE file in the project root for full license information.
//

#ifndef SQSGEN_IMPL_CONFIGURATION_SHELL_RADII_IMPL_HPP
#define SQSGEN_IMPL_CONFIGURATION_SHELL_RADII_IMPL_HPP

#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <ranges>
#include <variant>
#include <vector>

#include "sqsgen/configuration/shell_radii.h"
#include "sqsgen/core/helpers/misc.h"
#include "sqsgen/core/helpers/variant.h"
#include "sqsgen/core/sorted_vector.h"
#include "sqsgen/core/structure.h"
#include "sqsgen/types.h"

namespace sqsgen::configuration {

  namespace helpers = sqsgen::core::helpers;

  template <class T> T round_digits(T value, int n) {
    const T multiplier = static_cast<T>(std::pow(T{10}, n));
    return std::round(value * multiplier) / multiplier;
  }

  /**
   * @brief Number of significant digits of a tolerance: -log10(@p val).
   *
   * @p val is expected in the open interval (0, 1). Returns an error instead of throwing, so the
   * failure can cross the module boundary as a result_t.
   */
  template <class T> result_t<int> digits(T val) {
    auto num_digits = -static_cast<int>(std::round(std::log10(val)));
    if (num_digits <= 0)
      return std::unexpected(configuration_error{"shell_radii", error_code::bad_argument,
                                                 "a tolerance must be between 0 and 1"});
    return num_digits;
  }

  template <class T> result_t<std::vector<T>> validate_radii(const std::vector<T>& radii, T atol) {
    auto num_digits = digits(atol);
    if (!num_digits) return std::unexpected(std::move(num_digits).error());
    if (radii.empty())
      return std::unexpected(configuration_error{"shell_radii", error_code::invalid_size,
                                                 "shell radii vector cannot be empty"});
    core::sorted_vector<T> unique_radii(radii | std::ranges::views::transform([=](auto shell) {
                                          return round_digits<T>(shell, num_digits.value());
                                        }));

    if (helpers::is_close<T>(unique_radii.front(), 0.0)) {
      if (unique_radii.size() == 1)
        return std::unexpected(
            configuration_error{"shell_radii", error_code::invalid_size,
                                "you need to specify at least one shell radius"});
    } else
      unique_radii.insert(0.0);

    std::vector<T> out;
    out.reserve(unique_radii.size());
    out.push_back(unique_radii.front());
    T prev = unique_radii.front();
    for (std::size_t index = 1; index < unique_radii.size(); ++index) {
      auto radius = unique_radii.at(index);
      if (helpers::is_close(prev + atol, radius) || radius < prev + atol) {
        return std::unexpected(configuration_error{
            "shell_radii", error_code::bad_argument,
            std::format("two shells are too close (not even {:f} apart) or the second one "
                        "is smaller than the first. Those are {:f} and {:f}",
                        atol, prev, radius)});
      }
      out.push_back(radius);
      prev = radius;
    }
    return out;
  }

  template <class T, sublattice_mode Mode>
  std::expected<shell_radii_t<T, Mode>, configuration_error> validate_shell_radii_input(
      const shell_radii_input<T, Mode>& input, const structure_t<T, Mode>& structure, T atol,
      T rtol, T bin_width, T peak_isolation) {
    std::variant<shell_radii_detection, shell_radii_spec<T, Mode>> input_or_default
        = input.value_or(shell_radii_detection::peak);
    if constexpr (Mode == sublattice_mode::interact) {
      return std::visit(
          helpers::overloaded{
              [&](shell_radii_detection mode)
                  -> result_t<shell_radii_t<T, sublattice_mode::interact>> {
                // canonicalize detected radii exactly like an explicit spec, so a
                // detected set round-trips unchanged through to_input + re-parse
                if (mode == shell_radii_detection::naive) {
                  return validate_radii<T>(core::distances_naive(structure, atol, rtol), atol);
                }
                if (mode == shell_radii_detection::peak) {
                  return validate_radii<T>(
                      core::distances_histogram(structure, bin_width, peak_isolation), atol);
                }
                return std::unexpected(configuration_error{"shell_radii", error_code::unknown,
                                                           "Unknown shell detection mode"});
              },
              [&](const std::vector<T>& radii)
                  -> result_t<shell_radii_t<T, sublattice_mode::interact>> {
                auto shell_radii = validate_radii<T>(radii, atol);
                if (!shell_radii) return std::unexpected(std::move(shell_radii).error());
                return std::move(shell_radii).value();
              }},
          input_or_default);
    } else if constexpr (Mode == sublattice_mode::split) {
      using output_t = shell_radii_t<T, Mode>;
      return std::visit(
          helpers::overloaded{
              [&](shell_radii_detection mode) -> result_t<output_t> {
                if (mode != shell_radii_detection::naive && mode != shell_radii_detection::peak)
                  return std::unexpected(configuration_error{"shell_radii", error_code::unknown,
                                                             "Unknown shell detection mode"});
                // canonicalize detected radii exactly like an explicit spec (see interact mode)
                output_t out;
                out.reserve(structure.size());
                for (const auto& sublattice : structure) {
                  const auto radii = [&] {
                    if (mode == shell_radii_detection::naive)
                      return core::distances_naive(sublattice, atol, rtol);
                    return core::distances_histogram(sublattice, bin_width, peak_isolation);
                  }();
                  auto validated = validate_radii<T>(radii, atol);
                  if (!validated) return std::unexpected(std::move(validated).error());
                  out.push_back(std::move(validated).value());
                }
                return out;
              },
              [&](const shell_radii_spec<T, Mode>& radii) -> result_t<output_t> {
                if (radii.size() != structure.size()) {
                  return std::unexpected(configuration_error{
                      "shell_radii", error_code::invalid_size,
                      std::format("the number of shell radii vectors ({}) does not match "
                                  "the number of sublattices ({}).",
                                  radii.size(), structure.size())});
                }
                output_t out;
                out.reserve(structure.size());
                for (const auto& r : radii) {
                  auto validated = validate_radii(r, atol);
                  if (!validated) return std::unexpected(std::move(validated).error());
                  out.push_back(std::move(validated).value());
                }
                return out;
              }},
          input_or_default);
    } else
      static_assert(Mode == sublattice_mode::interact || Mode == sublattice_mode::split,
                    "unhandled sublattice_mode");
  }

  template <class T, sublattice_mode Mode>
  shell_radii_input<T, Mode> to_shell_radii_input(const shell_radii_t<T, Mode>& radii) {
    return shell_radii_input<T, Mode>{
        std::variant<shell_radii_detection, shell_radii_spec<T, Mode>>{radii}};
  }

}  // namespace sqsgen::configuration

#endif  // SQSGEN_IMPL_CONFIGURATION_SHELL_RADII_IMPL_HPP
