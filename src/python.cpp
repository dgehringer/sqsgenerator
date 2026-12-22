//
// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Dominik Gehringer
//
// This file is part of sqsgenerator, distributed under the MIT License.
// See the LICENSE file in the project root for full license information.
//

#include <nanobind/eigen/dense.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/function.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>

#include <array>
#include <cstddef>
#include <expected>
#include <format>
#include <functional>
#include <limits>
#include <optional>
#include <ranges>
#include <stdexcept>
#include <stop_token>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include "sqsgen/configuration.h"
#include "sqsgen/core/atom.h"
#include "sqsgen/core/structure.h"
#include "sqsgen/io/glaze.h"
#include "sqsgen/io/schema.h"
#include "sqsgen/io/structure.h"
#include "sqsgen/log.h"
#include "sqsgen/optimization/kernel_data.h"
#include "sqsgen/optimization/result_set.h"
#include "sqsgen/optimization/runner.h"
#include "sqsgen/types.h"

#define stringify_helper(x) #x
#define stringify(x) stringify_helper(x)

namespace nb = nanobind;
using namespace nb::literals;

namespace sqsgen::python {

  struct atom_dto {
    sqsgen::specie_t z;
    std::string name;
    std::string symbol;
    std::string electronic_configuration;
    double atomic_radius;
    double mass;
    double electronegativity;
  };
}  // namespace sqsgen::python

namespace {

  namespace core = sqsgen::core;
  namespace io = sqsgen::io;
  namespace configuration = sqsgen::configuration;
  namespace optimization = sqsgen::optimization;
  namespace log = sqsgen::log;
  namespace ranges = std::ranges;

  using sqsgen::configuration_t;
  using sqsgen::coords_t;
  using sqsgen::lattice_t;
  using sqsgen::sublattice_mode;
  using sqsgen::io::wire_format;

  template <class T> using site_t = core::detail::site<T>;

  template <class DTO>
  concept all_write_formats
      = glz::write_supported<DTO, glz::JSON> && glz::write_supported<DTO, glz::YAML>
        && glz::write_supported<DTO, glz::CBOR> && glz::write_supported<DTO, glz::MSGPACK>
        && glz::write_supported<DTO, glz::BEVE>;

  template <class DTO>
  concept all_read_formats
      = glz::read_supported<DTO, glz::JSON> && glz::read_supported<DTO, glz::YAML>
        && glz::read_supported<DTO, glz::CBOR> && glz::read_supported<DTO, glz::MSGPACK>
        && glz::read_supported<DTO, glz::BEVE>;

  // Prefer io::write_any (one runtime switch over all formats). When glaze cannot
  // instantiate every format for this DTO, io::write_any would not compile, so fall
  // back to a manual switch that only emits the per-format writers that are supported.
  template <class DTO>
  std::expected<std::string, io::parser_error> write_dto(const DTO& dto, wire_format fmt) {
    if constexpr (all_write_formats<DTO>) {
      return io::write_any(dto, fmt);
    } else {
      switch (fmt) {
        case wire_format::json:
          if constexpr (glz::write_supported<DTO, glz::JSON>)
            return io::write_format<DTO, wire_format::json>(dto);
          else
            break;
        case wire_format::yaml:
          if constexpr (glz::write_supported<DTO, glz::YAML>)
            return io::write_format<DTO, wire_format::yaml>(dto);
          else
            break;
        case wire_format::cbor:
          if constexpr (glz::write_supported<DTO, glz::CBOR>)
            return io::write_format<DTO, wire_format::cbor>(dto);
          else
            break;
        case wire_format::msgpack:
          if constexpr (glz::write_supported<DTO, glz::MSGPACK>)
            return io::write_format<DTO, wire_format::msgpack>(dto);
          else
            break;
        case wire_format::beve:
          if constexpr (glz::write_supported<DTO, glz::BEVE>)
            return io::write_format<DTO, wire_format::beve>(dto);
          else
            break;
      }
      return std::unexpected(
          io::parser_error{sqsgen::error_code::parsing, "wire format not supported for this type"});
    }
  }

  template <class DTO>
  std::expected<DTO, io::parser_error> read_dto(std::string_view data, wire_format fmt) {
    if constexpr (all_read_formats<DTO>) {
      return io::read_any<DTO>(data, fmt);
    } else {
      switch (fmt) {
        case wire_format::json:
          if constexpr (glz::read_supported<DTO, glz::JSON>)
            return io::read_format<DTO, wire_format::json>(data);
          else
            break;
        case wire_format::yaml:
          if constexpr (glz::read_supported<DTO, glz::YAML>)
            return io::read_format<DTO, wire_format::yaml>(data);
          else
            break;
        case wire_format::cbor:
          if constexpr (glz::read_supported<DTO, glz::CBOR>)
            return io::read_format<DTO, wire_format::cbor>(data);
          else
            break;
        case wire_format::msgpack:
          if constexpr (glz::read_supported<DTO, glz::MSGPACK>)
            return io::read_format<DTO, wire_format::msgpack>(data);
          else
            break;
        case wire_format::beve:
          if constexpr (glz::read_supported<DTO, glz::BEVE>)
            return io::read_format<DTO, wire_format::beve>(data);
          else
            break;
      }
      return std::unexpected(
          io::parser_error{sqsgen::error_code::parsing, "wire format not supported for this type"});
    }
  }

  // from_string accepts both str (text formats) and bytes (binary formats); copy the
  // payload into an owning buffer the caller can feed to read_dto as a string_view.
  std::string payload(nb::handle data) {
    if (nb::isinstance<nb::bytes>(data)) {
      const auto b = nb::cast<nb::bytes>(data);
      return std::string(b.c_str(), b.size());
    }
    if (nb::isinstance<nb::str>(data)) return nb::cast<std::string>(data);
    throw std::invalid_argument("expected str or bytes");
  }

  // Serialize a DTO to a given wire format; binary formats (cbor/msgpack/beve) are
  // returned as raw bytes, so the Python side always receives `bytes`.
  template <class DTO> nb::bytes dump_bytes(const DTO& dto, wire_format fmt) {
    auto out = write_dto(dto, fmt);
    if (!out) throw std::runtime_error(out.error().msg);
    return nb::bytes(out->data(), out->size());
  }

  using sqsgen::python::atom_dto;

  atom_dto to_atom_dto(const core::atom& a) {
    return {a.Z, a.name, a.symbol, a.electronic_configuration, a.atomic_radius, a.mass, a.en};
  }

  core::atom atom_from_z(int z) {
    auto a = core::atom::from_z(z);
    if (!a) throw std::invalid_argument("unknown atomic number");
    return a.value();
  }

  void bind_atom(nb::module_& m) {
    nb::class_<core::atom>(m, "Atom")
        .def_ro("z", &core::atom::Z)
        .def_ro("name", &core::atom::name)
        .def_ro("symbol", &core::atom::symbol)
        .def_ro("electronic_configuration", &core::atom::electronic_configuration)
        .def_ro("atomic_radius", &core::atom::atomic_radius)
        .def_ro("mass", &core::atom::mass)
        .def_ro("electronegativity", &core::atom::en)
        .def_static("from_z", &atom_from_z, "z"_a)
        .def_static(
            "from_symbol",
            [](const std::string& symbol) {
              auto a = core::atom::from_symbol(symbol);
              if (!a) throw std::invalid_argument("unknown element symbol");
              return a.value();
            },
            "symbol"_a)
        .def(
            "dump",
            [](const core::atom& a, wire_format fmt) { return dump_bytes(to_atom_dto(a), fmt); },
            "format"_a = wire_format::json)
        .def_static(
            "from_string",
            [](nb::handle data, wire_format fmt) {
              auto dto = read_dto<atom_dto>(payload(data), fmt);
              if (!dto) throw std::runtime_error(dto.error().msg);
              return atom_from_z(dto->z);
            },
            "data"_a, "format"_a = wire_format::json)
        .def("__repr__", [](const core::atom& a) {
          return "Atom(" + a.symbol + ", Z=" + std::to_string(a.Z) + ")";
        });
  }

  template <class T> std::vector<site_t<T>> site_list(const core::structure<T>& s) {
    return s.sites() | ranges::to<std::vector<site_t<T>>>();
  }

  template <class T> std::vector<core::atom> structure_atoms(const core::structure<T>& s) {
    std::vector<core::atom> out;
    out.reserve(s.species.size());
    for (const auto z : s.species) out.push_back(atom_from_z(z));
    return out;
  }

  template <class T>
  std::string structure_to_format(const core::structure<T>& s, io::structure_format fmt) {
    using sf = io::structure_format;
    switch (fmt) {
      case sf::sqsgen:
        return io::structure_adapter<T, sf::sqsgen>::format(s, wire_format::json);
      case sf::pymatgen:
        return io::structure_adapter<T, sf::pymatgen>::format(s);
      case sf::ase:
        return io::structure_adapter<T, sf::ase>::format(s, wire_format::json);
      case sf::cif:
        return io::structure_adapter<T, sf::cif>::format(s);
      case sf::poscar:
        return io::structure_adapter<T, sf::poscar>::format(s);
      case sf::pdb:
        return io::structure_adapter<T, sf::pdb>::format(s);
    }
    throw std::invalid_argument("unknown structure format");
  }

  // Parse a structure from a file format. Only pymatgen, poscar and sqsgen provide a reader;
  // cif, pdb and ase are write-only.
  template <class T>
  core::structure<T> structure_from_format(const std::string& data, io::structure_format fmt) {
    using sf = io::structure_format;
    const auto unwrap = [](auto&& result) -> core::structure<T> {
      if (!result) throw std::runtime_error(result.error().msg);
      return std::move(result).value();
    };
    switch (fmt) {
      case sf::sqsgen:
        return unwrap(io::structure_adapter<T, sf::sqsgen>::read(data, wire_format::json));
      case sf::pymatgen:
        return unwrap(io::structure_adapter<T, sf::pymatgen>::read(data));
      case sf::poscar:
        return unwrap(io::structure_adapter<T, sf::poscar>::read(data));
      default:
        throw std::invalid_argument("this structure format cannot be read, only written");
    }
  }

  template <class T>
  void bind_structure_types(nb::module_& m, const char* site_name, const char* structure_name) {
    auto site
        = nb::class_<site_t<T>>(m, site_name)
              .def_ro("index", &site_t<T>::index)
              .def_ro("specie", &site_t<T>::specie)
              .def_ro("frac_coords", &site_t<T>::frac_coords)
              .def("atom", &site_t<T>::atom)
              .def(
                  "__lt__", [](const site_t<T>& a, const site_t<T>& b) { return a < b; },
                  nb::is_operator())
              .def(
                  "__eq__", [](const site_t<T>& a, const site_t<T>& b) { return a == b; },
                  nb::is_operator())
              .def("__hash__", [](const site_t<T>& s) { return typename site_t<T>::hasher{}(s); });
    site.attr("__match_args__") = nb::make_tuple("index", "specie", "frac_coords");

    nb::class_<core::structure<T>>(m, structure_name)
        .def(nb::init<const lattice_t<T>&, const coords_t<T>&, const configuration_t&,
                      const std::array<bool, 3>&>(),
             "lattice"_a, "coords"_a, "species"_a, "pbc"_a)
        .def(nb::init<const lattice_t<T>&, const coords_t<T>&, const configuration_t&>(),
             "lattice"_a, "coords"_a, "species"_a)
        .def_ro("lattice", &core::structure<T>::lattice)
        .def_ro("frac_coords", &core::structure<T>::frac_coords)
        .def_ro("species", &core::structure<T>::species)
        .def_ro("pbc", &core::structure<T>::pbc)
        .def_ro("num_species", &core::structure<T>::num_species)
        .def("distance_matrix", &core::structure<T>::distance_matrix)
        .def("shell_matrix", &core::structure<T>::shell_matrix, "shell_radii"_a,
             "atol"_a = std::numeric_limits<T>::epsilon(), "rtol"_a = static_cast<T>(1.0e-9))
        .def("supercell", &core::structure<T>::supercell, "a"_a, "b"_a, "c"_a)
        .def("without_vacancies", &core::structure<T>::without_vacancies)
        .def_prop_ro("sites", &site_list<T>)
        .def_prop_ro("atoms", &structure_atoms<T>)
        .def_prop_ro("symbols",
                     [](const core::structure<T>& s) {
                       std::vector<std::string> out;
                       out.reserve(s.species.size());
                       for (const auto z : s.species)
                         out.push_back(core::atom::from_z(z).value().symbol);
                       return out;
                     })
        .def(
            "dump",
            [](const core::structure<T>& s, wire_format fmt) {
              return dump_bytes(s.template to_dto<core::array_mode::nested>(), fmt);
            },
            "format"_a = wire_format::json)
        .def_static(
            "from_string",
            [](nb::handle data, wire_format fmt) {
              auto dto
                  = read_dto<core::structure_dto<T, core::array_mode::nested>>(payload(data), fmt);
              if (!dto) throw std::runtime_error(dto.error().msg);
              auto s = core::structure<T>::template from_dto<core::array_mode::nested>(dto.value());
              if (!s) throw std::runtime_error(s.error().msg);
              return s.value();
            },
            "data"_a, "format"_a = wire_format::json)
        .def("to_format", &structure_to_format<T>, "format"_a)
        .def_static("from_format", &structure_from_format<T>, "data"_a, "format"_a)
        .def("__len__", [](const core::structure<T>& s) { return s.size(); })
        .def("__mul__",
             [](const core::structure<T>& s, const std::array<std::size_t, 3>& scale) {
               return s.supercell(scale[0], scale[1], scale[2]);
             })
        .def(
            "__eq__",
            [](const core::structure<T>& a, const core::structure<T>& b) {
              return site_list(a) == site_list(b);
            },
            nb::is_operator())
        .def("__iter__", [](nb::handle self) {
          // Delegate to the materialized `sites` list so the iterator owns its data.
          return self.attr("sites").attr("__iter__")();
        });
  }

  template <class T, sqsgen::sublattice_mode Mode>
  void bind_configuration_types(nb::module_& m, const char* input_name, const char* config_name) {
    using cfg_in = configuration::configuration_input<T, Mode>;
    using cfg = configuration::configuration<T, Mode>;

    nb::class_<cfg_in>(m, input_name)
        .def_ro("sublattice_mode", &cfg_in::sublattice_mode)
        .def_ro("prec", &cfg_in::prec)
        .def_ro("atol", &cfg_in::atol)
        .def_ro("rtol", &cfg_in::rtol)
        .def_ro("pairs", &cfg_in::pairs)
        .def_ro("triplets", &cfg_in::triplets)
        .def_ro("bin_width", &cfg_in::bin_width)
        .def_ro("peak_isolation", &cfg_in::peak_isolation)
        .def_ro("chunk_size", &cfg_in::chunk_size)
        .def_ro("keep", &cfg_in::keep)
        .def_ro("thread_config", &cfg_in::thread_config)
        .def_ro("max_results_per_objective", &cfg_in::max_results_per_objective)
        .def_ro("seed", &cfg_in::seed)
        .def(
            "dump", [](const cfg_in& c, wire_format fmt) { return dump_bytes(c, fmt); },
            "format"_a = wire_format::json)
        .def_static(
            "from_string",
            [](nb::handle data, wire_format fmt) {
              auto r = read_dto<cfg_in>(payload(data), fmt);
              if (!r) throw std::runtime_error(r.error().msg);
              return std::move(r).value();
            },
            "data"_a, "format"_a = wire_format::json);

    nb::class_<cfg>(m, config_name)
        .def_ro("sublattice_mode", &cfg::sublattice_mode)
        .def_ro("prec", &cfg::prec)
        .def_ro("atol", &cfg::atol)
        .def_ro("rtol", &cfg::rtol)
        .def_ro("pairs", &cfg::pairs)
        .def_ro("triplets", &cfg::triplets)
        .def_ro("bin_width", &cfg::bin_width)
        .def_ro("peak_isolation", &cfg::peak_isolation)
        .def_ro("chunk_size", &cfg::chunk_size)
        .def_ro("keep", &cfg::keep)
        .def_ro("thread_config", &cfg::thread_config)
        .def_ro("max_results_per_objective", &cfg::max_results_per_objective)
        .def_ro("seed", &cfg::seed)
        .def("to_input", &cfg::to_input)
        .def(
            "dump", [](const cfg& c, wire_format fmt) { return dump_bytes(c.to_input(), fmt); },
            "format"_a = wire_format::json)
        .def_static(
            "from_string",
            [](nb::handle data, wire_format fmt) {
              auto input = read_dto<cfg_in>(payload(data), fmt);
              if (!input) throw std::runtime_error(input.error().msg);
              auto parsed = configuration::parse_configuration(
                  configuration::configuration_input_variant_t{std::move(input).value()});
              if (!parsed) throw std::runtime_error(parsed.error().msg);
              return std::get<cfg>(std::move(parsed).value());
            },
            "data"_a, "format"_a = wire_format::json);
  }

  template <class Range, class Fn> nb::list map_to_list(Range&& range, Fn&& fn) {
    nb::list out;
    for (auto&& element : std::forward<Range>(range)) out.append(fn(element));
    return out;
  }

  struct pair_sro_parameter {
    std::size_t shell;
    std::string i;
    std::string j;
    double value;
  };

  struct triplet_sro_parameter {
    std::size_t xi;
    std::size_t eta;
    std::size_t zeta;
    std::string i;
    std::string j;
    std::string k;
    double value;
  };

  template <class T> nb::list pair_sro_entries(const sqsgen::pair_sro_t<T>& m) {
    return map_to_list(m, [](const auto& entry) {
      const auto& [key, value] = entry;
      return pair_sro_parameter{static_cast<std::size_t>(key.shell),
                                atom_from_z(key.species[0]).symbol,
                                atom_from_z(key.species[1]).symbol, static_cast<double>(value)};
    });
  }

  template <class T> nb::list triplet_sro_entries(const sqsgen::triplet_sro_t<T>& m) {
    return map_to_list(m, [](const auto& entry) {
      const auto& [key, value] = entry;
      return triplet_sro_parameter{static_cast<std::size_t>(key.shells[0]),
                                   static_cast<std::size_t>(key.shells[1]),
                                   static_cast<std::size_t>(key.shells[2]),
                                   atom_from_z(key.species[0]).symbol,
                                   atom_from_z(key.species[1]).symbol,
                                   atom_from_z(key.species[2]).symbol,
                                   static_cast<double>(value)};
    });
  }

  void bind_sro_parameters(nb::module_& m) {
    auto pair = nb::class_<pair_sro_parameter>(m, "PairSroParameter")
                    .def_ro("shell", &pair_sro_parameter::shell)
                    .def_ro("i", &pair_sro_parameter::i)
                    .def_ro("j", &pair_sro_parameter::j)
                    .def_ro("value", &pair_sro_parameter::value)
                    .def("__repr__", [](const pair_sro_parameter& p) {
                      return std::format("PairSroParameter(shell={}, i='{}', j='{}', value={})",
                                         p.shell, p.i, p.j, p.value);
                    });
    pair.attr("__match_args__") = nb::make_tuple("shell", "i", "j", "value");

    auto triplet
        = nb::class_<triplet_sro_parameter>(m, "TripletSroParameter")
              .def_ro("xi", &triplet_sro_parameter::xi)
              .def_ro("eta", &triplet_sro_parameter::eta)
              .def_ro("zeta", &triplet_sro_parameter::zeta)
              .def_ro("i", &triplet_sro_parameter::i)
              .def_ro("j", &triplet_sro_parameter::j)
              .def_ro("k", &triplet_sro_parameter::k)
              .def_ro("value", &triplet_sro_parameter::value)
              .def("__repr__", [](const triplet_sro_parameter& p) {
                return std::format(
                    "TripletSroParameter(xi={}, eta={}, zeta={}, i='{}', j='{}', k='{}', value={})",
                    p.xi, p.eta, p.zeta, p.i, p.j, p.k, p.value);
              });
    triplet.attr("__match_args__") = nb::make_tuple("xi", "eta", "zeta", "i", "j", "k", "value");
  }

  // A result plus its set: a result stores only species + SRO, so structure() needs the set's
  // configuration. The set owns the result; nb::keep_alive ties this view to it.
  template <class T, sublattice_mode Mode> struct result_ref {
    const optimization::sqs_result_set<T, Mode>* set;
    std::size_t index;
    const optimization::sqs_result<T, Mode>& get() const { return set->at(index); }
  };

  template <class T, sublattice_mode Mode>
  void bind_result_set_types(nb::module_& m, const char* result_name, const char* set_name) {
    using set_t = optimization::sqs_result_set<T, Mode>;
    using ref_t = result_ref<T, Mode>;

    // Interact mode yields one list; split mode yields one list per sublattice.
    constexpr const char* sro_sig = Mode == sublattice_mode::interact
                                        ? "def sro(self) -> list[PairSroParameter] | None"
                                        : "def sro(self) -> list[list[PairSroParameter]] | None";
    constexpr const char* sro_triplets_sig
        = Mode == sublattice_mode::interact
              ? "def sro_triplets(self) -> list[TripletSroParameter] | None"
              : "def sro_triplets(self) -> list[list[TripletSroParameter]] | None";

    nb::class_<ref_t>(m, result_name)
        .def_prop_ro("objective",
                     [](const ref_t& r) {
                       const auto& key = r.set->objective_at(r.index);
                       return nb::make_tuple(key.primary, key.secondary);
                     })
        .def_prop_ro("species", [](const ref_t& r) { return r.get().configuration; })
        .def(
            "structure",
            [](const ref_t& r, std::optional<std::size_t> index) {
              const auto& res = r.get();
              if (!index) return r.set->structure(res);
              const std::size_t n = Mode == sublattice_mode::interact
                                        ? std::size_t{1}
                                        : r.set->configuration().composition.size();
              if (index.value() >= n) throw nb::index_error();
              return r.set->structure(res, index.value());
            },
            "index"_a = nb::none())
        .def(
            "sro",
            [](const ref_t& r) -> nb::object {
              const auto& res = r.get();
              if (!res.pairs) return nb::none();
              if constexpr (Mode == sublattice_mode::interact) {
                return pair_sro_entries<T>(res.pairs->sro);
              } else {
                return map_to_list(res.pairs->sro,
                                   [](const auto& sub) { return pair_sro_entries<T>(sub); });
              }
            },
            nb::sig(sro_sig))
        .def(
            "sro_triplets",
            [](const ref_t& r) -> nb::object {
              const auto& res = r.get();
              if (!res.triplets) return nb::none();
              if constexpr (Mode == sublattice_mode::interact) {
                return triplet_sro_entries<T>(res.triplets->sro);
              } else {
                return map_to_list(res.triplets->sro,
                                   [](const auto& sub) { return triplet_sro_entries<T>(sub); });
              }
            },
            nb::sig(sro_triplets_sig));

    nb::class_<set_t>(m, set_name)
        .def_prop_ro("configuration", &set_t::configuration, nb::rv_policy::reference_internal)
        .def_prop_ro("input", &set_t::input, nb::rv_policy::reference_internal)
        .def_prop_ro("canonical", &set_t::canonical, nb::rv_policy::reference_internal)
        .def_prop_ro("statistics", &set_t::stats, nb::rv_policy::reference_internal)
        .def("__len__", [](const set_t& s) { return s.size(); })
        .def(
            "__getitem__",
            [](const set_t& s, Py_ssize_t i) {
              const auto n = static_cast<Py_ssize_t>(s.size());
              if (i < 0) i += n;
              if (i < 0 || i >= n) throw nb::index_error();
              return ref_t{&s, static_cast<std::size_t>(i)};
            },
            nb::keep_alive<0, 1>())
        .def(
            "best",
            [](const set_t& s) {
              if (s.size() == 0) throw nb::index_error();
              return ref_t{&s, 0};
            },
            nb::keep_alive<0, 1>())
        .def(
            "dump",
            [](const set_t& s, wire_format fmt) {
              return dump_bytes(optimization::to_dto(s), fmt);
            },
            "format"_a = wire_format::json)
        .def_static(
            "from_string",
            [](nb::handle data, wire_format fmt) {
              auto dto = read_dto<optimization::sqs_result_set_dto<T, Mode>>(payload(data), fmt);
              if (!dto) throw std::runtime_error(dto.error().msg);
              auto set = optimization::from_dto(dto.value());
              if (!set) throw std::runtime_error(set.error().msg);
              return std::move(set).value();
            },
            "data"_a, "format"_a = wire_format::json);
  }

}  // namespace

NB_MODULE(_core, m) {
  m.doc() = "sqsgenerator core extension (nanobind, stable ABI >= 3.12)";

#if defined(SQSGEN_MAJOR_VERSION) && defined(SQSGEN_MINOR_VERSION) && defined(SQSGEN_BUILD_NUMBER) \
    && defined(SQSGEN_BUILD_BRANCH) && defined(SQSGEN_BUILD_COMMIT)
  m.attr("__version__")
      = nb::make_tuple(SQSGEN_MAJOR_VERSION, SQSGEN_MINOR_VERSION, SQSGEN_BUILD_NUMBER);
  m.attr("__build__")
      = nb::make_tuple(stringify(SQSGEN_BUILD_BRANCH), stringify(SQSGEN_BUILD_COMMIT));
#endif

  nb::enum_<sqsgen::sublattice_mode>(m, "SublatticeMode")
      .value("interact", sqsgen::sublattice_mode::interact)
      .value("split", sqsgen::sublattice_mode::split);

  nb::enum_<sqsgen::prec>(m, "Prec")
      .value("single", sqsgen::prec::Single)
      .value("double", sqsgen::prec::Double);

  nb::enum_<sqsgen::io::wire_format>(m, "WireFormat")
      .value("json", sqsgen::io::wire_format::json)
      .value("yaml", sqsgen::io::wire_format::yaml)
      .value("cbor", sqsgen::io::wire_format::cbor)
      .value("msgpack", sqsgen::io::wire_format::msgpack)
      .value("beve", sqsgen::io::wire_format::beve);

  nb::enum_<sqsgen::io::structure_format>(m, "StructureFormat")
      .value("sqsgen", sqsgen::io::structure_format::sqsgen)
      .value("pymatgen", sqsgen::io::structure_format::pymatgen)
      .value("ase", sqsgen::io::structure_format::ase)
      .value("cif", sqsgen::io::structure_format::cif)
      .value("poscar", sqsgen::io::structure_format::poscar)
      .value("pdb", sqsgen::io::structure_format::pdb);

  nb::enum_<log::level>(m, "LogLevel")
      .value("trace", log::level::trace)
      .value("debug", log::level::debug)
      .value("info", log::level::info)
      .value("warn", log::level::warn)
      .value("error", log::level::error)
      .value("off", log::level::off);

  bind_atom(m);

  bind_structure_types<float>(m, "SiteFloat", "StructureFloat");
  bind_structure_types<double>(m, "SiteDouble", "StructureDouble");

  bind_configuration_types<float, sqsgen::sublattice_mode::interact>(
      m, "ConfigurationInputFloatInteract", "ConfigurationFloatInteract");
  bind_configuration_types<float, sqsgen::sublattice_mode::split>(m, "ConfigurationInputFloatSplit",
                                                                  "ConfigurationFloatSplit");
  bind_configuration_types<double, sqsgen::sublattice_mode::interact>(
      m, "ConfigurationInputDoubleInteract", "ConfigurationDoubleInteract");
  bind_configuration_types<double, sqsgen::sublattice_mode::split>(
      m, "ConfigurationInputDoubleSplit", "ConfigurationDoubleSplit");

  nb::class_<optimization::statistics>(m, "Statistics")
      .def_ro("iterations", &optimization::statistics::iterations)
      .def_ro("hits", &optimization::statistics::hits)
      .def_ro("seconds", &optimization::statistics::seconds);

  nb::class_<optimization::progress>(m, "Progress")
      .def_ro("done", &optimization::progress::done)
      .def_ro("total", &optimization::progress::total)
      .def_ro("elapsed_seconds", &optimization::progress::elapsed_seconds)
      .def_ro("rate", &optimization::progress::rate)
      .def_ro("remaining_seconds", &optimization::progress::remaining_seconds)
      .def_ro("best", &optimization::progress::best)
      .def_ro("since_best", &optimization::progress::since_best);

  bind_sro_parameters(m);

  bind_result_set_types<float, sqsgen::sublattice_mode::interact>(m, "SqsResultFloatInteract",
                                                                  "SqsResultSetFloatInteract");
  bind_result_set_types<float, sqsgen::sublattice_mode::split>(m, "SqsResultFloatSplit",
                                                               "SqsResultSetFloatSplit");
  bind_result_set_types<double, sqsgen::sublattice_mode::interact>(m, "SqsResultDoubleInteract",
                                                                   "SqsResultSetDoubleInteract");
  bind_result_set_types<double, sqsgen::sublattice_mode::split>(m, "SqsResultDoubleSplit",
                                                                "SqsResultSetDoubleSplit");

  using config_variant
      = std::variant<configuration::configuration<float, sqsgen::sublattice_mode::interact>,
                     configuration::configuration<float, sqsgen::sublattice_mode::split>,
                     configuration::configuration<double, sqsgen::sublattice_mode::interact>,
                     configuration::configuration<double, sqsgen::sublattice_mode::split>>;

  // optimize() is collective-free here (no MPI in the Python module); the GIL is released while
  // the kernel runs and re-acquired by the progress callback, which fires on the scheduler thread.
  m.def(
      "optimize",
      [](config_variant conf, log::level level,
         std::optional<std::function<void(const optimization::progress&, std::function<void()>)>>
             callback) -> nb::object {
        log::set_level(level);
        std::stop_source stop;
        optimization::progress_callback on_progress;
        if (callback)
          // The stop_source is copyable and shares its stop-state with the token handed to the run
          // context, so request_stop() from the callback cancels the running optimization.
          on_progress = [cb = std::move(callback), stop](const optimization::progress& p) {
            nb::gil_scoped_acquire gil;
            (*cb)(p, [stop]() mutable { stop.request_stop(); });
          };
        return std::visit(
            [&](const auto& c) -> nb::object {
              const auto context = optimization::make_local_run_context(
                  c.thread_config, stop.get_token(), on_progress);
              auto set = [&] {
                nb::gil_scoped_release nogil;
                return optimization::run(c, context);
              }();
              return nb::cast(std::move(set));
            },
            conf);
      },
      "configuration"_a, "log_level"_a = log::level::warn, "callback"_a = nb::none());

  m.def(
      "configuration_input_schema",
      [](sqsgen::prec p, sqsgen::sublattice_mode mode) -> std::string {
        using sqsgen::sublattice_mode;
        const auto emit = [](auto&& schema) -> std::string {
          if (!schema) throw std::runtime_error(schema.error().msg);
          return std::move(schema).value();
        };
        if (p == sqsgen::prec::Single && mode == sublattice_mode::interact)
          return emit(io::configuration_input_schema<float, sublattice_mode::interact>());
        if (p == sqsgen::prec::Single && mode == sublattice_mode::split)
          return emit(io::configuration_input_schema<float, sublattice_mode::split>());
        if (p == sqsgen::prec::Double && mode == sublattice_mode::split)
          return emit(io::configuration_input_schema<double, sublattice_mode::split>());
        return emit(io::configuration_input_schema<double, sublattice_mode::interact>());
      },
      "prec"_a = sqsgen::prec::Double, "sublattice_mode"_a = sqsgen::sublattice_mode::interact);
}
