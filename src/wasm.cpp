//
// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Dominik Gehringer
//
// This file is part of sqsgenerator, distributed under the MIT License.
// See the LICENSE file in the project root for full license information.
//

#include <emscripten/bind.h>
#include <emscripten/emscripten.h>
#include <emscripten/proxying.h>
#include <emscripten/threading.h>
#include <emscripten/val.h>

#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>
#include <stdexcept>
#include <stop_token>
#include <string>
#include <string_view>
#include <thread>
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

using namespace emscripten;

namespace sqsgen::wasm {
  struct set_meta_inner {
    std::optional<prec> prec;
    std::optional<sublattice_mode> sublattice_mode;
  };
  struct set_meta {
    set_meta_inner configuration;
  };
}  // namespace sqsgen::wasm

namespace {

  namespace core = sqsgen::core;
  namespace io = sqsgen::io;
  namespace configuration = sqsgen::configuration;
  namespace optimization = sqsgen::optimization;
  namespace log = sqsgen::log;

  using sqsgen::configuration_t;
  using sqsgen::prec;
  using sqsgen::sublattice_mode;
  using sqsgen::io::wire_format;
  using sqsgen::wasm::set_meta;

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

  std::string symbol_of(sqsgen::specie_t z) {
    auto a = core::atom::from_z(z);
    if (!a) return "X";
    return a.value().symbol;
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

  val error_object(sqsgen::error_code code, const std::string& key, const std::string& message) {
    val e = val::object();
    e.set("code", static_cast<int>(code));
    e.set("key", key);
    e.set("message", message);
    return e;
  }

  val progress_object(const optimization::progress& p) {
    val o = val::object();
    o.set("done", static_cast<double>(p.done));
    o.set("total", static_cast<double>(p.total));
    o.set("elapsedSeconds", p.elapsed_seconds);
    o.set("rate", p.rate);
    o.set("remainingSeconds", p.remaining_seconds ? val(*p.remaining_seconds) : val::null());
    o.set("best", p.best ? val(*p.best) : val::null());
    o.set("sinceBest", static_cast<double>(p.since_best));
    return o;
  }

  template <class T> val pair_entries(const sqsgen::pair_sro_t<T>& m) {
    val arr = val::array();
    for (const auto& [key, value] : m)
      arr.call<void>("push", val(pair_sro_parameter{
                                 static_cast<std::size_t>(key.shell), symbol_of(key.species[0]),
                                 symbol_of(key.species[1]), static_cast<double>(value)}));
    return arr;
  }

  template <class T> val triplet_entries(const sqsgen::triplet_sro_t<T>& m) {
    val arr = val::array();
    for (const auto& [key, value] : m)
      arr.call<void>(
          "push",
          val(triplet_sro_parameter{
              static_cast<std::size_t>(key.shells[0]), static_cast<std::size_t>(key.shells[1]),
              static_cast<std::size_t>(key.shells[2]), symbol_of(key.species[0]),
              symbol_of(key.species[1]), symbol_of(key.species[2]), static_cast<double>(value)}));
    return arr;
  }

  template <class> struct set_traits;
  template <class T, sublattice_mode Mode>
  struct set_traits<optimization::sqs_result_set<T, Mode>> {
    using value_type = T;
    static constexpr sublattice_mode mode = Mode;
  };

  using set_variant = std::variant<optimization::sqs_result_set<float, sublattice_mode::interact>,
                                   optimization::sqs_result_set<float, sublattice_mode::split>,
                                   optimization::sqs_result_set<double, sublattice_mode::interact>,
                                   optimization::sqs_result_set<double, sublattice_mode::split>>;

  class sqs_result_set_handle {
    set_variant set_;
    std::vector<std::uint8_t> msgpack_;

    template <class Fn> auto visit(Fn&& fn) const { return std::visit(std::forward<Fn>(fn), set_); }

    template <class Set> static const auto& solution(const Set& s, int o, int i) {
      const auto& groups = s.results();
      if (o < 0 || static_cast<std::size_t>(o) >= groups.size())
        throw std::out_of_range("objective");
      const auto& sols = groups[static_cast<std::size_t>(o)].second;
      if (i < 0 || static_cast<std::size_t>(i) >= sols.size()) throw std::out_of_range("solution");
      return sols[static_cast<std::size_t>(i)];
    }

  public:
    explicit sqs_result_set_handle(set_variant set) : set_(std::move(set)) {
      msgpack_ = visit([](const auto& s) {
        auto bytes = write_dto(optimization::to_dto(s), wire_format::msgpack);
        if (!bytes) throw std::runtime_error(bytes.error().msg);
        return std::vector<std::uint8_t>(bytes->begin(), bytes->end());
      });
    }

    int num_objectives() const {
      return visit([](const auto& s) { return static_cast<int>(s.results().size()); });
    }

    int num_solutions(int o) const {
      return visit([o](const auto& s) -> int {
        const auto& groups = s.results();
        if (o < 0 || static_cast<std::size_t>(o) >= groups.size())
          throw std::out_of_range("objective");
        return static_cast<int>(groups[static_cast<std::size_t>(o)].second.size());
      });
    }

    val objective(int o) const {
      return visit([o](const auto& s) -> val {
        const auto& groups = s.results();
        if (o < 0 || static_cast<std::size_t>(o) >= groups.size())
          throw std::out_of_range("objective");
        const auto& key = groups[static_cast<std::size_t>(o)].first;
        val out = val::object();
        out.set("primary", static_cast<double>(key.primary));
        out.set("secondary", static_cast<double>(key.secondary));
        return out;
      });
    }

    std::string format(int o, int i, int sub, io::structure_format fmt) const {
      return visit([&](const auto& s) -> std::string {
        const auto& res = solution(s, o, i);
        const auto structure
            = sub < 0 ? s.structure(res) : s.structure(res, static_cast<std::size_t>(sub));
        return structure_to_format(structure, fmt);
      });
    }

    std::string cif(int o, int i, int sub) const {
      return format(o, i, sub, io::structure_format::cif);
    }
    std::string poscar(int o, int i, int sub) const {
      return format(o, i, sub, io::structure_format::poscar);
    }
    std::string pdb(int o, int i, int sub) const {
      return format(o, i, sub, io::structure_format::pdb);
    }
    std::string sqsgen(int o, int i, int sub) const {
      return format(o, i, sub, io::structure_format::sqsgen);
    }
    std::string ase(int o, int i, int sub) const {
      return format(o, i, sub, io::structure_format::ase);
    }
    std::string pymatgen(int o, int i, int sub) const {
      return format(o, i, sub, io::structure_format::pymatgen);
    }

    val species(int o, int i, int sub) const {
      return visit([&](const auto& s) -> val {
        const auto& res = solution(s, o, i);
        const auto structure
            = sub < 0 ? s.structure(res) : s.structure(res, static_cast<std::size_t>(sub));
        val arr = val::array();
        for (const auto z : structure.species) arr.call<void>("push", symbol_of(z));
        return arr;
      });
    }

    val sro(int o, int i) const {
      return visit([&](const auto& s) -> val {
        using M = set_traits<std::decay_t<decltype(s)>>;
        using T = typename M::value_type;
        const auto& res = solution(s, o, i);
        if (!res.pairs) return val::null();
        if constexpr (M::mode == sublattice_mode::interact) {
          return pair_entries<T>(res.pairs->sro);
        } else {
          val arr = val::array();
          for (const auto& sub : res.pairs->sro) arr.call<void>("push", pair_entries<T>(sub));
          return arr;
        }
      });
    }

    val sro_triplets(int o, int i) const {
      return visit([&](const auto& s) -> val {
        using M = set_traits<std::decay_t<decltype(s)>>;
        using T = typename M::value_type;
        const auto& res = solution(s, o, i);
        if (!res.triplets) return val::null();
        if constexpr (M::mode == sublattice_mode::interact) {
          return triplet_entries<T>(res.triplets->sro);
        } else {
          val arr = val::array();
          for (const auto& sub : res.triplets->sro) arr.call<void>("push", triplet_entries<T>(sub));
          return arr;
        }
      });
    }

    optimization::statistics statistics() const {
      return visit([](const auto& s) { return s.stats(); });
    }

    val msgpack() const { return val(typed_memory_view(msgpack_.size(), msgpack_.data())); }

    static sqs_result_set_handle from_string(const std::string& data, wire_format fmt);
  };

  template <class T, sublattice_mode Mode>
  sqs_result_set_handle load_set(const std::string& data, wire_format fmt) {
    auto dto = read_dto<optimization::sqs_result_set_dto<T, Mode>>(data, fmt);
    if (!dto) throw std::runtime_error(dto.error().msg);
    auto set = optimization::from_dto(dto.value());
    if (!set) throw std::runtime_error(set.error().msg);
    return sqs_result_set_handle{set_variant{std::move(set).value()}};
  }

  sqs_result_set_handle sqs_result_set_handle::from_string(const std::string& data,
                                                           wire_format fmt) {
    auto meta = io::read_any<set_meta, glz::opts{.error_on_unknown_keys = false,
                                                 .error_on_missing_keys = false}>(data, fmt);
    if (!meta) throw std::runtime_error(meta.error().msg);
    const auto p = meta->configuration.prec.value_or(prec::Double);
    const auto m = meta->configuration.sublattice_mode.value_or(sublattice_mode::interact);
    if (p == prec::Single && m == sublattice_mode::interact)
      return load_set<float, sublattice_mode::interact>(data, fmt);
    if (p == prec::Single && m == sublattice_mode::split)
      return load_set<float, sublattice_mode::split>(data, fmt);
    if (p == prec::Double && m == sublattice_mode::split)
      return load_set<double, sublattice_mode::split>(data, fmt);
    return load_set<double, sublattice_mode::interact>(data, fmt);
  }

  val parse_config(const std::string& json) {
    val out = val::object();
    auto input = configuration::read_input(json, wire_format::json);
    if (!input) {
      out.set("ok", false);
      out.set("error", error_object(input.error().code, "", input.error().msg));
      return out;
    }
    auto parsed = configuration::parse_configuration(input.value());
    if (!parsed) {
      out.set("ok", false);
      out.set("error", error_object(parsed.error().code, parsed.error().key, parsed.error().msg));
      return out;
    }
    out.set("ok", true);
    return out;
  }

  std::string configuration_input_schema(prec p, sublattice_mode mode) {
    const auto emit = [](auto&& schema) -> std::string {
      if (!schema) throw std::runtime_error(schema.error().msg);
      return std::move(schema).value();
    };
    if (p == prec::Single && mode == sublattice_mode::interact)
      return emit(io::configuration_input_schema<float, sublattice_mode::interact>());
    if (p == prec::Single && mode == sublattice_mode::split)
      return emit(io::configuration_input_schema<float, sublattice_mode::split>());
    if (p == prec::Double && mode == sublattice_mode::split)
      return emit(io::configuration_input_schema<double, sublattice_mode::split>());
    return emit(io::configuration_input_schema<double, sublattice_mode::interact>());
  }

  val optimize(const std::string& json, log::level level, val callback) {
    val::promise_type promise;
    const pthread_t main_tid = emscripten_main_runtime_thread_id();
    auto cb = std::make_shared<val>(callback);

    std::thread([promise, main_tid, cb, json, level]() mutable {
      auto queue = std::make_shared<ProxyingQueue>();
      log::set_level(level);

      const auto reject = [&](const std::string& message) {
        queue->proxyAsync(main_tid,
                          [promise, message]() mutable { promise.reject_with(val(message)); });
      };

      auto input = configuration::read_input(json, wire_format::json);
      if (!input) return reject(input.error().msg);
      auto parsed = configuration::parse_configuration(input.value());
      if (!parsed) return reject(parsed.error().msg);

      std::stop_source stop;
      optimization::progress_callback on_progress;
      if (!cb->isUndefined() && !cb->isNull())
        on_progress = [cb, stop, main_tid, queue](const optimization::progress& p) {
          queue->proxyAsync(main_tid, [cb, snapshot = p, stop]() mutable {
            val ret = (*cb)(progress_object(snapshot));
            if (!ret.isUndefined() && !ret.isNull() && ret.as<bool>()) stop.request_stop();
          });
        };

      try {
        std::visit(
            [&](auto&& c) {
              const auto context = optimization::make_local_run_context(
                  c.thread_config, stop.get_token(), on_progress);
              auto set = optimization::run(c, context);
              queue->proxyAsync(main_tid, [promise, sv = set_variant{std::move(set)}]() mutable {
                promise.return_value(sqs_result_set_handle{std::move(sv)});
              });
            },
            std::move(parsed).value());
      } catch (const std::exception& e) {
        reject(e.what());
      }
    }).detach();

    return promise.get_return_object();
  }

}  // namespace

EMSCRIPTEN_BINDINGS(sqsgen) {
  enum_<sublattice_mode>("SublatticeMode")
      .value("interact", sublattice_mode::interact)
      .value("split", sublattice_mode::split);

  enum_<prec>("Prec").value("single", prec::Single).value("double", prec::Double);

  enum_<wire_format>("WireFormat")
      .value("json", wire_format::json)
      .value("yaml", wire_format::yaml)
      .value("cbor", wire_format::cbor)
      .value("msgpack", wire_format::msgpack)
      .value("beve", wire_format::beve);

  enum_<io::structure_format>("StructureFormat")
      .value("sqsgen", io::structure_format::sqsgen)
      .value("pymatgen", io::structure_format::pymatgen)
      .value("ase", io::structure_format::ase)
      .value("cif", io::structure_format::cif)
      .value("poscar", io::structure_format::poscar)
      .value("pdb", io::structure_format::pdb);

  enum_<log::level>("LogLevel")
      .value("trace", log::level::trace)
      .value("debug", log::level::debug)
      .value("info", log::level::info)
      .value("warn", log::level::warn)
      .value("error", log::level::error)
      .value("off", log::level::off);

  value_object<pair_sro_parameter>("PairSroParameter")
      .field("shell", &pair_sro_parameter::shell)
      .field("i", &pair_sro_parameter::i)
      .field("j", &pair_sro_parameter::j)
      .field("value", &pair_sro_parameter::value);

  value_object<triplet_sro_parameter>("TripletSroParameter")
      .field("xi", &triplet_sro_parameter::xi)
      .field("eta", &triplet_sro_parameter::eta)
      .field("zeta", &triplet_sro_parameter::zeta)
      .field("i", &triplet_sro_parameter::i)
      .field("j", &triplet_sro_parameter::j)
      .field("k", &triplet_sro_parameter::k)
      .field("value", &triplet_sro_parameter::value);

  value_object<optimization::statistics>("Statistics")
      .field("iterations", &optimization::statistics::iterations)
      .field("hits", &optimization::statistics::hits)
      .field("seconds", &optimization::statistics::seconds);

  class_<sqs_result_set_handle>("SqsResultSet")
      .function("numObjectives", &sqs_result_set_handle::num_objectives)
      .function("numSolutions", &sqs_result_set_handle::num_solutions)
      .function("objective", &sqs_result_set_handle::objective)
      .function("species", &sqs_result_set_handle::species)
      .function("sro", &sqs_result_set_handle::sro)
      .function("sroTriplets", &sqs_result_set_handle::sro_triplets)
      .function("cif", &sqs_result_set_handle::cif)
      .function("poscar", &sqs_result_set_handle::poscar)
      .function("pdb", &sqs_result_set_handle::pdb)
      .function("sqsgen", &sqs_result_set_handle::sqsgen)
      .function("ase", &sqs_result_set_handle::ase)
      .function("pymatgen", &sqs_result_set_handle::pymatgen)
      .function("statistics", &sqs_result_set_handle::statistics)
      .function("msgpack", &sqs_result_set_handle::msgpack)
      .class_function("fromString", &sqs_result_set_handle::from_string);

  function("parseConfig", &parse_config);
  function("configurationInputSchema", &configuration_input_schema);
  function("optimize", &optimize);
}

int main() {
  emscripten_exit_with_live_runtime();
  return EXIT_SUCCESS;
}
