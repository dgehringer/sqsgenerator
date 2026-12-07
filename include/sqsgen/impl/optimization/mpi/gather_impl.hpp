//
// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Dominik Gehringer
//
// This file is part of sqsgenerator, distributed under the MIT License.
// See the LICENSE file in the project root for full license information.
//

#ifndef SQSGEN_IMPL_OPTIMIZATION_MPI_GATHER_IMPL_HPP
#define SQSGEN_IMPL_OPTIMIZATION_MPI_GATHER_IMPL_HPP

#include <mpi.h>

#include <algorithm>
#include <cassert>
#include <glaze/beve.hpp>
#include <string>
#include <utility>

#include "sqsgen/optimization/mpi/gather.h"
#include "sqsgen/optimization/optimization.h"

namespace sqsgen::optimization::mpi {

  template <class T, sublattice_mode Mode>
  void gather_results(sqs_result_collection<T, Mode>& results, statistics& stats, MPI_Comm comm) {
    int rank = 0;
    int size = 1;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);
    if (size <= 1) return;

    if (rank != 0) {
      // worker: ship its results and stats to the head, then keep its own untouched
      const auto dto = to_dto(optimization_output<T, Mode>{results.snapshot(), stats});
      std::string buffer;
      [[maybe_unused]] const auto ec = glz::write_beve(dto, buffer);
      assert(!ec);
      MPI_Send(buffer.data(), static_cast<int>(buffer.size()), MPI_BYTE, 0, tag_gather, comm);
      return;
    }

    // head: receive one message from each worker and merge it in
    for (int worker = 1; worker < size; ++worker) {
      MPI_Status status;
      MPI_Probe(MPI_ANY_SOURCE, tag_gather, comm, &status);
      int count = 0;
      MPI_Get_count(&status, MPI_BYTE, &count);

      std::string buffer(static_cast<std::size_t>(count), '\0');
      MPI_Recv(buffer.data(), count, MPI_BYTE, status.MPI_SOURCE, tag_gather, comm,
               MPI_STATUS_IGNORE);

      optimization_output_dto<T, Mode> dto{};
      [[maybe_unused]] const auto ec = glz::read_beve(dto, buffer);
      assert(!ec);
      optimization_output<T, Mode> other = from_dto(dto);

      // statistics: iterations and hits accumulate; seconds is the slowest rank's wall time
      stats.iterations += other.stats.iterations;
      stats.hits += other.stats.hits;
      stats.seconds = std::max(stats.seconds, other.stats.seconds);

      // results: insert() re-buckets by objective and de-duplicates by configuration
      for (auto& [objective, group] : other.results)
        for (auto& result : group) results.insert(objective, std::move(result));
    }
  }

}  // namespace sqsgen::optimization::mpi

#endif  // SQSGEN_IMPL_OPTIMIZATION_MPI_GATHER_IMPL_HPP
