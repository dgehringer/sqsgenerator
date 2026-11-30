//
// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Dominik Gehringer
//
// This file is part of sqsgenerator, distributed under the MIT License.
// See the LICENSE file in the project root for full license information.
//

#ifndef SQSGEN_OPTIMIZATION_MPI_GATHER_H
#define SQSGEN_OPTIMIZATION_MPI_GATHER_H

#include <mpi.h>

#include "sqsgen/optimization/kernel_data.h"
#include "sqsgen/optimization/result_collection.h"
#include "sqsgen/types.h"

// The final reconciliation step of a distributed run: once every rank has finished, the head folds
// the workers' results and statistics into its own. Kept apart from the work protocol in
// mpi_source.h, which then stays free of result concerns.

namespace sqsgen::optimization::mpi {

  inline constexpr int tag_gather = 2;  // result gather; distinct from tag_work in mpi_source.h

  /**
   * @brief Fold every worker's results and statistics into the head's.
   *
   * Each worker serializes its results and stats (BEVE, via optimization_output_dto) and sends
   * them to the head; the head deserializes and inserts every result into @p results and sums the
   * statistics onto @p stats. Workers leave their own @p results and @p stats unchanged.
   * Collective over @p comm; a single rank is a no-op.
   */
  template <class T, sublattice_mode Mode>
  void gather_results(sqs_result_collection<T, Mode>& results, statistics& stats, MPI_Comm comm);

}  // namespace sqsgen::optimization::mpi

#include "sqsgen/impl/optimization/mpi/gather_impl.hpp"

#endif  // SQSGEN_OPTIMIZATION_MPI_GATHER_H
