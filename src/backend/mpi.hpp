#pragma once

#include "backend.hpp"
#include "problem_data/decomposition.hpp"
#include "problem_data/problem_data.hpp"
#include "utils/timings.hpp"
#include <mpi.h>

template <bool UseOpenMP> class DistributedBackend : public Backend {
  const ProblemData &problem;
  LocalGeometry geometry;
  MPI_Comm comm;
  Timings &times;

  mutable std::vector<double> left_halo, right_halo, bottom_halo, top_halo;
  mutable std::vector<double> column;

public:
  DistributedBackend(const ProblemData &p, const LocalGeometry &lg,
                     MPI_Comm comm, Timings &times);

  double dot(const std::vector<double> &u,
             const std::vector<double> &v) const override;

  void axpy(double a, const std::vector<double> &x,
            std::vector<double> &y) const override;

  void applyOperator(const std::vector<double> &w,
                     std::vector<double> &Aw) const override;

  void applyPreconditioner(const std::vector<double> &r,
                           std::vector<double> &z) const override;
};

using MPIBackend = DistributedBackend<false>;
using HybridBackend = DistributedBackend<true>;

std::vector<double> gatherSolution(const std::vector<double> &local,
                                   const Decomposition &decomposition,
                                   const Grid2D &grid, MPI_Comm comm);
