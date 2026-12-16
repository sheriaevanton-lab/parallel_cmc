#pragma once
#include "mpi.hpp"
#include "openmp.hpp"
#include "sequential.hpp"
#include <memory>
#include <mpi.h>
#include <stdexcept>

inline std::unique_ptr<Backend> makeBackend(BackendKind kind,
                                            const ProblemData &problem,
                                            const LocalGeometry *lg,
                                            MPI_Comm comm, Timings &times) {
  switch (kind) {
  case BackendKind::Sequential:
    return std::make_unique<SequentialBackend>(problem);
  case BackendKind::OpenMP:
    return std::make_unique<OpenMPBackend>(problem);
  case BackendKind::MPI:
    return std::make_unique<MPIBackend>(problem, *lg, comm, times);
  case BackendKind::Hybrid:
    return std::make_unique<HybridBackend>(problem, *lg, comm, times);
  case BackendKind::CUDA:
    throw std::runtime_error("CUDA requires make cuda and ./prog_cuda");
  }
  throw std::runtime_error("unknown backend type");
}
