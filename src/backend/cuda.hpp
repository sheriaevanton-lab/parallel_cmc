#pragma once

#include "cuda_device.hpp"
#include "problem_data/problem_data.hpp"
#include "solver/solver.hpp"
#include <mpi.h>

class CudaBackend {
public:
  static void selectDevice(MPI_Comm comm, int rank);
  CudaBackend(const ProblemData &problem, const LocalGeometry &geometry,
              MPI_Comm comm, Timings &times);
  ConjugateGradient::Result solve(double delta, std::size_t max_iter);
  void download(std::vector<double> &w) { device.download(w.data()); }
  std::size_t allocatedBytes() const { return device.allocatedBytes(); }
  std::size_t totalBytes() const { return device.totalBytes(); }

private:
  LocalGeometry geometry;
  MPI_Comm comm;
  Timings &times;
  double weight;
  CudaDevice device;
  bool distributed;

  void exchange();
  void globalSum(double *values, int count);
};
