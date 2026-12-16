#pragma once

#include "utils/timings.hpp"
#include <memory>

class CudaDevice {
public:
  struct Sums {
    double first, second;
  };

  static void select(int local_rank, char *bus_id, int length);
  CudaDevice(int nx, int ny, double h1, double h2, const double *q,
             const double *b, Timings &times);
  ~CudaDevice();

  double initialize();
  double *pack();
  double *receiveBuffer();
  void uploadHalo();
  Sums applyAndDot();
  double update(double alpha);
  void direction(double beta);
  void download(double *solution);
  std::size_t allocatedBytes() const;
  std::size_t totalBytes() const;

private:
  struct Storage;
  std::unique_ptr<Storage> data;
};
