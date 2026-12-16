#pragma once

#include <array>
#include <chrono>
#include <cstddef>
#include <ostream>

struct Timings {
  enum Phase {
    Init,
    Solve,
    Gather,
    Output,
    Cleanup,
    Residual,
    Operator,
    Precondition,
    Dot,
    UpdateW,
    UpdateR,
    Direction,
    Pack,
    Halo,
    Allreduce,
    Barrier,
    Upload,
    Download,
    GpuInit,
    GpuOperatorDots,
    GpuUpdatePreconditionDot,
    GpuReduce,
    GpuDirection,
    Count
  };
  using Clock = std::chrono::steady_clock;
  static double since(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
  }

  bool enabled = false;
  std::array<double, Count> seconds{};

  template <class F> void measure(Phase phase, F operation) {
    if (!enabled) {
      operation();
      return;
    }
    const auto parent = active;
    active = phase;
    const auto start = Clock::now();
    operation();
    const double elapsed = since(start);
    seconds[phase] += elapsed;
    if (parent != Count)
      seconds[parent] -= elapsed;
    active = parent;
  }

  void print(std::ostream &out) const {
    static const char *names[] = {"init",
                                  "solve",
                                  "gather",
                                  "output",
                                  "cleanup",
                                  "residual",
                                  "operator",
                                  "precondition",
                                  "dot",
                                  "update_w",
                                  "update_r",
                                  "direction",
                                  "pack",
                                  "mpi_halo",
                                  "mpi_allreduce",
                                  "mpi_barrier",
                                  "h2d",
                                  "d2h",
                                  "gpu_init",
                                  "gpu_operator_dots",
                                  "gpu_update_precondition_dot",
                                  "gpu_reduce",
                                  "gpu_direction"};
    static_assert(sizeof(names) / sizeof(*names) == Count,
                  "missing timer label");
    for (int i = 0; i < Count; ++i)
      out << "time_" << names[i] << ": " << seconds[i] << '\n';
  }

private:
  Phase active = Count;
};
