#include "backend/sequential.hpp"
#include "solver/solver.hpp"
#include "utils/utils.hpp"
#ifndef SEQ_ONLY
#include "backend/backend_factory.hpp"
#endif
#ifdef WITH_CUDA
#include "backend/cuda.hpp"
#endif
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>

int main(int argc, char *argv[]) {
  const auto start = Timings::Clock::now();
  int rank = 0, num_procs = 1;
#ifndef SEQ_ONLY
  int thread_support;
  if (MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &thread_support) !=
      MPI_SUCCESS) {
    std::cerr << "error: MPI initialization failed\n";
    return 1;
  }
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &num_procs);
#endif

  try {
    const auto parsed = utils::parseArgs(argc, argv);
    if (!parsed) {
      if (rank == 0)
        utils::printUsage();
#ifndef SEQ_ONLY
      MPI_Finalize();
#endif
      return 0;
    }
    const auto &config = *parsed;
    Timings times;
    times.enabled = config.profile;
    ConjugateGradient::Result result{};
    Timings::Clock::time_point cleanup;
    std::size_t gpu_bytes = 0, gpu_total = 0;
    {
      const Grid2D grid(config);
      const Domain domain;
      const bool distributed = config.backend == BackendKind::MPI ||
                               config.backend == BackendKind::Hybrid ||
                               config.backend == BackendKind::CUDA;
#ifdef SEQ_ONLY
      if (config.backend != BackendKind::Sequential)
        throw std::runtime_error("prog_seq only supports -b seq");
#else
      if ((config.backend == BackendKind::OpenMP ||
           config.backend == BackendKind::Hybrid) &&
          thread_support < MPI_THREAD_FUNNELED)
        throw std::runtime_error(
            "MPI_THREAD_FUNNELED thread support is required");
#ifdef WITH_CUDA
      if (config.backend == BackendKind::CUDA)
        CudaBackend::selectDevice(MPI_COMM_WORLD, rank);
#else
      if (config.backend == BackendKind::CUDA)
        throw std::runtime_error("use make cuda and ./prog_cuda -b cuda");
#endif
#endif
      const auto decomposition =
          make_decomposition(grid.M, grid.N, distributed ? num_procs : 1);
      const auto local = make_local_geometry(
          decomposition, distributed ? rank : 0, grid.M, grid.N);
      const ProblemData problem(grid, domain, local);
      std::vector<double> w(problem.size(), 0.0);
      std::unique_ptr<Backend> backend;
#ifdef SEQ_ONLY
      backend = std::make_unique<SequentialBackend>(problem);
#else
#ifdef WITH_CUDA
      std::unique_ptr<CudaBackend> gpu;
      if (config.backend == BackendKind::CUDA) {
        gpu = std::make_unique<CudaBackend>(problem, local, MPI_COMM_WORLD,
                                            times);
        gpu_bytes = gpu->allocatedBytes();
        gpu_total = gpu->totalBytes();
      } else
#endif
        backend =
            makeBackend(config.backend, problem, &local, MPI_COMM_WORLD, times);
      times.measure(Timings::Barrier, [] { MPI_Barrier(MPI_COMM_WORLD); });
#endif
      times.seconds[Timings::Init] = Timings::since(start);
      const auto solve_start = Timings::Clock::now();
#ifdef WITH_CUDA
      if (gpu)
        result = gpu->solve(config.delta, config.max_iter);
      else
#endif
        result = ConjugateGradient(*backend).solve(problem.B, w, config.delta,
                                                   config.max_iter, times);
#ifndef SEQ_ONLY
      times.measure(Timings::Barrier, [] { MPI_Barrier(MPI_COMM_WORLD); });
#endif
      times.seconds[Timings::Solve] = Timings::since(solve_start);

#ifdef WITH_CUDA
      if (gpu)
        gpu->download(w);
#endif
#ifndef SEQ_ONLY
      if (distributed && num_procs > 1)
        times.measure(Timings::Gather, [&] {
          w = gatherSolution(w, decomposition, grid, MPI_COMM_WORLD);
        });
#endif
      if (rank == 0 && config.output)
        times.measure(Timings::Output, [&] {
          utils::saveSolutionCsv(config.output_path, w, grid, domain);
        });
      cleanup = Timings::Clock::now();
    }
    times.seconds[Timings::Cleanup] = Timings::since(cleanup);
    double finalize = 0;
#ifndef SEQ_ONLY
    Timings maxima;
    MPI_Reduce(times.seconds.data(), maxima.seconds.data(), Timings::Count,
               MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    times.seconds = maxima.seconds;
    const auto finish = Timings::Clock::now();
    MPI_Finalize();
    finalize = Timings::since(finish);
#endif
    const double total = Timings::since(start);
    if (rank == 0) {
      const char *status = result.converged
                               ? "converged"
                               : (config.delta == 0 ? "iteration limit reached"
                                                    : "failed to converge");
      std::cout << status << "\ndelta_w_norm: " << result.residual
                << "\niterations: " << result.iterations
                << "\ntime: " << times.seconds[Timings::Solve] << '\n';
      if (gpu_total)
        std::cout << "gpu_bytes_rank0: " << gpu_bytes
                  << "\ngpu_total_bytes_rank0: " << gpu_total << '\n';
      std::cout << std::setprecision(10);
      if (config.profile) {
        times.print(std::cout);
        std::cout << "time_finalize_rank0: " << finalize << '\n';
      }
      if (config.profile || !config.output)
        std::cout << "time_total_rank0: " << total << '\n';
    }
  } catch (const std::exception &e) {
    std::cerr << "rank " << rank << " error: " << e.what() << '\n';
#ifndef SEQ_ONLY
    MPI_Abort(MPI_COMM_WORLD, 1);
#endif
    return 1;
  }
  return 0;
}
