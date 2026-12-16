#include "cuda.hpp"
#include <array>
#include <cstring>
#include <stdexcept>

void CudaBackend::selectDevice(MPI_Comm comm, int rank) {
  MPI_Comm node;
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &node);
  int local_rank, size;
  MPI_Comm_rank(node, &local_rank);
  MPI_Comm_size(node, &size);
  using BusId = std::array<char, 32>;
  BusId id{};
  CudaDevice::select(local_rank, id.data(), id.size());
  std::vector<BusId> ids(size);
  MPI_Allgather(id.data(), id.size(), MPI_CHAR, ids.data(), id.size(), MPI_CHAR,
                node);
  MPI_Comm_free(&node);
  for (int i = 0; i < size; ++i)
    for (int j = 0; j < i; ++j)
      if (std::strcmp(ids[i].data(), ids[j].data()) == 0)
        throw std::runtime_error(
            "multiple local MPI ranks assigned to one GPU");
}

CudaBackend::CudaBackend(const ProblemData &problem, const LocalGeometry &lg,
                         MPI_Comm comm, Timings &times)
    : geometry(lg), comm(comm), times(times), weight(problem.h1 * problem.h2),
      device(lg.lx, lg.ly, problem.h1, problem.h2, problem.Q.data(),
             problem.B.data(), times),
      distributed(lg.left != LocalGeometry::no_neighbor ||
                  lg.right != LocalGeometry::no_neighbor ||
                  lg.bottom != LocalGeometry::no_neighbor ||
                  lg.top != LocalGeometry::no_neighbor) {}

void CudaBackend::exchange() {
  const int nx = geometry.lx, ny = geometry.ly;
  double *send = device.pack();
  double *recv = device.receiveBuffer();
  const int neighbors[] = {geometry.left, geometry.right, geometry.bottom,
                           geometry.top};
  const int offsets[] = {0, ny, 2 * ny, 2 * ny + nx};
  times.measure(Timings::Halo, [&] {
    MPI_Request requests[8];
    int count = 0;
    for (int side = 0; side < 4; ++side) {
      const int peer = neighbors[side];
      if (peer == LocalGeometry::no_neighbor)
        continue;
      const int length = side < 2 ? ny : nx;
      MPI_Irecv(recv + offsets[side], length, MPI_DOUBLE, peer, side ^ 1, comm,
                &requests[count++]);
      MPI_Isend(send + offsets[side], length, MPI_DOUBLE, peer, side, comm,
                &requests[count++]);
    }
    MPI_Waitall(count, requests, MPI_STATUSES_IGNORE);
  });
  device.uploadHalo();
}

void CudaBackend::globalSum(double *values, int count) {
  if (distributed) {
    times.measure(Timings::Allreduce, [&] {
      MPI_Allreduce(MPI_IN_PLACE, values, count, MPI_DOUBLE, MPI_SUM, comm);
    });
  }
  for (int i = 0; i < count; ++i)
    values[i] *= weight;
}

ConjugateGradient::Result CudaBackend::solve(double delta,
                                             std::size_t max_iter) {
  double rz = device.initialize();
  globalSum(&rz, 1);
  if (rz == 0)
    return {0, 0, true};
  double norm = 0;
  for (std::size_t iter = 1; iter <= max_iter; ++iter) {
    if (distributed)
      exchange();
    const auto local = device.applyAndDot();
    double dots[] = {local.first, local.second};
    globalSum(dots, 2);
    const double alpha = rz / dots[0];
    if (!std::isfinite(alpha) || alpha <= 0)
      throw std::runtime_error("invalid CUDA CG step");
    norm = alpha * std::sqrt(dots[1]);
    double next = device.update(alpha);
    if (norm < delta)
      return {iter, norm, true};
    globalSum(&next, 1);
    if (next == 0)
      return {iter, 0, true};
    if (iter < max_iter)
      device.direction(next / rz);
    rz = next;
  }
  return {max_iter, norm, false};
}
