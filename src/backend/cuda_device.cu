#include "cuda_device.hpp"
#include <algorithm>
#include <cuda_runtime.h>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
constexpr int threads = 256;
constexpr int lanes = 32;
constexpr int maxBlocks = 2048;

void check(cudaError_t status, const char *what) {
  if (status != cudaSuccess)
    throw std::runtime_error(std::string(what) + ": " +
                             cudaGetErrorString(status));
}

template <class T, bool pinned = false> class Buffer {
  T *ptr = nullptr;

public:
  Buffer() = default;
  Buffer(const Buffer &) = delete;
  Buffer &operator=(const Buffer &) = delete;

  void allocate(std::size_t n) {
    void *p = nullptr;
    if (pinned)
      check(cudaMallocHost(&p, n * sizeof(T)), "cudaMallocHost");
    else
      check(cudaMalloc(&p, n * sizeof(T)), "cudaMalloc");
    ptr = static_cast<T *>(p);
  }
  T *get() const { return ptr; }
  ~Buffer() {
    if (ptr) {
      if (pinned)
        cudaFreeHost(ptr);
      else
        cudaFree(ptr);
    }
  }
};

struct Grid {
  int nx, ny, n;
  double ix, iy, diag;
};

struct Vectors {
  double *q, *r, *w, *p, *ap, *z;
};

__device__ void writeSum(double x, double y, double2 *partial) {
  for (int step = lanes / 2; step; step /= 2) {
    x += __shfl_down_sync(0xffffffffu, x, step);
    y += __shfl_down_sync(0xffffffffu, y, step);
  }
  if (threadIdx.x % lanes == 0)
    partial[(blockIdx.x * blockDim.x + threadIdx.x) / lanes] =
        make_double2(x, y);
}

__global__ void reducePairs(const double2 *values, int n, double2 *partial) {
  double x = 0, y = 0;
  for (int k = blockIdx.x * blockDim.x + threadIdx.x; k < n;
       k += blockDim.x * gridDim.x) {
    x += values[k].x;
    y += values[k].y;
  }
  writeSum(x, y, partial);
}

__global__ void initializeCG(Grid g, Vectors v, double2 *partial) {
  double rz = 0;
  for (int k = blockIdx.x * blockDim.x + threadIdx.x; k < g.n;
       k += blockDim.x * gridDim.x) {
    const double r = v.r[k];
    const double z = r / (g.diag + v.q[k]);
    v.p[k] = z;
    v.w[k] = 0;
    rz += r * z;
  }
  writeSum(rz, 0, partial);
}

__global__ void packEdges(Grid g, const double *p, double *edges) {
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k < g.ny) {
    edges[k] = p[k * g.nx];
    edges[g.ny + k] = p[(k + 1) * g.nx - 1];
  }
  if (k < g.nx) {
    edges[2 * g.ny + k] = p[k];
    edges[2 * g.ny + g.nx + k] = p[g.n - g.nx + k];
  }
}

__global__ void applyDots(Grid g, Vectors v, const double *halo,
                          double2 *partial) {
  double pap = 0, pp = 0;
  for (int k = blockIdx.x * blockDim.x + threadIdx.x; k < g.n;
       k += blockDim.x * gridDim.x) {
    const int j = k / g.nx, i = k - j * g.nx;
    const double c = v.p[k];
    const double l = i ? v.p[k - 1] : halo[j];
    const double r = i + 1 < g.nx ? v.p[k + 1] : halo[g.ny + j];
    const double b = j ? v.p[k - g.nx] : halo[2 * g.ny + i];
    const double t = j + 1 < g.ny ? v.p[k + g.nx] : halo[2 * g.ny + g.nx + i];
    const double ap =
        -(l - 2 * c + r) * g.ix - (b - 2 * c + t) * g.iy + v.q[k] * c;
    v.ap[k] = ap;
    pap += c * ap;
    pp += c * c;
  }
  writeSum(pap, pp, partial);
}

__global__ void updateCG(Grid g, Vectors v, double alpha, double2 *partial) {
  double rz = 0;
  for (int k = blockIdx.x * blockDim.x + threadIdx.x; k < g.n;
       k += blockDim.x * gridDim.x) {
    v.w[k] += alpha * v.p[k];
    const double r = v.r[k] - alpha * v.ap[k];
    const double z = r / (g.diag + v.q[k]);
    v.r[k] = r;
    v.z[k] = z;
    rz += r * z;
  }
  writeSum(rz, 0, partial);
}

__global__ void updateDirection(int n, Vectors v, double beta) {
  for (int k = blockIdx.x * blockDim.x + threadIdx.x; k < n;
       k += blockDim.x * gridDim.x)
    v.p[k] = v.z[k] + beta * v.p[k];
}
} // namespace

struct CudaDevice::Storage {
  Timings &times;
  Grid grid;
  Vectors v;
  int blocks, edges;
  std::size_t bytes, total;
  Buffer<double> vectors, halo, send;
  Buffer<double, true> outgoing, incoming;
  Buffer<double2> partial, scratch;

  explicit Storage(Timings &t) : times(t) {}

  template <class F> void launch(Timings::Phase phase, F kernel) {
    times.measure(phase, [&] {
      kernel();
      check(cudaGetLastError(), "kernel launch");
      if (times.enabled)
        check(cudaDeviceSynchronize(), "kernel execution");
    });
  }

  void copy(double *dst, const double *src, int count, cudaMemcpyKind kind) {
    times.measure(kind == cudaMemcpyHostToDevice ? Timings::Upload
                                                 : Timings::Download,
                  [&] {
                    check(cudaMemcpy(dst, src, count * sizeof(double), kind),
                          "cudaMemcpy");
                    if (times.enabled && kind == cudaMemcpyHostToDevice)
                      check(cudaDeviceSynchronize(), "upload");
                  });
  }

  Sums finishReduction() {
    int count = blocks * (threads / lanes);
    double2 *src = partial.get(), *dst = scratch.get();
    while (count > 1) {
      const int width = count <= 1024 ? lanes : threads;
      const int groups = (count + width * 8 - 1) / (width * 8);
      const int gridSize = width == lanes ? 1 : groups;
      launch(Timings::GpuReduce,
             [&] { reducePairs<<<gridSize, width>>>(src, count, dst); });
      count = gridSize * (width / lanes);
      std::swap(src, dst);
    }
    double2 result;
    times.measure(Timings::Download, [&] {
      check(cudaMemcpy(&result, src, sizeof(result), cudaMemcpyDeviceToHost),
            "download dot products");
    });
    return {result.x, result.y};
  }
};

void CudaDevice::select(int local_rank, char *bus_id, int length) {
  int visible;
  check(cudaGetDeviceCount(&visible), "cudaGetDeviceCount");
  const int id = visible == 1 ? 0 : local_rank;
  if (id >= visible)
    throw std::runtime_error("not enough visible GPUs for local MPI ranks");
  check(cudaSetDevice(id), "cudaSetDevice");
  check(cudaDeviceGetPCIBusId(bus_id, length, id), "cudaDeviceGetPCIBusId");
}

CudaDevice::CudaDevice(int nx, int ny, double h1, double h2, const double *q,
                       const double *b, Timings &times)
    : data(new Storage(times)) {
  auto &d = *data;
  const std::size_t n = static_cast<std::size_t>(nx) * ny;
  if (n > std::numeric_limits<int>::max() - threads * maxBlocks ||
      2LL * (nx + static_cast<long long>(ny)) > std::numeric_limits<int>::max())
    throw std::runtime_error("local CUDA grid exceeds 32-bit indexing");
  const double ix = 1 / (h1 * h1), iy = 1 / (h2 * h2);
  d.grid = {nx, ny, static_cast<int>(n), ix, iy, 2 * ix + 2 * iy};
  d.blocks = std::min(maxBlocks, (d.grid.n + threads - 1) / threads);
  d.edges = 2 * (nx + ny);
  const int warps = d.blocks * (threads / lanes);
  d.bytes =
      (6 * n + 2ULL * d.edges) * sizeof(double) + 2 * warps * sizeof(double2);
  std::size_t available;
  check(cudaMemGetInfo(&available, &d.total), "cudaMemGetInfo");
  if (d.bytes > available)
    throw std::runtime_error("insufficient free device memory for local grid");
  d.vectors.allocate(6 * n);
  double *base = d.vectors.get();
  d.v = {base,         base + n,     base + 2 * n,
         base + 3 * n, base + 4 * n, base + 5 * n};
  d.halo.allocate(d.edges);
  d.send.allocate(d.edges);
  d.outgoing.allocate(d.edges);
  d.incoming.allocate(d.edges);
  d.partial.allocate(warps);
  d.scratch.allocate(warps);
  std::fill_n(d.incoming.get(), d.edges, 0.0);
  d.copy(d.halo.get(), d.incoming.get(), d.edges, cudaMemcpyHostToDevice);
  d.copy(d.v.q, q, d.grid.n, cudaMemcpyHostToDevice);
  d.copy(d.v.r, b, d.grid.n, cudaMemcpyHostToDevice);
}

CudaDevice::~CudaDevice() = default;
std::size_t CudaDevice::allocatedBytes() const { return data->bytes; }
std::size_t CudaDevice::totalBytes() const { return data->total; }

double CudaDevice::initialize() {
  auto &d = *data;
  d.launch(Timings::GpuInit, [&] {
    initializeCG<<<d.blocks, threads>>>(d.grid, d.v, d.partial.get());
  });
  return d.finishReduction().first;
}

double *CudaDevice::pack() {
  auto &d = *data;
  const int blocks = (std::max(d.grid.nx, d.grid.ny) + threads - 1) / threads;
  d.launch(Timings::Pack, [&] {
    packEdges<<<blocks, threads>>>(d.grid, d.v.p, d.send.get());
  });
  d.copy(d.outgoing.get(), d.send.get(), d.edges, cudaMemcpyDeviceToHost);
  return d.outgoing.get();
}

double *CudaDevice::receiveBuffer() { return data->incoming.get(); }

void CudaDevice::uploadHalo() {
  auto &d = *data;
  d.copy(d.halo.get(), d.incoming.get(), d.edges, cudaMemcpyHostToDevice);
}

CudaDevice::Sums CudaDevice::applyAndDot() {
  auto &d = *data;
  d.launch(Timings::GpuOperatorDots, [&] {
    applyDots<<<d.blocks, threads>>>(d.grid, d.v, d.halo.get(),
                                     d.partial.get());
  });
  return d.finishReduction();
}

double CudaDevice::update(double alpha) {
  auto &d = *data;
  d.launch(Timings::GpuUpdatePreconditionDot, [&] {
    updateCG<<<d.blocks, threads>>>(d.grid, d.v, alpha, d.partial.get());
  });
  return d.finishReduction().first;
}

void CudaDevice::direction(double beta) {
  auto &d = *data;
  d.launch(Timings::GpuDirection, [&] {
    updateDirection<<<d.blocks, threads>>>(d.grid.n, d.v, beta);
  });
}

void CudaDevice::download(double *solution) {
  auto &d = *data;
  d.copy(solution, d.v.w, d.grid.n, cudaMemcpyDeviceToHost);
}
