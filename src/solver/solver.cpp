#include "solver.hpp"
#include <stdexcept>

ConjugateGradient::Result ConjugateGradient::solve(const std::vector<double> &B,
                                                   std::vector<double> &w,
                                                   double delta,
                                                   std::size_t max_iter,
                                                   Timings &times) const {
  const std::size_t n = w.size();
  std::vector<double> r(n), z(n), p(n), Ap(n);
  auto dot = [&](const auto &u, const auto &v) {
    double sum;
    times.measure(Timings::Dot, [&] { sum = backend.dot(u, v); });
    return sum;
  };

  times.measure(Timings::Operator, [&] { backend.applyOperator(w, Ap); });
  times.measure(Timings::Residual, [&] {
    for (std::size_t k = 0; k < n; ++k)
      r[k] = B[k] - Ap[k];
  });
  times.measure(Timings::Precondition,
                [&] { backend.applyPreconditioner(r, z); });
  times.measure(Timings::Direction, [&] { p = z; });

  double rz = dot(r, z);
  if (rz == 0.0)
    return {0, 0.0, true};
  double dw_norm = 0;
  for (std::size_t iter = 1; iter <= max_iter; ++iter) {
    times.measure(Timings::Operator, [&] { backend.applyOperator(p, Ap); });
    const double alpha = rz / dot(Ap, p);
    if (!std::isfinite(alpha) || alpha <= 0)
      throw std::runtime_error("invalid CG step");

    times.measure(Timings::UpdateW, [&] { backend.axpy(alpha, p, w); });
    times.measure(Timings::UpdateR, [&] { backend.axpy(-alpha, Ap, r); });

    dw_norm = alpha * std::sqrt(dot(p, p));
    if (dw_norm < delta)
      return {iter, dw_norm, true};

    times.measure(Timings::Precondition,
                  [&] { backend.applyPreconditioner(r, z); });
    const double rz_new = dot(z, r);
    if (rz_new == 0.0)
      return {iter, 0.0, true};
    if (iter == max_iter)
      break;
    const double beta = rz_new / rz;
    times.measure(Timings::Direction, [&] { backend.axpy(beta, p, z); });
    p.swap(z);
    rz = rz_new;
  }
  return {max_iter, dw_norm, false};
}
