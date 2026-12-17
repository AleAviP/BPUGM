#ifndef BPUGM_REPAIR_MATH_H
#define BPUGM_REPAIR_MATH_H

#include <cmath>
#include <stdexcept>

// Shared by the native fitters and the standalone C++ regression tests.
namespace bpugm_repair {
inline double diagonal_second_moment(double sii, double n, double tau) {
  if (!std::isfinite(sii) || sii < 0.0 || !std::isfinite(n) || n <= 0.0 ||
      !std::isfinite(tau) || tau <= 0.0)
    throw std::invalid_argument("Invalid second moment, sample size, or diagonal prior rate");
  const double answer = sii + 2.0 * tau / n;
  if (!std::isfinite(answer) || answer <= 0.0)
    throw std::runtime_error("Nonpositive or nonfinite diagonal update");
  return answer;
}

inline double logistic(double x) {
  if (x >= 0.0) return 1.0 / (1.0 + std::exp(-x));
  const double ex = std::exp(x);
  return ex / (1.0 + ex);
}

inline double log_add_exp(double a, double b) {
  const double hi = a > b ? a : b;
  const double lo = a > b ? b : a;
  if (std::isinf(hi)) return hi;
  return hi + std::log1p(std::exp(lo - hi));
}

inline double slab_log_ratio(double omega, double v0, double v1) {
  return std::log(v0) - std::log(v1) + std::abs(omega) * (1.0 / v0 - 1.0 / v1);
}
}  // namespace bpugm_repair
#endif
