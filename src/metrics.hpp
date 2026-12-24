#pragma once

#include <cmath>
#include <cstddef>
#include <vector>

struct Sums {
  long double trace = 0;
  long double diag_squared = 0;
  long double off_squared = 0;
};

struct Residuals {
  long double trace = 0;
  long double norm = 0;
};

template <typename T>
Sums matrix_sums(std::size_t n, const T *a, std::size_t tid,
                 std::size_t threads) {
  Sums sums;
  for (std::size_t i = tid; i < n; i += threads) {
    const long double d = a[i * n + i];
    sums.trace += d;
    sums.diag_squared += d * d;
    for (std::size_t j = i + 1; j < n; ++j) {
      const long double value = a[i * n + j];
      sums.off_squared += value * value;
    }
  }
  sums.off_squared *= 2;
  return sums;
}

inline Sums total_sums(const std::vector<Sums> &parts) {
  Sums total;
  for (const auto &part : parts) {
    total.trace += part.trace;
    total.diag_squared += part.diag_squared;
    total.off_squared += part.off_squared;
  }
  return total;
}

inline Residuals residuals(const Sums &original, const Sums &last) {
  const long double norm =
      std::sqrt(original.diag_squared + original.off_squared);
  return {std::abs(original.trace - last.trace),
          std::abs(norm - std::sqrt(last.diag_squared))};
}
