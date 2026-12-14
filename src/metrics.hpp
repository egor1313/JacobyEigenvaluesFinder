#pragma once

#include <cmath>
#include <cstddef>

struct Invariants {
  long double trace;
  long double norm;
};

template <typename T>
long double vector_norm(std::size_t count, const T *values) {
  long double sum = 0;
  for (std::size_t i = 0; i < count; ++i) {
    const long double value = values[i];
    sum += value * value;
  }
  return std::sqrt(sum);
}

template <typename T> Invariants matrix_invariants(std::size_t n, const T *a) {
  long double trace = 0;
  for (std::size_t i = 0; i < n; ++i)
    trace += a[i * n + i];
  return {trace, vector_norm(n * n, a)};
}

template <typename T>
Invariants residuals(std::size_t n, const T *x, const Invariants &original) {
  long double sum = 0;
  for (std::size_t i = 0; i < n; ++i)
    sum += x[i];
  return {std::abs(original.trace - sum),
          std::abs(original.norm - vector_norm(n, x))};
}
