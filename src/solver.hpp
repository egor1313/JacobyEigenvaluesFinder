#pragma once
#include "metrics.hpp"
#include <cmath>
#include <cstddef>
#include <stdexcept>

template <typename T> long double diagonal_norm(std::size_t n, const T *a) {
  long double sum = 0;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i + 1; j < n; ++j) {
      const long double value = a[i * n + j];
      sum += value * value;
    }
  }
  return 2 * sum;
}

template <typename T>
void rotate(std::size_t n, T *a, std::size_t p, std::size_t q) {
  T *row_p = a + p * n;
  T *row_q = a + q * n;
  const T apq = row_p[q];
  if (apq == 0)
    return;

  const long double x = -2.0L * apq;
  const long double y = static_cast<long double>(row_p[p]) - row_q[q];
  T c, s;
  if (y == 0) {
    c = 1 / std::sqrt(2.0L);
    s = c;
  } else {
    const long double r = std::sqrt(x * x + y * y);
    const int sign_xy = ((x < 0) == (y < 0)) ? 1 : -1;
    c = std::sqrt((1 + std::abs(y) / r) / 2);
    s = sign_xy * std::abs(x) / (2 * c * r);
  }

  const T shift = (s / c) * apq;
  row_p[p] -= shift;
  row_q[q] += shift;
  row_p[q] = 0;
  row_q[p] = 0;
  if (!std::isfinite(row_p[p]) || !std::isfinite(row_q[q]))
    throw std::overflow_error("overflow in Jacobi rotation");

  for (std::size_t i = 0; i < n; ++i) {
    if (i == p || i == q)
      continue;
    const T api = row_p[i];
    const T aqi = row_q[i];
    row_p[i] = c * api - s * aqi;
    row_q[i] = s * api + c * aqi;
    a[i * n + p] = row_p[i];
    a[i * n + q] = row_q[i];
  }
}

template <typename T> void solve(std::size_t n, T *a, T *x, double eps) {
  const long double norm_eps = eps * vector_norm(n * n, a);
  const int max_steps = 100;
  int steps = 0;

  while (diagonal_norm(n, a) > norm_eps * norm_eps) {
    if (steps >= max_steps)
      throw std::runtime_error("Jacobi method dont converge");

    for (std::size_t p = 0; p < n; ++p) {
      for (std::size_t q = p + 1; q < n; ++q) {
        rotate(n, a, p, q);
      }
    }
    steps += 1;
  }

  // После сходимости на диагонали стоят собственные значения.
  for (std::size_t i = 0; i < n; ++i)
    x[i] = a[i * n + i];
}
