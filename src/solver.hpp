#pragma once

#include "metrics.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <pthread.h>
#include <stdexcept>
#include <vector>

struct SolverStats {
  std::size_t steps = 0;
  std::size_t rotations = 0;
  Residuals residuals;
};

template <typename T> struct Rotation {
  std::size_t j;
  T c, s;

  void apply(T &u, T &v) const {
    const T u1 = c * u - s * v;
    const T v1 = s * u + c * v;
    u = u1;
    v = v1;
  }
};

template <typename T>
Rotation<T> make_rotation(std::size_t j, T aii, T ajj, T aij) {
  const long double x = -2.0L * aij;
  const long double y = static_cast<long double>(aii) - ajj;

  if (std::abs(y) <= std::numeric_limits<T>::epsilon() * std::abs(x)) {
    const T c = 1 / std::sqrt(2.0L);
    return {j, c, c};
  }

  const long double r = std::sqrt(x * x + y * y);
  const int sign = (x < 0) == (y < 0) ? 1 : -1;
  const T c = std::sqrt((1 + std::abs(y) / r) / 2);
  const T s = sign * std::abs(x) / (2 * c * r);
  return {j, c, s};
}

template <typename T>
bool prepare_rotations(std::size_t n, T *A, std::size_t i, long double eps,
                       std::vector<Rotation<T>> &rotations) {
  rotations.clear();
  T *Ai = A + i * n;
  T &aii = Ai[i];

  for (std::size_t j = i + 1; j < n; ++j) {
    T &aij = Ai[j];
    if (std::abs(aij) <= eps)
      continue;

    T *Aj = A + j * n;
    T &ajj = Aj[j];
    const auto rot = make_rotation(j, aii, ajj, aij);
    const T delta = (rot.s / rot.c) * aij;
    aii -= delta;
    ajj += delta;
    aij = 0;

    if (!std::isfinite(aii) || !std::isfinite(ajj))
      return false;

    rotations.push_back(rot);
    for (std::size_t k = j + 1; k < n; ++k)
      rot.apply(Ai[k], Aj[k]);
  }
  return true;
}

template <typename T>
void apply_rotations(std::size_t n, T *A, std::size_t i,
                     const std::vector<Rotation<T>> &rotations, std::size_t tid,
                     std::size_t p) {
  if (rotations.empty())
    return;

  const std::size_t block = 16;
  const std::size_t step = p * block;
  T *Ai = A + i * n;

  for (std::size_t k0 = tid * block; k0 < i; k0 += step) {
    const std::size_t k1 = std::min(k0 + block, i);
    for (const auto &rot : rotations) {
      for (std::size_t k = k0; k < k1; ++k)
        rot.apply(A[k * n + i], A[k * n + rot.j]);
    }
  }

  const std::size_t j_max = rotations.back().j;
  for (std::size_t k0 = i + 1 + tid * block; k0 < j_max; k0 += step) {
    for (const auto &rot : rotations) {
      const std::size_t k1 = std::min(k0 + block, rot.j);
      for (std::size_t k = k0; k < k1; ++k)
        rot.apply(Ai[k], A[k * n + rot.j]);
    }
  }
}

template <typename T> struct SolverData {
  std::size_t n, p;
  T *A, *lambda;
  double eps;
  std::vector<Rotation<T>> &rotations;
  std::vector<Sums> sums;
  pthread_barrier_t barrier{};

  SolverStats stats{};
  Sums original{};
  long double eps_norma = 0;
  bool done = false;
  const char *error = nullptr;

  void check_convergence() {
    const Sums total = total_sums(sums);
    if (stats.steps == 0) {
      original = total;
      const long double norma =
          std::sqrt(total.diag_squared + total.off_squared);
      eps_norma = eps * norma;
    }

    if (total.off_squared <= eps_norma * eps_norma) {
      stats.residuals = residuals(original, total);
      done = true;
    } else if (stats.steps >= 100) {
      error = "Jacobi method did not converge";
      done = true;
    }
  }

  void sync() {
    if (p > 1)
      pthread_barrier_wait(&barrier);
  }
};

template <typename T> struct WorkerData {
  SolverData<T> *data;
  std::size_t tid;
  pthread_t thread;
  pthread_barrier_t start;
};

template <typename T> void jacobi(SolverData<T> &d, std::size_t tid) {
  const std::size_t n = d.n;
  const std::size_t p = d.p;
  T *A = d.A;

  while (true) {
    d.sums[tid] = matrix_sums(n, A, tid, p);
    d.sync();
    if (tid == 0)
      d.check_convergence();
    d.sync();
    if (d.done)
      break;

    const long double porog = d.eps_norma / n;
    for (std::size_t i = 0; i + 1 < n; ++i) {
      if (tid == 0) {
        if (!prepare_rotations(n, A, i, porog, d.rotations))
          d.error = "Overflow in Jacobi rotation";
        d.stats.rotations += d.rotations.size();
      }
      d.sync();
      if (d.error)
        return;

      apply_rotations(n, A, i, d.rotations, tid, p);
      d.sync();
    }

    if (tid == 0)
      ++d.stats.steps;
  }

  if (!d.error) {
    for (std::size_t i = tid; i < n; i += p)
      d.lambda[i] = A[i * n + i];
  }
}

template <typename T> void *solver_worker(void *arg) {
  auto &worker = *static_cast<WorkerData<T> *>(arg);
  pthread_barrier_wait(&worker.start);
  if (!worker.data->error)
    jacobi(*worker.data, worker.tid);
  return nullptr;
}

template <typename T>
SolverStats solve(std::size_t n, T *A, T *lambda, double eps,
                  std::vector<Rotation<T>> &rotations, std::size_t p = 1) {
  if (n == 0 || p == 0)
    throw std::invalid_argument("Expected n > 0 and threads > 0");

  p = std::min(p, n);
  rotations.reserve(n);
  SolverData<T> data{n, p, A, lambda, eps, rotations, std::vector<Sums>(p)};
  std::vector<WorkerData<T>> workers(p);

  if (pthread_barrier_init(&data.barrier, nullptr, p) != 0)
    throw std::runtime_error("Cannot initialize barrier");

  std::size_t started = 1;
  for (std::size_t tid = 1; tid < p; ++tid) {
    auto &worker = workers[tid];
    worker.data = &data;
    worker.tid = tid;
    if (pthread_barrier_init(&worker.start, nullptr, 2) != 0) {
      data.error = "Cannot initialize start barrier";
      break;
    }
    if (pthread_create(&worker.thread, nullptr, solver_worker<T>, &worker) !=
        0) {
      pthread_barrier_destroy(&worker.start);
      data.error = "Cannot create thread";
      break;
    }
    ++started;
  }

  for (std::size_t tid = 1; tid < started; ++tid)
    pthread_barrier_wait(&workers[tid].start);

  if (!data.error)
    jacobi(data, 0);

  for (std::size_t tid = 1; tid < started; ++tid) {
    pthread_join(workers[tid].thread, nullptr);
    pthread_barrier_destroy(&workers[tid].start);
  }
  pthread_barrier_destroy(&data.barrier);

  if (data.error)
    throw std::runtime_error(data.error);
  return data.stats;
}
