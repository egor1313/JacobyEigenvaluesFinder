#include "matrix.hpp"
#include "metrics.hpp"
#include "solver.hpp"

#include <cerrno>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <vector>

bool str_to_int(const char *str, int &result) {
  char *end;
  errno = 0;
  const long value = std::strtol(str, &end, 10);
  if (errno != 0 || end == str || *end != '\0' || value < 0 ||
      value > INT_MAX) {
    return false;
  }
  result = static_cast<int>(value);
  return true;
}

bool str_to_eps(const char *str, double &eps) {
  char *end;
  errno = 0;
  eps = std::strtod(str, &end);
  return errno == 0 && end != str && *end == '\0' && std::isfinite(eps) &&
         eps > 0;
}

int main(int ac, char *av[]) {
  using Real = double;

  int n, m, k;
  double eps;
  if (ac != 5 && ac != 6) {
    std::cerr << "Usage: " << av[0] << " n m eps k [filename]\n";
    return 1;
  }

  if (!str_to_int(av[1], n) || !str_to_int(av[2], m) ||
      !str_to_eps(av[3], eps) || !str_to_int(av[4], k) || n == 0 || k > 4) {
    std::cerr << "Expected n > 0, m >= 0, eps > 0, 0 <= k <= 4\n";
    return 1;
  }
  if ((k == 0 && ac != 6) || (k != 0 && ac != 5)) {
    std::cerr << "Write filename only for k = 0\n";
    return 1;
  }
  const char *filename = (k == 0) ? av[5] : "";

  const std::size_t size = static_cast<std::size_t>(n);
  if (size > std::vector<Real>().max_size() / size) {
    std::cerr << "Matrix is too large\n";
    return 1;
  }

  try {
    std::vector<Real> a(size * size);
    std::vector<Real> x(size);
    initialize_matrix(size, k, filename, a.data());

    std::printf("A:\n");
    print_matrix(size, size, a.data(), m);

    const Invariants original = matrix_invariants(size, a.data());
    const auto start = std::chrono::steady_clock::now();
    solve(size, a.data(), x.data(), eps);
    const auto end = std::chrono::steady_clock::now();
    const double seconds = std::chrono::duration<double>(end - start).count();

    std::printf("Eigenvalues:\n");
    print_matrix(1, size, x.data(), m);
    const Invariants error = residuals(size, x.data(), original);
    std::printf("Trace residual: %.6Le\n", error.trace);
    std::printf("Frobenius norm residual: %.6Le\n", error.norm);
    std::printf("Time (in seconds): %.6f\n", seconds);
  } catch (const std::exception &error) {
    std::fprintf(stderr, "ERROR: %s\n", error.what());
    return 1;
  }
  return 0;
}
