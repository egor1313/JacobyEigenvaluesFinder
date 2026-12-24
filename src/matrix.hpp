#pragma once

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>

template <typename T>
T formula(int k, std::size_t n, std::size_t i, std::size_t j) {
  switch (k) {
  case 1:
    return static_cast<T>(n - std::max(i, j) + 1);
  case 2:
    if (i == j)
      return 2;
    return (i + 1 == j || j + 1 == i) ? -1 : 0;
  case 3:
    if (j == n)
      return static_cast<T>(i);
    if (i == n)
      return static_cast<T>(j);
    return (i == j) ? 1 : 0;
  case 4:
    return T{1} / (static_cast<T>(i) + static_cast<T>(j) - T{1});
  default:
    throw std::invalid_argument("The formula number must be from 1 to 4");
  }
}

template <typename T>
void read_matrix(const std::string &filename, std::size_t n, T *a) {
  std::ifstream input(filename);
  if (!input) {
    throw std::runtime_error("Cannot open file: " + filename);
  }
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < n; ++j) {
      T value = T{0};
      if (!(input >> value) || !std::isfinite(value)) {
        throw std::runtime_error("Invalid or missing matrix element");
      }
      if (!input.eof() && !std::isspace(input.peek())) {
        throw std::runtime_error("Expected whitespace between matrix elements");
      }
      if (i > j) {
        const T other = a[j * n + i];
        const T scale = std::max(std::abs(value), std::abs(other));
        if (std::abs(value - other) > std::numeric_limits<T>::epsilon() * scale)
          throw std::runtime_error("The matrix must be symmetric");
      }
      a[i * n + j] = value;
    }
  }
  input >> std::ws;
  if (!input.eof()) {
    throw std::runtime_error("Extra data after the matrix");
  }
}

template <typename T>
void initialize_matrix(std::size_t n, int k, const std::string &filename,
                       T *a) {
  if (k == 0) {
    read_matrix(filename, n, a);
    return;
  }
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < n; ++j) {
      a[i * n + j] = formula<T>(k, n, i + 1, j + 1);
    }
  }
}

template <typename T>
void print_matrix(std::size_t rows, std::size_t cols, const T *a,
                  std::size_t m) {
  for (std::size_t i = 0; i < std::min(rows, m); ++i) {
    for (std::size_t j = 0; j < std::min(cols, m); ++j) {
      std::printf(" %10.3e", static_cast<double>(a[i * cols + j]));
    }
    std::printf("\n");
  }
}
