cmake_minimum_required(VERSION 3.16)
project(EigenvaluesFinder LANGUAGES CXX)

add_executable(eigenvalues_finder
    src/main.cpp
)

target_compile_features(eigenvalues_finder PRIVATE cxx_std_17)
set_target_properties(eigenvalues_finder PROPERTIES CXX_EXTENSIONS OFF)

target_compile_options(eigenvalues_finder PRIVATE
    -Wall -Wextra -Wpedantic
    -march=native
    -fno-math-errno
    -funroll-loops
    -fno-trapping-math
    $<$<CONFIG:Release>:-O3>
)
