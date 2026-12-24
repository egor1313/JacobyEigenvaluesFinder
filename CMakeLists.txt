cmake_minimum_required(VERSION 3.16)
project(EigenvaluesFinder LANGUAGES CXX)

find_package(Threads REQUIRED)

add_executable(eigenvalues_finder
    src/main.cpp
)

target_link_libraries(eigenvalues_finder PRIVATE Threads::Threads)
target_compile_features(eigenvalues_finder PRIVATE cxx_std_17)
set_target_properties(eigenvalues_finder PROPERTIES CXX_EXTENSIONS OFF)

target_compile_options(eigenvalues_finder PRIVATE
    -Wall -Wextra -Wpedantic -Werror=float-equal
    -march=native
    -fno-math-errno
    -funroll-loops
    -fno-trapping-math
    $<$<CONFIG:Release>:-O3>
)

option(BUILD_TESTING "Build Jacobi solver tests" OFF)
if(BUILD_TESTING)
    enable_testing()
    add_executable(solver_test tests/solver.cpp)
    target_include_directories(solver_test PRIVATE src)
    target_link_libraries(solver_test PRIVATE Threads::Threads)
    target_compile_options(solver_test PRIVATE -Werror=float-equal)
    target_compile_features(solver_test PRIVATE cxx_std_17)
    add_test(NAME solver COMMAND solver_test)
endif()
