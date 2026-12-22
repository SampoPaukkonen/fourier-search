cmake_minimum_required(VERSION 3.20)
project(fourier_search LANGUAGES CXX)

find_package(OpenMP REQUIRED COMPONENTS CXX)
find_path(MPREAL_INCLUDE mpreal.h REQUIRED)
find_path(MPFR_INCLUDE mpfr.h REQUIRED)
find_path(GMP_INCLUDE gmpxx.h REQUIRED)
find_library(GMPXX_LIBRARY gmpxx REQUIRED)
find_library(GMP_LIBRARY gmp REQUIRED)
find_library(MPFR_LIBRARY mpfr REQUIRED)

add_library(numerics INTERFACE)
target_compile_features(numerics INTERFACE cxx_std_20)
target_include_directories(numerics SYSTEM INTERFACE ${MPREAL_INCLUDE} ${MPFR_INCLUDE} ${GMP_INCLUDE})
target_link_libraries(numerics INTERFACE OpenMP::OpenMP_CXX ${MPFR_LIBRARY} ${GMPXX_LIBRARY} ${GMP_LIBRARY})

add_library(search STATIC src/search_library.cpp)
target_include_directories(search PUBLIC src)
target_link_libraries(search PUBLIC numerics)

add_executable(fourier_demo examples/demo.cpp)
target_link_libraries(fourier_demo PRIVATE search)
include(CTest)
if(BUILD_TESTING)
  add_executable(check_values tests/check_values.cpp)
  target_link_libraries(check_values PRIVATE search)
  add_test(NAME tree_and_descendants COMMAND fourier_demo)
  add_test(NAME recorded_values COMMAND check_values ${CMAKE_CURRENT_SOURCE_DIR}/tests/saved_points.csv)
  add_test(NAME recorded_values_serial COMMAND check_values ${CMAKE_CURRENT_SOURCE_DIR}/tests/saved_points.csv)
  set_tests_properties(recorded_values_serial PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
  find_package(Python3 REQUIRED COMPONENTS Interpreter)
  add_test(NAME restart COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/restart.py $<TARGET_FILE:fourier_demo>)
  set_tests_properties(restart PROPERTIES TIMEOUT 30)

  add_executable(check_history tests/history.cpp)
  target_link_libraries(check_history PRIVATE search)
  add_test(NAME may_trace COMMAND check_history "${CMAKE_CURRENT_SOURCE_DIR}/records/may-tree.txt")
  add_test(NAME initial_ranges COMMAND check_history)

  # Compile the 2024 diagnostics as separate, unmodified programs.
  add_executable(native_probe original/MPFR_original_comparison.cpp)
  add_executable(extended_probe original/MPFR_test.cpp)
  target_link_libraries(native_probe PRIVATE numerics)
  target_link_libraries(extended_probe PRIVATE numerics)
  add_test(NAME integer_overflow
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_overflow.py
                   $<TARGET_FILE:native_probe> $<TARGET_FILE:extended_probe>)
  set_tests_properties(integer_overflow PROPERTIES TIMEOUT 40)
endif()
