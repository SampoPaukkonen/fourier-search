#ifndef SEARCH_LIBRARY_H
#define SEARCH_LIBRARY_H

#include <algorithm>
#include <iostream>
#include <fstream>
#include <filesystem>
#include <vector>
#include <cmath>
#include <map>
#include <stack>
#include <numbers>
#include <omp.h>
#include <chrono>
#include <bitset>
#include <list>
#include <string>
#include <mpreal.h>
#include <gmpxx.h>

typedef mpfr::mpreal mpr;

typedef mpz_t mpz;

typedef unsigned long ul;

typedef unsigned long long ull;

typedef long long ll;

typedef long double ld;



void initial_block_search(const int & block_value, const long long & run_time_in_minutes);

void initial_block_search_without_residue_class_division(const int & block_value, const long long & run_time_in_minutes);

void continuation_block_search_by_names(const std::string & process_stack_address, const std::string & max_address, const long long & run_time_in_minutes);

void continuation_block_search(const int & block_value, const long long & run_time_in_minutes);

void analyze_process_stack_of_block(const int & block_value);

void reorder_process_stack_from_file_by_S(const std::string & read_address, const ull & max_elems_per_S, const std::string & write_address, const std::string & tmp_stack_designated_name);

void reorder_process_stack_of_block(const int & block_value);

void divide_process_stack(const std::string & address, const ull & divisor);

#endif
