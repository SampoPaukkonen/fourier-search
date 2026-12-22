// Declarations for the selected 2024 functions. This header belongs to the demo.
#pragma once
#include <gmpxx.h>
#include <mpreal.h>
#include <list>
#include <string>
#include <utility>
#include <vector>

using mpr = mpfr::mpreal;
using ul = unsigned long;
using ull = unsigned long long;
using ll = long long;
using ld = long double;
using Pending = std::list<std::pair<int, std::vector<mpz_class>>>;

mpr frequency_per_S_and_m(const int& S, const mpz_class& m);
void divisibility_by_four_procession(const int& S, const std::vector<mpz_class>& src,
                                    std::vector<mpz_class>& dst);
void yield_descendants_from_processed_elements(
    const int& S, const ull& batch_size, const std::vector<mpz_class>& src,
    std::vector<std::vector<mpz_class>>& dst);
void read_process_stack_and_S_from_file(Pending& dst, const std::string& path);
void process_bad_frequencies_up_to_S_ub(
    const int& upper, const ld& epsilon, const Pending& initial,
    const ld& best, const int& best_S, const mpz_class& best_m,
    const std::string& queue, const std::string& queue_tmp,
    const std::string& maximum, const std::string& maximum_tmp, const ll& minutes);
void continuation_block_search_by_names(const std::string& queue, const std::string& maximum,
                                        const ll& minutes);
