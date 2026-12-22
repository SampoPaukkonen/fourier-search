// Sampo Paukkonen, University of Helsinki. Selected research code, 2024.
// For the source ranges and the small changes in this edition, see docs/provenance.md.
#include "search_library.h"
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <omp.h>
#include <sstream>
#include <stack>
#include <tuple>

// search_library.cpp, lines 33–37
const mpr pi2 { 2 * mpfr::const_pi() };

const std::string PROCESS_STACK_OUT_NAME { "process_stack.csv" };
const std::string MAX_FREQUENCY_OUT_NAME { "max_frequency.csv" };
const char DELIMITER { ',' };

// search_library.cpp, lines 53–106
mpr frequency_from_angle(const mpr & angle) {

    const mpr Re { (1 + mpfr::cos(pi2 * angle)) / 2 };
    const mpr Im { mpfr::sin(pi2 * angle) / 2 };

    return mpfr::sqrt(Re * Re + Im * Im);
}

void generate_values_to_list(const int & word_length, const int & k, const mpz_class & m, std::vector<std::vector<mpr>> & value_list) {

    std::map<int, mpz_class> modder_values;
    std::map<int, mpz_class> pow_2_values;

    for (int count { 0 }; count <= word_length; ++count) {

        const int l { count };
        const int r { count + 1 };

        if (not pow_2_values.contains(l)) {
            mpz_ui_pow_ui(pow_2_values[l].get_mpz_t(), 2, l);
        }

        if (not modder_values.contains(r)) {
                mpz_ui_pow_ui(modder_values[r].get_mpz_t(), 3, r);
        }
    }

    #pragma omp parallel for
    for (int zeros = 0; zeros <= word_length; ++zeros) {
        mpz_class tmp;

        const int l { k - zeros };

        for (int ones = 0; ones <= word_length - zeros; ++ones) {

            const int r { ones + 1 };

            mpz_mod(tmp.get_mpz_t(), m.get_mpz_t(), modder_values.at(r).get_mpz_t());

            tmp *= pow_2_values.at(l);

            mpz_mod(tmp.get_mpz_t(), tmp.get_mpz_t(), modder_values.at(r).get_mpz_t());

            const mpr xi { mpfr::mpreal(mpfr::mpreal(tmp.get_mpz_t()) * mpfr::pow(mpfr::mpreal(3), mpfr::mpreal(-r))) };

            value_list[zeros][ones] = frequency_from_angle(xi);

        }
    }

}

// search_library.cpp, lines 110–172
// Iterative function to calculate sum product
mpr iterative_sum_product(const int & S, const std::vector<std::vector<mpr>> & value_list) {

    std::stack<std::tuple<int, int, int>> call_stack;

    call_stack.push({0, 0, 0}); // Initial state

    // The map to store computed values
    std::map<std::tuple<int, int, int>, mpr> computed_values;

    const int stop_depth { S };

    while (!call_stack.empty()) {
        auto [current_depth, l, r] = call_stack.top();

        call_stack.pop();

        if (current_depth == stop_depth) {
            if (computed_values.find({current_depth, l, r}) == computed_values.end()) {

                computed_values[{current_depth, l, r}] = value_list[l][r];
            }
        } else {

            const int child_depth { current_depth + 1 };

            const auto left_child { std::make_tuple(child_depth, l + 1, r) };
            const auto right_child { std::make_tuple(child_depth, l, r + 1) };

            if (computed_values.find(left_child) != computed_values.end() &&
                computed_values.find(right_child) != computed_values.end()) {

                const mpr frequency { value_list[l][r] };
                const mpr frequency_l { computed_values[left_child] };
                const mpr frequency_r { computed_values[right_child] };

                computed_values[{current_depth, l, r}] = frequency * (frequency_l + frequency_r);

            } else {

                call_stack.push({current_depth, l, r});
                if (computed_values.find(left_child) == computed_values.end()) {

                    call_stack.push(left_child);
                }
                if (computed_values.find(right_child) == computed_values.end()) {

                    call_stack.push(right_child);
                }
            }
        }
    }

    const mpr top_frequency { computed_values[{0, 0, 0}] };

    const int division_exponent { -S };

    const mpr divisor_reciprocal { mpfr::pow(mpfr::mpreal(2), mpfr::mpreal(division_exponent)) };

    return top_frequency * divisor_reciprocal;

}

// Portfolio edition. Allocate one slot per possible worker without a shared write.
int get_max_thread_count() {
    return omp_get_max_threads();
}

// search_library.cpp, lines 230–239
mpr frequency_per_S_and_m(const int & S, const mpz_class & m) {

    const int word_length { S + 1};

    std::vector<std::vector<mpr>> value_list(word_length, std::vector<mpr>(word_length));

    generate_values_to_list(S, S, m, value_list);

    return { iterative_sum_product(S, value_list) };
}

// search_library.cpp, lines 411–440
void bad_list_by_epsilon_from_data(const int & S, const ld & epsilon, const std::vector<mpz_class> & src, std::vector<mpz_class> & dst) {

    const int word_length { S + 1 };

    const int thread_count { get_max_thread_count() };

    std::vector<std::vector<mpz_class>> thread_computed_bad_elements(thread_count);

    #pragma omp parallel for
    for (ul i = 0; i < src.size(); ++i) {

        const int thread_ind { omp_get_thread_num() };

        const mpz_class m { src[i] };

        std::vector<std::vector<mpr>> value_list(word_length, std::vector<mpr>(word_length));

        generate_values_to_list(S, S, m, value_list);
        const mpr frequency { iterative_sum_product(S, value_list) };
        if (frequency > epsilon) {
            thread_computed_bad_elements[thread_ind].push_back(m);
        }
    }

    for (const std::vector<mpz_class> & cont: thread_computed_bad_elements) {
        std::copy(cont.begin(), cont.end(), std::back_inserter(dst));
    }
}

// search_library.cpp, lines 511–533
void divisibility_by_four_procession(const int & S, const std::vector<mpz_class> &src, std::vector<mpz_class> & dst) {

    mpz_class adder;
    mpz_ui_pow_ui(adder.get_mpz_t(), 3, S + 1);

    ul modder { 4 };

    #pragma omp parallel for
    for (ull i = 0; i < dst.size(); ++i) {

        mpz_class m { src[i] };
        mpz_class tmp;
        mpz_class mod_value;
        for (ul j = 0; j < 4; ++j) {
            tmp = m + j * adder;
            mpz_mod_ui(mod_value.get_mpz_t(), tmp.get_mpz_t(), modder);
            if (mpz_cmp_ui(mod_value.get_mpz_t(), 0) == 0) {
                dst[i] = tmp / 4;
                break;
            }
        }
    }
}

// search_library.cpp, lines 538–579
void yield_descendants_from_processed_elements(const int & S, const ull & preferred_elem_count_per_descendant, const std::vector<mpz_class> &src, std::vector<std::vector<mpz_class>> & dst) {

    mpz_class adder;
    mpz_ui_pow_ui(adder.get_mpz_t(), 3, S + 1);

    ul max_child_count { 9 };
    ull N { src.size() };
    ull N9 { max_child_count * src.size() };
    std::vector<mpz_class> new_elems(N9);

    for (ul j = 0; j < max_child_count; ++j) {

        mpz_class new_add { j * adder };

        #pragma omp parallel for
        for (ull i = 0; i < N; ++i) {
            new_elems[i + j*N] = src[i] + new_add;
        }
    }

    ull n { N9 / preferred_elem_count_per_descendant };
    ull r { N9 % preferred_elem_count_per_descendant };

    for (ull k { 1 }; k <= n; ++k) {

        ull starting_point { (k - 1) *  preferred_elem_count_per_descendant };

        ull ending_point { starting_point +  preferred_elem_count_per_descendant };

        std::vector<mpz_class> tmp_elems;

        std::copy(new_elems.begin() + starting_point, new_elems.begin() + ending_point, std::back_inserter(tmp_elems));
        dst.push_back(tmp_elems);
    }

    if (r != 0) {
        std::vector<mpz_class> last_tmp_elems;
        ull last_starting_point { n * preferred_elem_count_per_descendant };
        std::copy(new_elems.begin() + last_starting_point, new_elems.end(), std::back_inserter(last_tmp_elems));
        dst.push_back(last_tmp_elems);
    }
}

// search_library.cpp, lines 613–655
std::pair<mpz_class, mpr> bad_data_max_frequency(const int & S, const std::vector<mpz_class> & src) {

    int thread_count { get_max_thread_count() };
    std::vector<std::pair<mpz_class, mpr>> thread_computed(thread_count);

    #pragma omp parallel for
    for (ull i = 0; i < src.size(); ++i) {

        const int thread_ind { omp_get_thread_num() };
        const mpz_class m { src[i] };

        const mpr new_frequency { frequency_per_S_and_m(S, m) };

        const std::pair<mpz_class, mpr> tp { thread_computed[thread_ind] };
        mpz_class f_m { tp.first };
        mpr f { tp.second };

        if (f < new_frequency) {
            f = new_frequency;
            f_m = m;
        }

        thread_computed[thread_ind] = std::make_pair(f_m, f);
    }

    mpz_class max_frequency_m { 0 };
    mpr max_frequency { 0 };

    for (int i { 0 }; i < thread_count; ++i) {

        const std::pair<mpz_class, mpr> tp { thread_computed[i] };
        mpz_class f_m { tp.first };
        mpr f { tp.second };

        if (max_frequency < f) {
            max_frequency = f;
            max_frequency_m = f_m;
        }

    }

    return { max_frequency_m, max_frequency };
}

// search_library.cpp, lines 679–710
void write_process_stack(
    const std::list<std::pair<int, std::vector<mpz_class>>> & src,
    const std::string & process_stack_designated_name,
    const std::string & tmp_stack_designated_name
    ) {

    const std::string tmp_stack_name = tmp_stack_designated_name.empty() ? "stack_tmp.csv" : tmp_stack_designated_name;
    const std::string process_stack_name = process_stack_designated_name.empty() ? PROCESS_STACK_OUT_NAME : process_stack_designated_name;

    std::ofstream out(tmp_stack_name);
    for (const std::pair<int, std::vector<mpz_class>> & p: src) {

        const int & S { p.first };

        const std::vector<mpz_class> & data { p.second };

        out << S;
        for (const mpz_class & m: data) {
            out << DELIMITER << m;
        }
        out << "\n";
    }
    out.close();
    std::cout << "Starting to remove the old process stack with name process_stack_name == " << process_stack_name << std::endl;
    std::filesystem::remove(process_stack_name);
    std::cout << "Removal completed" << std::endl;
    std::cout << "Renaming tmp_stack with name tmp_stack_name == " << tmp_stack_name << " to process_stack" << std::endl;
    std::filesystem::rename(tmp_stack_name, process_stack_name);
    std::cout << "Renaming completed" << std::endl;
}

// search_library.cpp, lines 816–836
void read_process_stack_and_S_from_file(std::list<std::pair<int, std::vector<mpz_class>>> & dst, const std::string & read_address) {
    std::fstream in(read_address);
    std::string line;
    std::string col;

    std::cout << "Received address == " << read_address << "\n";

    while(std::getline(in, line)) {
        std::stringstream ss(line);
        std::getline(ss, col, DELIMITER);

        const int S { std::stoi(col) };
        std::vector<mpz_class> data;
        while(std::getline(ss, col, DELIMITER)) {
            mpz_class val { col };
            data.push_back(val);
        }
        dst.push_back(std::make_pair(S, data));
    }
    in.close();
}

// search_library.cpp, lines 839–851
void write_max_frequency(const ld & max_frequency,
                               const mpz_class & max_frequency_S,
                               const mpz_class & max_frequency_m,
                               const std::string & write_address,
                               const std::string & tmp_address) {

    std::ofstream out(tmp_address);

    out << max_frequency << DELIMITER << max_frequency_S << DELIMITER << max_frequency_m << "\n";
    out.close();
    std::filesystem::remove(write_address);
    std::filesystem::rename(tmp_address, write_address);
}

// search_library.cpp, lines 860–878
void update_max_frequency_m_and_S(mpr & max_frequency, int & max_frequency_S, mpz_class & max_frequency_m, const std::pair<mpz_class, mpr> & src, const int & src_S) {

    const mpr new_frequency { src.second };

        if ((src_S > max_frequency_S and new_frequency > 0) or (src_S == max_frequency_S and max_frequency < new_frequency)) {
            max_frequency = new_frequency;
            max_frequency_S = src_S;
            max_frequency_m = src.first;
        }
}

void update_max_frequency_and_m(mpr & max_frequency, mpz_class & max_frequency_m, const std::pair<mpz_class, mpr> & src) {

        if (max_frequency < src.second) {
            max_frequency = src.second;
            max_frequency_m = src.first;
        }
}

// search_library.cpp, lines 880–1111
void process_bad_frequencies_up_to_S_ub(
                                        const int & S_ub,
                                        const ld & epsilon,
                                        const std::list<std::pair<int, std::vector<mpz_class>>> & initial_data,
                                        const ld & initial_max_frequency,
                                        const int & initial_max_frequency_S,
                                        const mpz_class & initial_max_frequency_m,
                                        const std::string & process_stack_designated_name,
                                        const std::string & tmp_stack_designated_name,
                                        const std::string & max_output_address,
                                        const std::string & max_tmp_address,
                                        const ll & run_time_in_minutes)
{
    auto t1 { std::chrono::high_resolution_clock::now() };

    const ull preferred_elem_count_per_descendant { 1000000 };
    std::list<std::pair<int, std::vector<mpz_class>>> process_stack { initial_data };

    int current_max_depth { 0 };

    mpr max_frequency { initial_max_frequency };
    int max_frequency_S { initial_max_frequency_S };
    mpz_class max_frequency_m { initial_max_frequency_m };

    mpz_class unprocessed_elem_count_old { 0 };

    mpz_class unprocessed_elem_count { 0 };

    std::cout << "Computing the number of unprocessed initial elements\n";

    for (const std::pair<int, std::vector<mpz_class>> & p: process_stack) {
        unprocessed_elem_count += p.second.size();
    }

    std::cout << "Unprocessed initial elements computed\n";

    unprocessed_elem_count_old = unprocessed_elem_count;

    std::map<int, std::pair<mpz_class, mpr>> S_values {};

    ul write_count { 0 };

    std::cout << "Beginning data processing\n";

    ull iteration_counts { 0 };

    bool running_low_on_time = false;

    int write_time_ub { 25 };

    // We have observed empirically that the writing times have been at most ~30 seconds with S <= 36

    // You need to adjust this value accordingly if the write times start to push one or two minute mark

    int write_time_lb { 22 };

    // the run_time_lb should be chosen such that there is likely enough time to write the new process stack to a file

    int run_time_lb { 25 };

    int number_of_hours_for_mandatory_write { 1 };

    auto mandatory_write_t1 { std::chrono::high_resolution_clock::now() };

    while (not process_stack.empty() and not running_low_on_time) {

        const auto t2 { std::chrono::high_resolution_clock::now() };

        const auto time_duration { std::chrono::duration_cast<std::chrono::minutes>(t2 - t1) };

        const auto mandatory_time_duration { std::chrono::duration_cast<std::chrono::hours>(t2 - mandatory_write_t1) };

        const ll minute_diff { run_time_in_minutes - time_duration.count() };

        if (mandatory_time_duration.count() >= number_of_hours_for_mandatory_write or (write_time_ub >= minute_diff and minute_diff >= write_time_lb)) {
            std::cout << "Starting to write process stack\n";

            const auto write_t1 { std::chrono::high_resolution_clock::now() };

            const ld max_f { max_frequency.toLDouble() };
            write_max_frequency(max_f, max_frequency_S, max_frequency_m, max_output_address, max_tmp_address);
            write_process_stack(process_stack, process_stack_designated_name, tmp_stack_designated_name);
            ++write_count;

            const auto write_t2 { std::chrono::high_resolution_clock::now() };

            const auto write_time_taken { std::chrono::duration_cast<std::chrono::milliseconds>(write_t2 - write_t1) };

            std::cout << "Total writing time was equal to == " << write_time_taken.count() << " milliseconds\n";
            std::cout << "Total number of writes so far == " << write_count << "\n";

            std::cout << "Process stack written\n";

            mandatory_write_t1 = std::chrono::high_resolution_clock::now();

        }

        const auto check_time { std::chrono::high_resolution_clock::now() };

        const auto check_duration { std::chrono::duration_cast<std::chrono::minutes>(check_time - t1) };

        const ll check_minute_diff { run_time_in_minutes - check_duration.count() };

        if (check_minute_diff >= run_time_lb) {
             const auto iteration_start { std::chrono::high_resolution_clock::now() };

            const std::pair<int, std::vector<mpz_class>> & p { process_stack.front() };

            const int current_S { p.first };

            const std::vector<mpz_class> bad_data { p.second };

            process_stack.pop_front();

            if (not S_values.contains(current_S)) {
                std::cout << "Adding new key current_S == " << current_S << " to S_values\n";
                S_values.insert({current_S, {}});
            }

            current_max_depth = std::max(current_S, current_max_depth);

            std::cout << "START OF ITERATION\n-----------------------------------------------------\n";

            std::cout << "Used threshold epsilon == " << epsilon << "\n";

            std::cout << "Maximum visited search depth: S ==  " << current_max_depth << "\n";

            std::cout << "Current depth by current_S == " << current_S << "\n";

            std::cout << "Total number of unprocessed elements == " << unprocessed_elem_count << "\n";

            std::cout << "Number of unprocessed childs after removing the current one == " << process_stack.size() << "\n";

            std::cout << "Current max frequency == " << max_frequency << " with largest S == " << max_frequency_S << " and m == " << max_frequency_m << "\n";

            std::cout << "Number of elements to be processed (bad_data.size()) == " << bad_data.size() << "\n";

            unprocessed_elem_count_old = unprocessed_elem_count;

            unprocessed_elem_count -= bad_data.size();

            std::cout << "Computing maximum frequency from bad_data\n";

            const std::pair<mpz_class, mpr> pf { bad_data_max_frequency(current_S, bad_data) };

            std::cout << "Computation completed\n";

            std::cout << "Updating maximum frequency m and S\n";

            update_max_frequency_m_and_S(max_frequency, max_frequency_S, max_frequency_m, pf, current_S);

            std::cout << "Update completed\n";

            std::cout << "Reading value at key current_S == " << current_S << " from S_values\n";

            std::pair<mpz_class, mpr> & S_m_and_f = S_values[current_S];

            std::cout << "Read at key current_S == " << current_S << " from S_values completed\n";

            std::cout << "Updating maximum frequency and  m\n";

            update_max_frequency_and_m(S_m_and_f.second, S_m_and_f.first, pf);

            std::cout << "Update completed\n";

            for (const std::pair<int, std::pair<mpz_class, mpr>> & S_pf : S_values) {
                std::cout << "For S == " << S_pf.first << " current maximum frequency is == " << S_pf.second.second << " with m == " << S_pf.second.first << "\n";
            }

            std::vector<mpz_class> initially_processed_bad_data(bad_data.size());

            divisibility_by_four_procession(current_S, bad_data, initially_processed_bad_data);

            std::vector<std::vector<mpz_class>> new_descendants;

            yield_descendants_from_processed_elements(current_S, preferred_elem_count_per_descendant, initially_processed_bad_data, new_descendants);

            std::cout << "Created number of new descendants == " << new_descendants.size() << " with preferred_elem_count_per_descendant == " << preferred_elem_count_per_descendant << "\n";

            const int new_S { current_S + 2 };
            int elem_ind { 1 };

            for (const std::vector<mpz_class> & cont: new_descendants) {
                if (new_S <= S_ub) {
                    std::vector<mpz_class> child_bad_data;
                    bad_list_by_epsilon_from_data(new_S, epsilon, cont, child_bad_data);
                    if (not child_bad_data.empty()) {
                        const mpz_class new_elem_count { child_bad_data.size() };
                        process_stack.push_back(std::make_pair(new_S, child_bad_data));
                        unprocessed_elem_count += new_elem_count;
                    } else {
                        const std::pair<mpz_class, mpr> descendant_max_freq_m_pair { bad_data_max_frequency(new_S, cont) };
                        std::cout << "Descendant at index == " << elem_ind << " did not contain any elements which violate the bound epsilon == " << epsilon << "; Maximum frequency of == " << descendant_max_freq_m_pair.second << " at m == " << descendant_max_freq_m_pair.first << " for S == " << new_S << "\n";
                    }
                } else {
                    current_max_depth = new_S;
                    std::cout << "Attempted to move to == " << current_max_depth << " which is beyond the maximum S_ub == " << S_ub << ". Cannot reliably determine whether all elements at depth == " << new_S << " are below the threshold epsilon == " << epsilon << "\n";
                    break;
                }
                ++elem_ind;
            }

            std::cout << "unprocessed_elem_count / unprocessed_elem_count_old == " << mpfr::mpreal(unprocessed_elem_count.get_mpz_t()) / mpfr::mpreal(unprocessed_elem_count_old.get_mpz_t()) << "\n";

            const auto iteration_end { std::chrono::high_resolution_clock::now() };

            const auto iteration_duration { std::chrono::duration_cast<std::chrono::milliseconds>(iteration_end - iteration_start) };

            std::cout << "Iteration (possible write not included) took == " << iteration_duration.count() << " milliseconds\n";

            ++iteration_counts;

            std::cout << "Current number of iteration counts == " << iteration_counts << "\n";

            std::cout << "END OF ITERATION\n-----------------------------------------------------\n";
        } else {
            running_low_on_time = true;
        }
    }

    std::cout << "Printing all gathered values of S\n-------------------------------------------------\n";

    for (const std::pair<int, std::pair<mpz_class, mpr>> & S_pf : S_values) {
            std::cout << "For S == " << S_pf.first << " current maximum frequency is == " << S_pf.second.second << " with m == " << S_pf.second.first << "\n";
    }

    std::cout << "Number of remaining unprocessed elements == " << unprocessed_elem_count << "\n";

    std::cout << "Maximum frequency number == " << max_frequency << " at S == " << max_frequency_S << " with m == " << max_frequency_m << "\n";
}

// search_library.cpp, lines 1294–1344
void continuation_block_search_by_names(const std::string & process_stack_address, const std::string & max_address, const ll & run_time_in_minutes) {

    const auto t1 { std::chrono::high_resolution_clock::now() };

    const int S_ub { 80 };

    int S { 0 };

    /*

    Right now the epsilon is hard coded to correspond to the epsilon used to generate a possible initial list of bad values

    Reason for hard coding is that this function should resumes after reading a particular process stack, which does not contain the epsilon value.

    */

    ld epsilon { 0.0001 };

    std::list<std::pair<int, std::vector<mpz_class>>> initial_data;

    std::cout << "Reading data\n";

    read_process_stack_and_S_from_file(initial_data, process_stack_address);

    std::cout << "Length of initial data == " << initial_data.size() << "\n";

    std::cout << "Cannot initialize maximum frequency from process stack; read the stack log for relevant information\n";

    const std::pair<mpz_class, mpr> pf { std::make_pair(0, 0)  };

    mpz_class max_frequency_m { pf.first };

    ld max_frequency { pf.second.toLDouble() };

    const std::string block_stack_tmp_out_name { "TMP_" + process_stack_address };

    const std::string block_max_tmp_out_name { "TMP_" + max_address };

    const auto t2 { std::chrono::high_resolution_clock::now() };

    const ll arbitrary_time_step { 5 };

    const ll initial_duration { std::chrono::duration_cast<std::chrono::minutes>(t2 - t1).count() + arbitrary_time_step };

    const ll remaining_time { run_time_in_minutes - initial_duration };

    process_bad_frequencies_up_to_S_ub(S_ub, epsilon, initial_data, max_frequency, S,
    max_frequency_m, process_stack_address, block_stack_tmp_out_name, max_address, block_max_tmp_out_name, remaining_time);

}
