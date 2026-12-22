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



const mpr pi2 { 2 * mpfr::const_pi() };

const std::string PROCESS_STACK_OUT_NAME { "process_stack.csv" };
const std::string MAX_FREQUENCY_OUT_NAME { "max_frequency.csv" };
const char DELIMITER { ',' };
const std::string PATHS_OUT_NAME { "paths.csv" };


const std::string TEST_OUT { "initial_bad_elements_with_epsilon_1.csv" };


const std::string INITIAL_BAD_DATA_OUT { "initial_bad_elements_with_epsilon_1e-4.csv" };
const std::string BAD_DATA { "bad_elements.csv" };
const std::string NEW_INITIAL_BAD_DATA_OUT { "initial_bad_elements_with_epsilon_1e-3.csv" };
const int MAX_PORTION_COUNT { 1000 };
const std::string INITIAL_BAD_DATA_OUT_BY_COUNT { "initial_bad_elements_" + std::to_string(MAX_PORTION_COUNT) + ".csv" };
const std::string PRINT_OUT_FILE { "print.txt" };
const std::string DATA_DIRECTORY_PATH { "./Data/" };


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

            mpz_mod(tmp.get_mpz_t(), m.get_mpz_t(), modder_values[r].get_mpz_t());

            tmp *= pow_2_values[l];
            
            mpz_mod(tmp.get_mpz_t(), tmp.get_mpz_t(), modder_values[r].get_mpz_t());

            const mpr xi { mpfr::mpreal(mpfr::mpreal(tmp.get_mpz_t()) * mpfr::pow(mpfr::mpreal(3), mpfr::mpreal(-r))) };

            value_list[zeros][ones] = frequency_from_angle(xi);

        }
    }

}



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

bool computed_frequency_comparison(const std::pair<mpz_class, mpr> & a, const std::pair<mpz_class, mpr> & b) {

    return a.second < b.second;

}


int get_max_thread_count() {

    int thread_count { 1 };

    #pragma omp parallel
    {
     thread_count = omp_get_num_threads();
    }

    return thread_count;
}

mpz_class largest_multiple(const int & S, const int & j_0, const int & b) {

    mpz_class tmp_1, tmp_2, tmp_3, tmp_4;

    mpz_ui_pow_ui(tmp_1.get_mpz_t(), 3, S);

    mpz_ui_pow_ui(tmp_2.get_mpz_t(), 2, S - j_0);

    tmp_3 = b;

    tmp_4 = 6;

    return (tmp_1 * tmp_2 - tmp_3) / tmp_4;

}

mpz_class largest_multiple_of_3(const int & S, const int & b) {

    mpz_class tmp_1, tmp_2, tmp_3;

    mpz_ui_pow_ui(tmp_1.get_mpz_t(), 3, S);

    tmp_2 = b;

    tmp_3 = 3;

    return (tmp_1 - tmp_2) / tmp_3;

}

ul largest_multiple_of_3_ul(const int & S, const int & b) {

    return ( std::pow(3, S) - b ) / 3;

}


mpr frequency_per_S_and_m(const int & S, const mpz_class & m) {

    const int word_length { S + 1};

    std::vector<std::vector<mpr>> value_list(word_length, std::vector<mpr>(word_length));

    generate_values_to_list(S, S, m, value_list);

    return { iterative_sum_product(S, value_list) };
}


/*

NOTE: generate_initial_bad_list_by_epsilon is meant to be used only up to an integer range representable with the type unsigned long, so about 2^(32) 

In practise this means that S can be theoretically most about 20 (32*log_3(2) \approx 20.19), but maybe 18 is a safer alternative

*/

/*When we are computing values of |m2^S/3|_S, the integer values m should be from the range 1 to 3^{S+1} since the map x mapsto |x2^S/3|_S has a period of 3^{S+1}*/

/*Right now we want to explicitly study the values |m2^S/3|_S and that is why such shortcuts are utilized.*/

void generate_initial_bad_list_by_epsilon(const int & S, const ld & epsilon,  std::vector<mpz_class> & initial_bad_elems) {

    const int multiplier { 3 };

    const int word_length { S + 1 };

    const ul power_of_three { S + 1 };

    const ul max_multiple { largest_multiple_of_3_ul(power_of_three, 2) };

    const int thread_count { get_max_thread_count() };

    std::vector<std::vector<mpz_class>> thread_computed_bad_elements(thread_count);

    #pragma omp parallel for
    for (ul k = 0; k <= max_multiple; ++k) {
        for (int b = 1; b <= 2; ++b) {
            const mpz_class m { multiplier * k + b};
            const int thread_ind { omp_get_thread_num() };
            std::vector<std::vector<mpr>> value_list(word_length, std::vector<mpr>(word_length));

            generate_values_to_list(S, S, m, value_list);
            const mpr frequency { iterative_sum_product(S, value_list) };
            if (frequency > epsilon) {
                thread_computed_bad_elements[thread_ind].push_back(m);
            }
        }
    }
    for (const std::vector<mpz_class> & cont: thread_computed_bad_elements) {
        std::copy(cont.begin(), cont.end(), std::back_inserter(initial_bad_elems));
    }
}

void write_S_epsilon_and_bad_data(const int & S, const ld & epsilon, const std::vector<mpz_class> bad_elements, const std::string & address) {
    std::ofstream out(address);

    out << S << DELIMITER << epsilon;

    for (ull i { 0 }; i < bad_elements.size(); ++i) {
        const mpz_class e { bad_elements[i] };
        out << DELIMITER << e;

    }

    out.close();

}

void write_initial_S_epsilon_and_bad_data_up_to_count(const int & S, const ld & epsilon, const std::vector<mpz_class> bad_elements) {
    std::ofstream out(INITIAL_BAD_DATA_OUT_BY_COUNT);

    out << S << DELIMITER << epsilon;

    int counter { MAX_PORTION_COUNT };

     for (ull i { 0 }; i < bad_elements.size(); ++i) {

        if (counter == 0) {
            break;
        }

        const mpz_class e { bad_elements[i] };
        out << DELIMITER << e;
        --counter;

    }

    out.close();

}

void read_initial_S_epsilon_and_bad_data(int & dst_S, ld & dst_epsilon, std::vector<mpz_class> & dst_data) {

    std::cout << "Before reading size of dst_data == " << dst_data.size() << "\n";

    std::fstream in(INITIAL_BAD_DATA_OUT);
    std::string line;
    std::string col;

    std::getline(in, line);
    std::stringstream ss(line);

    std::getline(ss, col, DELIMITER);
    dst_S = std::stoi(col);

    std::getline(ss, col, DELIMITER);
    dst_epsilon = std::stold(col);


    while(std::getline(ss, col, DELIMITER)) {
        mpz_class val { col };
        dst_data.push_back(val);
    }
    
    in.close();

    std::cout << "After reading size of dst_data == " << dst_data.size() << "\n";

}

void read_S_epsilon_and_bad_data(int & dst_S, ld & dst_epsilon, std::vector<mpz_class> & dst_data, const std::string & read_address) {

    std::cout << "Before reading size of dst_data == " << dst_data.size() << "\n";

    std::fstream in(read_address);
    std::string line;
    std::string col;

    std::getline(in, line);
    std::stringstream ss(line);

    std::getline(ss, col, DELIMITER);
    dst_S = std::stoi(col);

    std::getline(ss, col, DELIMITER);
    dst_epsilon = std::stold(col);

    while(std::getline(ss, col, DELIMITER)) {
        mpz_class val { col };
        dst_data.push_back(val);
    }

    in.close();

    std::cout << "After reading size of dst_data == " << dst_data.size() << "\n";

}

void read_portion_of_initial_S_epsilon_and_bad_data(int & dst_S, ld & dst_epsilon, std::vector<mpz_class> & dst_data) {

    std::cout << "Before reading size of dst_data == " << dst_data.size() << "\n";

    std::fstream in(INITIAL_BAD_DATA_OUT_BY_COUNT);
    std::string line;
    std::string col;

    std::getline(in, line);
    std::stringstream ss(line);

    std::getline(ss, col, DELIMITER);
    dst_S = std::stoi(col);

    std::getline(ss, col, DELIMITER);
    dst_epsilon = std::stold(col);

    while(std::getline(ss, col, DELIMITER)) {
        mpz_class val { col };
        dst_data.push_back(val);
    }

    in.close();

    std::cout << "After reading size of dst_data == " << dst_data.size() << "\n";

}


void bad_list_by_epsilon_from_data(const int & S, const ld & epsilon, const std::vector<mpz_class> & src, std::vector<mpz_class> & dst) {

    const mpz_class multiplier { 3 };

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


void process_bad_elements(const int & S, const std::vector<mpz_class> & src, std::vector<mpz_class> & dst) {

    const int lb { 0 };
    const int ub { 8 };

    const ull N { src.size() };

    mpz_class adder;

    mpz_ui_pow_ui(adder.get_mpz_t(), 3, S);
    
    for (int l { lb }; l <= ub; ++l) {

        const mpz_class new_add { l * adder };
        
        #pragma omp parallel for
        for (ull i = 0; i < N; ++i) {
            dst[l * N + i] = src[i] + new_add;
        }
    }
}



/*
It is assumed that dst is assumed that dst is initialized with four empty vectors.*/
/*

TODO: Implement possible checks to check the size of dst since gmp works only up to unsigned long of standard C++ types

*/
void divide_processed_bad_elements(const int & S, const std::vector<mpz_class> & src, std::vector<std::vector<mpz_class>> & dst) {    
    
    ul modder { dst.size() };

    for (ull i { 0 }; i < src.size(); ++i) {
        
        mpz_class e { src[i] };

        mpz_class mod_e;

        mpz_mod_ui(mod_e.get_mpz_t(), e.get_mpz_t(), modder);

        dst[mpz_get_ui(mod_e.get_mpz_t())].push_back(e);
    }

    const int next_S { S + 2 };

    mpz_class adder;

    mpz_ui_pow_ui(adder.get_mpz_t(), 3, next_S);

    for (ul k { 1 }; k <= dst.size(); ++k) {

        const ul ind { k % modder };

        const mpz_class new_add { (modder - k) * adder };
        
        #pragma omp parallel for
        for (ull i = 0; i < dst[ind].size(); ++i) {

            dst[ind][i] = (dst[ind][i] + new_add) / 4;

        }
    }
}

/*Right now we are studying the specific values of |m2^S/3|_S with 1 <= m <= 3^{S+1}, so that is why adder is defined with S + 1*/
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

/*Here it is known that there can be up to nine possible descendant of a given source node*/

/*Right now we are studying the specific values of |m2^S/3|_S with 1 <= m <= 3^{S+1}, so that is why adder is defined with S + 1*/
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





void modify_the_processed_bad_elements_in_place(const int & S, std::vector<mpz_class> & data, const ul & residue_class_count) {

    mpz_class adder;

    const int next_S { S + 2 };

    mpz_ui_pow_ui(adder.get_mpz_t(), 3, next_S);    
    
    #pragma omp parallel for
    for (ull i = 0; i < data.size(); ++i) {
        
        const mpz_class e { data[i] };

        mpz_class mod_e;

        mpz_mod_ui(mod_e.get_mpz_t(), e.get_mpz_t(), residue_class_count);

        const mpz_class new_add { mod_e * adder };

        data[i] = (e + new_add) / 4;
    }
}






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

    for (ull i { 0 }; i < thread_count; ++i) {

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



void generate_initial_processed_list_of_bad_frequencies(const int & S, const ld & epsilon, std::vector<std::vector<mpz_class>> & new_residue_data, const mpz_class & residue_class_count, const ull & process_iterations) {

    std::vector<mpz_class> initial_bad_elems;
    generate_initial_bad_list_by_epsilon(S, epsilon, initial_bad_elems);

    if (initial_bad_elems.empty()) {
        std::cout << "For S == " << S << ", epsilon == " << epsilon << " the initially generated list of bad elements was empty\n";
        return;
    }

    std::vector<mpz_class> processed_bad_elements(initial_bad_elems.size() * process_iterations);

    process_bad_elements(S, initial_bad_elems, processed_bad_elements);

    divide_processed_bad_elements(S, processed_bad_elements, new_residue_data);

}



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


void make_pairs_from_non_empty_kv_pairs(const std::map<int, std::vector<mpz_class>> & src_map, std::vector<std::pair<int, std::vector<mpz_class>>> & dst) {

    for (const auto & [k, v]: src_map) {
        if (not v.empty()) {
            dst.push_back(std::make_pair(k, v));
        }
    }
}

bool stack_element_comparison(const std::pair<int, std::vector<mpz_class>> & a, const std::pair<int, std::vector<mpz_class>> & b) {
    return (a.first < b.first) or (a.first == b.first and a.second.size() >= b.second.size());
}

void reorder_process_stack_from_file_by_S(const std::string & read_address, const ull & max_elems_per_S, const std::string & write_address, const std::string & tmp_stack_designated_name) {
    std::fstream in(read_address);
    std::string line;
    std::string col;
    std::map<int, std::vector<mpz_class>> S_elems {};

    std::vector<std::pair<int, std::vector<mpz_class>>> S_elems_pairs {};

    while(std::getline(in, line)) {
        std::stringstream ss(line);
        std::getline(ss, col, DELIMITER);

        const int S { std::stoi(col) };

        if (not S_elems.contains(S)) {
            S_elems.insert({S, {}});
        }

        while(std::getline(ss, col, DELIMITER)) {
            mpz_class val { col };
            S_elems[S].push_back(val);
            if (S_elems[S].size() == max_elems_per_S) {
                S_elems_pairs.push_back(std::make_pair(S, S_elems[S]));
                S_elems[S].clear();
            }
        }
    }
    in.close();

    make_pairs_from_non_empty_kv_pairs(S_elems, S_elems_pairs);

    std::sort(S_elems_pairs.begin(), S_elems_pairs.end(), stack_element_comparison);

    std::list<std::pair<int, std::vector<mpz_class>>> stack_list(S_elems_pairs.begin(), S_elems_pairs.end());

    write_process_stack(stack_list, write_address, tmp_stack_designated_name);
}

void reorder_process_stack_of_block(const int & block_value) {

    const std::string block_stack_read_name { "PROCESS_STACK_OF_BLOCK" + std::to_string(block_value) + ".csv" };

    const std::string block_stack_tmp_out_name { "TMP_PROCESS_STACK_OF_BLOCK" + std::to_string(block_value) + ".csv" };

    const ull max_elemets_per_S { 1000000 };

    reorder_process_stack_from_file_by_S(block_stack_read_name, max_elemets_per_S, block_stack_read_name, block_stack_tmp_out_name);

}



void analyze_process_stack_file(const std::string & read_address) {
    std::fstream in(read_address);
    std::string line;
    std::string col;
    std::map<int, ull> S_elems {};

    while(std::getline(in, line)) {
        std::stringstream ss(line);
        std::getline(ss, col, DELIMITER);

        const int S { std::stoi(col) };

        if (not S_elems.contains(S)) {
            S_elems.insert({S, 0});
        }

        ull counter { 0 };
        while(std::getline(ss, col, DELIMITER)) {
            ++counter;
        }
        S_elems[S] += counter;
    }
    in.close();

    for (const auto & [k, v]: S_elems) {
        std::cout << "For S == " << k << " there are in total == " << v << " number of elements in the process stack with name == " << read_address << "\n";
    }

}


/*
NOTE!!! When reading/writing data to a file you have to make sure that you have a correct stdin/stdout function
Right now this fuction uses the stoi-function, which is a priori unlikely to work well with the extended numerical types
as it returns an unsigned long long.
*/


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


/*TODO:
 * 1.) Move the initial_bad_data etc. step to a new function which executes all the steps of Lauritz's optimization and returns the newly obtained non-empty lists
 * 2.) Add the newly created non-empty lists to the process_stack of this function and execute rest of the function (assuming that we obtained at least one non-empty list) as is
*/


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

    const ld max_f { max_frequency.toLDouble() };

    std::cout << "Maximum frequency number == " << max_frequency << " at S == " << max_frequency_S << " with m == " << max_frequency_m << "\n";
}



/*NOTE: The for loop will likely have to be changed to a while loop if the range of values for k gets too large since the for loop does not play well with type mpr iterable*/

/*This function can only be used up to the numerical limits of unsigned long, or about up to 2^(32). In terms of S this means that S can be at most 18 for safe computations

Theoretical limit is 20 as 32_log_3(2) \approx 20.19 */

void max_frequency_finder(const int & S) {

    const int multiplier { 3 };

    const int word_length { S + 1};

    const ul max_multiple { largest_multiple_of_3_ul(S, 2) };

    std::cout << "max_multiple == " << max_multiple << "\n";

    const int thread_count { get_max_thread_count() };

    std::vector<std::pair<mpz_class, mpr>> thread_computed_frequency(thread_count);

    #pragma omp parallel for
    for (ul k = 0 ; k <= max_multiple; ++k) {
        for (int b = 1; b <= 2; ++b) {

            mpz_class m { multiplier * k + b};
            int thread_ind { omp_get_thread_num() };
            std::vector<std::vector<mpr>> value_list(word_length, std::vector<mpr>(word_length));

            generate_values_to_list(S, S, m, value_list);
            const mpr new_frequency { iterative_sum_product(S, value_list) };

            const std::pair<mpz_class, mpr> new_m_and_frequency { std::make_pair(m, new_frequency) };

            std::pair<mpz_class, mpr> & tp {thread_computed_frequency[thread_ind]};

            update_max_frequency_and_m(tp.second, tp.first, new_m_and_frequency);
        }
    }

    std::cout << "For S == " << S << ":\n";

    std::cout << "------------------------------\n";

    std::sort(thread_computed_frequency.begin(), thread_computed_frequency.end(), computed_frequency_comparison);

    const std::pair<mpz_class, mpr> & tp { thread_computed_frequency.back() };

    std::cout << "Maximum frequency: " << tp.second << " with m == " << tp.first << "\n";

    std::cout << "------------------------------\n";
}


void search_0() {

    const int S { 4 };

    ld epsilon { 1 };

    std::vector<mpz_class> data;

    generate_initial_bad_list_by_epsilon(S, epsilon, data);

    write_S_epsilon_and_bad_data(S, epsilon, data, TEST_OUT);
}


void divide_data(const std::string & address, const ull & divisor) {
    std::cout << "Given address == " << address << "\n";
    std::fstream count_in(address);
    std::string line;
    std::string col;

    ull row_count { 0 };
    while(std::getline(count_in, line)) {
        ++row_count;
    }

    count_in.close();

    const ull n { row_count / divisor };
    const ull r { row_count % divisor}; 

    std::cout << "Row_count == " << row_count << "\n";
    std::cout << "Number of elements in each of the == " << divisor << " new proper blocks == " << n << " number of elements in the last remainder block == " << r << "\n";


    std::fstream modify_in(address);

    std::list<std::pair<int, std::vector<mpz_class>>> current_stack;
    ull current_block_count { 1 };
    while(std::getline(modify_in, line)) {
        std::stringstream ss(line);

    ull block_count { total_elem_count / divisor };
    ull remaining_elements { total_elem_count % divisor };
    const int S { std::stoi(col) }; 

    std::cout << "block_count == " << block_count << "\n";

    std::cout << "remaining_elements == " << remaining_elements << "\n";

    while(std::getline(process_ss, col, DELIMITER)) {
        mpz_class val { col };
        elems.push_back(val);
        ++current_elem_count;
        if (current_elem_count == block_count) {
            const std::string block_name { "BLOCK_" + std::to_string(current_block) + "_OF_" + address };
            write_S_epsilon_and_bad_data(dst_S, dst_epsilon, elems, block_name);
            elems.clear();
            ++current_block;
            current_elem_count = 0;
            std::cout << "reseting element count\n";
        }
    }
    modify_in.close();

    if (elems.size() > 0) {
        const std::string block_name { "BLOCK_" + std::to_string(current_block) + "_OF_" + address };
        write_S_epsilon_and_bad_data(dst_S, dst_epsilon, elems, block_name);
    }

}

void initial_block_search(const int & block_value, const ll & run_time_in_minutes) {

    const auto t1 { std::chrono::high_resolution_clock::now() };

    const int S_ub { 80 };

    int S { 0 };
    ld epsilon { 0 };

    const std::string block_name { "BLOCK_" + std::to_string(block_value) + "_OF_" + INITIAL_BAD_DATA_OUT };

    std::vector<mpz_class> data;

    std::cout << "Starting to read data\n";

    read_S_epsilon_and_bad_data(S, epsilon, data, block_name);

    std::cout << "Data read to read data\n";

    std::cout << "Starting to compute max frequency\n";

    const std::pair<mpz_class, mpr> pf { bad_data_max_frequency(S, data)  };

    std::cout << "Max frequency computed\n";

    mpz_class max_frequency_m { pf.first };

    ld max_frequency { pf.second.toLDouble() };

    std::list<std::pair<int, std::vector<mpz_class>>>  initial_data;
    initial_data.push_front(std::make_pair(S, data));

    const std::string block_stack_out_name { "PROCESS_STACK_OF_BLOCK" + std::to_string(block_value) + ".csv" };

    const std::string block_stack_tmp_out_name { "TMP_PROCESS_STACK_OF_BLOCK" + std::to_string(block_value) + ".csv" };

    const std::string block_max_out_name { "MAX_OF_BLOCK_" + std::to_string(block_value) + ".csv"};
    
    const std::string block_max_tmp_out_name { "TMP_MAX_OF_BLOCK_" + std::to_string(block_value) + ".csv"};

    const auto t2 { std::chrono::high_resolution_clock::now() };

    const ll arbitrary_time_step { 5 };

    const ll initial_duration { std::chrono::duration_cast<std::chrono::minutes>(t2 - t1).count() + arbitrary_time_step };

    const ll remaining_time { run_time_in_minutes - initial_duration };

    process_bad_frequencies_up_to_S_ub(S_ub, epsilon, initial_data, max_frequency, S,
    max_frequency_m, block_stack_out_name, block_stack_tmp_out_name, block_max_out_name, block_max_tmp_out_name, remaining_time);


}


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

void continuation_block_search(const int & block_value, const ll & run_time_in_minutes) {

    const auto t1 { std::chrono::high_resolution_clock::now() };

    const int S_ub { 80 };

    int S { 0 };

    /*
    
    Right now the epsilon is hard coded to correspond to the epsilon used to generate a possible initial list of bad values

    Reason for hard coding is that this function should resumes after reading a particular process stack, which does not contain the epsilon value.

    */

    ld epsilon { 0.0001 };

    const std::string process_stack_name { "PROCESS_STACK_OF_BLOCK" + std::to_string(block_value) + ".csv" };

    std::list<std::pair<int, std::vector<mpz_class>>> initial_data;

    std::cout << "Reading data\n";

    read_process_stack_and_S_from_file(initial_data, process_stack_name);

    std::cout << "Cannot initialize maximum frequency from process stack; read the stack log for relevant information\n";

    const std::pair<mpz_class, mpr> pf { std::make_pair(0, 0)  };

    mpz_class max_frequency_m { pf.first };

    ld max_frequency { pf.second.toLDouble() };

    const std::string block_stack_out_name { "PROCESS_STACK_OF_BLOCK" + std::to_string(block_value) + ".csv" };

    const std::string block_stack_tmp_out_name { "TMP_PROCESS_STACK_OF_BLOCK" + std::to_string(block_value) + ".csv" };

    const std::string block_max_out_name { "MAX_OF_BLOCK_" + std::to_string(block_value) + ".csv"};

    const std::string block_max_tmp_out_name { "TMP_MAX_OF_BLOCK_" + std::to_string(block_value) + ".csv"};

    const auto t2 { std::chrono::high_resolution_clock::now() };

    const ll arbitrary_time_step { 5 };

    const ll initial_duration { std::chrono::duration_cast<std::chrono::minutes>(t2 - t1).count() + arbitrary_time_step };

    const ll remaining_time { run_time_in_minutes - initial_duration };

    process_bad_frequencies_up_to_S_ub(S_ub, epsilon, initial_data, max_frequency, S,
    max_frequency_m, block_stack_out_name, block_stack_tmp_out_name, block_max_out_name, block_max_tmp_out_name, remaining_time);


}


void analyze_process_stack_of_block(const int & block_value) {
        const std::string block_stack_out_name { "PROCESS_STACK_OF_BLOCK" + std::to_string(block_value) + ".csv" };                   
        analyze_process_stack_file(block_stack_out_name);
}


void search_2() {

        auto whole_start = std::chrono::steady_clock::now();
        for (int S { 1 };  S <= 15; ++S) {
            std::cout << "NEW ITERATION\n";
            auto start = std::chrono::steady_clock::now();
            
            max_frequency_finder(S);

            auto end = std::chrono::steady_clock::now();

            std::cout << "For S == " << S << " computations took: " << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count() << " milliseconds\n";
            std::cout << "-------------------------------------------------------------------------------------------------------\n";
        }
        auto whole_end = std::chrono::steady_clock::now();
        std::cout << "END OF COMPUTATION\n";
        std::cout << "Whole computations for all values of S took: " << std::chrono::duration_cast<std::chrono::milliseconds>(whole_end - whole_start).count() << " milliseconds\n";
        std::cout << "-------------------------------------------------------------------------------------------------------\n";

}
