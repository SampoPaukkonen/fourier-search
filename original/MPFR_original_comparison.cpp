 #include <algorithm>
#include <iostream>
#include <fstream>
#include <filesystem>
#include <vector>
#include <cmath>
#include <complex>
#include <map>
#include <stack>
#include <numbers>
#include <omp.h>
#include <chrono>
#include <bitset>
#include <list>


typedef unsigned long long int ull;

typedef long double ld;

typedef std::complex<ld> complex;

constexpr ld pi2 { 2 * std::numbers::pi_v<ld> };

const std::string PROCESS_STACK_OUT_NAME { "process_stack.csv" };
const std::string MAX_COMPLEX_AND_ABS_OUT_NAME { "max_complex_and_abs.csv" };
constexpr char DELIMITER { ',' };
const std::string PATHS_OUT_NAME { "paths.csv" };
const std::string INITIAL_BAD_DATA_OUT { "initial_bad_elements_with_epsilon_1e-4.csv" };
const std::string BAD_DATA { "bad_elements.csv" };
const std::string NEW_INITIAL_BAD_DATA_OUT { "initial_bad_elements_with_epsilon_1e-3.csv" };
constexpr ull MAX_PORTION_COUNT { 1000 };
const std::string INITIAL_BAD_DATA_OUT_BY_COUNT { "initial_bad_elements_" + std::to_string(MAX_PORTION_COUNT) + ".csv" };
const std::string PRINT_OUT_FILE { "print.txt" };
const std::string DATA_DIRECTORY_PATH { "./Data/" };

const std::string DATA_CHILD_1_INPUT { "./Data/Child 1/epsilon=0.000100_1_child_of_S=22_with_bad_elements.csv" };
const std::string DATA_CHILD_2_INPUT { "./Data/Child 2/epsilon=0.000100_2_child_of_S=22_with_bad_elements.csv" };
const std::string DATA_CHILD_3_INPUT { "./Data/Child 3/epsilon=0.000100_3_child_of_S=22_with_bad_elements.csv" };
const std::string DATA_CHILD_4_INPUT { "./Data/Child 4/epsilon=0.000100_4_child_of_S=22_with_bad_elements.csv" };

const std::string DATA_CHILD_1_SEARCH_OUTPUT { "./Data/Child 1/search_output.txt" };
const std::string DATA_CHILD_2_SEARCH_OUTPUT { "./Data/Child 2/search_output.txt" };
const std::string DATA_CHILD_3_SEARCH_OUTPUT { "./Data/Child 3/search_output.txt" };
const std::string DATA_CHILD_4_SEARCH_OUTPUT { "./Data/Child 4/search_output.txt" };

const std::string DATA_CHILD_1_MAX_OUTPUT { "./Data/Child 1/max_complex_and_abs.csv" };
const std::string DATA_CHILD_2_MAX_OUTPUT { "./Data/Child 2/max_complex_and_abs.csv" };
const std::string DATA_CHILD_3_MAX_OUTPUT { "./Data/Child 3/max_complex_and_abs.csv" };
const std::string DATA_CHILD_4_MAX_OUTPUT { "./Data/Child 4/max_complex_and_abs.csv" };













// Helper function to create complex numbers from an angle
complex c(const ld & angle) {

    return complex((1 + std::cos(-pi2 * angle))/2, std::sin(-pi2 * angle)/2);
}


ull my_pow(const ull x, const ull n) {
    if (n == 0) return 1;
    ull u { my_pow(x, n/2) };
    u = u * u;
    if (n % 2 == 1) u = u * x;
    return u;
}

ull my_pow_mod(const ull x, const ull n, const ull modder) {
    if (n == 0) return 1 % modder;
    ull u { my_pow_mod(x, n/2, modder) };
    u = (u * u) % modder;
    if (n % 2 == 1) u = (u * x) % modder;
    return u;
}




// Mhelp = m * std::pow(2, -l) modulo std::pow(3, r)

// Replace m * std:(pow(2, -l) by Mhelp in the line below

// Function to get the complex number and its magnitude


/*
N.B. Due to problem specific reasons (c.f. the call in generate_values_to_list), the first argument
will always be non-positive. For this reason, -l is used in my_pow and my_pow_mod.
*/
std::pair<complex, ld> r_c(const int & l, const int & r, const ull & m) {

    const ull modder { my_pow(3, r) };

    std::cout << "modder: my_pow(3, " << r << ") == " << modder << "\n";

    const ull m_mod { m % modder };

    std::cout << "m_mod: " << m << " % " << modder << " == " << m_mod << "\n";

    // const ull pow_2 { my_pow_mod(2, -l, modder) };

    const ull pow_2 { my_pow(2, -l) };

    std::cout << "pow_2: my_pow_mod(2, " << -l << ", " << modder << ") == " << pow_2 << "\n";

    // const ull Mhelp { (pow_2 * m_mod) % modder };

    // const ull M_test_help { ((pow_2 % modder) * (m_mod % modder)) % modder };

    const ull Mhelp { ((pow_2 % modder) * (m_mod % modder)) % modder };

    std::cout << "Mhelp: " << pow_2 << " * " << m_mod << " % " << modder << " == " << Mhelp << "\n";

    // std::cout << "M_test_help: " << M_test_help << "\n";

    const ld xi { Mhelp * std::pow(3, -r) };

    std::cout << "xi: " << xi << "\n";

    std::cout << Mhelp << " * " << std::pow(3, -r) << " == " << xi << "\n";

    const complex z { c(xi) };

    const ld z_abs { std::abs(z) };

    return std::make_pair(z, z_abs);
}


void generate_values_to_list(const int & word_length, const int & k, const ull & m, std::vector<std::vector<std::pair<complex, ld>>> & value_list) {

    for (int zeros { 0 }; zeros <= word_length; ++zeros) {

        for (int ones { 0 }; ones <= word_length - zeros; ++ones) {

            std::cout << "(" << zeros << ", " << ones << ")\n";

            value_list[zeros][ones] = r_c(zeros - k, ones + 1, m);
        }
    }

}





int main() {

        // mpz a;

        // mpz_init_set_str (a, "3141592653589793238462643383279502884", 10);

        // mpz_out_str(nullptr, 10, a);

        // std::cout << "\n";

        // mpz_mul(a, a, a);

        // mpz_out_str(nullptr, 10, a);

        // std::cout << "\n";

        // mpz_clear(a);

        // std::map<int, mpz> modder_values;

        // std::map<int, mpz> m_mod_values;


        int S { 63 };

        ull m { 4611686018427387904 };

        int word_length { S + 1 };

        std::vector<std::vector<std::pair<complex, ld>>> value_list(word_length, std::vector<std::pair<complex, ld>>(word_length));

        generate_values_to_list(S, S, m, value_list);


        for (int i { 0 }; i < value_list.size(); ++i) {
                for (int j { 0 }; j < value_list.size() - i; ++j) {
                        std::cout << "(" << i << ", " << j << ") == " << value_list[i][j].second << "\n";
                }
        }
       

        return 0;
}
