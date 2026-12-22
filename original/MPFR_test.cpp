#include <algorithm>
#include <iostream>
#include <fstream>
#include <filesystem>
#include <vector>
#include <cmath>
#include <map>
#include <stack>
#include <stdio.h>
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
#include <mpreal.h>
#include <gmpxx.h>



typedef mpfr::mpreal mpr;

typedef mpz_t mpz;



typedef unsigned long long ull;



const mpr pi2 { 2 * mpfr::const_pi() };

const std::string PROCESS_STACK_OUT_NAME { "process_stack.csv" };
const std::string MAX_FREQUENCY_OUT_NAME { "max_frequency.csv" };
const char DELIMITER { ',' };
const std::string PATHS_OUT_NAME { "paths.csv" };
const std::string INITIAL_BAD_DATA_OUT { "initial_bad_elements_with_epsilon_1e-4.csv" };
const std::string BAD_DATA { "bad_elements.csv" };
const std::string NEW_INITIAL_BAD_DATA_OUT { "initial_bad_elements_with_epsilon_1e-3.csv" };
const int MAX_PORTION_COUNT { 1000 };
const std::string INITIAL_BAD_DATA_OUT_BY_COUNT { "initial_bad_elements_" + std::to_string(MAX_PORTION_COUNT) + ".csv" };
const std::string PRINT_OUT_FILE { "print.txt" };
const std::string DATA_DIRECTORY_PATH { "./Data/" };




// void generate_values_to_list(const int & word_length, const int & k, const mpr & m, std::vector<std::vector<mpr>> & value_list) {


//     std::map<ull, mpz> modder_values;      
//     std::map<ull, mpz> pow_2_values;

//     for (ull count { 0 }; count <= word_length; ++count) {

//         const ull l { count };
//         const ull r { count + 1 };

//         if (not pow_2_values.contains(l)) {    
//             mpz_init(pow_2_values[l]);
//             mpz_ui_pow_ui(pow_2_values[l], 2, l);

//         }

//         if (not modder_values.contains(r)) {
//                 mpz_init(modder_values[r]);
//                 mpz_ui_pow_ui(modder_values[r], 3, r);
//         }       
//     }

//     mpz tmp;

//     mpz_init(tmp);

//     for (ull zeros { 0 }; zeros <= word_length; ++zeros) {

//         const ull l { k - zeros };

//         for (ull ones { 0 }; ones <= word_length - zeros; ++ones) {

//             const ull r { ones + 1 };

//             mpz_mod(tmp, m, modder_values[r]);

//             mpz_mul(tmp, tmp, pow_2_values[l]);

//             mpz_mod(tmp, tmp, modder_values[r]);

//             const mpr xi { mpfr::mpreal(mpfr::mpreal(tmp) * mpfr::pow(mpfr::mpreal(3), mpfr::mpreal(-r))) };

//             value_list[zeros][ones] = frequency_from_angle(xi);

//         }
//     }
    
//     mpz_clear(tmp);


//     for (ull i { 0 }; i <= word_length; ++i) {

//         mpz_clear(pow_2_values[i]);

//         mpz_clear(modder_values[i]);
//     }

// }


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

            std::cout << "count == " << count << ", pow_2_values[" << l << "] == ";
            mpz_out_str(nullptr, 10, pow_2_values[l].get_mpz_t());
            std::cout << "\n";
            

        }

        if (not modder_values.contains(r)) {
                mpz_ui_pow_ui(modder_values[r].get_mpz_t(), 3, r);
                std::cout << "count == " << count << ", modder_values[" << r << "] == ";
                mpz_out_str(nullptr, 10, modder_values[r].get_mpz_t());
                std::cout << "\n";
        }       
    }

    mpz_class tmp;

    for (int zeros { 0 }; zeros <= word_length; ++zeros) {

        const int l { k - zeros };

        for (int ones { 0 }; ones <= word_length - zeros; ++ones) {

            const int r { ones + 1 };

            std::cout << "(zeros, ones, l, r) == " << "(" << zeros << ", " << ones << ", " << l << ", " << r << ")\n"; 

            mpz_mod(tmp.get_mpz_t(), m.get_mpz_t(), modder_values[r].get_mpz_t());

            std::cout << "m % modder: ";
            mpz_out_str(nullptr, 10, m.get_mpz_t());
            std::cout << " % ";
            mpz_out_str(nullptr, 10, modder_values[r].get_mpz_t());
            std::cout << " == ";
            mpz_out_str(nullptr, 10, tmp.get_mpz_t());
            std::cout << "\n";

            std::cout << "m_mod * pow_2: ";
            mpz_out_str(nullptr, 10, tmp.get_mpz_t());
            std::cout << " * ";
            mpz_out_str(nullptr, 10, pow_2_values[l].get_mpz_t());
            std::cout << " == ";

            tmp *= pow_2_values[l];

            mpz_out_str(nullptr, 10, tmp.get_mpz_t());
            std::cout << "\n";

            std::cout << "Mhelp = (m_mod * pow_2) % modder: ";

            mpz_out_str(nullptr, 10, tmp.get_mpz_t());

            std::cout << " % ";

            mpz_out_str(nullptr, 10, modder_values[r].get_mpz_t());
            

            mpz_mod(tmp.get_mpz_t(), tmp.get_mpz_t(), modder_values[r].get_mpz_t());

            std::cout << " == ";
            mpz_out_str(nullptr, 10, tmp.get_mpz_t());
            std::cout << "\n";




            std::cout << "Mhelp / 3^r: ";

            std::cout << mpfr::mpreal(tmp.get_mpz_t()) << " * " << mpfr::pow(mpfr::mpreal(3), mpfr::mpreal(-r)) << " == " << mpfr::mpreal(mpfr::mpreal(tmp.get_mpz_t()) * mpfr::pow(mpfr::mpreal(3), mpfr::mpreal(-r))) << "\n";

            const mpr xi { mpfr::mpreal(mpfr::mpreal(tmp.get_mpz_t()) * mpfr::pow(mpfr::mpreal(3), mpfr::mpreal(-r))) };

            value_list[zeros][ones] = frequency_from_angle(xi);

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

        mpz_class m;

        mpz_ui_pow_ui(m.get_mpz_t(), 2, 62);


        int word_length { S + 1 };

        std::vector<std::vector<mpr>> value_list(word_length, std::vector<mpr>(word_length));

        generate_values_to_list(S, S, m, value_list);


        for (int i { 0 }; i < value_list.size(); ++i) {
                for (int j { 0 }; j < value_list.size() - i; ++j) {
                        std::cout << "(" << i << ", " << j << ") == " << value_list[i][j] << "\n";
                }
        }
       

        return 0;
}
