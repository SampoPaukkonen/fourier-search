// New regression driver for the saved decimal output.
#include "search_library.h"
#include <omp.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

int main(int argc, char** argv) try {
    if (argc != 2) throw std::runtime_error("Expected a CSV file.");
    omp_set_num_threads(mpfr_buildopt_tls_p() ? std::min(4, omp_get_max_threads()) : 1);
    std::ifstream input(argv[1]);
    std::string line;
    if (!std::getline(input, line) || line != "S,m,value")
        throw std::runtime_error("Expected S,m,value in the first row.");
    int count = 0;
    while (std::getline(input, line)) {
        std::istringstream row(line);
        std::string level, index, value;
        if (!std::getline(row, level, ',') || !std::getline(row, index, ',') ||
            !std::getline(row, value)) throw std::runtime_error("Bad CSV row.");
        const int S = std::stoi(level);
        if (S < 0 || S > 80) throw std::runtime_error("Unexpected depth.");
        const auto result = frequency_per_S_and_m(S, mpz_class(index, 10));
        std::ostringstream rounded;
        rounded << std::setprecision(6) << result.toLDouble();
        if (std::stold(rounded.str()) != std::stold(value))
            throw std::runtime_error("Mismatch at " + line + "  Computed " + rounded.str());
        ++count;
    }
    if (!input.eof() || count == 0) throw std::runtime_error("No complete input.");
    std::cout << count << " recorded values reproduced at six significant digits.\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
