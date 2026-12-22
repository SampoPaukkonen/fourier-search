// New test harness. Only the two functions included below come from May 2024.
#include "search_library.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <omp.h>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace may {
using complex = std::complex<double>;
#include "../records/may-binary.inc"

using Entry = std::pair<complex, double>;

// Recreate the unhalved factors in the S = 3, m = 1 working note.
// Its complex root has unit phase. The later evaluator only uses magnitudes.
Entry factor(int l, int r) {
    if (l + r == 0) return {1, 1};
    const double y = std::ldexp(1., 3 - l) / std::pow(3., r + 1);
    const auto z = 1. + std::polar(1., -2 * std::numbers::pi * y);
    return {z, std::abs(z)};
}

// Shift the origin to each recorded state. The old binary implementation
// divides by 4^depth. The working note records the sums before that division.
Entry subtree(int l, int r, int depth) {
    if (depth == 0) return factor(l, r);
    std::vector<std::vector<Entry>> table(depth + 1);
    for (int i = 0; i <= depth; ++i)
        for (int j = 0; j <= depth - i; ++j)
            table[i].push_back(factor(l + i, r + j));
    auto [z, bound] = iterative_sum_product_binary(depth, table);
    const double scale = std::pow(4., depth);
    return {z * scale, bound * scale};
}

void replay(const char* note) {
    std::ifstream input(note);
    if (!input) throw std::runtime_error("Cannot read the May note.");
    std::string line;
    int checked = 0;
    for (int stop : {2, 3}) {
        const std::string heading = stop == 2 ? "Original output:"
                                              : "After changing stop_depth from S - 1 to S:";
        while (std::getline(input, line) && line != heading) {}
        if (line != heading || !std::getline(input, line) || !std::getline(input, line))
            throw std::runtime_error("Missing table in the May note.");
        for (int d = 0; d <= stop; ++d) {
            for (int l = 0; l <= d; ++l) {
                const int r = d - l;
                const auto [z, bound] = subtree(l, r, stop - d);
                std::ostringstream result;
                result << "Key: (" << d << ", " << l << ", " << r << ") Value: z == "
                       << z << " abs == " << bound;
                if (!std::getline(input, line)) throw std::runtime_error("Incomplete note.");
                if (line != result.str()) throw std::runtime_error(line + " differs from " + result.str());
                if (d == 0) std::cout << "Stop depth " << stop << "   " << result.str() << '\n';
                ++checked;
            }
        }
    }
    const double normalised = subtree(0, 0, 3).second / 128.;
    const auto current = frequency_per_S_and_m(3, mpz_class(1)).toLDouble();
    if (std::abs(normalised - current) > 1e-12L) throw std::runtime_error("Normalisation mismatch.");
    std::cout << checked << " rows match the two printed lists. Normalised control value "
              << std::setprecision(12) << current << '\n';
}
} // namespace may

// Compare the two initial domains with a single evaluator and a toy cutoff.
void compare_ranges() {
    ld small = 0, large = 0;
    std::vector<int> above;
    for (int m = 1; m < 27; ++m) {
        if (m % 3 == 0) continue;
        const ld f = frequency_per_S_and_m(2, mpz_class(m)).toLDouble();
        if (m < 9) small = std::max(small, f);
        large = std::max(large, f);
        if (f > 0.25L) above.push_back(m);
    }
    if (above != std::vector<int>{13, 14} ||
        std::abs(small - 0.245673026764L) > 1e-12L ||
        std::abs(large - 0.273136029600L) > 1e-12L)
        throw std::runtime_error("Unexpected maxima or surviving indices.");
    std::cout << std::setprecision(12) << "S = 2, excluding multiples of 3\n"
              << "m < 9    maximum " << small << "   no values above 0.25\n"
              << "m < 27   maximum " << large << "   m = 13 and 14 exceed 0.25\n";
}

int main(int argc, char** argv) try {
    omp_set_num_threads(1);
    if (argc == 1) compare_ranges();
    else if (argc == 2) may::replay(argv[1]);
    else throw std::runtime_error("Expected at most one path to the May note.");
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
