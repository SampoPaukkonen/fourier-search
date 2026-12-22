// New demonstration driver. The numerical and queue routines are in src/.
#include "search_library.h"
#include <omp.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <set>
#include <stdexcept>
#include <string_view>

namespace {
const mpz_class sample("24656612409362292590186");
constexpr int depth = 48;
constexpr ld epsilon = 1e-4L;
const Pending one_batch{{depth, {sample}}};
const std::string queue_file = "queue.csv", maximum_file = "best.csv";

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

// A deliberately independent reference. Follow each of the eight words literally.
ld direct_depth_three() {
    ld sum = 0;
    for (unsigned word = 0; word < 8; ++word) {
        ld y = 8.0L / 3, product = 1;
        for (int step = 0; step <= 3; ++step) {
            product *= std::abs(std::cos(std::numbers::pi_v<ld> * y));
            if (step < 3) y /= ((word >> step) & 1U) ? 3 : 2;
        }
        sum += product;
    }
    return sum / 8;
}

void investigate() {
    const auto tiny = frequency_per_S_and_m(3, mpz_class(1)).toLDouble();
    require(std::abs(tiny - direct_depth_three()) < 1e-12L, "Direct check failed.");
    std::cout << std::setprecision(12)
              << "S = 3, m = 1     " << tiny << "    matches the direct average over eight paths\n";
    const auto parent = frequency_per_S_and_m(depth, sample).toLDouble();
    require(std::abs(parent - 0.00010170554017387753L) < 1e-15L, "Archived point mismatch.");

    std::vector<mpz_class> residue(1);
    divisibility_by_four_procession(depth, {sample}, residue);
    std::vector<std::vector<mpz_class>> batches;
    yield_descendants_from_processed_elements(depth, 9, residue, batches);
    require(batches.size() == 1 && batches.at(0).size() == 9, "Unexpected batch size.");
    mpz_class period;
    mpz_ui_pow_ui(period.get_mpz_t(), 3, depth + 1);
    std::set<mpz_class> seen;
    ld largest = 0;
    for (const auto& x : batches.at(0)) {
        require(x > 0 && x < 9 * period && (4*x - sample) % period == 0,
                "Invalid lifted index.");
        require(seen.insert(x).second, "Repeated index.");
        const auto child = frequency_per_S_and_m(depth + 2, x).toLDouble();
        require(child > 0 && child <= epsilon, "An unexpected candidate survived.");
        largest = std::max(largest, child);
    }
    std::cout << "S = 48, m = " << sample << "    " << parent << '\n'
              << "S = 50, nine distinct descendants, largest value " << largest << '\n'
              << "No descendant exceeds 0.0001. The search stops here for this input.\n";
}

void checkpoint() {
    for (const auto& name : {queue_file, maximum_file, "TMP_" + queue_file, "TMP_" + maximum_file})
        require(!std::filesystem::exists(std::filesystem::symlink_status(name)),
                "Use an empty working directory. A demo file already exists.");
    const auto value = frequency_per_S_and_m(depth, sample).toLDouble();
    // With 24 minutes left, the historical loop saves before accepting more work.
    process_bad_frequencies_up_to_S_ub(80, epsilon, one_batch, value, depth, sample,
        queue_file, "TMP_" + queue_file, maximum_file, "TMP_" + maximum_file, 24);
}

void resume() {
    Pending loaded;
    read_process_stack_and_S_from_file(loaded, queue_file);
    require(loaded == one_batch, "Expected the exact one-row demo checkpoint.");
    continuation_block_search_by_names(queue_file, maximum_file, 60);
}
}

int main(int argc, char** argv) try {
    omp_set_dynamic(0);
    omp_set_max_active_levels(1);
    omp_set_num_threads(mpfr_buildopt_tls_p() ? std::min(4, omp_get_max_threads()) : 1);
    if (argc == 1) investigate();
    else if (argc == 2 && std::string_view(argv[1]) == "--checkpoint") checkpoint();
    else if (argc == 2 && std::string_view(argv[1]) == "--resume") resume();
    else throw std::runtime_error("Usage: fourier_demo [--checkpoint|--resume]");
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
