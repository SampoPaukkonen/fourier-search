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

#include "search_library.h"

int main() {
    const std::string process_stack_address { "BLOCK_2_OF_PROCESS_STACK_OF_BLOCK14.csv" };
    const std::string max_address { "MAX_OF_BLOCK_2_OF_PROCESS_STACK_OF_BLOCK14.csv" };  
    continuation_block_search_by_names(process_stack_address, max_address, 2880);
    return 0;
}
