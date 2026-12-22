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
    //initial_block_search(1, 2880);
    continuation_block_search(1, 2880);
    return 0;
}
