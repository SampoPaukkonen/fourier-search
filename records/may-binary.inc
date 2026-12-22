std::pair<int, int> zeros_and_one_in_k_bits(const int & src, const int & len) {

    int zeros { 0 };

    int ones { 0 };

    for (int shift { 0 }; shift <= len - 1; ++shift ) {

        if (src & (1 << shift)) {

            ++ones;
        }
        else {

            ++zeros;
        }
    }
    return {zeros, ones};
}

// Iterative function to calculate sum product
std::pair<complex, double> iterative_sum_product_binary(const int & S, const std::vector<std::vector<std::pair<complex, double>>> & value_list) {


    // The map to store computed values

    int last_upper { (1 << ( S - 1)) - 1};

    //std::vector<std::vector<std::tuple<complex, double>>> computed_values(S + 1, std::vector<std::tuple<complex, double>>(last_upper + 1));
    std::vector<std::tuple<complex, double>> computed_values(last_upper + 1);



    // z, |w|, depth, node

    // Precompute parents of the leaf nodes

    for (int m { 0 }; m <= last_upper; ++m) {

        int l { 2 * m };

        int r { 2 * m + 1};

        int parent { m };

        auto [l_zeros, l_ones] { zeros_and_one_in_k_bits(l, S) };

        auto [r_zeros, r_ones] { std::make_pair(l_zeros - 1, l_ones + 1)};

        auto [parent_zeros, parent_ones] { std::make_pair(l_zeros - 1, l_ones)};

        auto [l_z, l_abs] { value_list[l_zeros][l_ones] };

        auto [r_z, r_abs] { value_list[r_zeros][r_ones] };

        auto [parent_z, parent_abs] { value_list[parent_zeros][parent_ones] };

        computed_values[m] = { parent_z * (l_z + r_z), parent_abs * (l_abs + r_abs)};

    }

    for (int depth { S - 1}; depth >= 1; --depth) {

        int upper { (1 << ( depth - 1)) - 1 };

        for (int m { 0 }; m <= upper; ++m) {

            int l { 2 * m };

            int r { 2 * m + 1};

            int parent { m };

            auto [parent_zeros, parent_ones] { zeros_and_one_in_k_bits(parent, depth - 1)};

            auto [l_z, l_abs] { computed_values[l] };

            auto [r_z, r_abs] { computed_values[r] };

            auto [parent_z, parent_abs] { value_list[parent_zeros][parent_ones] };

            computed_values[m] = { parent_z * (l_z + r_z), parent_abs * (l_abs + r_abs)};

        }
    }


    const double div { std::pow(4, S) };

    auto [z, z_abs] { computed_values[0] };

    return {z / div, z_abs / div};

}
