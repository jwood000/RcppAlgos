#pragma once

#include "cpp11/protect.hpp"
#include <cstddef>
#include <limits>
#include <vector>

inline int CartesianColumnCount(R_xlen_t size) {
    if (size < 1 || size > std::numeric_limits<int>::max()) {
        cpp11::stop("Invalid number of Cartesian input pools");
    }

    return static_cast<int>(size);
}

// Every pool shares the same flat index space, including mixed-type grids.
inline int AddCartesianPoolLength(int total, R_xlen_t length) {
    if (length > std::numeric_limits<int>::max() - total) {
        cpp11::stop("The combined length of Cartesian input pools exceeds %d",
                    std::numeric_limits<int>::max());
    }

    return total + static_cast<int>(length);
}

// Each dimension fits in int, but the row-major offsets may not.
inline std::size_t CartesianIndexSize(std::size_t rows, std::size_t cols) {
    if (cols && rows > std::vector<int>().max_size() / cols) {
        cpp11::stop("The Cartesian data frame index is too large");
    }

    return rows * cols;
}
