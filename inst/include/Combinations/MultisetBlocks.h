#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <vector>

// Each value with positive frequency f contributes 1 + x + ... + x^f.
// The coefficient of x^k counts the ways to fill k places. Remove the
// current value before querying the blocks for its feasible multiplicities.
template <typename T>
class MultisetBlocks {
    std::uint64_t available;
    std::vector<T> ways;

    // Selecting k copies and omitting available - k copies are equivalent.
    // Neither number increases as we fix the multiplicity of each value.
    std::size_t Degree(int k) const {
        return std::min<std::uint64_t>(k, available - k);
    }

    // Multiply by 1 + x + ... + x^f. Descending order keeps the previous
    // coefficients intact until they leave the window.
    void Add(std::size_t f, std::size_t top) {
        T windowSum = 0;

        for (std::size_t j = top - std::min(f, top); j < top; ++j) {
            windowSum += ways[j];
        }

        for (std::size_t j = top; j > 0; --j) {
            ways[j] += windowSum;
            windowSum -= ways[j - 1];
            if (j > f) windowSum += ways[j - f - 1];
        }
    }

public:
    MultisetBlocks(const std::vector<int> &Reps, int m) :
        available(std::accumulate(Reps.begin(), Reps.end(), std::uint64_t(0))),
        ways(Degree(m) + 1) {

        // The full product is symmetric and unimodal. Through Degree(m)
        // each partial coefficient is bounded by the full count at m.
        ways[0] = 1;
        std::size_t top = 0;

        for (std::size_t f : Reps) {
            top = std::min(top + f, ways.size() - 1);
            Add(f, top);
        }
    }

    // If A = B (1 + x + ... + x^f), recover B[j] by subtracting the
    // previous f coefficients of B from A[j], this time in ascending order.
    void Remove(std::size_t f, int remaining) {
        const std::size_t top = Degree(remaining);
        available -= f;
        T windowSum = 0;

        for (std::size_t j = 1; j <= top; ++j) {
            if (j > f) windowSum -= ways[j - f - 1];
            windowSum += ways[j - 1];
            ways[j] -= windowSum;
        }
    }

    const T &operator[](int remaining) const {
        return ways[Degree(remaining)];
    }
};
