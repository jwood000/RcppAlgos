#pragma once

#include <cstddef>
#include <vector>

// Both matrix dimensions fit in int, but the column-major offset may not.
// Widen the operands before multiplying, even for character matrices.
constexpr std::size_t MatrixOffset(std::size_t row, std::size_t col,
                                   std::size_t nRows) {
    return row + col * nRows;
}

// For choose(30, 15) rows, addition crosses INT_MAX in column 13
// and multiplication alone crosses it in column 14 (zero-based).
static_assert(MatrixOffset(155117519, 13, 155117520) == 2171645279ULL,
              "Matrix row addition must use a wide offset");
static_assert(MatrixOffset(0, 14, 155117520) == 2171645280ULL,
              "Matrix column multiplication must use a wide offset");
static_assert(sizeof(std::size_t) < 8 ||
              MatrixOffset(0, 100000, 50000) == 5000000000ULL,
              "Matrix offsets must support more than 32 bits");

template <typename T>
void PopulateVector(const std::vector<T> &v,
                    std::vector<T> &cnstrntVec,
                    std::vector<int> &z, std::size_t &count,
                    std::size_t m, std::size_t nRows, bool IsComb);

template <typename T>
void PopulateMatrix(T* mat, const std::vector<T> &v,
                    std::vector<int> &z, std::size_t &count,
                    std::size_t m, std::size_t nRows, bool IsComb);
