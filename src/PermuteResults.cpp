#include "Permutations/PermutationResults.h"

// Both loops leave the last row for a separate write. A one-row range
// skips both loops and never asks for a successor.
// Full permutations reuse the first aggregate up to that last row.
// Floating-point rounding can depend on the order of the values.
template <typename T>
void PermuteResDistinct(T* mat, const std::vector<T> &v,
                        std::vector<int> &z, std::size_t n, std::size_t m,
                        std::size_t nRows, const funcPtr<T> myFun) {

    std::vector<T> vPass(m);
    int* const arrPerm = z.data();

    if (m == n && nRows > 1) {
        for (std::size_t j = 0; j < m; ++j) {
            vPass[j] = v[arrPerm[j]];
        }

        const auto myRes = myFun(vPass, m);

        for (std::size_t count = 0, numR1 = nRows - 1,
             maxInd = n - 1; count < numR1; ++count) {

            for (std::size_t j = 0; j < m; ++j) {
                mat[count + nRows * j] = v[arrPerm[j]];
            }

            mat[count + nRows * m] = myRes;
            nextFullPerm(arrPerm, maxInd);
        }
    } else {
        for (std::size_t count = 0, numR1 = nRows - 1, lastCol = m - 1,
             maxInd = n - 1; count < numR1; ++count) {

            for (std::size_t j = 0; j < m; ++j) {
                vPass[j] = v[arrPerm[j]];
                mat[count + nRows * j] = vPass[j];
            }

            mat[count + nRows * m] = myFun(vPass, m);
            nextPartialPerm(arrPerm, lastCol, maxInd);
        }
    }

    // Get last permutation
    for (std::size_t j = 0; j < m; ++j) {
        vPass[j] = v[arrPerm[j]];
        mat[nRows - 1L + nRows * j] = vPass[j];
    }

    mat[nRows - 1L + nRows * m] = myFun(vPass, m);
}

template <typename T>
void PermuteResDistinct(RcppParallel::RMatrix<T> &mat,
                        const std::vector<T> &v, std::vector<int> &z,
                        std::size_t n, std::size_t m, std::size_t strt,
                        std::size_t nRows, const funcPtr<T> myFun) {

    std::vector<T> vPass(m);
    int* const arrPerm = z.data();

    if (m == n && strt + 1 < nRows) {
        for (std::size_t j = 0; j < m; ++j) {
            vPass[j] = v[arrPerm[j]];
        }

        const auto myRes = myFun(vPass, m);

        for (std::size_t count = strt, numR1 = nRows - 1,
             maxInd = n - 1; count < numR1; ++count) {

            for (std::size_t j = 0; j < m; ++j) {
                mat(count, j) = v[arrPerm[j]];
            }

            mat(count, m) = myRes;
            nextFullPerm(arrPerm, maxInd);
        }
    } else {
        for (std::size_t count = strt, numR1 = nRows - 1, lastCol = m - 1,
             maxInd = n - 1; count < numR1; ++count) {

            for (std::size_t j = 0; j < m; ++j) {
                vPass[j] = v[arrPerm[j]];
                mat(count, j) = vPass[j];
            }

            mat(count, m) = myFun(vPass, m);
            nextPartialPerm(arrPerm, lastCol, maxInd);
        }
    }

    // Get last permutation
    for (std::size_t j = 0; j < m; ++j) {
        vPass[j] = v[arrPerm[j]];
        mat(nRows - 1L, j) = vPass[j];
    }

    mat(nRows - 1L, m) = myFun(vPass, m);
}

template <typename T>
void PermuteResRep(T* mat, const std::vector<T> &v,
                   std::vector<int> &z, std::size_t n, std::size_t m,
                   std::size_t nRows, const funcPtr<T> myFun) {

    std::vector<T> vPass(m);

    for (std::size_t count = 0, maxInd = n - 1,
         lastCol = m - 1; count < nRows; ++count) {

        for (std::size_t j = 0; j < m; ++j) {
            vPass[j] = v[z[j]];
            mat[count + nRows * j] = vPass[j];
        }

        mat[count + nRows * m] = myFun(vPass, m);

        if (count + 1 < nRows) NextSecRep(z, maxInd, lastCol);
    }
}

template <typename T>
void PermuteResRep(RcppParallel::RMatrix<T> &mat,
                   const std::vector<T> &v,
                   std::vector<int> &z, std::size_t n,
                   std::size_t m, std::size_t strt,
                   std::size_t nRows, const funcPtr<T> myFun) {

    std::vector<T> vPass(m);

    for (std::size_t count = strt, maxInd = n - 1,
         lastCol = m - 1; count < nRows; ++count) {

        for (std::size_t j = 0; j < m; ++j) {
            vPass[j] = v[z[j]];
            mat(count, j) = vPass[j];
        }

        mat(count, m) = myFun(vPass, m);

        if (count + 1 < nRows) NextSecRep(z, maxInd, lastCol);
    }
}

template <typename T>
void MultisetPermRes(T* mat, const std::vector<T> &v,
                     std::vector<int> &z, std::size_t n, std::size_t m,
                     std::size_t nRows, const std::vector<int> &freqs,
                     const funcPtr<T> myFun) {

    const std::size_t lenFreqs = freqs.size();
    std::vector<T> vPass(m);
    int* const arrPerm = z.data();

    if (m == lenFreqs && nRows > 1) {
        for (std::size_t j = 0; j < m; ++j) {
            vPass[j] = v[arrPerm[j]];
        }

        const auto myRes = myFun(vPass, m);

        for (std::size_t count = 0, numR1 = nRows - 1,
             maxInd = lenFreqs - 1; count < numR1; ++count) {

            for (std::size_t j = 0; j < m; ++j) {
                mat[count + j * nRows] = v[arrPerm[j]];
            }

            mat[count + m * nRows] = myRes;
            nextFullPerm(arrPerm, maxInd);
        }
    } else {
        for (std::size_t count = 0, numR1 = nRows - 1, lastCol = m - 1,
             maxInd = lenFreqs - 1; count < numR1; ++count) {

            for (std::size_t j = 0; j < m; ++j) {
                vPass[j] = v[arrPerm[j]];
                mat[count + j * nRows] = vPass[j];
            }

            mat[count + m * nRows] = myFun(vPass, m);
            nextPartialPerm(arrPerm, lastCol, maxInd);
        }
    }

    // Get last permutation
    for (std::size_t j = 0; j < m; ++j) {
        vPass[j] = v[arrPerm[j]];
        mat[nRows - 1 + j * nRows] = vPass[j];
    }

    mat[nRows - 1 + m * nRows] = myFun(vPass, m);
}

template <typename T>
void MultisetPermRes(RcppParallel::RMatrix<T> &mat, const std::vector<T> &v,
                     std::vector<int> &z, std::size_t n, std::size_t m,
                     std::size_t strt, std::size_t nRows,
                     const std::vector<int> &freqs, const funcPtr<T> myFun) {

    const std::size_t lenFreqs = freqs.size();
    std::vector<T> vPass(m);
    int* const arrPerm = z.data();

    if (m == lenFreqs && strt + 1 < nRows) {
        for (std::size_t j = 0; j < m; ++j) {
            vPass[j] = v[arrPerm[j]];
        }

        const auto myRes = myFun(vPass, m);

        for (std::size_t count = strt, numR1 = nRows - 1,
             maxInd = lenFreqs - 1; count < numR1; ++count) {

            for (std::size_t j = 0; j < m; ++j) {
                mat(count, j) = v[arrPerm[j]];
            }

            mat(count, m) = myRes;
            nextFullPerm(arrPerm, maxInd);
        }
    } else {
        for (std::size_t count = strt, numR1 = nRows - 1, lastCol = m - 1,
             maxInd = lenFreqs - 1; count < numR1; ++count) {

            for (std::size_t j = 0; j < m; ++j) {
                vPass[j] = v[arrPerm[j]];
                mat(count, j) = vPass[j];
            }

            mat(count, m) = myFun(vPass, m);
            nextPartialPerm(arrPerm, lastCol, maxInd);
        }
    }

    // Get last permutation
    for (std::size_t j = 0; j < m; ++j) {
        vPass[j] = v[arrPerm[j]];
        mat(nRows - 1, j) = vPass[j];
    }

    mat(nRows - 1, m) = myFun(vPass, m);
}

template void PermuteResDistinct(int*, const std::vector<int>&,
                                 std::vector<int>&, std::size_t, std::size_t,
                                 std::size_t, const funcPtr<int>);
template void PermuteResDistinct(double*, const std::vector<double>&,
                                 std::vector<int>&, std::size_t, std::size_t,
                                 std::size_t, const funcPtr<double>);
template void PermuteResDistinct(RcppParallel::RMatrix<int>&,
                                 const std::vector<int>&, std::vector<int>&,
                                 std::size_t, std::size_t, std::size_t,
                                 std::size_t, const funcPtr<int>);
template void PermuteResDistinct(RcppParallel::RMatrix<double>&,
                                 const std::vector<double>&,
                                 std::vector<int>&, std::size_t,
                                 std::size_t, std::size_t,
                                 std::size_t, const funcPtr<double>);

template void PermuteResRep(int*, const std::vector<int>&, std::vector<int>&,
                            std::size_t, std::size_t, std::size_t,
                            const funcPtr<int>);
template void PermuteResRep(double*, const std::vector<double>&,
                            std::vector<int>&, std::size_t, std::size_t,
                            std::size_t, const funcPtr<double>);
template void PermuteResRep(RcppParallel::RMatrix<int>&,
                            const std::vector<int>&,
                            std::vector<int>&, std::size_t, std::size_t,
                            std::size_t, std::size_t, const funcPtr<int>);
template void PermuteResRep(RcppParallel::RMatrix<double>&,
                            const std::vector<double>&,
                            std::vector<int>&, std::size_t, std::size_t,
                            std::size_t, std::size_t, const funcPtr<double>);

template void MultisetPermRes(int*, const std::vector<int>&,
                              std::vector<int>&, std::size_t,
                              std::size_t, std::size_t,
                              const std::vector<int>&, const funcPtr<int>);
template void MultisetPermRes(double*, const std::vector<double>&,
                              std::vector<int>&, std::size_t,
                              std::size_t, std::size_t,
                              const std::vector<int>&,
                              const funcPtr<double>);
template void MultisetPermRes(RcppParallel::RMatrix<int>&,
                              const std::vector<int>&,
                              std::vector<int>&, std::size_t,
                              std::size_t, std::size_t, std::size_t,
                              const std::vector<int>&, const funcPtr<int>);
template void MultisetPermRes(RcppParallel::RMatrix<double>&,
                              const std::vector<double>&,
                              std::vector<int>&, std::size_t,
                              std::size_t, std::size_t, std::size_t,
                              const std::vector<int>&, const funcPtr<double>);
