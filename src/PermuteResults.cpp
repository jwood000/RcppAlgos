#include "Permutations/PermutationResults.h"
#include "PopulateUtils.h"
#include <algorithm>
#include <stdexcept>
#include <type_traits>

namespace {

    enum class Aggregate { Sum, Mean, Prod, Min, Max };

    // Follow the same left-to-right order as UserConstraintFuns.cpp.
    // The stride is the row count of the entire output matrix.
    // Each worker writes [first, end) and keeps the last row's indices.
    template <Aggregate fun, typename T>
    void WriteFullRows(T* mat, const std::vector<T> &v, int* z,
                       int m, std::size_t stride, std::size_t first,
                       std::size_t end) {

        constexpr bool isExtremum = fun == Aggregate::Min || fun == Aggregate::Max;

        for (std::size_t i = first; i < end; ++i) {
            T result = (fun == Aggregate::Prod) ? 1 : 0;

            // Keep the first value on ties, including +0 and -0.
            if (isExtremum) {
                result = v[z[0]];
                mat[i] = result;
            }

            for (int j = isExtremum ? 1 : 0; j < m; ++j) {
                const T value = v[z[j]];
                mat[MatrixOffset(i, j, stride)] = value;

                if (fun == Aggregate::Prod) {
                    result *= value;
                } else if (fun == Aggregate::Min) {
                    result = std::min(result, value);
                } else if (fun == Aggregate::Max) {
                    result = std::max(result, value);
                } else {
                    result += value;
                }
            }

            if (fun == Aggregate::Mean) result /= m;
            mat[MatrixOffset(i, m, stride)] = result;

            if (i + 1 < end) nextFullPerm(z, m - 1);
        }
    }

    // Resolve the operation once per worker, outside the row loop.
    template <typename T>
    void FullPermResults(T* mat, const std::vector<T> &v, int* z,
                         int m, std::size_t stride, std::size_t first,
                         std::size_t end, funcPtr<T> myFun) {

        if (myFun == GetFuncPtr<T>("sum")) {
            WriteFullRows<Aggregate::Sum>(mat, v, z, m, stride, first, end);
        } else if (myFun == GetFuncPtr<T>("mean")) {
            WriteFullRows<Aggregate::Mean>(mat, v, z, m, stride, first, end);
        } else if (myFun == GetFuncPtr<T>("prod")) {
            WriteFullRows<Aggregate::Prod>(mat, v, z, m, stride, first, end);
        } else if (myFun == GetFuncPtr<T>("min")) {
            WriteFullRows<Aggregate::Min>(mat, v, z, m, stride, first, end);
        } else if (myFun == GetFuncPtr<T>("max")) {
            WriteFullRows<Aggregate::Max>(mat, v, z, m, stride, first, end);
        } else {
            throw std::logic_error("Unknown permutation aggregate");
        }
    }
}

// Full integer permutations retain the cached aggregate. The remaining
// paths leave their last row for a separate write.
template <typename T>
void PermuteResDistinct(T* mat, const std::vector<T> &v,
                        std::vector<int> &z, std::size_t n, std::size_t m,
                        std::size_t nRows, const funcPtr<T> myFun) {

    if (std::is_floating_point<T>::value && m == n) {
        return FullPermResults(mat, v, z.data(), m, nRows, 0, nRows, myFun);
    }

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

    if (std::is_floating_point<T>::value && m == n) {
        return FullPermResults(mat.begin(), v, z.data(), m, mat.nrow(),
                               strt, nRows, myFun);
    }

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
    if (std::is_floating_point<T>::value && m == lenFreqs) {
        return FullPermResults(mat, v, z.data(), m, nRows, 0, nRows, myFun);
    }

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
    if (std::is_floating_point<T>::value && m == lenFreqs) {
        return FullPermResults(mat.begin(), v, z.data(), m, mat.nrow(),
                               strt, nRows, myFun);
    }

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
