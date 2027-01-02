#include "Partitions/NextComposition.h"
#include "RMatrix.h"

template <int one_or_zero, typename T>
int CompsGenRepCapped(T* mat, const std::vector<T> &v, std::vector<int> &z,
                      std::size_t width, std::size_t nRows) {

    if (!nRows) return 1;

    const int cap = v.size() - 1;

    // z already holds the first row. The capped step requires a successor,
    // and at width two stepping past the final row would access z[-1].
    for (std::size_t count = 0;;) {
        for (std::size_t k = 0; k < width; ++k) {
            mat[count + nRows * k] = v[z[k]];
        }

        if (++count == nRows) break;
        NextCompositionRep<one_or_zero>(z, width - 1, cap);
    }

    return 1;
}

template <int one_or_zero, typename T>
int CompsGenRep(T* mat, const std::vector<T> &v, std::vector<int> &z,
                std::size_t width, std::size_t nRows) {

    if (!nRows) return 1;

    for (std::size_t count = 0;;) {
        for (std::size_t k = 0; k < width; ++k) {
            mat[count + nRows * k] = v[z[k]];
        }

        if (++count == nRows) break;
        NextCompositionRep<one_or_zero>(z, width - 1);
    }

    return 1;
}

template <int one_or_zero, typename T>
int CompsGenRepCapped(RcppParallel::RMatrix<T> &mat, const std::vector<T> &v,
                      std::vector<int> &z, std::size_t strt,
                      std::size_t width, std::size_t nRows) {

    if (strt >= nRows) return 1;

    const int cap = v.size() - 1;

    // Each worker starts on its first row, just like the serial writer.
    for (std::size_t count = strt;;) {
        for (std::size_t k = 0; k < width; ++k) {
            mat(count, k) = v[z[k]];
        }

        if (++count == nRows) break;
        NextCompositionRep<one_or_zero>(z, width - 1, cap);
    }

    return 1;
}

template <int one_or_zero, typename T>
int CompsGenRep(RcppParallel::RMatrix<T> &mat, const std::vector<T> &v,
                std::vector<int> &z, std::size_t strt,
                std::size_t width, std::size_t nRows) {

    if (strt >= nRows) return 1;

    for (std::size_t count = strt;;) {
        for (std::size_t k = 0; k < width; ++k) {
            mat(count, k) = v[z[k]];
        }

        if (++count == nRows) break;
        NextCompositionRep<one_or_zero>(z, width - 1);
    }

    return 1;
}

template <int one_or_zero>
int CompsRep(int* mat, std::vector<int> &z,
             std::size_t width, std::size_t nRows) {

    if (!nRows) return 1;

    for (std::size_t count = 0;;) {
        for (std::size_t k = 0; k < width; ++k) {
            mat[count + nRows * k] = z[k];
        }

        if (++count == nRows) break;
        NextCompositionRep<one_or_zero>(z, width - 1);
    }

    return 1;
}

template <int one_or_zero>
int CompsRep(RcppParallel::RMatrix<int> &mat, std::vector<int> &z,
             std::size_t strt, std::size_t width, std::size_t nRows) {

    if (strt >= nRows) return 1;

    for (std::size_t count = strt;;) {
        for (std::size_t k = 0; k < width; ++k) {
            mat(count, k) = z[k];
        }

        if (++count == nRows) break;
        NextCompositionRep<one_or_zero>(z, width - 1);
    }

    return 1;
}

template int CompsGenRepCapped<0>(int*, const std::vector<int>&,
                                  std::vector<int>&, std::size_t, std::size_t);
template int CompsGenRepCapped<0>(double*, const std::vector<double>&,
                                  std::vector<int>&, std::size_t, std::size_t);
template int CompsGenRepCapped<1>(int*, const std::vector<int>&,
                                  std::vector<int>&, std::size_t, std::size_t);
template int CompsGenRepCapped<1>(double*, const std::vector<double>&,
                                  std::vector<int>&, std::size_t, std::size_t);

template int CompsGenRep<0>(int*, const std::vector<int>&,
                            std::vector<int>&, std::size_t, std::size_t);
template int CompsGenRep<0>(double*, const std::vector<double>&,
                            std::vector<int>&, std::size_t, std::size_t);
template int CompsGenRep<1>(int*, const std::vector<int>&,
                            std::vector<int>&, std::size_t, std::size_t);
template int CompsGenRep<1>(double*, const std::vector<double>&,
                            std::vector<int>&, std::size_t, std::size_t);

template int CompsGenRepCapped<0>(RcppParallel::RMatrix<int>&,
                                  const std::vector<int>&, std::vector<int>&,
                                  std::size_t, std::size_t, std::size_t);
template int CompsGenRepCapped<0>(RcppParallel::RMatrix<double>&,
                                  const std::vector<double>&, std::vector<int>&,
                                  std::size_t, std::size_t, std::size_t);
template int CompsGenRepCapped<1>(RcppParallel::RMatrix<int>&,
                                  const std::vector<int>&, std::vector<int>&,
                                  std::size_t, std::size_t, std::size_t);
template int CompsGenRepCapped<1>(RcppParallel::RMatrix<double>&,
                                  const std::vector<double>&, std::vector<int>&,
                                  std::size_t, std::size_t, std::size_t);

template int CompsGenRep<0>(RcppParallel::RMatrix<int>&,
                            const std::vector<int>&, std::vector<int>&,
                            std::size_t, std::size_t, std::size_t);
template int CompsGenRep<0>(RcppParallel::RMatrix<double>&,
                            const std::vector<double>&, std::vector<int>&,
                            std::size_t, std::size_t, std::size_t);
template int CompsGenRep<1>(RcppParallel::RMatrix<int>&,
                            const std::vector<int>&, std::vector<int>&,
                            std::size_t, std::size_t, std::size_t);
template int CompsGenRep<1>(RcppParallel::RMatrix<double>&,
                            const std::vector<double>&, std::vector<int>&,
                            std::size_t, std::size_t, std::size_t);

template int CompsRep<0>(int* mat, std::vector<int>&,
                         std::size_t, std::size_t);
template int CompsRep<1>(int* mat, std::vector<int>&,
                         std::size_t, std::size_t);

template int CompsRep<0>(RcppParallel::RMatrix<int>&, std::vector<int>&,
                         std::size_t, std::size_t, std::size_t);
template int CompsRep<1>(RcppParallel::RMatrix<int>&, std::vector<int>&,
                         std::size_t, std::size_t, std::size_t);
