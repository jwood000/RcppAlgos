#pragma once

#include "NextComboSection.h"
#include "PopulateUtils.h"

template <typename T>
void CombinationsDistinct(T* mat, const std::vector<T> &v,
                          std::vector<int> &z, int n, int m, int nRows) {

    for (int count = 0, m1 = m - 1, nMinusM = n - m; count < nRows;) {
        for (int j = 0; j < m; ++j) {
            mat[MatrixOffset(count, j, nRows)] = v[z[j]];
        }

        if (++count == nRows) return;
        if (++z[m1] == n) {
            nextCombSec(z, m1, nMinusM);
        }
    }
}

template <typename typeMat, typename T>
void CombinationsDistinct(typeMat &mat, const std::vector<T> &v,
                          std::vector<int> &z, int n,
                          int m, int strt, int nRows) {

    for (int count = strt, m1 = m - 1, nMinusM = n - m; count < nRows;) {
        for (int j = 0; j < m; ++j) {
            mat(count, j) = v[z[j]];
        }

        if (++count == nRows) return;
        if (++z[m1] == n) {
            nextCombSec(z, m1, nMinusM);
        }
    }
}

void CombinationsDistinct(SEXP mat, SEXP v, std::vector<int> &z,
                          int n, int m, int nRows) {

    for (int count = 0, m1 = m - 1, nMinusM = n - m; count < nRows;) {
        for (int j = 0; j < m; ++j) {
            SET_STRING_ELT(mat, MatrixOffset(count, j, nRows),
                           STRING_ELT(v, z[j]));
        }

        if (++count == nRows) return;
        if (++z[m1] == n) {
            nextCombSec(z, m1, nMinusM);
        }
    }
}
