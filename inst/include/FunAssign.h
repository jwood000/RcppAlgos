#pragma once

#include "cpp11/protect.hpp"
#include <limits>

inline int ApplyValueLength(SEXP RFunVal) {
    // Rf_isVector also accepts expressions, which would take the list branch.
    if (TYPEOF(RFunVal) == EXPRSXP) {
        cpp11::stop("'FUN.VALUE' of type 'expression' is not supported");
    }

    if (!Rf_isVector(RFunVal)) cpp11::stop("'FUN.VALUE' must be a vector");

    // Each result dimension must fit in int, even for a long result vector.
    const R_xlen_t len = Rf_xlength(RFunVal);
    if (len > std::numeric_limits<int>::max()) {
        cpp11::stop("'FUN.VALUE' length exceeds the maximum R dimension");
    }

    return static_cast<int>(len);
}

inline R_xlen_t ApplyResultSize(int nRows, int commonLen) {
    // Check before multiplying so this also works on short-vector builds.
    if (commonLen && nRows > R_XLEN_T_MAX / commonLen) {
        cpp11::stop("The requested result exceeds R's vector length limit");
    }

    return static_cast<R_xlen_t>(nRows) * commonLen;
}

void FunAssign(SEXP res, SEXP vectorPass, SEXP sexpFun,
               SEXP rho, int commonType, int commonLen,
               int count, int nRows, int retType);

void SetDims(SEXP RFunVal, SEXP res, int commonLen, int nRows);
