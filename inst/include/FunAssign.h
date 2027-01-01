#pragma once

#include "cpp11/protect.hpp"
#include <limits>

inline void SetApplyFactor(SEXP vectorPass, SEXP Rv) {
    // Keep the attribute order that FUN sees in comboGeneral and permuteGeneral.
    Rf_setAttrib(vectorPass, R_LevelsSymbol, Rf_getAttrib(Rv, R_LevelsSymbol));
    Rf_setAttrib(vectorPass, R_ClassSymbol, Rf_getAttrib(Rv, R_ClassSymbol));
}

inline int ApplyValueLength(SEXP RFunVal) {
    // Rf_isVector accepts expressions, but vapply does not support them.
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

// commonType is the type of FUN.VALUE. NILSXP stores the entire return
// value in one list element. VECSXP unpacks it according to a list template.
void FunAssign(SEXP res, SEXP vectorPass, SEXP sexpFun,
               SEXP rho, int commonType, int commonLen,
               int count, int nRows);

void SetDims(SEXP RFunVal, SEXP res, int commonLen, int nRows);
