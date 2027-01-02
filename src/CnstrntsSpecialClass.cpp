#include "Constraints/CnstrntsSpecialClass.h"

CnstrntsSpecial::CnstrntsSpecial(
    SEXP Rv, int Rm, SEXP RcompRows, const std::vector<int> &bVec,
    const std::vector<int> &Rreps, const std::vector<int> &Rfreqs,
    const std::vector<int> &RvInt, const std::vector<double> &RvNum,
    VecType typePass, int RmaxThreads, SEXP RnumThreads, bool Rparallel,
    const PartDesign &Rpart, const std::vector<std::string> &RcompVec,
    std::vector<double> &RtarVals, std::vector<int> &RtarIntVals,
    std::vector<int> &RstartZ, const std::string &RmainFun,
    const std::string &RFunTest, funcPtr<double> RfunDbl,
    ConstraintType Rctype, int RstrtLen, int Rcap, bool RKeepRes,
    bool RnumUnknown, double RcnstrtRows, const mpz_class &RcnstrtRowsMpz
) : ComboRes(Rv, Rm, RcompRows, bVec, Rreps, Rfreqs, RvInt, RvNum, typePass,
             RmaxThreads, RnumThreads, Rparallel, Rpart, RcompVec, RtarVals,
             RtarIntVals, RstartZ, RmainFun, RFunTest, RfunDbl, Rctype,
             RstrtLen, Rcap, RKeepRes, RnumUnknown, RcnstrtRows,
             RcnstrtRowsMpz) {
    keepGoing = true;
    prevIterAvailable = false;
}

void CnstrntsSpecial::startOver() {
    matchCount = 0;
    keepGoing = true;
    exhaustionPending = false;
    Combo::startOver();
}

SEXP CnstrntsSpecial::nextIter() {

    if (CheckExhaustion()) {
        return R_NilValue;
    }

    cpp11::sexp res = ComboRes::nextNumIters(Rf_ScalarInteger(1));

    if (Rf_isNull(res)) {
        keepGoing = false;
        return res;
    } else {
        if (Rf_nrows(res)) {
            ++matchCount;
            Rf_setAttrib(res, R_DimSymbol, R_NilValue);
            return res;
        } else {
            keepGoing = false;
            return ToSeeLast();
        }
    }
}

SEXP CnstrntsSpecial::nextNumIters(SEXP RNum) {

    if (CheckExhaustion()) {
        return R_NilValue;
    }

    cpp11::sexp res = ComboRes::nextNumIters(RNum);

    if (Rf_isNull(res)) {
        keepGoing = false;
        return res;
    } else {
        int num;
        CppConvert::convertPrimitive(RNum, num, VecType::Integer,
                                       "The number of results");

        const int returned_nrows = Rf_nrows(res);

        if (returned_nrows) {
            const bool is_full = (num == returned_nrows);

            keepGoing = is_full;
            exhaustionPending = !is_full;

            matchCount += returned_nrows;
            return res;
        } else {
            keepGoing = false;
            return ToSeeLast();
        }
    }
}

SEXP CnstrntsSpecial::nextGather() {

    if (CheckExhaustion()) {
        return R_NilValue;
    }

    cpp11::sexp res = ComboRes::nextGather();
    keepGoing = false;

    if (Rf_isNull(res)) {
        return res;
    } else if (Rf_nrows(res)) {
        matchCount += Rf_nrows(res);
        exhaustionPending = true;
        return res;
    } else {
        return ToSeeLast();
    }
}

SEXP CnstrntsSpecial::currIter() {

    if (CheckExhaustion()) {
        return R_NilValue;
    }

    return ComboRes::currIter();
}

SEXP CnstrntsSpecial::summary() {
    cpp11::sexp res = Combo::summary();
    std::string desc(R_CHAR(STRING_ELT(VECTOR_ELT(res, 0), 0)));

    std::string val1 = (RTYPE == INTSXP) ?
                       std::to_string(tarIntVals.front()) :
                       std::to_string(tarVals.front());

    desc += " where the " + funTest + " is ";

    if (tarVals.size() == 2) {
        std::string val2 = (RTYPE == INTSXP) ?
                            std::to_string(tarIntVals.back()) :
                            std::to_string(tarVals.back());

        if (compVec.size() == 1) {
            desc += "between (" + compVec.front() +
                    ") " + val1 + " and " + val2;
        } else {
            desc += compVec.front() + " " + val1 +
                    " or " + compVec.back() + " " + val2;
        }
    } else {
        desc += compVec.front() + " " + val1;
    }

    // Even a GMP-sized candidate space can have just a few matches.
    const bool useGmp = cmp(matchCount, Significand53) > 0;
    SET_VECTOR_ELT(res, 0, Rf_mkString(desc.c_str()));
    SET_VECTOR_ELT(res, 1, CppConvert::GetCount(
        useGmp, matchCount, useGmp ? 0.0 : matchCount.get_d()
    ));
    SET_VECTOR_ELT(res, 2, Rf_ScalarReal(R_NaReal));
    SET_VECTOR_ELT(res, 3, Rf_ScalarReal(R_NaReal));
    return res;
}
