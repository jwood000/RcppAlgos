#include "Constraints/ConstraintsGeneral.h"
#include "Constraints/ConstraintsSpecial.h"
#include "Constraints/ConstraintsUtils.h"
#include "Partitions/PartitionsManager.h"
#include "Partitions/PartitionsUtils.h"
#include "Partitions/ThreadSafeParts.h"
#include "CombinatoricsResGlue.h"

namespace {
    // Standard rows contain the parts themselves. For a source starting
    // at zero they are also valid indices, so the general writers can
    // fill double matrices directly for the types they support.
    bool CanMapStandardParts(const PartDesign &part) {
        return part.includeZero && (
            IsCompDistinct(part.ptype) ||
            part.ptype == PartitionType::CompRepZero ||
            part.ptype == PartitionType::DistinctMZ ||
            part.ptype == PartitionType::PrmDstPartMZ ||
            part.ptype == PartitionType::LengthOne
        );
    }
}

template <typename T>
void ConstraintsVector(
    const std::vector<int> &freqs, std::vector<T> &cnstrntVec,
    std::vector<T> &resVec, std::vector<T> &v, std::vector<T> &tarVals,
    const std::vector<std::string> &compVec, std::vector<int> &Reps,
    const std::string &mainFun, const std::string &funTest,
    std::vector<int> &z, ConstraintType ctype, PartitionType ptype,
    double lower, mpz_class &lowerMpz, int n, int maxRows, int width,
    int nThreads, bool IsComb, bool IsRep, bool IsMult, bool bUpper,
    bool xtraCol, bool IsGmp, bool useRangeSemantics
) {

    if (ctype == ConstraintType::General ||
        ctype == ConstraintType::PartitionEsque) {
        ConstraintsGeneral(v, Reps, compVec, cnstrntVec, resVec,
                           tarVals, mainFun, funTest, maxRows, n, width,
                           IsRep, IsComb, IsMult, bUpper, xtraCol, ctype);
    } else if (ctype == ConstraintType::SpecialCnstrnt) {
        ConstraintsSpecial(v, tarVals, compVec, Reps, freqs, cnstrntVec,
                           resVec, mainFun, z, lower, lowerMpz, n, width,
                           maxRows, nThreads, IsRep, xtraCol, IsComb,
                           IsMult, IsGmp, useRangeSemantics);

        // Mean filters compare sums against scaled limits. Convert only
        // the saved sums after collecting the matches from all workers.
        if (xtraCol && funTest == "mean") {
            for (auto &value : resVec) value /= width;
        }
    } else {
        PartsGenManager(cnstrntVec, v, Reps, z, width, maxRows, ptype);
    }
}

SEXP ConstraintsReturn(
    const std::vector<int> &freqs, std::vector<double> &vNum,
    std::vector<int> &vInt, std::vector<int> &Reps,
    std::vector<double> &tarVals, std::vector<int> &tarIntVals,
    std::vector<int> &z, const std::vector<std::string> &compVec,
    const std::string &mainFun, const std::string &funTest,
    const PartDesign &part, VecType myType, ConstraintType ctype,
    double userNum, double lower, mpz_class &lowerMpz, int n, int m,
    int nRows, int nThreads, double strt, bool IsComb, bool IsRep,
    bool IsMult, bool bUpper, bool xtraCol, bool numUnknown,
    int strtLen, int cap, bool IsGmp, bool useRangeSemantics
) {

    const int lastElem = n - 1;
    const int width    = (part.isPart) ? part.width : m;
    const int lastCol  = width - 1;
    const int nCols    = (xtraCol) ? width + 1 : width;
    const bool convertStandard = myType == VecType::Numeric &&
        ctype == ConstraintType::PartStandard && !CanMapStandardParts(part);

    if (part.isPart && !part.solnExist) {
        if (myType == VecType::Integer) {
            cpp11::sexp res = Rf_allocMatrix(INTSXP, 0, nCols);
            return res;
        } else {
            cpp11::sexp res = Rf_allocMatrix(REALSXP, 0, nCols);
            return res;
        }
    } else if (myType == VecType::Integer && numUnknown) {
        std::vector<int> cnstrntVec;
        std::vector<int> resVec;
        const double vecMax = std::floor(cnstrntVec.max_size() / width);
        const double upperBound = std::min(vecMax, dblIntMax);
        const int maxRows = std::min(upperBound, userNum);

        ConstraintsVector(freqs, cnstrntVec, resVec, vInt, tarIntVals,
                          compVec, Reps, mainFun, funTest, z, ctype,
                          part.ptype, lower, lowerMpz, n, maxRows, width,
                          nThreads, IsComb, IsRep, IsMult, bUpper,
                          xtraCol, IsGmp, useRangeSemantics);

        const std::size_t vecLen = cnstrntVec.size();
        const std::size_t numResult = vecLen / width;

        cpp11::sexp res = Rf_allocMatrix(INTSXP, numResult, nCols);
        int* matInt = INTEGER(res);

        VectorToMatrix(cnstrntVec, resVec, matInt,
                       part.target, numResult, width,
                       upperBound, xtraCol, part.isPart);
        return res;
    } else if (numUnknown) {
        std::vector<double> cnstrntVec;
        std::vector<double> resVec;

        const double vecMax = std::floor(cnstrntVec.max_size() / width);
        const double upperBound = std::min(vecMax, dblIntMax);
        const int maxRows = std::min(upperBound, userNum);

        ConstraintsVector(freqs, cnstrntVec, resVec, vNum, tarVals,
                          compVec, Reps, mainFun, funTest, z, ctype,
                          part.ptype, lower, lowerMpz, n, maxRows, width,
                          nThreads, IsComb, IsRep, IsMult, bUpper,
                          xtraCol, IsGmp, useRangeSemantics);

        const std::size_t vecLen = cnstrntVec.size();
        const std::size_t numResult = vecLen / width;

        cpp11::sexp res = Rf_allocMatrix(REALSXP, numResult, nCols);
        double* matDbl = REAL(res);

        VectorToMatrix(cnstrntVec, resVec, matDbl,
                       part.target, numResult, width,
                       upperBound, xtraCol, part.isPart);
        return res;
    } else if (myType == VecType::Integer || convertStandard) {
        cpp11::sexp res = Rf_allocMatrix(INTSXP, nRows, nCols);
        int* matInt = INTEGER(res);

        if (ctype == ConstraintType::PartStandard) {
            StandardPartitions(
                matInt, z, part.ptype, lower, lowerMpz, nCols, width, nRows,
                nThreads, lastCol, lastElem, part.mapTar, part.mapIncZero,
                strtLen, cap, IsGmp, IsComb, part.includeZero, part.isComp,
                part.maxZeros
            );
        } else {
            GeneralPartitions(matInt, vInt, Reps, z, part, lower, lowerMpz,
                              nCols, nRows, nThreads, lastCol, lastElem,
                              strtLen, cap, IsComb);
        }

        if (xtraCol) AddResultToParts(matInt, part.target, nRows, width);
        if (convertStandard) {
            return cpp11::safe[Rf_coerceVector](res, REALSXP);
        }
        return res;
    } else {
        cpp11::sexp res = Rf_allocMatrix(REALSXP, nRows, nCols);
        double* matDbl = REAL(res);

        GeneralPartitions(matDbl, vNum, Reps, z, part, lower, lowerMpz,
                          nCols, nRows, nThreads, lastCol, lastElem,
                          strtLen, cap, IsComb);

        if (xtraCol) AddResultToParts(matDbl, part.target, nRows, width);
        return res;
    }
}

SEXP GetConstraints(
    const PartDesign &part, const std::vector<std::string> &compVec,
    const std::vector<int> &freqs, std::vector<int> &myReps,
    std::vector<double> &vNum, std::vector<int> &vInt,
    std::vector<double> &tarVals, std::vector<int> &tarIntVals,
    std::vector<int> &startZ, const std::string &mainFun,
    const std::string &funTest, funcPtr<double> funDbl, double lower,
    mpz_class &lowerMpz, double userNum, ConstraintType ctype, VecType myType,
    int nThreads, int nRows, int n, int strtLen, int cap, int m,
    bool IsComb, bool Parallel, bool IsGmp, bool IsRep, bool IsMult,
    bool bUpper, bool KeepRes, bool numUnknown, bool useRangeSemantics
) {

    if (ctype == ConstraintType::NoConstraint) {
        const int nCols = m + 1;

        if (myType == VecType::Integer) {
            if (!CheckIsInteger(funTest, n, m, vNum, vNum, funDbl,
                                false, IsRep, IsMult)) {
                myType = VecType::Numeric;
            }
        }

        if (myType == VecType::Integer) {
            const funcPtr<int> funInt = GetFuncPtr<int>(mainFun);
            cpp11::sexp res = Rf_allocMatrix(INTSXP, nRows, nCols);
            int* matInt = INTEGER(res);

            ResultsMain(matInt, vInt, funInt, n, m, IsComb, Parallel,
                        IsRep, IsMult, IsGmp, freqs, startZ, myReps,
                        lower, lowerMpz, nRows, nThreads);

            return res;
        } else {
            cpp11::sexp res = Rf_allocMatrix(REALSXP, nRows, nCols);
            double* matNum = REAL(res);

            ResultsMain(matNum, vNum, funDbl, n, m, IsComb, Parallel,
                        IsRep, IsMult, IsGmp, freqs, startZ, myReps,
                        lower, lowerMpz, nRows, nThreads);

            return res;
        }
    } else {
        return ConstraintsReturn(
            freqs, vNum, vInt, myReps, tarVals, tarIntVals, startZ, compVec,
            mainFun, funTest, part, myType, ctype, userNum, lower, lowerMpz,
            n, m, nRows, nThreads, lower, IsComb, IsRep, IsMult, bUpper,
            KeepRes, numUnknown, strtLen, cap, IsGmp, useRangeSemantics
        );
    }
}
