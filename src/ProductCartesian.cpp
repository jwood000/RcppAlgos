#include "Cartesian/GetProduct.h"

[[cpp11::register]]
SEXP ExpandGridCpp(
    cpp11::list RList, SEXP Rlow, SEXP Rhigh, SEXP RNumThreads,
    SEXP RmaxThreads, bool IsSample, SEXP RindexVec, SEXP RmySeed,
    SEXP RNumSamp, SEXP baseSample, SEXP RNamed, SEXP myEnv, bool Force_DF
) {

    bool IsNamed  = (IsSample) ?
        CppConvert::convertFlag(RNamed, "namedSample") : false;

    const int nCols = CartesianColumnCount(RList.size());
    std::vector<int> starts(nCols);
    std::vector<int> typeCheck(N_TYPES, 0);

    std::vector<int> IsFactor(nCols);
    std::vector<int> lenGrps(nCols);
    const int sumLength = CartesianInitialPrep(
        RList, IsFactor, lenGrps, starts, nCols
    );

    cpp11::writable::strings charVec(sumLength);
    std::vector<Rcomplex> cmplxVec(sumLength);
    std::vector<Rbyte> rawVec(sumLength);
    std::vector<double> dblVec(sumLength);
    std::vector<int> intVec(sumLength);
    std::vector<int> boolVec(sumLength);

    VecType myType = VecType::Integer;
    bool IsDF = true;

    ProductPrepare(
        RList, IsFactor, lenGrps, starts, charVec, cmplxVec, rawVec,
        dblVec, intVec, boolVec, typeCheck, myType, nCols, IsDF
    );

    IsDF = IsDF || Force_DF;

    int nRows = 0;
    int nThreads = 1;
    int maxThreads = 1;

    CppConvert::convertPrimitive(RmaxThreads, maxThreads,
                                 VecType::Integer, "maxThreads");

    // A product that overflows double before a later empty pool would give
    // Inf * 0 and pass NaN to the integer row-count conversion.
    const bool empty =
        std::find(lenGrps.begin(), lenGrps.end(), 0) != lenGrps.end();
    const double computedRows = empty ? 0 : CartesianCount(lenGrps);

    const bool IsGmp = !std::isfinite(computedRows) ||
        (IsSample ? computedRows > SampleLimit : computedRows > Significand53);

    mpz_class computedRowsMpz;

    if (IsGmp) {
        CartesianCountGmp(computedRowsMpz, lenGrps);
    }

    double lower = 0;
    bool Parallel = false;

    mpz_class lowerMpz;
    mpz_class upperMpz;

    if (!IsSample) {
        double upper = 0;
        bool bLower = false;
        bool bUpper = false;

        SetBounds(Rlow, Rhigh, IsGmp, bLower, bUpper, lower, upper,
                  lowerMpz, upperMpz, computedRowsMpz, computedRows);

        double userNumRows = 0;

        SetNumResults(
            IsGmp, bUpper, true, upperMpz, lowerMpz, lower, upper,
            computedRows, computedRowsMpz, nRows, userNumRows
        );
    }

    int sampSize;
    std::vector<double> mySample;

    if (IsSample) {
        SetRandomSample(RindexVec, RNumSamp, sampSize, IsGmp,
                        computedRows, mySample, baseSample, myEnv);
    }

    const int bigSampSize = (IsSample && IsGmp) ? sampSize : 1;
    std::vector<mpz_class> myBigSamp(bigSampSize);

    if (IsSample) {
        SetRandomSampleMpz(RindexVec, RmySeed, sampSize,
                           IsGmp, computedRowsMpz, myBigSamp);
    }

    const int numResults = (IsSample) ? sampSize : nRows;
    const int limit = (IsSample) ? 2 : 20000;

    SetThreads(Parallel, maxThreads, numResults,
               myType, nThreads, RNumThreads, limit);

    std::vector<int> startZ;

    if (!IsSample && numResults > 0) {
        GetStartProd(lenGrps, startZ, lowerMpz, lower, 0, IsGmp);
    }

    cpp11::sexp res = GetProduct(
        starts, typeCheck, IsFactor, RList, intVec, dblVec, boolVec, cmplxVec,
        rawVec, charVec, lenGrps, startZ, mySample, myBigSamp, lower, lowerMpz,
        numResults, nCols, IsDF, nThreads, Parallel, IsGmp, IsSample
    );

    if (IsSample && IsNamed) {
        SetSampleNames(res, IsGmp, numResults, mySample,
                       myBigSamp, IsNamed, RList.names(), 1);
    } else {
        SetMatrixColnames(res, RList.names());
    }

    return res;
}
