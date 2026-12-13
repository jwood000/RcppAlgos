#pragma once

#include "cpp11/strings.hpp"

#include "Cartesian/CartesianSize.h"
#include "SetUpUtils.h"
#include <numeric>

double CartesianCount(const std::vector<int> &lenGrps);

void CartesianCountGmp(mpz_class &result, const std::vector<int> &lenGrps);

std::vector<int> nthProduct(double dblIdx, const std::vector<int> &lenGrp);

std::vector<int> nthProductGmp(const mpz_class &mpzIdx,
                               const std::vector<int> &lenGrp);

inline bool nextProduct(const std::vector<int> &lenGrps,
                        std::vector<int> &z, int m) {

    // z holds zero-based positions within the pools. Carry right to left.
    for (int j = m - 1; j >= 0; --j) {
        if (++z[j] < lenGrps[j]) return true;
        z[j] = 0;
    }

    return false;
}

bool prevProduct(const std::vector<int> &lenGrps,
                 std::vector<int> &z, int m);

void GetStartProd(
    const std::vector<int> &lenGrps, std::vector<int> &z,
    mpz_class &lowerMpz, double &lower, int stepSize, bool IsGmp
);

int CartesianInitialPrep(
    cpp11::list RList, std::vector<int> &IsFactor,
    std::vector<int> &lenGrps, std::vector<int> &starts, int nCols
);

void ProductPrepare(
    cpp11::list RList, const std::vector<int> &IsFactor,
    const std::vector<int> &lenGrps, const std::vector<int> &starts,
    cpp11::writable::strings &charVec, std::vector<Rcomplex> &cmplxVec,
    std::vector<Rbyte> &rawVec, std::vector<double> &dblVec,
    std::vector<int> &intVec, std::vector<int> &boolVec,
    std::vector<int> &typeCheck, VecType &myType, int nCols, bool &IsDF
);
