#include "cpp11/protect.hpp"
#include "cpp11/strings.hpp"

#include "Combinations/NthCombination.h"
#include "Permutations/NthPermutation.h"
#include "Permutations/PermuteCount.h"
#include "CppConvert.h"
#include <algorithm> // std:: sort, std::minmax
#include <numeric>   // std::accumulate, std::iota
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits>

static gmp_randstate_t seed_state;
static int seed_init = 0;

void SetType(VecType &myType, SEXP Rv) {

    if (Rf_isMatrix(Rv)) {
        cpp11::stop("Matrices are not supported for v");
    }

    switch(TYPEOF(Rv)) {
        case LGLSXP: {
            myType = VecType::Logical;
            break;
        } case INTSXP: {
            myType = VecType::Integer;
            break;
        } case REALSXP: {
            myType = VecType::Numeric;
            break;
        } case STRSXP: {
            myType = VecType::Character;
            break;
        } case CPLXSXP: {
            myType = VecType::Complex;
            break;
        } case RAWSXP: {
            // Vectors of class bigZ and mpfr cause a lot of headaches, and for
            // this we simply exclude all raw vectors that have any attributes.
            // If you think there is a clean solution for including these
            // cases, please contact me @ jwood000@gmail.com. N.B., see commit
            // 655 which includes a function for returning a matrix of class
            // bigz. I observed terrible performance compared to simply
            // converting to a character vector.
            if (!Rf_isObject(Rv)) {
                myType = VecType::Raw;
                break;
            }

            if (Rf_inherits(Rv, "bigz") || Rf_inherits(Rv, "bigZ")) {
                cpp11::stop("Class 'bigz' is not supported for raw input v");
            }
            if (Rf_inherits(Rv, "mpfr")) {
                cpp11::stop("Class 'mpfr' is not supported for raw input v");
            }

            cpp11::stop("Raw vectors with class/attributes are not supported for v");
        } default: {
            cpp11::stop("Only atomic types are supported for v");
        }
    }

    // An empty source would give a default width or group size of zero.
    if (Rf_xlength(Rv) == 0) {
        cpp11::stop("v must not be empty");
    }
}

void SetFactorClass(SEXP res, SEXP Rv) {
    Rf_setAttrib(res, R_ClassSymbol, Rf_getAttrib(Rv, R_ClassSymbol));
    Rf_setAttrib(res, R_LevelsSymbol, Rf_getAttrib(Rv, R_LevelsSymbol));
}

bool IsDecimal(SEXP Rv) {

    if (TYPEOF(Rv) == REALSXP && Rf_length(Rv) == 1) {
        const double res = Rf_asReal(Rv);
        return std::isfinite(res) && std::trunc(res) != res;
    } else {
        return false;
    }
}

int GetLength(SEXP Rv, VecType myType) {

    if (myType >= VecType::Logical || Rf_isFactor(Rv)) {
        return(Rf_length(Rv));
    } else if (IsDecimal(Rv)) {
        return(1);
    } else if (Rf_length(Rv) == 1) {
        int seqEnd = 0;

        // numOnly = true, checkWhole = true, negPoss = true
        CppConvert::convertPrimitive(Rv, seqEnd, myType,
                                       "v, if v is not a character"
                                       " and of length 1,",
                                       true, true, true);

        const int first = (seqEnd < 0) ? -1 : ((seqEnd == 0) ? 0 : 1);
        std::pair<int, int> mnmx = std::minmax(first, seqEnd);
        const int n = mnmx.second - mnmx.first + 1;

        if (n >= maxVecSize) {
            cpp11::stop("Not enough memory! The vector you have"
                            " requested is larger than %s",
                            std::to_string(maxVecSize).c_str());
        }

        return(n);
    } else {
        return(Rf_length(Rv));
    }
}

// Keep multiplicities compact until the values are in their final order.
static int SetRepsAndM(std::vector<int> &Reps, SEXP RFreqs, SEXP Rm,
                       int n, int &m, bool &IsMult, bool &IsRep) {

    int total = 0;
    IsMult = false;

    if (!Rf_isNull(RFreqs)) {
        // Supplied frequencies take precedence over repetition.
        IsRep = false;
        CppConvert::convertVector(RFreqs, Reps, VecType::Integer, "freqs");

        // The expanded length is used as an int for widths and indices.
        const std::int64_t sumFreqs = std::accumulate(
            Reps.cbegin(), Reps.cend(), std::int64_t(0)
        );

        if (sumFreqs > std::numeric_limits<int>::max()) {
            cpp11::stop("The sum of freqs must be less than or equal to %d",
                        std::numeric_limits<int>::max());
        }

        total = static_cast<int>(sumFreqs);
        // Frequencies are positive, so equality means they are all one.
        IsMult = total != static_cast<int>(Reps.size());
        if (!IsMult) Reps.clear();
    }

    if (Rf_isNull(Rm)) {
        m = total ? total : n;
    } else {
        CppConvert::convertPrimitive(Rm, m, VecType::Integer, "m");
    }

    return total;
}

static void ExpandFreqs(const std::vector<int> &Reps,
                        std::vector<int> &freqs, int total) {

    if (Reps.empty()) {
        // Preserve the all-ones representation for distinct inputs.
        freqs.assign(total, 1);
        return;
    }

    freqs.reserve(total);

    for (std::size_t i = 0; i < Reps.size(); ++i) {
        for (int j = 0; j < Reps[i]; ++j) {
            freqs.push_back(i);
        }
    }
}

void SetFreqsAndM(std::vector<int> &Reps,
                  std::vector<int> &freqs, SEXP RFreqs, SEXP Rm,
                  int &n, int &m, bool &IsMult, bool &IsRep) {

    const int total = SetRepsAndM(Reps, RFreqs, Rm, n, m, IsMult, IsRep);
    ExpandFreqs(Reps, freqs, total);
}

// Constraint algorithms expect sorted values with missing entries removed.
static void SetFinalValues(VecType &myType, std::vector<int> &Reps,
                           std::vector<int> &freqs, std::vector<int> &vInt,
                           std::vector<double> &vNum, int &n, int &m,
                           bool IsMult, bool IsRep, bool IsConstrained,
                           int total) {

    // The R argument freqs is stored in Reps. Validate its original length
    // before using value positions to erase or swap multiplicities.
    if (IsMult && n != static_cast<int>(Reps.size())) {
        cpp11::stop("the length of freqs must equal the length of v");
    }

    if (IsConstrained && vNum.size()) {
        for (int i = (vNum.size() - 1); i >= 0; --i) {
            if (CppConvert::CheckNA(vNum[i], myType)) {
                vNum.erase(vNum.begin() + i);

                if (IsMult) {
                    total -= Reps[i];
                    Reps.erase(Reps.begin() + i);
                } else {
                    total = 0;
                }
            }
        }

        if (IsRep) {
            vNum.erase(std::unique(vNum.begin(), vNum.end()), vNum.end());
        }

        n = vNum.size();

        if (IsMult) {
            for (int i = 0; i < (n - 1); ++i) {
                for (int j = (i + 1); j < n; ++j) {
                    if (vNum[i] > vNum[j]) {
                        std::swap(vNum[i], vNum[j]);
                        std::swap(Reps[i], Reps[j]);
                    }
                }
            }
        } else {
            std::sort(vNum.begin(), vNum.end());
        }
    }

    if (IsMult) {
        m = std::min(m, total);
    } else if (!IsRep && m > n) {
        cpp11::stop("m must be less than or equal to the length of v");
    }

    // Constraint setup needs at least one value to compute extrema.
    if (IsConstrained && n == 0) {
        cpp11::stop("v must contain at least one non-missing value");
    }

    ExpandFreqs(Reps, freqs, total);

    if (myType == VecType::Integer && vInt.size() == 0) {
        vInt.clear();
        vInt.reserve(n);

        for (auto v_i: vNum) {
            vInt.push_back(static_cast<int>(v_i));
        }
    }
}

// Note, when user passes a singleton along with freqs with one value, we
// need to check after we have already confirmed Rv is NOT a Boolean.
void SetBasic(SEXP Rv, SEXP RFreqs, std::vector<double> &vNum,
              std::vector<int> &vInt, int &n, VecType &myType) {

    if (myType > VecType::Logical) {
        n = Rf_length(Rv);
    } else if (IsDecimal(Rv)) {
        vNum.resize(1);
        vNum[0] = REAL(Rv)[0];
        n = 1;
    } else if (myType == VecType::Logical) {
        n = Rf_length(Rv);

        if (n > 0) {
            const int* intVec = LOGICAL(Rv);
            vInt.assign(intVec, intVec + n);
        } else {
            vInt.clear();
        }
    } else if (Rf_length(Rv) != 1 || Rf_isFactor(Rv)) {
        // Even a single factor code identifies a level, so keep it as supplied.
        vNum = CppConvert::GetVec<double>(Rv);
        n = vNum.size();
    } else if (!Rf_isNull(RFreqs) && Rf_length(RFreqs) == 1) {
        double tmp = 0.0;
        // numOnly=true so strings error here,
        // checkWhole=false, negPoss=true
        CppConvert::convertPrimitive(Rv, tmp, myType, "v", true, false, true);
        vNum.assign(1, tmp);
        n = 1;
    } else {
        int seqEnd = 0;
        myType = VecType::Integer;

        // numOnly = true, checkWhole = true, negPoss = true
        CppConvert::convertPrimitive(
            Rv, seqEnd, myType, "v, if v is not a character"
            " and of length 1,", true, true, true
        );

        const int first = (seqEnd < 0) ? -1 : ((seqEnd == 0) ? 0 : 1);
        std::pair<int, int> mnmx = std::minmax(first, seqEnd);
        n = mnmx.second - mnmx.first + 1;

        if (n >= maxVecSize) {
            cpp11::stop("Not enough memory! The vector you have"
                        " requested is larger than %s",
                        std::to_string(maxVecSize).c_str());
        }

        vNum.resize(n);
        std::iota(vNum.begin(), vNum.end(), static_cast<double>(mnmx.first));
    }
}

void SetValues(VecType &myType, std::vector<int> &Reps,
               std::vector<int> &freqs, std::vector<int> &vInt,
               std::vector<double> &vNum, SEXP Rv, SEXP RFreqs,
               SEXP Rm, int &n, int &m, bool &IsMult,
               bool &IsRep, bool IsConstrained) {

    SetBasic(Rv, RFreqs, vNum, vInt, n, myType);
    const int total = SetRepsAndM(Reps, RFreqs, Rm, n, m, IsMult, IsRep);
    SetFinalValues(myType, Reps, freqs, vInt, vNum,
                   n, m, IsMult, IsRep, IsConstrained, total);
}

void SetThreads(bool &Parallel, int maxThreads, int nRows,
                VecType myType, int &nThreads, SEXP RNumThreads, int limit) {

    const int halfLimit = limit / 2;

    // Defensive: sanitize inputs (should not happen, but prevents weirdness)
    if (nRows < 0) {
        cpp11::stop("Internal error: nRows must be non-negative");
    }

    if (maxThreads < 1) maxThreads = 1;
    if (nThreads < 1) nThreads = 1;

    // Determined empirically. Setting up threads can be expensive,
    // so we set the cutoff below to ensure threads aren't spawned
    // unnecessarily. We also protect users with fewer than 2 threads
    if ((nRows < limit) || (maxThreads < 2) || myType > VecType::Logical) {
        Parallel = false;
        nThreads = 1;
        return;
    }

    auto clamp_to_work = [&](int t) -> int {
        // Never exceed hardware cap
        if (t > maxThreads) t = maxThreads;

        // Never exceed available work units
        if (nRows > 0 && t > nRows) t = nRows;

        // Ensure each thread gets at least halfLimit rows when possible
        if (halfLimit > 0 && t > 1 && (nRows / t) < halfLimit) {
            t = nRows / halfLimit;  // may become 0 if nRows < halfLimit
        }

        // Final guard
        if (t < 1) t = 1;
        if (t > maxThreads) t = maxThreads;
        if (nRows > 0 && t > nRows) t = nRows;

        return t;
    };

    if (!Rf_isNull(RNumThreads)) {
        int userThreads = 1;

        CppConvert::convertPrimitive(
            RNumThreads, userThreads, VecType::Integer, "nThreads"
        );

        userThreads = clamp_to_work(userThreads);

        if (userThreads > 1) {
            Parallel = true;
            nThreads = userThreads;
        } else {
            Parallel = false;
            nThreads = 1;
        }

        return;
    }

    // If Parallel requested (logical flag upstream), choose a default
    if (Parallel) {
        int t = (maxThreads > 2) ? (maxThreads - 1) : maxThreads;
        t = clamp_to_work(t);

        if (t > 1) {
            nThreads = t;
            Parallel = true;
        } else {
            nThreads = 1;
            Parallel = false;
        }
    } else {
        nThreads = 1;
    }
}

void SetNumResults(
    bool IsGmp, bool bUpper, bool bSetNum, const mpz_class &upperMpz,
    const mpz_class &lowerMpz, double lower, double upper, double computedRows,
    const mpz_class &computedRowsMpz, int &nRows, double &userNumRows
) {

    if (IsGmp) {
        mpz_class testBound;

        if (lower > 0 && bUpper) {
            testBound = upperMpz - lowerMpz;
            mpz_class absTestBound(abs(testBound));

            if (cmp(absTestBound, std::numeric_limits<int>::max()) > 0) {
                cpp11::stop("The number of rows cannot exceed 2^31 - 1.");
            }

            userNumRows = testBound.get_d();
        } else if (bUpper) {
            if (cmp(upperMpz, std::numeric_limits<int>::max()) > 0) {
                cpp11::stop("The number of rows cannot exceed 2^31 - 1.");
            }

            userNumRows = upperMpz.get_d();
        } else if (lower > 0) {
            testBound = abs(computedRowsMpz - lowerMpz);

            if (cmp(testBound, std::numeric_limits<int>::max()) > 0) {
                cpp11::stop("The number of rows cannot exceed 2^31 - 1.");
            }

            userNumRows = testBound.get_d();
        }
    } else {
        if (lower > 0 && bUpper) {
            userNumRows = upper - lower;
        } else if (bUpper) {
            userNumRows = upper;
        } else if (lower > 0) {
            userNumRows = computedRows - lower;
        }
    }

    if (userNumRows == 0 && lower > 0 && bUpper) {
        // Since lower is decremented and upper isn't, this implies that
        // upper - lower = 0 which means that lower is one larger than
        // upper as put in by the user

        cpp11::stop("The number of rows must be positive. Either the"
                    "lowerBound exceeds the maximum number of possible"
                    " results or the lowerBound is greater "
                    "than the upperBound.");
    } else if (userNumRows == 0) {
        // See comment in ConstraintsMain.cpp. Basically, we don't want to
        // throw an error when we don't really know how many constrained
        // results we have as computedRows is a strict upper bound and not
        // the least upper bound.
        if (bSetNum && computedRows > std::numeric_limits<int>::max()) {
            cpp11::stop("The number of rows cannot exceed 2^31 - 1.");
        }

        userNumRows = computedRows;

        if (bSetNum) {
            nRows = static_cast<int>(computedRows);
        }
    } else if (userNumRows < 0) {
        cpp11::stop(
            "The number of rows must be positive. Either the lowerBound"
            " exceeds the maximum number of possible results or the"
            " lowerBound is greater than the upperBound."
        );
    } else if (userNumRows > std::numeric_limits<int>::max()) {
        cpp11::stop("The number of rows cannot exceed 2^31 - 1.");
    } else {
        nRows = static_cast<int>(userNumRows);
    }
}

void SetBounds(SEXP Rlow, SEXP Rhigh, bool IsGmp, bool &bLower,
               bool &bUpper, double &lower, double &upper,
               mpz_class &lowerMpz, mpz_class &upperMpz,
               const mpz_class &computedRowsMpz, double computedRows) {

    bLower = !Rf_isNull(Rlow);
    bUpper = !Rf_isNull(Rhigh);

    if (bLower && IsGmp) {
        CppConvert::convertMpzClass(Rlow, lowerMpz, "lower");
        lower = cmp(lowerMpz, 1) > 0 ? 1 : 0;

        if (cmp(lowerMpz, computedRowsMpz) > 0) {
            cpp11::stop("bounds cannot exceed the maximum "
                        "number of possible results");
        }

        --lowerMpz;
    } else if (bLower) {
                                       // numOnly = false
        CppConvert::convertPrimitive(Rlow, lower, VecType::Numeric,
                                     "lower", false);

        if (lower > computedRows) {
            cpp11::stop("bounds cannot exceed the maximum "
                        "number of possible results");
        }

        --lower;
    }

    if (bUpper && IsGmp) {
        CppConvert::convertMpzClass(Rhigh, upperMpz, "upper");

        if (cmp(upperMpz, computedRowsMpz) > 0) {
            cpp11::stop("bounds cannot exceed the maximum "
                         "number of possible results");
        }
    } else if (bUpper) {
        CppConvert::convertPrimitive(Rhigh, upper,   // numOnly = false
                                     VecType::Numeric, "upper", false);

        if (upper > computedRows) {
            cpp11::stop("bounds cannot exceed the maximum "
                         "number of possible results");
        }
    }
}

bool IsBeyondBound(double value, double bound) {
    return !std::isfinite(value) || value > bound;
}

void PermuteSpecific(int &phaseOne, bool &generalRet, int n, int m,
                     int nRows, bool IsMult, bool IsCharacter,
                     bool IsComb, bool bLower, bool IsRep) {

    if (!IsComb) {
        double phaseOneDbl = 0.0;

        // If we have permutations and trivial starting index (i.e. bLower = false)
        if (!bLower) {
            if (IsRep) {
                phaseOneDbl = std::pow(static_cast<double>(n),
                                       static_cast<double>(m - 1));
            } else {
                phaseOneDbl = NumPermsNoRep(n - 1, m - 1);
            }
        }

        generalRet = IsMult      ||
                     bLower      ||
                     n == 1      ||
                     IsCharacter ||
                     phaseOneDbl > std::numeric_limits<int>::max();

        if (!generalRet) {
            // Since we create an indexing matrix, we want to make sure
            // it is worthwhile. If phaseOne takes up too much time, we
            // are better off generating permutations one at a time,
            // thus we would need generalRet = true.

            if ((phaseOneDbl * 2.0) > nRows) {
                generalRet = true;
            } else {

                // Here, we estimate the maximum size of an array of ints
                // by taking advantage of the max_size method of vectors.
                // If the indexing matrix takes up too much space, it will
                // not be worth it, thus we fall back to generating one
                // at a time (i.e. generalRet = true).

                std::vector<int> sizeTestVec;
                const double first = (IsRep) ? 1.0 : 0.0;

                if (phaseOneDbl * (static_cast<double>(m) - first) >
                        sizeTestVec.max_size()) {
                    generalRet = true;
                }
            }
        }

        phaseOne = (generalRet) ? 0 : static_cast<int>(phaseOneDbl);
    }
}

void SetStartZ(const std::vector<int> &myReps,
               const std::vector<int> &freqs, std::vector<int> &z,
               bool IsComb, int n, int m, double lower,
               const mpz_class &lowerMpz, bool IsRep,
               bool IsMult, bool IsGmp) {

    if (lower > 0) {
        if (IsComb) {
            const nthCombPtr nthCombFun = GetNthCombFunc(IsMult,
                                                         IsRep, IsGmp);
            z = nthCombFun(n, m, lower, lowerMpz, myReps);
        } else {
            const nthPermPtr nthPermFun = GetNthPermFunc(IsMult,
                                                         IsRep, IsGmp);
            z = nthPermFun(n, m, lower, lowerMpz, myReps);
            TopOffPerm(z, myReps, n, m, IsRep, IsMult);
        }
    } else {
        if (IsComb) {
            if (IsMult)
                z.assign(freqs.cbegin(), freqs.cbegin() + m);
            else if (IsRep)
                std::fill(z.begin(), z.end(), 0);
            else
                std::iota(z.begin(), z.end(), 0);
        } else {
            if (IsMult) {
                z = freqs;
            } else if (IsRep) {
                std::fill(z.begin(), z.end(), 0);
            } else {
                z.resize(n);
                std::iota(z.begin(), z.end(), 0);
            }
        }
    }
}

int GetIndexVecSize(SEXP input, const char* name) {
    R_xlen_t size = Rf_xlength(input);

    if (TYPEOF(input) == RAWSXP) {
        int count = 0;
        const R_xlen_t wordBytes = sizeof(count);

        if (size < wordBytes) {
            cpp11::stop("%s has an invalid bigz header", name);
        }

        std::memcpy(&count, RAW(input), sizeof(count));

        if (count < 0) {
            cpp11::stop("%s has an invalid bigz header", name);
        }

        // Every encoded element requires at least its word-count integer.
        const R_xlen_t remainingBytes = size - wordBytes;

        if (static_cast<R_xlen_t>(count) > remainingBytes / wordBytes) {
            cpp11::stop("%s has an invalid bigz payload", name);
        }

        size = count;
    }

    if (size == 0) {
        cpp11::stop("%s must contain at least one index", name);
    }

    if (size > std::numeric_limits<int>::max()) {
        cpp11::stop("The number of rows cannot exceed 2^31 - 1");
    }

    return static_cast<int>(size);
}

void SetRandomSample(SEXP RindexVec, SEXP RNumSamp, int &sampSize,
                     bool IsGmp, double computedRows,
                     std::vector<double> &mySample,
                     SEXP baseSample, SEXP rho) {

    // We must treat gmp case special. We first have to get the size of our sample
    // vector, as we have to declare a mpz_class array with known size. You will note
    // that in the base case below, we simply populate mySample, otherwise we just
    // get the size. This size var will be used in the next block (If (IsGmp)...)
    if (Rf_isNull(RindexVec)) {
        if (Rf_isNull(RNumSamp)) {
            cpp11::stop("n and sampleVec cannot both be NULL");
        }

        CppConvert::convertPrimitive(RNumSamp, sampSize,
                                     VecType::Integer, "n", false);

        if (!IsGmp) {
            if (sampSize > computedRows) {
                cpp11::stop("n exceeds the maximum number of possible results");
            }

            cpp11::sexp sexpNRows = Rf_ScalarReal(computedRows);
            cpp11::sexp sexpNSize = Rf_ScalarInteger(sampSize);
            cpp11::sexp sample = Rf_lang3(baseSample, sexpNRows, sexpNSize);
            cpp11::sexp val = Rf_eval(sample, rho);
            mySample.resize(sampSize);

            if (computedRows < std::numeric_limits<int>::max()) {
                int* intSamp = INTEGER(val);

                for (int j = 0; j < sampSize; ++j) {
                    mySample[j] = intSamp[j];
                }
            } else {
                double* dblSamp = REAL(val);

                for (int j = 0; j < sampSize; ++j) {
                    mySample[j] = dblSamp[j];
                }
            }
        }
    } else {
        sampSize = GetIndexVecSize(RindexVec, "sampleVec");

        if (!IsGmp) {
            CppConvert::convertVector(
                RindexVec, mySample, VecType::Numeric, "sampleVec", false
            );

            const double myMax =
                *std::max_element(mySample.cbegin(), mySample.cend());

            if (myMax > computedRows) {
                cpp11::stop(
                    "One or more of the requested values in sampleVec "
                    "exceeds the maximum number of possible results"
                );
            }
        }
    }

    // Get zero base index
    for (auto &s: mySample) {
        --s;
    }
}

void SetRandomSampleMpz(SEXP RindexVec, SEXP RmySeed, int sampSize,
                        bool IsGmp, const mpz_class &computedRowsMpz,
                        std::vector<mpz_class> &myVec) {

    if (IsGmp) {
        if (!Rf_isNull(RindexVec)) {
            CppConvert::convertMPZVector(RindexVec, myVec,
                                         sampSize, "sampleVec");

            // get zero base
            for (int i = 0; i < sampSize; ++i) {
                --myVec[i];
            }
        } else {
            // The following code is very similar to the source
            // code of gmp::urand.bigz. The main difference is
            // the use of mpz_urandomm instead of mpz_urandomb
            if (seed_init == 0) {
                gmp_randinit_default(seed_state);
            }

            seed_init = 1;

            if (!Rf_isNull(RmySeed)) {
                mpz_class mpzSeed;
                CppConvert::convertMpzClass(RmySeed, mpzSeed, "seed");
                gmp_randseed(seed_state, mpzSeed.get_mpz_t());
            }

            // random number is between 0 and gmpRows[0] - 1
            // so we need to add 1 to each element
            for (int i = 0; i < sampSize; ++i) {
                mpz_urandomm(myVec[i].get_mpz_t(), seed_state,
                             computedRowsMpz.get_mpz_t());
            }
        }

        mpz_class maxGmp(myVec.front());

        for (int i = 1; i < sampSize; ++i) {
            if (cmp(myVec[i], maxGmp) > 0) {
                maxGmp = myVec[i];
            }
        }

        if (cmp(maxGmp, computedRowsMpz) >= 0) {
            cpp11::stop("One or more of the requested values in sampleVec "
                     "exceeds the maximum number of possible results");
        }
    }
}

void SetSampleNames(SEXP object, bool IsGmp, int sampSize,
                    const std::vector<double> &mySample,
                    const std::vector<mpz_class> &myBigSamp,
                    bool IsNamed, SEXP colNames, int xtraDims) {

    if (!IsNamed) return;

    cpp11::writable::strings myNames(sampSize);
    SEXP names = myNames;

    // Keep the owners outside the callback so an R error can unwind them.
    std::string name;
    mpz_class rank;
    std::exception_ptr formatError;

    cpp11::unwind_protect([&] {
        for (int i = 0; i < sampSize; ++i) {
            try {
                // Restore one-based ranks before formatting, including GMP.
                if (IsGmp) {
                    rank = myBigSamp[i] + 1;
                    name = rank.get_str();
                } else {
                    name = std::to_string(static_cast<int64_t>(mySample[i] + 1));
                }
            } catch (...) {
                // Let R_UnwindProtect return before rethrowing a C++ error.
                formatError = std::current_exception();
                return;
            }

            SET_STRING_ELT(names, i, Rf_mkCharCE(name.c_str(), CE_UTF8));
        }

        if (Rf_isMatrix(object) || Rf_isArray(object)) {
            SEXP dimNames = PROTECT(Rf_allocVector(VECSXP, 1 + xtraDims));
            SET_VECTOR_ELT(dimNames, 0, names);
            if (xtraDims) SET_VECTOR_ELT(dimNames, xtraDims, colNames);
            Rf_setAttrib(object, R_DimNamesSymbol, dimNames);
            UNPROTECT(1);
        } else if (Rf_inherits(object, "data.frame")) {
            Rf_setAttrib(object, R_RowNamesSymbol, names);
        } else if (Rf_isList(object) || Rf_isVector(object)) {
            Rf_setAttrib(object, R_NamesSymbol, names);
        }
    });

    if (formatError) std::rethrow_exception(formatError);
}

void SetMatrixColnames(SEXP res, SEXP myNames) {
    if (Rf_isMatrix(res)) {
        cpp11::sexp dimNames = Rf_allocVector(VECSXP, 2);
        SET_VECTOR_ELT(dimNames, 1, myNames);
        Rf_setAttrib(res, R_DimNamesSymbol, dimNames);
    }
}

SEXP GetInt64Vec(const std::vector<std::int64_t> &v) {
    const int size = v.size();
    cpp11::sexp res = Rf_allocVector(REALSXP, size);
    double* ptrRes = REAL(res);

    for (int i = 0; i < size; ++i) {
        ptrRes[i] = v[i];
    }

    return res;
}

int HomoFactors(const std::vector<int> &IsFactor,
                cpp11::list RList, int nCols) {

    std::vector<std::string> testLevels;

    for (int i = 0; i < nCols; ++i) {
        if (IsFactor[i]) {
            cpp11::strings facVec(Rf_getAttrib(RList[i], R_LevelsSymbol));
            std::vector<std::string> strVec;

            for (auto f: facVec) {
                const std::string temp(CHAR(f));
                strVec.push_back(temp);
            }

            if (testLevels.size()) {
                if (strVec != testLevels) {
                    return 1;
                }
            } else {
                testLevels = strVec;
            }
        }
    }

    return 0;
}
