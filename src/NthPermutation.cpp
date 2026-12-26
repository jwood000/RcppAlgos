#include "Permutations/BigPermuteCount.h"
#include "Permutations/NthPermutation.h"
#include "Permutations/PermuteCount.h"
#include <algorithm> // std::find
#include <numeric>
#include <cmath>

std::vector<int> nthPerm(int n, int m, double dblIdx, const mpz_class &mpzIdx,
                         const std::vector<int> &Reps) {

    double index1 = dblIdx;
    std::vector<int> res(m);

    double block = NumPermsNoRep(n, m);
    std::vector<int> indexVec(n);
    std::iota(indexVec.begin(), indexVec.end(), 0);

    for (int k = 0, n1 = n; k < m; ++k, --n1) {
        block /= n1;
        int j = static_cast<int>(index1 / block);
        res[k] = indexVec[j];
        index1 -= (block * j);
        indexVec.erase(indexVec.begin() + j);
    }

    return res;
}

std::vector<int> nthPermRep(int n, int m, double dblIdx, const mpz_class &mpzIdx,
                            const std::vector<int> &Reps) {

    double index1 = dblIdx;
    std::vector<int> res(m);

    double block = std::pow(static_cast<double>(n),
                           static_cast<double>(m));

    for (int k = 0; k < m; ++k) {
        block /= n;
        int j = static_cast<int>(index1 / block);
        res[k] = j;
        index1 -= (block * j);
    }

    return res;
}

std::vector<int> nthPermMult(int n, int m, double dblIdx, const mpz_class &mpzIdx,
                             const std::vector<int> &Reps) {

    double index1 = dblIdx + 1;
    double index2 = index1;

    std::vector<int> res(m);
    std::vector<int> TempReps = Reps;

    for (int k = 0, r1 = m - 1; k < m; ++k, --r1) {

        int j = 0;

        while (TempReps[j] == 0) {
            ++j;
        }

        --TempReps[j];
        std::vector<int> Counts = nonZeroVec(TempReps);
        double test = MultisetPermRowNum(Counts.size(), r1, Counts);
        double block = test;

        for (; test < index1; test += block) {
            index2 -= block;
            ++TempReps[j];
            ++j;

            while (TempReps[j] == 0) {
                ++j;
            }

            --TempReps[j];
            Counts = nonZeroVec(TempReps);
            block = MultisetPermRowNum(Counts.size(), r1, Counts);
        }

        res[k] = j;
        index1 = index2;
    }

    return res;
}

std::vector<int> nthPermGmp(int n, int m, double dblIdx,
                            const mpz_class &mpzIdx,
                            const std::vector<int> &Reps) {

    mpz_class block;
    mpz_class temp2;
    mpz_class index1(mpzIdx);
    NumPermsNoRepGmp(block, n, m);

    std::vector<int> res(m);
    std::vector<int> indexVec(n);
    std::iota(indexVec.begin(), indexVec.end(), 0);

    for (int k = 0, n1 = n; k < m; ++k, --n1) {
        mpz_divexact_ui(block.get_mpz_t(), block.get_mpz_t(), n1);
        temp2 = index1 / block;
        int j = temp2.get_si();
        res[k] = indexVec[j];
        index1 -= (block * j);
        indexVec.erase(indexVec.begin() + j);
    }

    return res;
}

std::vector<int> nthPermRepGmp(int n, int m, double dblIdx,
                               const mpz_class &mpzIdx,
                               const std::vector<int> &Reps) {

    mpz_class block;
    mpz_class temp2;
    mpz_class index1(mpzIdx);

    std::vector<int> res(m);
    mpz_ui_pow_ui(block.get_mpz_t(), n, m);

    for (int k = 0; k < m; ++k) {
        mpz_divexact_ui(block.get_mpz_t(), block.get_mpz_t(), n);
        temp2 = index1 / block;
        int j = temp2.get_si();
        res[k] = j;
        index1 -= (block * j);
    }

    return res;
}

std::vector<int> nthPermMultGmp(int n, int m, double dblIdx,
                                const mpz_class &mpzIdx,
                                const std::vector<int> &Reps) {

    mpz_class block;
    mpz_class index1(mpzIdx);
    ++index1;

    std::vector<int> res(m);
    std::vector<int> TempReps = Reps;

    mpz_class test;
    mpz_class index2(index1);

    for (int k = 0, r1 = m - 1; k < m; ++k, --r1) {

        int j = 0;

        while (TempReps[j] == 0) {
            ++j;
        }

        --TempReps[j];
        std::vector<int> Counts = nonZeroVec(TempReps);
        MultisetPermRowNumGmp(block, static_cast<int>(Counts.size()),
                              r1, Counts);
        test = block;

        while (cmp(test, index1) < 0) {
            index2 -= block;
            ++TempReps[j];
            ++j;

            while (TempReps[j] == 0) {
                ++j;
            }

            --TempReps[j];
            Counts = nonZeroVec(TempReps);
            MultisetPermRowNumGmp(block, static_cast<int>(Counts.size()),
                                  r1, Counts);
            test += block;
        }

        res[k] = j;
        index1 = index2;
    }

    return res;
}

nthPermPtr GetNthPermFunc(bool IsMult, bool IsRep, bool IsGmp) {

    if (IsGmp) {
        if (IsMult) {
            return(nthPermPtr(nthPermMultGmp));
        } else if (IsRep) {
            return(nthPermPtr(nthPermRepGmp));
        } else {
            return(nthPermPtr(nthPermGmp));
        }
    } else {
        if (IsMult) {
            return(nthPermPtr(nthPermMult));
        } else if (IsRep) {
            return(nthPermPtr(nthPermRep));
        } else {
            return(nthPermPtr(nthPerm));
        }
    }
}

void TopOffPerm(std::vector<int> &z, const std::vector<int> &myReps,
                int n, int m, bool IsRep, bool IsMult) {

    if (IsMult) {
        std::vector<int> f(n, 0);

        for (int i = 0; i < m; ++i) {
            ++f[z[i]];
        }

        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < (myReps[i] - f[i]); ++j) {
                z.push_back(i);
            }
        }
    } else if (!IsRep && m < n) {
        for (int i = 0; i < n; ++i) {
            if (std::find(z.begin(), z.end(), i) == z.end()) {
                z.push_back(i);
            }
        }
    }
}
