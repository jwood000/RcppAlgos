#include "Permutations/RankPermutation.h"
#include "Permutations/BigPermuteCount.h"
#include "Permutations/PermuteCount.h"
#include <algorithm> // std::find
#include <numeric>
#include <cmath>

int which(const std::vector<int> &idx, int j) {
    auto it = std::find(idx.cbegin(), idx.cend(), j);
    return std::distance(idx.cbegin(), it);
}

void rankPerm(std::vector<int>::iterator iter, int n, int m, double &dblIdx,
              mpz_class &mpzIdx, const std::vector<int> &Reps) {

    dblIdx = 0;
    double block = NumPermsNoRep(n, m);

    std::vector<int> indexVec(n);
    std::iota(indexVec.begin(), indexVec.end(), 0);

    for (int k = 0, n1 = n; k < m; ++k, --n1, ++iter) {
        block /= n1;
        int j = which(indexVec, *iter);
        dblIdx += (block * j);
        indexVec.erase(indexVec.begin() + j);
    }
}

void rankPermRep(std::vector<int>::iterator iter, int n,
                 int m, double &dblIdx, mpz_class &mpzIdx,
                 const std::vector<int> &Repss) {

    dblIdx = 0;
    double block = std::pow(static_cast<double>(n),
                           static_cast<double>(m));

    for (int k = 0; k < m; ++k, ++iter) {
        block /= n;
        dblIdx += (block * (*iter));
    }
}

void rankPermMult(std::vector<int>::iterator iter, int n,
                  int m, double &dblIdx, mpz_class &mpzIdx,
                  const std::vector<int> &Reps) {

    dblIdx = 0;
    std::vector<int> TempReps = Reps;

    for (int k = 0, r1 = m - 1; k < m; ++k, --r1, ++iter) {

        int j = 0;

        while (TempReps[j] == 0) {
            ++j;
        }

        --TempReps[j];
        std::vector<int> Counts = nonZeroVec(TempReps);
        double test = MultisetPermRowNum(Counts.size(), r1, Counts);
        double block = test;

        for (int idx = *iter; j < idx; test += block) {
            dblIdx += block;
            ++TempReps[j];
            ++j;

            while (TempReps[j] == 0) {
                ++j;
            }

            --TempReps[j];
            Counts = nonZeroVec(TempReps);
            block = MultisetPermRowNum(Counts.size(), r1, Counts);
        }
    }
}

void rankPermGmp(std::vector<int>::iterator iter, int n,
                 int m, double &dblIdx, mpz_class &mpzIdx,
                 const std::vector<int> &Reps) {

    mpz_class block;
    mpzIdx = 0;
    NumPermsNoRepGmp(block, n, m);

    std::vector<int> indexVec(n);
    std::iota(indexVec.begin(), indexVec.end(), 0);

    for (int k = 0, n1 = n; k < m; ++k, --n1, ++iter) {
        mpz_divexact_ui(block.get_mpz_t(), block.get_mpz_t(), n1);
        int j = which(indexVec, *iter);
        mpzIdx += (block * j);
        indexVec.erase(indexVec.begin() + j);
    }
}

void rankPermRepGmp(std::vector<int>::iterator iter, int n,
                    int m, double &dblIdx, mpz_class &mpzIdx,
                    const std::vector<int> &Reps) {

    mpz_class block;
    mpzIdx = 0;
    mpz_ui_pow_ui(block.get_mpz_t(), n, m);

    for (int k = 0; k < m; ++k, ++iter) {
        mpz_divexact_ui(block.get_mpz_t(), block.get_mpz_t(), n);
        mpzIdx += (block * (*iter));
    }
}

void rankPermMultGmp(std::vector<int>::iterator iter, int n,
                     int m, double &dblIdx, mpz_class &mpzIdx,
                     const std::vector<int> &Reps) {

    mpz_class test;
    mpz_class block;

    mpzIdx = 0;
    std::vector<int> TempReps = Reps;

    for (int k = 0, r1 = m - 1; k < m; ++k, --r1, ++iter) {

        int j = 0;

        while (TempReps[j] == 0) {
            ++j;
        }

        --TempReps[j];
        std::vector<int> Counts = nonZeroVec(TempReps);
        MultisetPermRowNumGmp(block, static_cast<int>(Counts.size()),
                              r1, Counts);
        test = block;

        for (int idx = *iter; j < idx;) {
            mpzIdx += block;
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
    }
}

rankPermPtr GetRankPermFunc(bool IsMult, bool IsRep, bool IsGmp) {

    if (IsGmp) {
        if (IsMult) {
            return(rankPermPtr(rankPermMultGmp));
        } else if (IsRep) {
            return(rankPermPtr(rankPermRepGmp));
        } else {
            return(rankPermPtr(rankPermGmp));
        }
    } else {
        if (IsMult) {
            return(rankPermPtr(rankPermMult));
        } else if (IsRep) {
            return(rankPermPtr(rankPermRep));
        } else {
            return(rankPermPtr(rankPerm));
        }
    }
}
