#include "Combinations/RankCombination.h"
#include "Combinations/BigComboCount.h"
#include "Combinations/ComboCount.h"
#include "Combinations/MultisetBlocks.h"

void rankComb(std::vector<int>::iterator iter, int n, int m,
              double &dblIdx, mpz_class &mpzIdx,
              const std::vector<int> &Reps) {

    dblIdx = 0;
    double block = nChooseK(n - 1, m - 1);

    for (int k = 0, j = 0, n1 = n - 1, r1 = m - 1;
         k < m; ++k, --n1, --r1, ++j, ++iter) {

        for (int s = n1 - r1, idx = *iter; j < idx; --n1, ++j, --s) {
            dblIdx += block;
            block *= s;
            block /= n1;
        }

        block *= r1;
        block /= n1;
    }
}

void rankCombRep(std::vector<int>::iterator iter, int n, int m,
                 double &dblIdx, mpz_class &mpzIdx,
                 const std::vector<int> &Reps) {

    dblIdx = 0;
    double block = NumCombsWithRep(n, m - 1);

    for (int k = 0, j = 0, n1 = n, r1 = m - 1; k < m; ++k, --r1, ++iter) {
        for (int idx = *iter; j < idx; --n1, ++j) {
            dblIdx += block;
            block *= (n1 - 1);
            block /= (n1 + r1 - 1);
        }

        block *= r1;
        block /= (n1 + r1 - 1);
    }
}

namespace {

template <typename T>
void RankCombMult(std::vector<int>::iterator iter, int n, int m,
                  T &rank, const std::vector<int> &Reps) {

    rank = 0;
    MultisetBlocks<T> blocks(Reps, m);

    // The input is sorted. Skip every block using more copies of i
    // than the row does. The last value has only one feasible choice.
    for (int i = 0; i < n - 1 && m; ++i) {
        int used = 0;
        while (used < m && *iter == i) {
            ++iter;
            ++used;
        }

        blocks.Remove(Reps[i], m);
        for (int take = std::min(m, Reps[i]); take > used; --take) {
            rank += blocks[m - take];
        }

        m -= used;
    }
}

}

void rankCombMult(std::vector<int>::iterator iter, int n, int m,
                  double &dblIdx, mpz_class &mpzIdx,
                  const std::vector<int> &Reps) {

    if (m == 1) {
        dblIdx = *iter;
        return;
    }

    std::uint64_t rank;
    RankCombMult(iter, n, m, rank, Reps);
    dblIdx = rank;
}

void rankCombGmp(std::vector<int>::iterator iter, int n, int m,
                 double &dblIdx, mpz_class &mpzIdx,
                 const std::vector<int> &Reps) {

    mpz_class block;
    mpzIdx = 0;
    nChooseKGmp(block, n - 1, m - 1);

    for (int k = 0, j = 0, n1 = n - 1, r1 = m - 1;
         k < m; ++k, --n1, --r1, ++j, ++iter) {

        for (int s = n1 - r1, idx = *iter; j < idx; --s, ++j, --n1) {
            mpzIdx += block;
            block *= s;
            mpz_divexact_ui(block.get_mpz_t(), block.get_mpz_t(), n1);
        }

        block *= r1;
        if (n1 > 0) mpz_divexact_ui(block.get_mpz_t(), block.get_mpz_t(), n1);
    }
}

void rankCombRepGmp(std::vector<int>::iterator iter, int n, int m,
                    double &dblIdx, mpz_class &mpzIdx,
                    const std::vector<int> &Reps) {

    mpz_class block;
    mpzIdx = 0;
    NumCombsWithRepGmp(block, n, m - 1);

    for (int k = 0, j = 0, n1 = n, r1 = m - 1; k < m; ++k, --r1, ++iter) {
        for (int idx = *iter; j < idx; ++j, --n1) {
            mpzIdx += block;
            block *= (n1 - 1);
            mpz_divexact_ui(block.get_mpz_t(), block.get_mpz_t(), n1 + r1 - 1);
        }

        block *= r1;
        if ((n1 + r1) > 2) mpz_divexact_ui(block.get_mpz_t(), block.get_mpz_t(), n1 + r1 - 1);
    }
}

void rankCombMultGmp(std::vector<int>::iterator iter, int n, int m,
                     double &dblIdx, mpz_class &mpzIdx,
                     const std::vector<int> &Reps) {

    RankCombMult(iter, n, m, mpzIdx, Reps);
}

rankCombPtr GetRankCombFunc(bool IsMult, bool IsRep, bool IsGmp) {

    if (IsGmp) {
        if (IsMult) {
            return(rankCombPtr(rankCombMultGmp));
        } else if (IsRep) {
            return(rankCombPtr(rankCombRepGmp));
        } else {
            return(rankCombPtr(rankCombGmp));
        }
    } else {
        if (IsMult) {
            return(rankCombPtr(rankCombMult));
        } else if (IsRep) {
            return(rankCombPtr(rankCombRep));
        } else {
            return(rankCombPtr(rankComb));
        }
    }
}
