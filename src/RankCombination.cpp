#include "Combinations/RankCombination.h"
#include "Combinations/BigComboCount.h"
#include "Combinations/ComboCount.h"
#include "Combinations/MultisetBlocks.h"
#include <cstdint>
#include <limits>

namespace {

    template <bool IsRep>
    std::uint64_t RankComb64(std::vector<int>::iterator iter, int n, int m,
                             std::uint64_t block) {

        // Each skip decreases s by one. After the last pick, only values
        // above it remain. Once s reaches finalS there are no more skips.
        const std::uint64_t finalS = n - 1 - iter[m - 1];
        std::uint64_t s = IsRep ? n - 1 : n - m;

        std::uint64_t n1 = s + (m - 1);
        std::uint64_t u64idx = 0;

        // As in NthComb64, block = C(n1, r1) counts rows including j.
        for (int j = 0, r1 = m - 1; s > finalS && r1 > 0; ++iter, --n1, --r1) {
            for (; j < *iter; --n1, ++j, --s) {
                u64idx += block;
                block *= s;
                block /= n1;
            }

            if (!IsRep) ++j;

            // The complement avoids the potentially large block * r1.
            if (s > finalS && r1 > 1) {
                block -= block * s / n1;
            }
        }

        // Each skip on the last pick contributes exactly one row.
        return u64idx + (s - finalS);
    }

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

    template <bool IsRep>
    void RankCombExact(std::vector<int>::iterator iter,
                       int n, int m, mpz_class &mpzIdx) {

        mpzIdx = 0;
        const int finalS = n - 1 - iter[m - 1];
        int s = IsRep ? n - 1 : n - m;
        if (s == finalS) return;

        int r1 = m - 1;
        mpz_class block;

        if (IsRep) {
            NumCombsWithRepGmp(block, n, r1);
        } else {
            nChooseKGmp(block, n - 1, r1);
        }

        // At most s skips can contribute, each no larger than the first
        // block. Thus first * s bounds the rank and every native product.
        // The conversion back to GMP also has to fit unsigned long.
        if (block.fits_ulong_p()) {
            const unsigned long first = block.get_ui();

            if (first <= std::numeric_limits<unsigned long>::max() / s) {
                mpzIdx = static_cast<unsigned long>(
                    RankComb64<IsRep>(iter, n, m, first)
                );
                return;
            }
        }

        unsigned long n1 = static_cast<unsigned long>(s) + r1;

        for (int j = 0; s > finalS && r1 > 0; ++iter, --n1, --r1) {
            for (; j < *iter; --n1, ++j, --s) {
                mpzIdx += block;
                block *= s;
                mpz_divexact_ui(block.get_mpz_t(), block.get_mpz_t(), n1);
            }

            if (!IsRep) ++j;

            if (s > finalS && r1 > 1) {
                block *= r1;
                mpz_divexact_ui(block.get_mpz_t(), block.get_mpz_t(), n1);
            }
        }

        mpzIdx += s - finalS;
    }
}

void rankComb(std::vector<int>::iterator iter, int n, int m,
              double &dblIdx, mpz_class &mpzIdx,
              const std::vector<int> &Reps) {

    if (m == 1) {
        dblIdx = *iter;
        return;
    }

    const std::uint64_t block = nChooseK(n - 1, m - 1);
    dblIdx = RankComb64<false>(iter, n, m, block);
}

void rankCombRep(std::vector<int>::iterator iter, int n, int m,
                 double &dblIdx, mpz_class &mpzIdx,
                 const std::vector<int> &Reps) {

    if (m == 1) {
        dblIdx = *iter;
        return;
    }

    const std::uint64_t block = NumCombsWithRep(n, m - 1);
    dblIdx = RankComb64<true>(iter, n, m, block);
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

    RankCombExact<false>(iter, n, m, mpzIdx);
}

void rankCombRepGmp(std::vector<int>::iterator iter, int n, int m,
                    double &dblIdx, mpz_class &mpzIdx,
                    const std::vector<int> &Reps) {

    RankCombExact<true>(iter, n, m, mpzIdx);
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
