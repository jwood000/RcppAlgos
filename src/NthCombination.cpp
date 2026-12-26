#include "Combinations/NthCombination.h"
#include "Combinations/BigComboCount.h"
#include "Combinations/ComboCount.h"
#include "Combinations/MultisetBlocks.h"
#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>

namespace {
    // Adding k to the kth zero-based index turns a nondecreasing row into
    // a distinct combination of n + m - 1 elements in the same order.
    // Keep the original index j by advancing it only on skips for repetition.
    template <bool IsRep>
    std::vector<int> NthComb64(int n, int m, std::uint64_t block,
                               std::uint64_t u64idx) {

        std::vector<int> res(m);

        int k = 0;
        int j = 0;
        int r1 = m - 1;
        std::uint64_t n1 = n - 1;
        if (IsRep) n1 += r1;

        // block = C(n1, r1) counts completions that include j.
        for (; u64idx && r1 > 0; ++k, --n1, --r1) {
            std::uint64_t s = n1 - r1;

            for (; block <= u64idx; --n1, ++j, --s) {
                u64idx -= block;
                block *= s;
                block /= n1;
            }

            res[k] = j;
            if (!IsRep) ++j;

            // C(n1 - 1, r1 - 1) = block - C(n1 - 1, r1).
            // Using the complement avoids the potentially large block * r1.
            if (u64idx && r1 > 1) block -= block * s / n1;
        }

        // Rank zero takes the first available suffix. For one remaining
        // element the rank is its offset among the remaining candidates.
        j += static_cast<int>(u64idx);

        if (IsRep) {
            std::fill(res.begin() + k, res.end(), j);
        } else {
            std::iota(res.begin() + k, res.end(), j);
        }

        return res;
    }

    template <typename T>
    std::vector<int> NthCombMult(int n, int m, T rank,
                                 const std::vector<int> &Reps) {

        std::vector<int> res(m);
        MultisetBlocks<T> blocks(Reps, m);
        auto res_it = res.begin();

        for (int i = 0; i < n && m; ++i) {
            int take = std::min(m, Reps[i]);

            // More copies of the smallest available value come first.
            // Rank zero always takes the maximum feasible multiplicity.
            if (rank != 0) {
                blocks.Remove(Reps[i], m);

                while (take && rank >= blocks[m - take]) {
                    rank -= blocks[m - take];
                    --take;
                }
            }

            res_it = std::fill_n(res_it, take, i);
            m -= take;
        }

        return res;
    }

    template <bool IsRep>
    std::vector<int> NthCombExact(int n, int m, const mpz_class &inputIdx) {

        if (m == 0) return {};

        int r1 = m - 1;
        mpz_class block;

        if (IsRep) {
            NumCombsWithRepGmp(block, n, r1);
        } else {
            nChooseKGmp(block, n - 1, r1);
        }

        int s = IsRep ? n - 1 : n - m;

        // A valid index can exceed the first block. Check both before
        // extraction. Neither factor of block * s increases in NthComb64.
        if (block.fits_ulong_p() && inputIdx.fits_ulong_p()) {
            const std::uint64_t first = block.get_ui();

            if (s == 0 ||
                first <= std::numeric_limits<std::uint64_t>::max() / s) {
                return NthComb64<IsRep>(n, m, first, inputIdx.get_ui());
            }
        }

        mpz_class mpzIdx(inputIdx);
        std::vector<int> res(m);
        int k = 0;
        int j = 0;
        unsigned long n1 = static_cast<unsigned long>(s) + r1;

        for (; mpzIdx != 0 && r1 > 0; ++k, --n1, --r1) {
            for (; cmp(block, mpzIdx) <= 0; --n1, ++j, --s) {
                mpzIdx -= block;
                block *= s;
                mpz_divexact_ui(block.get_mpz_t(), block.get_mpz_t(), n1);
            }

            res[k] = j;
            if (!IsRep) ++j;

            if (mpzIdx != 0 && r1 > 1) {
                block *= r1;
                mpz_divexact_ui(block.get_mpz_t(), block.get_mpz_t(), n1);
            }
        }

        // A nonzero index now selects the last element, so it is below n - j.
        j += static_cast<int>(mpzIdx.get_si());

        if (IsRep) {
            std::fill(res.begin() + k, res.end(), j);
        } else {
            std::iota(res.begin() + k, res.end(), j);
        }

        return res;
    }
}

std::vector<int> nthComb(int n, int m, double dblIdx,
                         const mpz_class &mpzIdx,
                         const std::vector<int> &Reps) {

    if (m == 1) return {
        static_cast<int>(dblIdx)
    };

    const std::uint64_t block = nChooseK(n - 1, m - 1);

    // C(58,29) > 2^53, so min(m,n-m) <= 28 for native counts.
    return NthComb64<false>(n, m, block, static_cast<std::uint64_t>(dblIdx));
}

std::vector<int> nthCombRep(int n, int m, double dblIdx,
                            const mpz_class &mpzIdx,
                            const std::vector<int> &Reps) {

    if (m == 1) return {
        static_cast<int>(dblIdx)
    };

    const std::uint64_t block = NumCombsWithRep(n, m - 1);
    return NthComb64<true>(n, m, block, static_cast<std::uint64_t>(dblIdx));
}

std::vector<int> nthCombMult(int n, int m, double dblIdx,
                             const mpz_class &mpzIdx,
                             const std::vector<int> &Reps) {

    if (m == 1) return {
        static_cast<int>(dblIdx)
    };

    return NthCombMult(n, m, static_cast<std::uint64_t>(dblIdx), Reps);
}

std::vector<int> nthCombGmp(int n, int m, double dblIdx,
                            const mpz_class &mpzIdx,
                            const std::vector<int> &Reps) {

    return NthCombExact<false>(n, m, mpzIdx);
}

std::vector<int> nthCombRepGmp(int n, int m, double dblIdx,
                               const mpz_class &mpzIdx,
                               const std::vector<int> &Reps) {

    return NthCombExact<true>(n, m, mpzIdx);
}

std::vector<int> nthCombMultGmp(int n, int m, double dblIdx,
                                const mpz_class &mpzIdx,
                                const std::vector<int> &Reps) {

    return NthCombMult(n, m, mpzIdx, Reps);
}

nthCombPtr GetNthCombFunc(bool IsMult, bool IsRep, bool IsGmp) {

    if (IsGmp) {
        if (IsMult) {
            return(nthCombPtr(nthCombMultGmp));
        } else if (IsRep) {
            return(nthCombPtr(nthCombRepGmp));
        } else {
            return(nthCombPtr(nthCombGmp));
        }
    } else {
        if (IsMult) {
            return(nthCombPtr(nthCombMult));
        } else if (IsRep) {
            return(nthCombPtr(nthCombRep));
        } else {
            return(nthCombPtr(nthComb));
        }
    }
}
