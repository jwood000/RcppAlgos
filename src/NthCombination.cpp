#include "Combinations/NthCombination.h"
#include "Combinations/BigComboCount.h"
#include "Combinations/ComboCount.h"
#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>

namespace {
    // Adding k to the kth zero-based index turns a nondecreasing row into
    // a distinct combination of n + m - 1 elements in the same order.
    // Keep the original index i by advancing it only on skips for repetition.
    template <bool IsRep>
    std::vector<int> NthComb64(int n, int m, std::uint64_t total,
                               std::uint64_t rank) {

        std::vector<int> res(m);
        const int skips = IsRep ? n - 1 : n - m;
        const bool dense = m > skips;
        unsigned long q = static_cast<unsigned long>(skips) + m;
        int k = 0;
        int i = 0;

        for (; rank && k < m - 1; --q) {
            const int g = m - k;
            // Of C(q,g) completions, C(q-1,g-1) include i. For dense
            // choices subtract the block omitting i to bound the product.
            const std::uint64_t with = dense ?
                total - total * (q - g) / q : total * g / q;

            if (rank < with) {
                res[k++] = i;
                if (!IsRep) ++i;
                total = with;
            } else {
                ++i;
                rank -= with;
                total -= with;
            }
        }

        // Rank zero takes the first available suffix. For one remaining
        // element the rank is its offset among the remaining candidates.
        i += static_cast<int>(rank);

        if (IsRep) {
            std::fill(res.begin() + k, res.end(), i);
        } else {
            std::iota(res.begin() + k, res.end(), i);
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

    const std::uint64_t total = nChooseK(n, m);

    // C(58,29) > 2^53, so min(m,n-m) <= 28 for native counts.
    return NthComb64<false>(n, m, total, static_cast<std::uint64_t>(dblIdx));
}

std::vector<int> nthCombRep(int n, int m, double dblIdx,
                            const mpz_class &mpzIdx,
                            const std::vector<int> &Reps) {

    if (m == 1) return {
        static_cast<int>(dblIdx)
    };

    const std::uint64_t total = NumCombsWithRep(n, m);
    return NthComb64<true>(n, m, total, static_cast<std::uint64_t>(dblIdx));
}

std::vector<int> nthCombMult(int n, int m, double dblIdx,
                             const mpz_class &mpzIdx,
                             const std::vector<int> &Reps) {

    std::vector<int> res(m);
    std::vector<int> Counts = Reps;
    std::vector<int> TempReps = Reps;

    for (int k = 0, j = 0, n1 = n, r1 = m - 1; k < m; ++k, --r1) {

        ManageCountsVector(Counts, n1);
        double temp = MultisetCombRowNumFast(n1, r1, Counts);

        for (; temp <= dblIdx; ++j) {
            dblIdx -= temp;
            TempReps[j] = 0;

            if (static_cast<int>(Counts.size()) == (n - j)) {
                --n1;
                Counts.erase(Counts.begin());
            }

            ManageCountsVector(Counts, n1);
            temp = MultisetCombRowNumFast(n1, r1, Counts);
        }

        res[k] = j;
        --TempReps[j];
        if (TempReps[j] <= 0) ++j;
    }

    return res;
}

namespace {

template <bool IsRep>
std::vector<int> NthCombExact(int n, int m, const mpz_class &mpzIdx) {

    if (m == 0) return {};

    mpz_class temp;
    if (IsRep) {
        NumCombsWithRepGmp(temp, n, m);
    } else {
        nChooseKGmp(temp, n, m);
    }

    int skips = IsRep ? n - 1 : n - m;
    const int width = std::min(m, skips);

    // The validated rank is below the count. Both the count and the
    // chosen multiplier are nonincreasing throughout the recurrence.
    if (temp.fits_ulong_p()) {
        const std::uint64_t total = temp.get_ui();
        if (width == 0 ||
            total <= std::numeric_limits<std::uint64_t>::max() / width) {
            return NthComb64<IsRep>(n, m, total, mpzIdx.get_ui());
        }
    }

    mpz_class idx(mpzIdx);
    std::vector<int> res(m);
    // Of q remaining positions, skips can be omitted. The block
    // including the current position has size C(q - 1, m - k - 1).
    unsigned long q = static_cast<unsigned long>(skips) + m;
    temp *= m;
    mpz_divexact_ui(temp.get_mpz_t(), temp.get_mpz_t(), q);

    int j = 0;
    for (int k = 0; k < m - 1; ++k) {
        while (cmp(temp, idx) <= 0) {
            idx -= temp;
            temp *= skips;
            --skips;
            ++j;
            --q;
            mpz_divexact_ui(temp.get_mpz_t(), temp.get_mpz_t(), q);
        }

        res[k] = j;
        if (!IsRep) ++j;
        temp *= m - k - 1;
        --q;
        mpz_divexact_ui(temp.get_mpz_t(), temp.get_mpz_t(), q);
    }

    // Only one element remains, so 0 <= idx < n - j.
    res.back() = j + static_cast<int>(idx.get_si());
    return res;
}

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

// N.B. In the non-Gmp version, Counts is a vector. Here, we use a deque.
// We have empirically determined that using a vector with smaller cases is
// computationally faster than using a deque, even though the algorithmic
// complexity is larger. However, with larger cases, deque proves to be
// more efficient.
std::vector<int> nthCombMultGmp(int n, int m, double dblIdx,
                                const mpz_class &mpzIdx,
                                const std::vector<int> &Reps) {

    mpz_class idx(mpzIdx);
    mpz_class temp;

    std::vector<int> res(m);
    std::deque<int> Counts(Reps.cbegin(), Reps.cend());
    std::vector<int> TempReps(Reps.cbegin(), Reps.cend());

    for (int k = 0, n1 = n, j = 0, r1 = m - 1; k < m; ++k, --r1) {

        ManageCountsDeque(Counts, n1);
        MultisetCombRowNumGmp(temp, n1, r1, Counts);

        for (; cmp(temp, idx) <= 0; ++j) {
            idx -= temp;
            TempReps[j] = 0;

            if (static_cast<int>(Counts.size()) == (n - j)) {
                --n1;
                Counts.pop_front();
            }

            ManageCountsDeque(Counts, n1);
            MultisetCombRowNumGmp(temp, n1, r1, Counts);
        }

        res[k] = j;
        --TempReps[j];
        if (TempReps[j] <= 0) ++j;
    }

    return res;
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
