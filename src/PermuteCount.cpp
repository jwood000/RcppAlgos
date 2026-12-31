#include "Permutations/BigPermuteCount.h"
#include "CppConvert/Constants.h"
#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>

double NumPermsWithRep(const std::vector<int> &v) {
    mpz_class result;
    NumPermsWithRepGmp(result, v);
    return result.get_d();
}

double NumPermsNoRep(int n, int k) {
    double result = 1.0;

    for (double i = n, m = n - k; i > m; --i) {
        result *= i;
    }

    return result;
}

namespace {

    // Return std::numeric_limits<double>::infinity() to signal GMP dispatch.
    constexpr std::uint64_t maxCount = Significand53Int;

    // Why do we require m <= maxWidth in MultisetPermRowNum64?
    // We multiply before dividing by k, so the intermediate product
    // must fit in std::uint64_t. In the general case we have
    //
    //    k <= myMax <= m - j
    //    j + k <= m <= maxWidth
    //
    // With two values, the multiplier m - k + 1 is also at most m.
    // In both loops, block starts at 1 or a stored count <= maxCount.
    // After each division, we return early if adding block would exceed
    // maxCount. Thus block <= maxCount before every multiplication, so
    //
    //    block * m <= maxCount * maxWidth <= UINT64_MAX
    constexpr int maxWidth =
        std::numeric_limits<std::uint64_t>::max() / maxCount;

    // Randy Lai's multiset recurrence (arrangements, iterpc), scaled to
    // count words of each length directly instead of using factorials.
    //
    // Note, the 64 suffix refers to the integer arithmetic used throughout
    // the recurrence. We return double so that we can signal GMP dispatch
    // with infinity. Every finite result is exactly representable as a double.
    double MultisetPermRowNum64(int n, int m, std::int64_t omitted,
                                const std::vector<int> &Reps) {

        // Start with the most frequent value to keep the insertion loops
        // short. Relabeling the values does not change the count.
        const int first = std::max_element(Reps.cbegin(), Reps.cend()) -
                          Reps.cbegin();

        // With two values, choose k positions for the rarer one.
        if (n == 2) {
            const int minK = std::max(0, m - Reps[first]);
            const int maxK = std::min(m, Reps[1 - first]);

            // Start with C(m, 0) = 1 and count it only if k = 0 is feasible.
            // Each step needs C(m, k - 1), so we build up to minK using
            // native integers. Calling nChooseK(m, minK) would use GMP and
            // could return a double too large to convert to uint64_t.
            std::uint64_t total = (minK == 0) ? 1 : 0;
            std::uint64_t block = 1;

            // We need each block to calculate the next one, even though
            // we only start adding them to total when k reaches minK.
            for (int k = 1; k <= maxK; ++k) {
                block *= m - k + 1;
                block /= k;

                // The more frequent value can fill at least half the slots,
                // so minK <= m / 2. The blocks grow up to minK. If a block
                // we skip is already too large, so is the first one we add.
                if (block > maxCount - total) {
                    return std::numeric_limits<double>::infinity();
                }

                if (k >= minK) total += block;
            }

            return static_cast<double>(total);
        }

        std::int64_t available = Reps[first];
        std::vector<std::uint64_t> counts(m + 1);
        std::fill_n(counts.begin(), std::min(m, Reps[first]) + 1, 1);

        for (int i = 1; i < n; ++i) {
            const int freq = i == first ? Reps[0] : Reps[i];

            // At most 'omitted' of the available copies can be left out.
            // Descend so each source still counts only the previous values.
            const int minLen = std::max<std::int64_t>(0, available - omitted);
            const int maxLen = std::min<std::int64_t>(m - 1, available);

            for (int j = maxLen; j >= minLen; --j) {
                const int myMax = std::min(m - j, freq);
                std::uint64_t block = counts[j];

                for (int k = 1; k <= myMax; ++k) {
                    // Insert k identical copies in C(j + k, k) ways.
                    block *= (j + k);
                    block /= k;

                    // Every partial word can be extended to length m.
                    // An excess here therefore guarantees GMP dispatch.
                    if (block > maxCount - counts[j + k]) {
                        return std::numeric_limits<double>::infinity();
                    }

                    counts[j + k] += block;
                }
            }

            available += freq;
        }

        return static_cast<double>(counts[m]);
    }
}

double MultisetPermRowNum(int n, int m, const std::vector<int> &Reps) {

    if (n < 2 || m < 1) {
        return 1.0;
    }

    const std::int64_t sumFreqs = std::accumulate(
        Reps.cbegin(), Reps.cend(), std::int64_t(0)
    );

    if (m == sumFreqs) {
        std::vector<int> freqs(sumFreqs);

        for (int i = 0, k = 0; i < static_cast<int>(Reps.size()); ++i) {
            for (int j = 0; j < Reps[i]; ++j, ++k) {
                freqs[k] = i;
            }
        }

        return NumPermsWithRep(freqs);
    }

    if (m > sumFreqs) {
        return 0.0;
    }

    if (m <= maxWidth) {
        return MultisetPermRowNum64(n, m, sumFreqs - m, Reps);
    }

    mpz_class result;
    MultisetPermRowNumGmp(result, n, m, Reps);

    return cmp(result, Significand53) > 0 ?
        std::numeric_limits<double>::infinity() : result.get_d();
}

std::vector<int> nonZeroVec(const std::vector<int> &v) {
    std::vector<int> nonZero;

    for (std::size_t i = 0; i < v.size(); i++) {
        if (v[i] > 0) {
            nonZero.push_back(v[i]);
        }
    }

    return nonZero;
}
