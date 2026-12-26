#include "NumbersUtils/MotleyStartIndex.h"
#include "NumbersUtils/libdivide.h"
#include <vector>
#include <cmath>

namespace MotleyPrimes {

    template <typename T>
    void PrimeFactorizationSieve(T m, T retN, T offsetStrt,
                                 const std::vector<T> &primes,
                                 std::vector<std::vector<T>> &primeList) {

        const T n = retN;
        const T myRange = (n - m) + 1;
        // Initialization and marking cursors may advance past the final value.
        std::int64_t myNum = m;

        if (n > 3) {
            std::vector<std::uint8_t> myMemory(myRange, 1u);
            const T sqrtBound = std::sqrt(static_cast<double>(retN));

            // Both passes visit p, p^2, ... through n. Check before
            // multiplying so the next power always fits in T.
            for (auto p = primes.cbegin(); (*p) <= sqrtBound; ++p) {
                const T maxBase = n / *p;
                T myStep = 1;
                while (myStep <= maxBase) {
                    myStep *= *p;
                    const T myStart = m < 2 ? myStep - 1 :
                        getStartIndexPowP(m, myStep, *p);

                    for (std::int64_t j = myStart; j < myRange; j += myStep) {
                        ++myMemory[j];
                    }
                }
            }

            std::vector<uint8_t>::iterator myMalloc;
            typename std::vector<std::vector<T>>::iterator it2d;
            const auto itEnd = primeList.begin() + offsetStrt + myRange;

            if (myNum < 2) {
                ++myNum;
                it2d = primeList.begin() + 1;
                myMalloc = myMemory.begin() + 1;
            } else {
                it2d = primeList.begin() + offsetStrt;
                myMalloc = myMemory.begin();
            }

            for (; it2d != itEnd; ++it2d, ++myNum, ++myMalloc) {
                it2d->reserve(*myMalloc);
                it2d->push_back(static_cast<T>(myNum));
            }

            const T offsetRange = myRange + offsetStrt;
            for (auto p = primes.cbegin(); (*p) <= sqrtBound; ++p) {
                const T maxBase = n / *p;
                const libdivide::divider<T> fastDiv(*p);
                T myStep = 1;
                while (myStep <= maxBase) {
                    myStep *= *p;
                    const T start = m < 2 ? myStep - 1 :
                        getStartIndexPowP(m, myStep, *p);
                    const std::int64_t myStart = static_cast<std::int64_t>(offsetStrt) + start;

                    for (std::int64_t j = myStart; j < offsetRange; j += myStep) {
                        if (primeList[j].back() > *p) {
                            primeList[j].back() /= fastDiv;
                            primeList[j].insert(primeList[j].end() - 1, *p);
                        }
                    }
                }
            }
        } else { // edge case where m,n = 2 or 3
            int strt = 0;

            if (m == 1) {
                ++strt;
                ++myNum;
            }

            for (int i = strt; i < myRange; ++i, ++myNum) {
                primeList[i].push_back(static_cast<T>(myNum));
            }
        }
    }
}

template void MotleyPrimes::PrimeFactorizationSieve(
        std::int64_t, std::int64_t, std::int64_t,
        const std::vector<std::int64_t>&,
        std::vector<std::vector<std::int64_t>>&
);

template void MotleyPrimes::PrimeFactorizationSieve(
        int, int, int, const std::vector<int>&,
        std::vector<std::vector<int>>&
);
