#include "NumbersUtils/MotleyStartIndex.h"
#include "NumbersUtils/Eratosthenes.h"
#include "NumbersUtils/libdivide.h"
#include <cmath>

namespace MotleyPrimes {

    template <typename T, typename U>
    void EulerPhiSieve(T m, U retN, T offsetStrt,
                       const std::vector<T> &primes,
                       std::vector<T> &numSeq,
                       U* EulerPhis) {

        const T n = static_cast<T>(retN);
        const T myRange = (n - m) + 1;

        if (m < 2) {
            for (T i = 0; i < myRange; ++i) {
                EulerPhis[i] = static_cast<U>(m + i);
            }

            bool tempPar = false;
            std::vector<T> fullPrimes;
            const std::int_fast64_t intMin = static_cast<std::int_fast64_t>(m);
            const std::int_fast64_t intMax = static_cast<std::int_fast64_t>(retN);
            std::vector<std::vector<T>> tempList;
            PrimeSieve::PrimeSieveMain(tempList, fullPrimes, intMin, intMax, tempPar);

            for (auto p: fullPrimes) {
                const libdivide::divider<T> fastDiv(p);
                // The final marking step can pass the integer output limit.
                for (std::int64_t j = (p - 1); j < n; j += p) {
                    T myNum = static_cast<T>(EulerPhis[j]);
                    myNum /= fastDiv;
                    EulerPhis[j] -= static_cast<U>(myNum);
                }
            }
            return;
        }

        for (T i = 0; i < myRange; ++i) {
            const T myNum = m + i;
            EulerPhis[offsetStrt + i] = static_cast<U>(myNum);
            numSeq[offsetStrt + i] = myNum;
        }

        if (n > 3) {
            typename std::vector<T>::const_iterator p;
            const T sqrtBound = static_cast<T>(std::sqrt(static_cast<double>(retN)));
            const T offsetRange = myRange + offsetStrt;

            for (p = primes.cbegin(); (*p) <= sqrtBound; ++p) {
                const std::int64_t myStart = static_cast<std::int64_t>(offsetStrt) +
                    getStartIndexPowP(m, *p, *p);
                const libdivide::divider<T> fastDiv(*p);

                for (std::int64_t j = myStart; j < offsetRange; j += *p) {
                    numSeq[j] /= fastDiv;
                    T myNum = static_cast<T>(EulerPhis[j]);
                    myNum /= fastDiv;
                    EulerPhis[j] -= static_cast<U>(myNum);
                }

                // The first pass already applied the totient correction.
                // Strip every remaining copy of p, including when n is p^k.
                const T maxBase = n / *p;
                T myStep = *p;
                while (myStep <= maxBase) {
                    myStep *= *p;
                    const std::int64_t myStart = static_cast<std::int64_t>(offsetStrt) +
                        getStartIndexPowP(m, myStep, *p);

                    for (std::int64_t j = myStart; j < offsetRange; j += myStep) {
                        numSeq[j] /= fastDiv;
                    }
                }
            }

            for (T i = offsetStrt; i < offsetRange; ++i) {
                if (numSeq[i] > 1) {
                    T myNum = static_cast<T>(EulerPhis[i]);
                    myNum /= numSeq[i];
                    EulerPhis[i] -= static_cast<U>(myNum);
                }
            }

        } else { // edge case where m,n = 2 or 3
            for (int i = 0; i < myRange; ++i) {
                --EulerPhis[i];
            }
        }
    }
}

template void MotleyPrimes::EulerPhiSieve(int, int, int,
                                          const std::vector<int>&,
                                          std::vector<int>&, int*);

template void MotleyPrimes::EulerPhiSieve(std::int64_t, double, std::int64_t,
                                          const std::vector<std::int64_t>&,
                                          std::vector<std::int64_t>&, double*);
