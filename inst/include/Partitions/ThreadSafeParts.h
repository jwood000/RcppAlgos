#pragma once

#include "Partitions/PartitionsTypes.h"

// Both launchers use n - part.mapIncZero as the cap for unranking.
// Shifting 0:4 to 1:5 for weak compositions raises this cap to 5
// while part.cap remains 4.
void StandardPartitions(
    int* mat, std::vector<int> &z, const PartDesign &part, double lower,
    mpz_class &lowerMpz, int nCols, int nRows, int nThreads,
    int lastCol, int lastElem, int strtLen, int cap
);

template <typename T>
void GeneralPartitions(
    T* mat, const std::vector<T> &v, const std::vector<int> &Reps,
    std::vector<int> &z, const PartDesign &part, double lower,
    mpz_class &lowerMpz, int nCols, int nRows, int nThreads,
    int lastCol, int lastElem, int strtLen, int cap
);
