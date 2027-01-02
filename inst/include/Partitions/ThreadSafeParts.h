#pragma once

#include "Partitions/PartitionsTypes.h"

void StandardPartitions(
    int* mat, std::vector<int> &z, PartitionType ptype, double lower,
    mpz_class &lowerMpz, int nCols, int width, int nRows, int nThreads,
    int lastCol, int lastElem, int tar, bool mapIncZero, int strtLen, int cap,
    bool IsGmp, bool IsComb, bool includeZero, bool IsComp, int zeroBudget
);

template <typename T>
void GeneralPartitions(
    T* mat, const std::vector<T> &v, const std::vector<int> &Reps,
    std::vector<int> &z, const PartDesign &part, double lower,
    mpz_class &lowerMpz, int nCols, int nRows, int nThreads,
    int lastCol, int lastElem, int strtLen, int cap, bool IsComb
);
