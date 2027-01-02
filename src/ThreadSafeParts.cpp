#include "Partitions/PartitionsManager.h"
#include "Partitions/NthPartition.h"
#include "ThreadBatch.h"

void StandardPartitions(
    int* mat, std::vector<int> &z, PartitionType ptype, double lower,
    mpz_class &lowerMpz, int nCols, int width, int nRows, int nThreads,
    int lastCol, int lastElem, int tar, bool mapIncZero, int strtLen, int cap,
    bool IsGmp, bool IsComb, bool includeZero, bool IsComp, int zeroBudget
) {

    if (nThreads > 1 && (IsComb || IsComp)) {
        RcppParallel::RMatrix<int> parMat(mat, nRows, nCols);

        const int stepSize = nRows / nThreads;
        int nextStep = stepSize;
        int step = 0;

        const nthPartsPtr nthPartFun =
            GetNthPartsFuncOrStop(ptype, IsGmp, mapIncZero);
        std::vector<std::vector<int>> zs(nThreads, z);
        const std::vector<int> Reps;
        RcppAlgos::ThreadBatch batch(nThreads);

        for (int j = 0; j < (nThreads - 1);
             ++j, step += stepSize, nextStep += stepSize) {

            batch.launch([&, j, step, nextStep] {
                PartsStdParallel(parMat, zs[j], step, width, lastElem,
                                 lastCol, nextStep, ptype, zeroBudget);
            });

            if (IsGmp) {
                lowerMpz += stepSize;
            } else {
                lower += stepSize;
            }

            zs[j + 1] = nthPartFun(
                tar, width, cap, strtLen, lower, lowerMpz, Reps
            );

            if (!includeZero) {
                for (auto &z_i: zs[j + 1]) {
                    ++z_i;
                }
            }
        }

        batch.launch([&, step] {
            PartsStdParallel(parMat, zs.back(), step, width, lastElem,
                             lastCol, nRows, ptype, zeroBudget);
        });

        batch.finish();
    } else {
        PartsStdManager(
            mat, z, width, lastElem, lastCol, nRows, ptype, zeroBudget
        );
    }
}

template <typename T>
void GeneralPartitions(
    T* mat, const std::vector<T> &v, const std::vector<int> &Reps,
    std::vector<int> &z, const PartDesign &part, double lower,
    mpz_class &lowerMpz, int nCols, int nRows, int nThreads,
    int lastCol, int lastElem, int strtLen, int cap, bool IsComb
) {

    if (nThreads > 1 && (IsComb || part.isComp)) {
        RcppParallel::RMatrix<T> parMat(mat, nRows, nCols);

        const int stepSize = nRows / nThreads;
        int nextStep = stepSize;
        int step = 0;

        const nthPartsPtr nthPartFun =
            GetNthPartsFuncOrStop(part.ptype, part.isGmp, part.mapIncZero);
        std::vector<std::vector<int>> zs(nThreads, z);
        RcppAlgos::ThreadBatch batch(nThreads);

        for (int j = 0; j < (nThreads - 1);
             ++j, step += stepSize, nextStep += stepSize) {

            batch.launch([&, j, step, nextStep] {
                PartsGenParallel(parMat, v, Reps, zs[j], step, part.width,
                                 lastElem, lastCol, nextStep,
                                 part.ptype, part.maxZeros);
            });

            if (part.isGmp) {
                lowerMpz += stepSize;
            } else {
                lower    += stepSize;
            }

            zs[j + 1] = nthPartFun(
                part.mapTar, part.width, cap, strtLen, lower, lowerMpz, Reps
            );
        }

        batch.launch([&, step] {
            PartsGenParallel(parMat, v, Reps, zs.back(), step, part.width,
                             lastElem, lastCol, nRows,
                             part.ptype, part.maxZeros);
        });

        batch.finish();
    } else {
        PartsGenManager(mat, v, Reps, z, part.width, lastElem,
                        lastCol, nRows, part.ptype, part.maxZeros);
    }
}

template void GeneralPartitions(
    int*, const std::vector<int>&, const std::vector<int>&,
    std::vector<int>&, const PartDesign&, double, mpz_class&,
    int, int, int, int, int, int, int, bool
);

template void GeneralPartitions(
    double*, const std::vector<double>&, const std::vector<int>&,
    std::vector<int>&, const PartDesign&, double, mpz_class&,
    int, int, int, int, int, int, int, bool
);
