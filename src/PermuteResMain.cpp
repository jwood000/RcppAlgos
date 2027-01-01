#include "Permutations/PermuteResGlue.h"
#include "NthResult.h"
#include "ThreadBatch.h"
#include <gmpxx.h>

template <typename T>
void PermuteResMain(T* mat, const std::vector<T> &v, const funcPtr<T> myFun,
                    int n, int m, bool Parallel, bool IsRep, bool IsMult,
                    bool IsGmp, const std::vector<int> &freqs,
                    std::vector<int> &z, const std::vector<int> &myReps,
                    double lower, mpz_class &lowerMpz, int nRows,
                    int nThreads) {

    if (Parallel) {
        const std::size_t nCols = static_cast<std::size_t>(m) + 1;
        RcppParallel::RMatrix<T> parMat(mat, nRows, nCols);

        const int stepSize = nRows / nThreads;
        int nextStep = stepSize;
        int step = 0;

        const nthResultPtr nthResFun = GetNthResultFunc(false, IsMult,
                                                        IsRep, IsGmp);
        std::vector<std::vector<int>> zs(nThreads, z);
        RcppAlgos::ThreadBatch batch(nThreads);

        for (int j = 0; j < (nThreads - 1);
             ++j, step += stepSize, nextStep += stepSize) {

            batch.launch([&, j, step, nextStep] {
                PermuteResPar(parMat, v, zs[j], n, m, step, nextStep,
                              freqs, myFun, IsMult, IsRep);
            });

            SetNextIter(myReps, zs[j + 1], nthResFun, lower, lowerMpz,
                        stepSize, n, m, IsGmp, false, IsRep, IsMult);
        }

        batch.launch([&, step] {
            PermuteResPar(parMat, v, zs.back(), n, m, step, nRows,
                          freqs, myFun, IsMult, IsRep);
        });

        batch.finish();
        z.swap(zs.back());
    } else {
        PermuteResStd(mat, v, z, n, m, nRows, IsMult, IsRep, freqs, myFun);
    }
}

template void PermuteResMain(int*, const std::vector<int>&,
                             const funcPtr<int>, int, int, bool, bool, bool,
                             bool, const std::vector<int>&, std::vector<int>&,
                             const std::vector<int>&, double,
                             mpz_class&, int, int);

template void PermuteResMain(double*, const std::vector<double>&,
                             const funcPtr<double>, int, int, bool, bool, bool,
                             bool, const std::vector<int>&, std::vector<int>&,
                             const std::vector<int>&, double,
                             mpz_class&, int, int);
