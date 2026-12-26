#include "cpp11/R.hpp"
#include "Combinations/BigComboCount.h"
#include <gmpxx.h>
#include <vector>

// Returns number of k-combinations from n elements.
// Mathematically speaking, we have: n! / (m! * (n - m)!)
//
// Using gmp function to get rid of floating point errors.
// E.g. choose(92, 13) = 2232785266876081
// shoule be gmp::chooseZ(92, 13) = 2232785266876080
//
// Returns the binomial coefficient "n choose m" as a double.
//
// Notes:
// * For counting routines that operate in double, we still compute the
//   coefficient with GMP (mpz_bin_uiui) to avoid floating-point drift in
//   intermediate calculations (e.g., R's choose()).
// * The returned double is only guaranteed to represent the integer exactly
//   when the true value is <= 2^53 - 1 (the largest consecutive integer
//   representable in IEEE-754 double). Callers must enforce this when exact
//   integer semantics are required.
// * For invalid inputs (n < 0, m < 0, or m > n) we return 0, which matches
//   the combinatorial convention used in inclusion-exclusion sums.
double nChooseK(int n, int m) {

    if (n < 0 || m < 0 || m > n) {
        return 0.0;
    }

    if (m == n || m == 0) {
        return 1.0;
    }

    mpz_class temp;
    mpz_bin_uiui(temp.get_mpz_t(),
                 static_cast<unsigned long>(n),
                 static_cast<unsigned long>(m));

    return temp.get_d();
}

double NumCombsWithRep(int n, int m) {
    mpz_class total;
    NumCombsWithRepGmp(total, n, m);
    return total.get_d();
}

// Only add nonnegative counts when deciding whether GMP is needed.
double MultisetCombRowNum(int n, int m, const std::vector<int> &Reps) {

    if (m < 1 || n <= 1) {
        return 1;
    }

    const int m1 = m + 1;
    const int limit = (m1 > Reps[0] + 1) ? Reps[0] + 1 : m1;

    std::vector<double> temp(m1);
    std::vector<double> triangleVec(m1);

    for (int i = 0; i < limit; ++i) {
        triangleVec[i] = 1;
    }

    temp = triangleVec;

    for (int k = 1; k < n; ++k) {
        for (int i = m; i > 0; --i) {
            int myMax = i - Reps[k];

            if (myMax < 0) {
                myMax = 0;
            }

            double tempSum = 0;

            for (int j = myMax; j <= i; ++j) {
                tempSum += triangleVec[j];
            }

            temp[i] = tempSum;
        }

        triangleVec = temp;
    }

    return triangleVec[m];
}
