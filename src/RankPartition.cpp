#include "Partitions/RankPartition.h"
#include "Partitions/MultisetCountEngine.h"
#include "Partitions/MultisetCountClass.h"
#include "Partitions/PartitionsCountDistinct.h"
#include "Partitions/PartitionsCountRep.h"
#include "Partitions/PartitionsCount.h"
#include <memory>
#include <numeric>
#include <vector>

void rankPartsRepLen(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    dblIdx = 0;

    --n;
    --m;

    for (int i = 0, j = 0; i < (width - 1); ++i, --n, --m, ++iter) {
        double block = CountPartsRepLen(n, m);

        for (int idx = *iter; j < idx; ++j) {
            n -= (m + 1);
            dblIdx += block;
            block = CountPartsRepLen(n, m);
        }
    }
}

void rankPartsRepLenGmp(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    mpzIdx = 0;

    --n;
    --m;

    mpz_class block;
    const PartitionType ptype = PartitionType::RepShort;
    std::unique_ptr<CountClass> Counter = MakeCount(ptype);

    Counter->SetArrSize(ptype, n, m);
    Counter->InitializeMpz();

    for (int i = 0, j = 0; i < (width - 1); ++i, --n, --m, ++iter) {
        Counter->GetCount(block, n, m);

        for (int idx = *iter; j < idx; ++j) {
            n -= (m + 1);
            mpzIdx += block;
            Counter->GetCount(block, n, m);
        }
    }
}

void rankPartsRepShort(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> &Reps
) {

    rankPartsRepLen(iter, n, m, cap, k, dblIdx, mpzIdx, Reps);
}

void rankPartsRepShortGmp(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> &Reps
) {

    rankPartsRepLenGmp(iter, n, m, cap, k, dblIdx, mpzIdx, Reps);
}

void rankPartsRep(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> &Reps
) {

    rankPartsRepLen(iter, n * 2, m, cap, k, dblIdx, mpzIdx, Reps);
}

void rankPartsRepGmp(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> &Reps
) {

    rankPartsRepLenGmp(iter, n * 2, m, cap, k, dblIdx, mpzIdx, Reps);
}

void rankPartsRepCap(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    dblIdx = 0;

    --n;
    --m;

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);

    for (int i = 0, j = 0; i < (width - 1); ++i, --n, --m, ++iter) {
        double block = CountPartsRepLenRstrctd(n, m, allowed);

        for (int idx = *iter; j < idx; ++j) {
            n -= (m + 1);
            allowed.pop_back();
            dblIdx += block;
            block = CountPartsRepLenRstrctd(n, m, allowed);
        }
    }
}

void rankPartsRepCapGmp(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    mpzIdx = 0;

    --n;
    --m;

    mpz_class block;
    const PartitionType ptype = PartitionType::RepCapped;
    std::unique_ptr<CountClass> Counter = MakeCount(ptype);

    Counter->SetArrSize(ptype, n, m);
    Counter->InitializeMpz();

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);

    for (int i = 0, j = 0; i < (width - 1); ++i, --n, --m, ++iter) {
        Counter->GetCount(block, n, m, allowed, k);

        for (int idx = *iter; j < idx; ++j) {
            n -= (m + 1);
            allowed.pop_back();
            mpzIdx += block;
            Counter->GetCount(block, n, m, allowed, k);
        }
    }
}

void rankPartsDistinctLen(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    dblIdx = 0;

    n -= m;
    --m;

    for (int i = 0, j = 0; i < (width - 1); ++i, n -= m, --m, ++j, ++iter) {
        double block = CountPartsDistinctLen(n, m);

        for (int idx = *iter; j < idx; ++j) {
            n -= (m + 1);
            dblIdx += block;
            block = CountPartsDistinctLen(n, m);
        }
    }
}

void rankPartsDistinctLenGmp(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    mpzIdx = 0;

    n -= m;
    --m;

    mpz_class block;
    const PartitionType ptype = PartitionType::DistinctNoZero;
    std::unique_ptr<CountClass> Counter = MakeCount(ptype);

    Counter->SetArrSize(ptype, n, m);
    Counter->InitializeMpz();

    for (int i = 0, j = 0; i < (width - 1); ++i, n -= m, --m, ++j, ++iter) {
        Counter->GetCount(block, n, m);

        for (int idx = *iter; j < idx; ++j) {
            n -= (m + 1);
            mpzIdx += block;
            Counter->GetCount(block, n, m);
        }
    }
}

void rankPartsDistinctOneZero(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> &Reps
) {

    rankPartsDistinctLen(iter, n, m, cap, k, dblIdx, mpzIdx, Reps);
}

void rankPartsDistinctOneZeroGmp(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> &Reps
) {

    rankPartsDistinctLenGmp(iter, n, m, cap, k, dblIdx, mpzIdx, Reps);
}

void rankPartsDistinctMZ(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    dblIdx = 0;

    bool incr_j = false;
    --m;

    std::vector<int> empty_allowed;

    for (int i = 0, j = 0; i < (width - 1); ++i, --m, ++iter) {
        double block = (incr_j || i >= (width - k)) ?
                      CountPartsDistinctLen(n, m) :
                      CountPartsDistinctMZ(n, m, empty_allowed, k);

        for (int idx = *iter; j < idx; ++j) {
            incr_j = true;
            n -= (m + 1);
            dblIdx += block;
            block = CountPartsDistinctLen(n, m);
        }

        if (incr_j || (i + 1) >= (width - k)) {
            ++j;
            n -= m;
        }
    }
}

void rankPartsDistinctMZGmp(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    mpzIdx = 0;

    bool incr_j = false;
    --m;

    mpz_class block;
    const PartitionType ptype = PartitionType::DistinctMZ;
    std::unique_ptr<CountClass> Counter = MakeCount(ptype);

    Counter->SetArrSize(ptype, n, m);
    Counter->InitializeMpz();

    std::vector<int> empty_allowed;

    for (int i = 0, j = 0; i < (width - 1); ++i, --m, ++iter) {
        const bool bLiteral = !(incr_j || i >= (width - k));
        Counter->GetCount(block, n, m, empty_allowed, k, bLiteral);

        for (int idx = *iter; j < idx; ++j) {
            incr_j = true;
            n -= (m + 1);
            mpzIdx += block;
            Counter->GetCount(block, n, m, empty_allowed, k, false);
        }

        if (incr_j || (i + 1) >= (width - k)) {
            ++j;
            n -= m;
        }
    }
}

void rankPartsDistinctCap(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    dblIdx = 0;

    n -= m;
    --cap;
    --m;

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);

    for (int i = 0, j = 0; i < (width - 1); ++i, n -= m, --m, ++j, ++iter) {
        double block = CountPartsDistLenRstrctd(n, m, allowed, k);

        for (int idx = *iter; j < idx; ++j) {
            n -= (m + 1);
            allowed.pop_back();
            dblIdx += block;
            block = CountPartsDistLenRstrctd(n, m, allowed, k);
        }

        allowed.pop_back();
    }
}

void rankPartsDistinctCapGmp(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    mpzIdx = 0;

    n -= m;
    --cap;
    --m;

    mpz_class block;
    const PartitionType ptype = PartitionType::DistinctCapped;
    std::unique_ptr<CountClass> Counter = MakeCount(ptype);

    Counter->SetArrSize(ptype, n, m);
    Counter->InitializeMpz();

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);

    for (int i = 0, j = 0; i < (width - 1); ++i, n -= m, --m, ++j, ++iter) {
        Counter->GetCount(block, n, m, allowed, k);

        for (int idx = *iter; j < idx; ++j) {
            n -= (m + 1);
            allowed.pop_back();
            mpzIdx += block;
            Counter->GetCount(block, n, m, allowed, k);
        }

        allowed.pop_back();
    }
}

void rankPartsDistinctCapMZ(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    dblIdx = 0;

    bool incr_j = false;
    --m;

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);

    for (int i = 0, j = 0; i < (width - 1); ++i, --m, ++iter) {
        double block = (incr_j || i >= (width - k)) ?
                    CountPartsDistLenRstrctd(n, m, allowed, k) :
                    CountPartsDistinctRstrctdMZ(n, m, allowed, k);

        for (int idx = *iter; j < idx; ++j) {
            incr_j = true;
            n -= (m + 1);
            allowed.pop_back();
            dblIdx += block;
            block = CountPartsDistLenRstrctd(n, m, allowed, k);
        }

        if (incr_j || (i + 1) >= (width - k)) {
            ++j;
            n -= m;
            allowed.pop_back();
        }
    }
}

void rankPartsDistinctCapMZGmp(
    std::vector<int>::iterator iter, int n, int m, int cap, int k,
    double &dblIdx, mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    mpzIdx = 0;

    bool incr_j = false;
    --m;

    mpz_class block;
    const PartitionType ptype = PartitionType::DistinctCappedMZ;
    std::unique_ptr<CountClass> Counter = MakeCount(ptype);

    Counter->SetArrSize(ptype, n, m);
    Counter->InitializeMpz();

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);

    for (int i = 0, j = 0; i < (width - 1); ++i, --m, ++iter) {
        const bool bLiteral = !(incr_j || i >= (width - k));
        Counter->GetCount(block, n, m, allowed, k, bLiteral);

        for (int idx = *iter; j < idx; ++j) {
            incr_j = true;
            n -= (m + 1);
            allowed.pop_back();
            mpzIdx += block;
            Counter->GetCount(block, n, m, allowed, k, false);
        }

        if (incr_j || (i + 1) >= (width - k)) {
            ++j;
            n -= m;
            allowed.pop_back();
        }
    }
}

// Both multiset rankers use the contract in RankPartition.h. Public freqs
// validation rejects zero multiplicities; zero-valued parts are still valid.
// Only the front bucket is consumed; later buckets stay positive until reached.
// The validated row guarantees an available selected bucket. If reserving
// the current bucket gives -1, that selection must be in a later bucket.
// Otherwise, j < *iter guarantees a later bucket whenever we erase one.
// These invariants keep front() valid without repeated emptiness checks.
void rankPartsMultiset(
    std::vector<int>::iterator iter, int n, int m, int cap, int /* k */,
    double &dblIdx, mpz_class & /* mpzIdx */, const std::vector<int> &Reps
) {

    const int width = m;
    dblIdx = 0;

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);
    std::vector<int> lclReps(Reps);
    MultisetCountEngine<false> counter;
    --n;
    --m;

    // As in unranking, j is the original bucket offset and allowed is 1..k.
    // Reserve each candidate before counting its suffix. Advancing a bucket
    // shifts the candidate and all m remaining parts, so n -= m + 1.
    for (int i = 0, j = 0; i < (width - 1); ++i, --n, --m, ++iter) {
        --lclReps.front();

        if (lclReps.front() < 0) {
            lclReps.erase(lclReps.begin());
            allowed.pop_back();
            n -= (m + 1);
            ++j;
            --lclReps.front();
        }

        // Input values and multiplicities are validated by the caller.
        // Only blocks preceding the selected value contribute to its rank.
        for (; j < *iter; ++j) {
            dblIdx += counter.Count(n, m, allowed, lclReps);
            lclReps.erase(lclReps.begin());
            allowed.pop_back();
            --lclReps.front();
            n -= (m + 1);
        }
    }
}

void rankPartsMultisetGmp(
    std::vector<int>::iterator iter, int n, int m, int cap, int /* k */,
    double & /* dblIdx */, mpz_class &mpzIdx, const std::vector<int> &Reps
) {

    const int width = m;
    mpzIdx = 0;

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);
    std::vector<int> lclReps(Reps);
    --n;
    --m;

    mpz_class block;
    PartsMultiset counter(Reps);
    counter.SetArrSize(PartitionType::Multiset, n, m);
    counter.InitializeMpz();

    // As in unranking, j is the original bucket offset and allowed is 1..k.
    // Reserve each candidate before counting its suffix. Advancing a bucket
    // shifts the candidate and all m remaining parts, so n -= m + 1.
    for (int i = 0, j = 0; i < (width - 1); ++i, --n, --m, ++iter) {
        --lclReps.front();

        if (lclReps.front() < 0) {
            lclReps.erase(lclReps.begin());
            allowed.pop_back();
            n -= (m + 1);
            ++j;
            --lclReps.front();
        }

        // Input values and multiplicities are validated by the caller.
        // Only blocks preceding the selected value contribute to its rank.
        for (; j < *iter; ++j) {
            counter.GetCount(block, n, m, allowed, lclReps);
            mpzIdx += block;
            lclReps.erase(lclReps.begin());
            allowed.pop_back();
            --lclReps.front();
            n -= (m + 1);
        }
    }
}
