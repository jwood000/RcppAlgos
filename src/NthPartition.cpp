#include "Partitions/PartitionsCountMultiset.h"
#include "Partitions/PartitionsCountDistinct.h"
#include "Partitions/MultisetCountEngine.h"
#include "Partitions/MultisetCountClass.h"
#include "Partitions/PartitionsCountRep.h"
#include "Partitions/PartitionsCount.h"
#include "Partitions/NthPartition.h"
#include <memory>
#include <numeric>
#include <vector>

// See NthPartition.h for block-scan and offset-representation conventions.

std::vector<int> nthPartsRepLen(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    const int max_n = n;

    std::vector<int> res(width);
    --n;
    --m;

    for (int i = 0, j = 0; i < (width - 1); ++i, --n, --m) {
        for (double block = CountPartsRepLen(n, m); block <= dblIdx; ++j) {
            n -= (m + 1);
            dblIdx -= block;
            block = CountPartsRepLen(n, m);
        }

        res[i] = j;
    }

    // See OFFSET (POSITIVE) REPRESENTATION NOTE
    res.back() = (max_n - width) - std::accumulate(res.begin(), res.end(), 0);
    return res;
}

std::vector<int> nthPartsRepLenGmp(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    const int max_n = n;

    std::vector<int> res(width);
    --n;
    --m;

    mpz_class block;
    mpz_class index(mpzIdx);

    const PartitionType ptype = PartitionType::RepShort;
    std::unique_ptr<CountClass> Counter = MakeCount(ptype);

    Counter->SetArrSize(ptype, n, m);
    Counter->InitializeMpz();

    for (int i = 0, j = 0; i < (width - 1); ++i, --n, --m) {
        Counter->GetCount(block, n, m);

        for (; cmp(block, index) <= 0; ++j) {
            n -= (m + 1);
            index -= block;
            Counter->GetCount(block, n, m);
        }

        res[i] = j;
    }

    // See OFFSET (POSITIVE) REPRESENTATION NOTE
    res.back() = (max_n - width) - std::accumulate(res.begin(), res.end(), 0);
    return res;
}

std::vector<int> nthPartsRepShort(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> &Reps
) {

    return nthPartsRepLen(n, m, cap, k, dblIdx, mpzIdx, Reps);
}

std::vector<int> nthPartsRepShortGmp(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> &Reps
) {

    return nthPartsRepLenGmp(n, m, cap, k, dblIdx, mpzIdx, Reps);
}

std::vector<int> nthPartsRep(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> &Reps
) {

    return nthPartsRepLen(n * 2, m, cap, k, dblIdx, mpzIdx, Reps);
}

std::vector<int> nthPartsRepGmp(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> &Reps
) {

    return nthPartsRepLenGmp(n * 2, m, cap, k, dblIdx, mpzIdx, Reps);
}

std::vector<int> nthPartsRepCap(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    const int max_n = n;

    std::vector<int> res(width);
    --n;
    --m;

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);

    for (int i = 0, j = 0; i < (width - 1); ++i, --n, --m) {
        for (double block = CountPartsRepLenRstrctd(n, m, allowed);
             block <= dblIdx; ++j) {
            n -= (m + 1);
            allowed.pop_back();
            dblIdx -= block;
            block = CountPartsRepLenRstrctd(n, m, allowed);
        }

        res[i] = j;
    }

    // See OFFSET (POSITIVE) REPRESENTATION NOTE
    res.back() = (max_n - width) - std::accumulate(res.begin(), res.end(), 0);
    return res;
}

std::vector<int> nthPartsRepCapGmp(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    const int max_n = n;

    std::vector<int> res(width);
    --n;
    --m;

    mpz_class block;
    mpz_class index(mpzIdx);

    const PartitionType ptype = PartitionType::RepCapped;
    std::unique_ptr<CountClass> Counter = MakeCount(ptype);

    Counter->SetArrSize(ptype, n, m);
    Counter->InitializeMpz();

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);

    for (int i = 0, j = 0; i < (width - 1); ++i, --n, --m) {
        Counter->GetCount(block, n, m, allowed);

        for (; cmp(block, index) <= 0; ++j) {
            n -= (m + 1);
            allowed.pop_back();
            index -= block;
            Counter->GetCount(block, n, m, allowed);
        }

        res[i] = j;
    }

    // See OFFSET (POSITIVE) REPRESENTATION NOTE
    res.back() = (max_n - width) - std::accumulate(res.begin(), res.end(), 0);
    return res;
}

std::vector<int> nthPartsDistinctLen(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    const int max_n = n;

    std::vector<int> res(width);
    n -= m;
    --m;

    for (int i = 0, j = 0; i < (width - 1); ++i, n -= m, --m, ++j) {
        for (double block = CountPartsDistinctLen(n, m); block <= dblIdx; ++j) {
            n -= (m + 1);
            dblIdx -= block;
            block = CountPartsDistinctLen(n, m);
        }

        res[i] = j;
    }

    // See OFFSET (POSITIVE) REPRESENTATION NOTE
    res.back() = (max_n - width) - std::accumulate(res.begin(), res.end(), 0);
    return res;
}

std::vector<int> nthPartsDistinctLenGmp(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    const int max_n = n;

    std::vector<int> res(width);
    n -= m;
    --m;

    mpz_class block;
    mpz_class index(mpzIdx);

    const PartitionType ptype = PartitionType::DistinctNoZero;
    std::unique_ptr<CountClass> Counter = MakeCount(ptype);

    Counter->SetArrSize(ptype, n, m);
    Counter->InitializeMpz();

    for (int i = 0, j = 0; i < (width - 1); ++i, n -= m, --m, ++j) {
        Counter->GetCount(block, n, m);

        for (; cmp(block, index) <= 0; ++j) {
            n -= (m + 1);
            index -= block;
            Counter->GetCount(block, n, m);
        }

        res[i] = j;
    }

    // See OFFSET (POSITIVE) REPRESENTATION NOTE
    res.back() = (max_n - width) - std::accumulate(res.begin(), res.end(), 0);
    return res;
}

std::vector<int> nthPartsDistinctMZ(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    const int max_n = n;

    std::vector<int> res(width);
    bool incr_j = false;
    --m;

    std::vector<int> empty_allowed;

    for (int i = 0, j = 0; i < (width - 1); ++i, --m) {
        double block = (incr_j || i >= (width - k)) ?
                      CountPartsDistinctLen(n, m) :
                      CountPartsDistinctMZ(n, m, empty_allowed, k);

        for (; block <= dblIdx; ++j) {
            incr_j = true;
            n -= (m + 1);
            dblIdx -= block;
            block = CountPartsDistinctLen(n, m);
        }

        res[i] = j;

        if (incr_j || (i + 1) >= (width - k)) {
            ++j;
            n -= m;
        }
    }

    res.back() = max_n - std::accumulate(res.begin(), res.end(), 0);
    return res;
}

std::vector<int> nthPartsDistinctMZGmp(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    const int max_n = n;

    std::vector<int> res(width);
    bool incr_j = false;
    --m;

    mpz_class block;
    mpz_class index(mpzIdx);

    const PartitionType ptype = PartitionType::DistinctMZ;
    std::unique_ptr<CountClass> Counter = MakeCount(ptype);

    Counter->SetArrSize(ptype, n, m);
    Counter->InitializeMpz();

    std::vector<int> empty_allowed;

    for (int i = 0, j = 0; i < (width - 1); ++i, --m) {
        const bool bLiteral = !(incr_j || i >= (width - k));
        Counter->GetCount(block, n, m, empty_allowed, k, bLiteral);

        for (; cmp(block, index) <= 0; ++j) {
            incr_j = true;
            n -= (m + 1);
            index -= block;
            Counter->GetCount(block, n, m, empty_allowed, k, false);
        }

        res[i] = j;

        if (incr_j || (i + 1) >= (width - k)) {
            ++j;
            n -= m;
        }
    }

    res.back() = max_n - std::accumulate(res.begin(), res.end(), 0);
    return res;
}

std::vector<int> nthPartsDistinctCap(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    const int max_n = n;

    std::vector<int> res(width);
    n -= m;
    --cap;
    --m;

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);

    for (int i = 0, j = 0; i < (width - 1); ++i, n -= m, --m, ++j) {
        for (double block = CountPartsDistLenRstrctd(n, m, allowed);
             block <= dblIdx; ++j) {
            n -= (m + 1);
            allowed.pop_back();
            dblIdx -= block;
            block = CountPartsDistLenRstrctd(n, m, allowed);
        }

        res[i] = j;
        allowed.pop_back();
    }

    // See OFFSET (POSITIVE) REPRESENTATION NOTE
    res.back() = (max_n - width) - std::accumulate(res.begin(), res.end(), 0);
    return res;
}

std::vector<int> nthPartsDistinctCapGmp(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    const int max_n = n;

    std::vector<int> res(width);
    n -= m;
    --cap;
    --m;

    mpz_class block;
    mpz_class index(mpzIdx);

    const PartitionType ptype = PartitionType::DistinctCapped;
    std::unique_ptr<CountClass> Counter = MakeCount(ptype);

    Counter->SetArrSize(ptype, n, m);
    Counter->InitializeMpz();

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);

    for (int i = 0, j = 0; i < (width - 1); ++i, n -= m, --m, ++j) {
        Counter->GetCount(block, n, m, allowed, k);

        for (; cmp(block, index) <= 0; ++j) {
            n -= (m + 1);
            allowed.pop_back();
            index -= block;
            Counter->GetCount(block, n, m, allowed, k);
        }

        res[i] = j;
        allowed.pop_back();
    }

    // See OFFSET (POSITIVE) REPRESENTATION NOTE
    res.back() = (max_n - width) - std::accumulate(res.begin(), res.end(), 0);
    return res;
}

std::vector<int> nthPartsDistinctCapMZ(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    const int max_n = n;

    std::vector<int> res(width);
    bool incr_j = false;
    --m;

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);

    for (int i = 0, j = 0; i < (width - 1); ++i, --m) {
        double block = (incr_j || i >= (width - k)) ?
                CountPartsDistLenRstrctd(n, m, allowed) :
                CountPartsDistinctRstrctdMZ(n, m, allowed, k);

        for (; block <= dblIdx; ++j) {
            incr_j = true;
            n -= (m + 1);
            allowed.pop_back();
            dblIdx -= block;
            block = CountPartsDistLenRstrctd(n, m, allowed);
        }

        res[i] = j;

        if (incr_j || (i + 1) >= (width - k)) {
            ++j;
            n -= m;
            allowed.pop_back();
        }
    }

    res.back() = max_n - std::accumulate(res.begin(), res.end(), 0);
    return res;
}

std::vector<int> nthPartsDistinctCapMZGmp(
    int n, int m, int cap, int k, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> & /* Reps */
) {

    const int width = m;
    const int max_n = n;

    std::vector<int> res(width);
    bool incr_j = false;
    --m;

    mpz_class block;
    mpz_class index(mpzIdx);

    const PartitionType ptype = PartitionType::DistinctCappedMZ;
    std::unique_ptr<CountClass> Counter = MakeCount(ptype);

    Counter->SetArrSize(ptype, n, m);
    Counter->InitializeMpz();

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);

    for (int i = 0, j = 0; i < (width - 1); ++i, --m) {
        const bool bLiteral = !(incr_j || i >= (width - k));
        Counter->GetCount(block, n, m, allowed, k, bLiteral);

        for (; cmp(block, index) <= 0; ++j) {
            incr_j = true;
            n -= (m + 1);
            allowed.pop_back();
            index -= block;
            Counter->GetCount(block, n, m, allowed, k, false);
        }

        res[i] = j;

        if (incr_j || (i + 1) >= (width - k)) {
            ++j;
            n -= m;
            allowed.pop_back();
        }
    }

    res.back() = max_n - std::accumulate(res.begin(), res.end(), 0);
    return res;
}

// Both multiset unrankers use the contract in NthPartition.h. Public freqs
// validation rejects zero multiplicities; zero-valued parts are still valid.
// Only the front bucket is consumed; later buckets stay positive until reached.
// At each position, the residual index is inside the feasible suffix count.
// With correct block counts, skipping a block cannot erase the last bucket:
// some later block must contain that index. If reservation gives -1,
// feasibility likewise guarantees a later bucket. Thus front() is unchecked.
// A zero count is an empty block, not a signal to stop searching.
// j is the original bucket offset, while allowed stays normalized to 1..k.
// Dropping the front multiplicity therefore removes allowed.back(). Advancing
// j shifts the candidate and its m remaining parts down by one, so n -= m + 1.
std::vector<int> nthPartsMultiset(
    int n, int m, int cap, int /* k */, double dblIdx,
    const mpz_class &mpzIdx, const std::vector<int> &Reps
) {

    const int width = m;
    const int max_n = n;

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);

    std::vector<int> lclReps(Reps.begin(), Reps.end());
    std::vector<int> res(width, 0);
    --n;
    --m;

    MultisetCountEngine<false> counter;

    for (int i = 0, j = 0; i < (width - 1); ++i, --n, --m) {
        --lclReps.front();

        if (lclReps.front() < 0) {
            lclReps.erase(lclReps.begin());
            allowed.pop_back();
            n -= (m + 1);
            ++j;

            // Reserve the candidate from the new bucket before counting.
            --lclReps.front();
        }

        double block = counter.Count(n, m, allowed, lclReps);

        for (; block <= dblIdx; ++j) {
            lclReps.erase(lclReps.begin());
            allowed.pop_back();

            // Every new candidate consumes one occurrence of its own value.
            --lclReps.front();

            n -= (m + 1);
            dblIdx -= block;
            block = counter.Count(n, m, allowed, lclReps);
        }

        res[i] = j;
    }

    res.back() = (max_n - width) - std::accumulate(res.begin(), res.end(), 0);
    return res;
}

std::vector<int> nthPartsMultisetGmp(
    int n, int m, int cap, int /* k */, double /* dblIdx */,
    const mpz_class &mpzIdx, const std::vector<int> &Reps
) {

    const int width = m;
    const int max_n = n;

    std::vector<int> allowed(cap);
    std::iota(allowed.begin(), allowed.end(), 1);

    std::vector<int> lclReps(Reps.begin(), Reps.end());
    std::vector<int> res(width, 0);
    --n;
    --m;

    mpz_class block;
    mpz_class index(mpzIdx);
    PartsMultiset counter(Reps);
    counter.SetArrSize(PartitionType::Multiset, n, m);
    counter.InitializeMpz();

    for (int i = 0, j = 0; i < (width - 1); ++i, --n, --m) {
        --lclReps.front();

        if (lclReps.front() < 0) {
            lclReps.erase(lclReps.begin());
            allowed.pop_back();
            n -= (m + 1);
            ++j;

            // Reserve the candidate from the new bucket before counting.
            --lclReps.front();
        }

        counter.GetCount(block, n, m, allowed, lclReps);

        for (; cmp(block, index) <= 0; ++j) {
            lclReps.erase(lclReps.begin());
            allowed.pop_back();

            // Every new candidate consumes one occurrence of its own value.
            --lclReps.front();

            n -= (m + 1);
            index -= block;
            counter.GetCount(block, n, m, allowed, lclReps);
        }

        res[i] = j;
    }

    res.back() = (max_n - width) - std::accumulate(res.begin(), res.end(), 0);
    return res;
}
