#include "Partitions/CompositionsDistinct.h"
#include "Partitions/CompositionsRep.h"
#include "Partitions/PartitionsDistinct.h"
#include "Partitions/PartitionsRep.h"
#include "check.h"

namespace {
    using Row = std::vector<int>;
    using Matrix = RcppParallel::RMatrix<int>;

    // An extra step after the last write is invisible in the R matrix.
    // Check z directly for empty, single-row and two-row ranges.
    template <typename Serial, typename Worker>
    void CheckRows(const Row &first, const Row &second,
                   Serial serial, Worker worker, int removedZeros = 0) {
        const std::size_t width = first.size();

        for (int n = 0; n <= 2; ++n) {
            Row last = n == 2 ? second : first;
            // Padded distinct writers retain a single zero in the working row.
            if (n && removedZeros) {
                last.erase(last.begin(), last.begin() + removedZeros);
            }
            Row z = first;
            Row buffer(n * width + 1, -1);
            serial(buffer.data(), z, n);
            NATIVE_CHECK(z == last);
            NATIVE_CHECK(buffer.back() == -1);

            // Leave a row on either side of the worker's range [1, n + 1).
            z = first;
            Row storage((n + 2) * width, -1);
            Matrix mat(storage.data(), n + 2, width);
            worker(mat, z, n + 1);
            NATIVE_CHECK(z == last);

            for (std::size_t k = 0; k < width; ++k) {
                NATIVE_CHECK(mat(0, k) == -1 && mat(n + 1, k) == -1);
                for (int i = 0; i < n; ++i) {
                    const int value = i == 0 ? first[k] : second[k];
                    NATIVE_CHECK(buffer[i + n * k] == value);
                    NATIVE_CHECK(mat(i + 1, k) == value);
                }
            }
        }
    }
}

[[cpp11::register]]
void check_partition_writers() {
    // Identity mapping makes the expected matrix entries equal to z.
    const Row v{0, 1, 2, 3, 4};

    CheckRows({1, 3}, {2, 2},
        [](int* m, Row &z, int n) { PartsRep(m, z, 2, 3, 1, n); },
        [](Matrix &m, Row &z, int end) { PartsRep(m, z, 1, 2, 3, 1, end); });
    CheckRows({1, 4}, {2, 3},
        [](int* m, Row &z, int n) { PartsDistinct(m, z, 2, 4, 1, n); },
        [](Matrix &m, Row &z, int end) { PartsDistinct(m, z, 1, 2, 4, 1, end); });
    CheckRows({0, 4}, {1, 3},
        [&](int* m, Row &z, int n) { PartsGenRep(m, v, z, 2, 4, 1, n); },
        [&](Matrix &m, Row &z, int end) { PartsGenRep(m, v, z, 1, 2, 4, 1, end); });
    CheckRows({0, 4}, {1, 3},
        [&](int* m, Row &z, int n) { PartsGenDistinct(m, v, z, 2, 4, 1, n); },
        [&](Matrix &m, Row &z, int end) { PartsGenDistinct(m, v, z, 1, 2, 4, 1, end); });

    CheckRows({1, 4}, {2, 3},
        [](int* m, Row &z, int n) { CompsRep<1>(m, z, 2, n); },
        [](Matrix &m, Row &z, int end) { CompsRep<1>(m, z, 1, 2, end); });
    CheckRows({0, 0, 0, 2}, {0, 0, 1, 1},
        [&](int* m, Row &z, int n) { CompsGenRep<1>(m, v, z, 4, n); },
        [&](Matrix &m, Row &z, int end) { CompsGenRep<1>(m, v, z, 1, 4, end); });
    CheckRows({3, 4}, {4, 3},
        [&](int* m, Row &z, int n) { CompsGenRepCapped<0>(m, v, z, 2, n); },
        [&](Matrix &m, Row &z, int end) { CompsGenRepCapped<0>(m, v, z, 1, 2, end); });

    // The positive parts have only two permutations. The second worker row
    // is at offset two, so the exclusive block end must include the start.
    CheckRows({0, 0, 1, 2}, {0, 0, 2, 1},
        [](int* m, Row &z, int n) { CompsDistinct(m, z, 4, n, false, 2); },
        [](Matrix &m, Row &z, int end) {
            CompsDistinct(m, z, 1, 4, end, false, 2);
        }, 1);
    CheckRows({0, 0, 0, 1, 3}, {0, 0, 0, 3, 1},
        [&](int* m, Row &z, int n) { CompsGenDistinct(m, v, z, 5, n, false, 3); },
        [&](Matrix &m, Row &z, int end) {
            CompsGenDistinct(m, v, z, 1, 5, end, false, 3);
        }, 2);
}
