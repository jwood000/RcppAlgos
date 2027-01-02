#include "cpp11/protect.hpp"
#include "Partitions/PartitionsUtils.h"
#include "CppConvert/ConvertUtils.h"

namespace {
    bool MappingFitsInt64(const std::vector<std::int64_t> &v,
                         std::int64_t target, int m) {
        if (target == std::numeric_limits<std::int64_t>::min()) {
            return false;
        }

        // Every sum contains at most m source terms; distances also subtract the
        // target. Check m * max(abs(v)) + abs(target) <= INT64_MAX by division.
        const std::int64_t limit =
            (std::numeric_limits<std::int64_t>::max() - std::abs(target)) / m;

        return std::all_of(v.cbegin(), v.cend(), [limit](std::int64_t value) {
            return value >= -limit && value <= limit;
        });
    }

    bool DifferenceFitsInt64(std::int64_t a, std::int64_t b) {
        const auto lo = std::numeric_limits<std::int64_t>::min();
        const auto hi = std::numeric_limits<std::int64_t>::max();

        return !((b > 0 && a < lo + b) || (b < 0 && a > hi + b));
    }

    int MappingTarget(std::int64_t value) {
        if (value < 0 || value > std::numeric_limits<int>::max()) {
            cpp11::stop("The mapped partition target exceeds the supported integer range.");
        }

        return static_cast<int>(value);
    }

    std::int64_t MappingShift(const PartDesign &part) {
        const auto lo = std::numeric_limits<std::int64_t>::min();
        const auto hi = std::numeric_limits<std::int64_t>::max();

        if (part.mapTar != 0 &&
            (part.slope < lo / part.mapTar || part.slope > hi / part.mapTar)) {
            cpp11::stop("The partition mapping arithmetic exceeds the supported integer range.");
        }

        const std::int64_t product = part.slope * part.mapTar;

        if (!DifferenceFitsInt64(product, part.target)) {
            cpp11::stop("The partition mapping arithmetic exceeds the supported integer range.");
        }

        const std::int64_t numerator = product - part.target;

        if (numerator % part.width) {
            cpp11::stop("Strange mapping!!!");
        }

        return numerator / part.width;
    }
} // namespace

std::string GetPTypeName(PartitionType ptype) {
    using U = std::underlying_type_t<PartitionType>;
    const int idx = static_cast<int>(static_cast<U>(ptype));

    if (idx >= 0 && idx < static_cast<int>(PartitionType::NumTypes)) {
        return PTypeNames[idx];
    }

    cpp11::stop("Unknown PartitionType index: %d", idx);
    return "Unknown"; // unreachable, but silences some compilers
}

void BinaryNextElem(int &uppBnd, int &lowBnd, int &ind, int lastElem,
                    std::int64_t target, std::int64_t partial,
                    const std::vector<std::int64_t> &v) {

    std::int64_t dist = target - (partial + v[ind]);

    while ((uppBnd - lowBnd) > 1 && dist != 0) {
        const int mid = (uppBnd - lowBnd) / 2;
        ind = lowBnd + mid;
        dist = target - (partial + v[ind]);

        if (dist > 0) {
            lowBnd = ind;
        } else {
            uppBnd = ind;
        }
    }

    // Check last index. There are some cases when ind == lowBnd and dist < 0.
    // This will not matter as we simply reassign ind and recompute dist
    if (dist < 0) {
        ind = lowBnd;
        dist = target - (partial + v[ind]);
    }

    // We must have dist <= 0. Below is an informal proof.
    // The sub-sequences are defined as below:
    //
    //                  A_max = a_(i + 1), a_(i + 2), ..., a_m
    //                  A_set = a_1, a_2, ..., a_(i - 1)
    //
    // A_set are those elements that have already been determined by the algo.
    // A_max is maximal (i.e. constructed of the the (m - i) largest elements).
    // We seek to determine the i_th element given the following constraints:
    //
    //                      A_sum = A_set + a_i + A_max
    //                       dist = target - A_sum
    //
    // With the goal of finding the minimum lexicographic combination such that
    // the dist = 0 (i.e. target = A_sum). If we have dist > 0 for any i, then
    // it will be impossible to obtain dist = 0. dist > 0 implies that the
    // target > A_sum, and since A_max is already maximal, we are not able to
    // increase A_sum in later iters, thus we must have dist <= 0 for all i.

    if (dist > 0 && ind < lastElem) {
        ++ind;
    }
}

// A return of -2 means that the length was too short.
// A return of -1 means the lengths is too long.
// A return of 0 means that the length was okay, however
//    no solution exists
// A return of 1 means we found a solution
int GetFirstPartition(const std::vector<std::int64_t> &v,
                      const std::vector<int> &freqs, std::vector<int> &z,
                      std::vector<int> repsCounter, std::int64_t target,
                      int m, int lenV, bool IsRep, bool IsMult) {

    std::int64_t testMax = 0;
    const int lastElem = lenV - 1;
    constexpr std::int64_t zero64 = 0;

    if (IsRep) {
        testMax = v[lastElem] * m;
    } else if (IsMult) {
        const int lenMinusM = freqs.size() - m;

        for (int i = freqs.size() - 1; i >= lenMinusM; --i) {
            testMax += v[freqs[i]];
        }
    } else {
        testMax = std::accumulate(v.cend() - m, v.cend(), zero64);
    }

    // The length is too small
    if (testMax < target) {
        return -2;
    }

    int zExpCurrPos = IsMult ? freqs.size() - m : 0;
    int currPos = IsMult ? freqs[zExpCurrPos] :
        (IsRep ? lastElem : (lenV - m));

    std::int64_t partial = testMax;
    partial -= v[currPos];
    std::int64_t testMin = 0;

    if (IsRep) {
        testMin = v.front() * m;
    } else if (IsMult) {
        for (int i = 0; i < m; ++i) {
            testMin += v[freqs[i]];
        }
    } else {
        testMin = std::accumulate(v.cbegin(), v.cbegin() + m, zero64);
    }

    // The length is too long
    if (testMin > target) {
        return -1;
    }

    int mid = currPos / 2;
    std::int64_t dist = target - (partial + v[mid]);

    int lowBnd = (dist > 0) ? mid : 0;
    int uppBnd = (dist > 0) ? currPos : mid;
    int ind = mid;

    for (int i = 0, lastCol = m - 1; i < lastCol; ++i) {
        BinaryNextElem(uppBnd, lowBnd, ind, lastElem, target, partial, v);
        z[i] = ind;
        partial += v[ind];

        if (IsMult) {
            --repsCounter[ind];

            if (repsCounter[ind] == 0) {
                ++ind;
            }

            ++zExpCurrPos;
            currPos = freqs[zExpCurrPos];
        } else if (!IsRep) {
            ++ind;
            ++currPos;
        }

        lowBnd = ind;
        uppBnd = currPos;
        mid = (uppBnd - lowBnd) / 2;

        ind = lowBnd + mid;
        partial -= v[currPos];
    }

    BinaryNextElem(uppBnd, lowBnd, ind, lastElem, target, partial, v);
    z[m - 1] = ind;

    // The algorithm above finds the first possible sum that equals
    // target. If there is no combination of elements from v that sum
    // to target, the algo returns the combination such that its sum
    // is closest to target and greater than target
    std::int64_t finalCheck = 0;

    for (int i = 0; i < m; ++i) {
        finalCheck += v[z[i]];
    }

    if (finalCheck != target) {
        return 0;
    }

    return 1;
}

void GetTarget(const std::vector<double> &v,
               const std::vector<int> &Reps,
               PartDesign &part, int &m, int lenV) {

    std::vector<std::int64_t> v64(v.cbegin(), v.cend());

    // The initial width bounds all later searches if mIsNull reduces m.
    if (!MappingFitsInt64(v64, part.target, m)) {
        cpp11::stop("The partition mapping search exceeds the supported integer range.");
    }

    std::vector<int> z(m, 0);
    std::vector<int> zExpanded;

    for (std::size_t i = 0; i < Reps.size(); ++i) {
        for (int j = 0; j < Reps[i]; ++j) {
            zExpanded.push_back(i);
        }
    }

    int res = 0;

    while (res != 1) {
        res = GetFirstPartition(
            v64, zExpanded, z, Reps, part.target,
            m, lenV, part.isRep, part.isMult
        );

        if (part.mIsNull && res != 1 && m > 1) {
            --m;
            z.assign(m, 0);
        } else if (!part.mIsNull || (res != 1 && m == 1)) {
            break;
        }
    }

    part.width = m;

    if (res == 1) {
        part.startZ    = z;
        part.solnExist = true;

        // sum(z) + width <= width * lenV <= INT_MAX^2 fits in int64.
        const std::int64_t mapped = std::accumulate(
            z.cbegin(), z.cend(), std::int64_t(0)
        ) + static_cast<std::int64_t>(!part.includeZero) * part.width;

        part.mapTar = MappingTarget(mapped);
        part.shift = MappingShift(part);
    } else {
        part.startZ.assign(part.width, 0);
        part.solnExist = false;
    }
}

void SetStartPartitionZ(const std::vector<int> &Reps,
                        PartDesign &part) {

    part.startZ.assign(part.width, 0);

    switch (part.ptype) {
        case PartitionType::RepShort:
        case PartitionType::LengthOne:
        case PartitionType::RepStdAll:
        case PartitionType::PrmRepPart:
        case PartitionType::DistinctStdAll:
        case PartitionType::CompRepWeak:
        case PartitionType::CompRepZero:
            part.startZ.back() = part.target;
            break;

        case PartitionType::RepNoZero:
        case PartitionType::CompRepNoZero:
        case PartitionType::PrmRepPartNoZ:
            std::fill(part.startZ.begin(), part.startZ.end(), 1);
            part.startZ.back() = part.target - part.width + 1;
            break;

        case PartitionType::DistinctNoZero:
        case PartitionType::CompDistinctNoZero:
        case PartitionType::PrmDstPartNoZ:
            std::iota(part.startZ.begin(), part.startZ.end(), 1);
            part.startZ.back() = part.target - (part.width *
                                            (part.width - 1)) / 2;
            break;

        case PartitionType::DistinctOneZero:
        case PartitionType::CompDistinctWeak:
        case PartitionType::PrmDstPrtOneZ:
            std::iota(part.startZ.begin(), part.startZ.end(), 0);
            part.startZ.back() = part.target - ((part.width - 1) *
                                            (part.width - 2)) / 2;
            break;

        case PartitionType::PrmDstPartMZ:
        case PartitionType::CompDistinctZero:
        case PartitionType::DistinctMZ:
        case PartitionType::CompDistinctMZWeak:

            // This happens when we don't specific freqs and includeZero = TRUE
            // E.g. compositionsGeneral(0:10, 5)
            //
            // Any place we see Reps.front() in the last block we simply
            // replace with 1.
            if (Reps.empty()) {
                // The below statement is equivalent to:
                //
                //    std::iota(part.startZ.begin(), part.startZ.end(), 0)
                //
                // We leave the '+ 1' and starter at 1 to mimic the else block
                // for consistency
                std::iota(part.startZ.begin() + 1, part.startZ.end(), 1);
                part.startZ.back() = part.target -
                    (part.width - 1) * (part.width - 2) / 2;
            } else if (Reps.front() >= (part.width - 1)) {
                part.startZ.back() = part.target;
            } else {
                std::iota(part.startZ.begin() + Reps.front(),
                          part.startZ.end(), 1);
                part.startZ.back() = part.target - (part.width -
                    Reps.front()) * (part.width - (Reps.front() + 1)) / 2;
            }

            break;

        default:
            part.startZ.back() = part.target;
    }
}

// Invariant note (mapped design space):
//
// DiscoverPType operates on the mapped/standard problem representation used by
// the next-lex engines. In any mapped case that would route to PartsGenManager
// (i.e. any case where we have a dedicated mapped algorithm), we do NOT keep a
// literal zero in the mapped value space. If the user supplied v containing 0,
// that 0 is mapped to a positive integer (via shifting / mapping heuristics).
//
// Consequence:
//   - The canonical "isoz" vector here is an index/result vector in the mapped
//     space, not the user's original value space.
//   - Therefore, the weak repetition composition type CompRepWeak (which
//     conceptually corresponds to allowing literal zeros in the *user* value
//     space) should not appear as a mapped type that triggers PartsGenManager.
//   - When part.isComp && part.isWeak is true in this mapped context and
//     startZ equals the canonical isoz starter, the correct mapped type is
//     CompRepNoZero (not CompRepWeak), because the mapped domain contains no
//     literal zeros.
//
// This is the same invariant documented in PartitionsManager.cpp:
//   "PrmRepPart, ... and CompRepWeak shouldn't happen. In any mapped case that
//    would trigger PartsGenManager, the zero would be mapped to some non-zero
//    integer."
//
// If a future refactor allows literal zeros to persist into the mapped space,
// this classification logic must be revisited (and CompRepWeak may become
// reachable here).
int DiscoverPType(const std::vector<int> &Reps,
                  PartDesign &part, int lenV, bool vHasZero) {

    if (part.width == 1) {
        part.ptype = PartitionType::LengthOne;
        return 1;
    } else if (part.isRep) {
        const int last_val = part.mapTar -
            static_cast<int>(!part.includeZero) * part.width;

        std::vector<int> isoz(part.width, 0);
        isoz.back() = last_val;

        // Note: part.isWeak here means "weak in the user's domain"; mapped
        // startZ/isoz lives in a zero-free domain by design, so this still
        // classifies as CompRepNoZero.
        if (part.isComp && part.isWeak && isoz == part.startZ) {
            part.ptype = PartitionType::CompRepNoZero;
            return 1;
        } else if (part.isComp && isoz == part.startZ && part.includeZero) {
            part.ptype = PartitionType::CompRepZero;
            return 1;
        } else if (part.isComp && isoz == part.startZ) {
            part.ptype = PartitionType::CompRepNoZero;
            return 1;
        } else if (isoz == part.startZ) {
            part.ptype = part.isPerm ? PartitionType::PrmRepPartNoZ :
                PartitionType::RepNoZero;
            return 1;
        }

        std::vector<int> iso_cap_z(part.width, 0);
        int partial = last_val;
        const int cap = part.cap - static_cast<int>(!part.includeZero);

        if (cap < 1) {
            cpp11::stop(
                "The maximum value is malformed. Please open an issue here:\n\t"
                "https://github.com/jwood000/RcppAlgos/issues"
            );
        }

        for (int i = part.width - 1; partial > 0 && i >= 0; --i) {
            if (partial >= cap) {
                iso_cap_z[i] = cap;
            } else {
                iso_cap_z[i] = partial;
            }

            partial -= iso_cap_z[i];
        }

        if (part.isComb && iso_cap_z == part.startZ) {
            part.ptype = PartitionType::RepCapped;
            return 1;
        } else if (part.isPerm && iso_cap_z == part.startZ) {
            part.ptype = PartitionType::PrmRepCapped;
            return 1;
        } else if (part.isComp && part.isWeak && iso_cap_z == part.startZ) {
            part.ptype = PartitionType::CompRepWeakCap;
            return 1;
        } else if (part.isComp && iso_cap_z == part.startZ && part.includeZero) {
            part.ptype = PartitionType::CompRepCapZero;
            return 1;
        } else if (part.isComp && iso_cap_z == part.startZ) {
            part.ptype = PartitionType::CompRepCapped;
            return 1;
        }
    } else {

        for (auto ptype: {
            PartitionType::DistinctMZ,
            PartitionType::DistinctNoZero,
            PartitionType::DistinctCapped,
            PartitionType::DistinctCappedMZ
        }) {

            std::vector<int> isoz(part.width, 0);
            bool IsCapped = false;

            switch (ptype) {
                case PartitionType::DistinctCapped: {
                    IsCapped = true;
                    std::iota(isoz.begin(), isoz.end(), 0);

                    int curr_max = part.cap - 1;
                    const int test_sum = curr_max +
                        (part.width * (part.width - 1)) / 2;

                    if (test_sum < part.mapTar) {
                        isoz.back() = curr_max;

                        for (int i = part.width - 2,
                             residual = part.mapTar - test_sum - 1;
                             i >= 0 && residual > 0;
                             --i) {

                            --curr_max;

                            // how much we can add without breaking order
                            const int room = curr_max - isoz[i];

                            if (residual <= room) {
                                isoz[i] += residual;
                                break;
                            } else {
                                residual += isoz[i];
                                isoz[i] = curr_max;
                                residual -= curr_max;
                            }
                        }
                    } else {
                        isoz.back() = part.mapTar - 1 -
                            (part.width * (part.width - 1)) / 2;
                    }

                    break;
                } case PartitionType::DistinctNoZero: {
                    std::iota(isoz.begin(), isoz.end(), 0);
                    isoz.back() = part.mapTar - 1 - (part.width *
                        (part.width - 1)) / 2;

                    break;
                } case PartitionType::DistinctMZ: {
                    if (!Reps.empty() && Reps.front() >= (part.width - 1)) {
                        isoz.back() = part.mapTar;
                    } else if (!Reps.empty()) {
                        std::iota(isoz.begin() + Reps.front(),
                                  isoz.end(), 1);
                        isoz.back() = part.mapTar -
                            (part.width - Reps.front()) *
                            (part.width - (Reps.front() + 1)) / 2;
                    }

                    break;
                } case PartitionType::DistinctCappedMZ: {
                    if (!Reps.empty()) {
                        IsCapped = true;
                        int testSum = 0;
                        int max_rep = part.width;

                        for (int j = part.cap; max_rep > 1; --j) {
                            testSum += j;
                            --max_rep;

                            if (testSum >= part.mapTar) {
                                break;
                            }
                        }

                        max_rep = std::min(max_rep, Reps.front());

                        if (max_rep < (part.width - 1)) {
                            std::iota(isoz.begin() + max_rep,
                                      isoz.end(), 1);
                        }

                        int bound = part.mapTar - (part.width - max_rep) *
                                    (part.width - (max_rep + 1)) / 2;
                        int idx = part.width - 1;

                        for (int my_max = part.cap; my_max < bound &&
                             isoz[idx]; --idx, --my_max) {

                            bound += (isoz[idx - 1] - my_max);
                            isoz[idx] = my_max;
                        }

                        isoz[idx] = bound;
                    }

                    break;
                } default: {
                    // Do nothing
                }
            }

            if (isoz == part.startZ && IsCapped) {
                if (part.isMult && part.allOne && part.isComp) {
                    part.ptype = (part.isWeak || !vHasZero) ?
                        PartitionType::CompDistinctCapMZWeak :
                        PartitionType::CompDistinctCapMZ;
                    return 1;
                } else if (part.isMult && part.allOne) {
                    // In practice we typically see:
                    //        PartitionType::DistinctCappedMZ
                    part.ptype = part.isPerm ?
                        PartitionType::PrmDstPrtCapMZ : ptype;
                    return 1;
                } else if (part.isDist && part.isComp && part.includeZero) {
                    part.ptype = part.isWeak ?
                        PartitionType::CompDistinctCapWeak :
                        PartitionType::CompDistinctCapMZ;
                    return 1;
                } else if (part.isDist && part.isComp) {
                    part.ptype = part.isWeak ?
                        PartitionType::CompDistinctCapWeak :
                        PartitionType::CompDistinctCapped;
                    return 1;
                } else if (part.isDist && part.isPerm) {
                    part.ptype = PartitionType::PrmDstPrtCap;
                    return 1;
                } else if (part.isDist) {
                    // In practice we typically see: PartitionType::DistinctCapped
                    part.ptype = ptype;
                    return 1;
                }
            } else if (isoz == part.startZ) {
                if (part.isMult && part.allOne && part.isComp) {
                    part.ptype = (part.isWeak || !vHasZero) ?
                        PartitionType::CompDistinctMZWeak :
                        PartitionType::CompDistinctZero;
                    return 1;
                } else if (part.isMult && part.allOne) {
                    // In practice we typically see:
                    //        PartitionType::DistinctMZ
                    part.ptype = part.isPerm ?
                        PartitionType::PrmDstPartMZ : ptype;
                    return 1;
                } else if (part.isDist && part.isComp && part.includeZero) {
                    part.ptype = (part.isWeak || !vHasZero) ?
                        PartitionType::CompDistinctWeak :
                        PartitionType::CompDistinctZero;
                    return 1;
                } else if (part.isDist && part.isComp) {
                    part.ptype = part.isWeak ?
                        PartitionType::CompDistinctWeak :
                        PartitionType::CompDistinctNoZero;
                    return 1;
                } else if (part.isDist && part.isPerm) {
                    part.ptype = PartitionType::PrmDstPartNoZ;
                    return 1;
                } else if (part.isDist) {
                    // In practice we typically see: PartitionType::DistinctNoZero
                    part.ptype = ptype;
                    return 1;
                }
            }
        }
    }

    return 0;
}

// ****************************************************************************
// Let v_i = (v_i1, v_i2, ..., v_im) be the ith partition of our target, T.
// Thus v_i1 + v_i2 + ... + v_im = T. We want to find the mapped target value.
// For our case, the only mapped partitions occur by linear shifts
// (a.k.a. translations) and/or constant multiples. Thus we can formulate a
// mapping function as:
//
//                   f(x) = (1 / a) * x - b
//
// Where a is the distance between consecutive non-zero elements in the
// original sorted vector and b is the distance of the smallest element in
// v_mapped from zero. This can be distilled to:
//
// If includeZero = TRUE:
//
//               b = (smallest element of v) / a
//
// Else:
//
//             b = (smallest element of v) / a - 1
//             b = ((smallest element of v) - a) / a
//
// If we are not including zero, then we need to subtract 1. How we determine
// to include zero or not remains a mystery for now. I'm inclined to always
// include zero as the mapping will be much easier. That is, we can index
// without constantly subtracting one.
//
// Note, this is true for positive, negative, and mixed cases.
//
// If we map each element of v_i, we obtain:
//
// v_i_mapped = ((v_i1 / a - b), (v_i2 / a - b), ..., (v_im / a - b))
//
// Thus our new mapped target T_mapped is:
//
// T_mapped = (v_i1 / a - b) + (v_i2 / a - b) + ... + (v_im / a - b)
// T_mapped = (v_i1 / a) + (v_i2 / a) + ... + (v_im / a) - b * m
// T_mapped = (1 / a) * (v_i1 + v_i2 + ... + v_im) - b * m
//
// This gives us our main result:
//
//                  T_mapped = (1 / a) * T - b * m
//
// Since we cannot guarantee that a will evenly divide T or the smallest
// element of v, we instead use the following form:
//
//                  T_mapped = (T - min(v) * m) / a
//
// This is true regardless of IsRep, IsMult, etc. as our original assumption is
// that we are given the ith partition.
//
// ****************************************************************
//
// Our philosophy is that if the user supplies the width, we give that to them.
// If the user leaves it NULL, we figure out the 'best' width possible. You
// will see that we give preference to the longest possible width.
void StandardDesign(const std::vector<int> &Reps,
                    PartDesign &part, int m, int lenV) {

    // The excerpt below only holds when elements are distinct (except zero)
    //
    // The eqn below can be derived by taking note that the smallest number of
    // elements whose sum is at least the target will be comprised of the first
    // x numbers. That is, we need to solve for x such that:
    //
    //        sum(1:(x - 1)) <= target <= sum(1:x)
    //
    // These are triangle numbers which have the form:
    //
    //              sum(1:x) = x * (x + 1) / 2
    //
    // Given n = target, we have:
    //
    //    x * (x + 1) / 2 >= n  -->>  x^2 + x - 2n >= 0
    //
    // Finally, using the quadratic formula, we obtain: (a = 1, b = 1, c = -2)
    //
    //      x = (-1 + sqrt(1 + 4 * 1 * 2n)) / 2 * 1
    //
    // After solving for x, if sum(1:x) > target, we know that the solution
    // with the fewest number of elements will contain x - 1 elements, hence
    // std::floor (or just integer division).

    const double discriminant = 1.0 + 8.0 * static_cast<double>(part.target);
    const int max_width       = (-1 + std::sqrt(discriminant)) / 2;

    // We set an estimated initial width if it isn't given by the user
    int width = part.isRep ? m : (part.mIsNull ? std::max(max_width, 1) : m);
    part.solnExist = true;

    if (width == 1) {
        part.ptype = PartitionType::LengthOne;
    } else if (part.isMult) {
        // If we get here, all cases should map to a distinct type. In the
        // calling code, we have ensured that the leading element is zero and
        // that the multiplicity of each non-zero element should be one.

        if (width == max_width && (Reps.front() >= (max_width - 1))) {
            // partitionsCount(0:20, freqs = c(4, rep(1, 20)))
            // partitionsCount(0:20, freqs = c(40, rep(1, 20))) gives same res
            part.ptype = part.isPerm ? PartitionType::PrmDstPartMZ :
                PartitionType::DistinctStdAll;
        } else if (width <= (max_width + Reps.front())) {
            // partitionsCount(0:20, freqs = c(3, rep(1, 20)))
            // partitionsCount(0:20, freqs = c(2, rep(1, 20)))
            // partitionsCount(0:20, 5, freqs = c(2, rep(1, 20)))
            // partitionsCount(0:20, 4, freqs = c(3, rep(1, 20)))
            part.ptype = part.isPerm ? PartitionType::PrmDstPartMZ :
                PartitionType::DistinctMZ;
        } else {
            // I don't think it is possible to get here.
            part.ptype = part.isPerm ? PartitionType::PrmMultiset :
                (part.isComp ? PartitionType::CompMultiset :
                    PartitionType::Multiset);
            part.solnExist = false;
        }

        if (part.isComp && part.solnExist) {
            part.ptype = part.isWeak ? PartitionType::CompDistinctMZWeak :
                PartitionType::CompDistinctZero;
        }
    } else if (part.isRep) {
        if (((part.isComp && part.isWeak) || part.isPerm) && part.includeZero) {
            // compositionsCount(0:20, repetition = TRUE, weak = TRUE)
            // [1] 68923264410
            //
            // N.B. For weak compositions, the width matters. Unlike in the
            // Partition cases, if the user gives a width that is larger
            // than the target, then we respect it. E.g.
            //
            // compositionsCount(0:20, 200, repetition = TRUE, weak = TRUE)
            // Big Integer ('bigz') :
            // [1] 10820905393777036173478835910
            //
            // compositionsCount(0:20, 5, repetition = TRUE, weak = TRUE)
            if (part.mIsNull) width = part.target;
            part.ptype      = part.isPerm ? PartitionType::PrmRepPart :
                PartitionType::CompRepWeak;
            part.mapTar = MappingTarget(
                static_cast<std::int64_t>(part.mapTar) + width
            );
            part.mapIncZero = false;
        } else if (part.mIsNull && part.includeZero) {
            // partitionsCount(0:20, repetition = TRUE)
            // compositionsCount(0:20, repetition = TRUE)
            width      = part.target; // i.e. 1 * target = target
            part.ptype = part.isComp ? PartitionType::CompRepZero :
                PartitionType::RepStdAll;
        } else if (part.mIsNull) {
            // partitionsCount(20, repetition = TRUE);
            // compositionsCount(20, repetition = TRUE)
            width      = part.target; // i.e. 1 * target = target
            part.ptype = part.isComp ? PartitionType::CompRepNoZero :
                (part.isPerm ? PartitionType::PrmRepPartNoZ :
                     PartitionType::RepNoZero);
        } else if (part.isComp && part.includeZero && width < part.target) {
            // compositionsCount(0:20, 5, repetition = TRUE)
            part.ptype = PartitionType::CompRepZero;
        } else if (part.includeZero && width < part.target) {
            // partitionsCount(0:20, 5, TRUE)
            part.ptype = part.isPerm ? PartitionType::PrmRepPart :
                PartitionType::RepShort;
            part.mapTar = MappingTarget(
                static_cast<std::int64_t>(part.mapTar) + width
            );
            part.mapIncZero = false;
        }else if (part.includeZero) {
            // partitionsCount(0:20, 20, TRUE)
            // partitionsCount(0:20, 2000, TRUE) -->> same result
            //
            // ## Same with compositions
            // compositionsCount(0:20, 20, repetition = TRUE)
            // compositionsCount(0:20, 200, repetition = TRUE) -->> same result
            //
            // permuteGeneral(
            //     0:10,
            //     m = 10,
            //     repetition = TRUE,
            //     constraintFun = "sum",
            //     comparisonFun = "==",
            //     limitConstraints = 10
            // )
            width      = part.target;
            part.ptype = part.isComp ? PartitionType::CompRepZero :
                (part.isPerm ? PartitionType::PrmRepPart :
                    PartitionType::RepStdAll);
        } else if (width <= part.target) {
            // partitionsCount(20, 20, TRUE); partitionsCount(20, 5, TRUE)
            part.ptype = part.isComp ? PartitionType::CompRepNoZero :
                (part.isPerm ? PartitionType::PrmRepPartNoZ :
                     PartitionType::RepNoZero);
        } else {
            // partitionsCount(20, 21, TRUE)
            part.ptype = part.isComp ? PartitionType::CompRepNoZero :
                (part.isPerm ? PartitionType::PrmRepPartNoZ :
                     PartitionType::RepNoZero);
            part.solnExist = false;
        }
    } else if (part.isDist) {
        if (part.includeZero && part.isComp && part.isWeak) {
            // compositionsCount(0:20, 3, weak = TRUE)
            part.ptype = PartitionType::CompDistinctWeak;

            // We need to add m in target in order to
            // correctly count the number of partitions
            part.mapTar = MappingTarget(
                static_cast<std::int64_t>(part.mapTar) + width
            );
            part.mapIncZero = false;
        } else if (part.includeZero && part.isComp) {
            // compositionsCount(0:20, 3)
            part.ptype = PartitionType::CompDistinctZero;
        } else if (part.includeZero) {
            // partitionsCount(0:20)
            // partitionsCount(0:20, 3)
            part.ptype = part.isPerm ?
                PartitionType::PrmDstPrtOneZ :
                PartitionType::DistinctOneZero;

            // We need to add m in target in order to
            // correctly count the number of partitions
            part.mapTar = MappingTarget(
                static_cast<std::int64_t>(part.mapTar) + width
            );
            part.mapIncZero = false;
        } else {
            // partitionsCount(20, 3)
            // compositionsCount(20, 3)
            part.ptype = part.isPerm ? PartitionType::PrmDstPartNoZ :
                (part.isComp ? PartitionType::CompDistinctNoZero :
                    PartitionType::DistinctNoZero);
        }
    }

    part.width = width;

    // Standard designs may add the width when mapping a zero-based domain.
    part.shift = MappingShift(part);
}

/**
 * Determine whether the supplied constraint represents a partition problem.
 *
 * A constraint qualifies for the specialized partition algorithms when:
 *   - The comparison operator is equality and the constraint function is sum.
 *   - The input values are integers forming an arithmetic progression,
 *     within the supplied tolerance.
 *   - The target is an integer and all target values are identical.
 *
 * When these conditions hold, part.isPart is set to true and part.target
 * is initialized. The caller can then use SetPartitionDesign() to determine
 * the appropriate partition algorithm.
 *
 * Otherwise, the problem remains outside the specialized partition
 * framework. Certain equality or between-type constraints with an explicit
 * width are classified as CoarseGrained, allowing subsequent processing
 * by the general constraint machinery.
 *
 * This function identifies the problem category; it does not determine
 * whether a particular counting, generation, or ranking algorithm exists.
 *
 * @param funTest    Original constraint name, before mapping mean to sum.
 * @param part       Partition design updated with the classification.
 * @param tolerance  Tolerance used when checking arithmetic progression.
 * @param IsBetween  Whether the constraint represents a between comparison.
 */
void CheckPartition(const std::vector<std::string> &compFunVec,
                    const std::vector<double> &v, const std::string &funTest,
                    const std::vector<double> &target, PartDesign &part,
                    int lenV, int m, double tolerance, bool IsBetween) {

    /// We start by assuming we don't have a nice partition case
    part.ptype = PartitionType::NotPartition;
    bool IsPartition = false;

    if (compFunVec.front() == "==" && funTest == "sum") {
        if (CppConvert::IsInt64(v[0])) {

            IsPartition = true;
            std::int64_t previous = static_cast<std::int64_t>(v[0]);
            std::int64_t slope = 1;

            for (int i = 1; i < lenV; ++i) {
                if (!CppConvert::IsInt64(v[i])) {
                    IsPartition = false;
                    break;
                }

                const auto current = static_cast<std::int64_t>(v[i]);

                if (!DifferenceFitsInt64(current, previous)) {
                    IsPartition = false;
                    break;
                }

                // Subtraction in double can round an exact spacing of 2^53 + 1.
                const std::int64_t difference = current - previous;

                if (i == 1) {
                    slope = difference;
                }

                if (!DifferenceFitsInt64(difference, slope) ||
                    m * std::abs(static_cast<double>(difference - slope)) > tolerance) {
                    IsPartition = false;
                    break;
                }

                previous = current;
            }

            if (IsPartition) {
                part.slope = slope;
            }
        }

        const bool IsTarUnique =
            target.size() == 1 || target.front() == target.back();

        const bool IsTarWhole = CppConvert::IsInt64(target.front());

        if (IsPartition && IsTarUnique && IsTarWhole) {
            part.target = static_cast<std::int64_t>(target.front());
        } else {
            IsPartition = false;
        }
    }

    if (!IsPartition &&
        (compFunVec.front() == "==" || IsBetween) &&
        funTest != "max" &&
        funTest != "min" &&
        !part.mIsNull) {

        // N.B. When we arrive here, the user must provide the width.
        // That is, m cannot be NULL
        part.ptype = PartitionType::CoarseGrained;
    }

    part.isPart = IsPartition;
}

void SetPartitionDesign(
    const std::vector<int> &Reps, const std::vector<double> &v,
    PartDesign &part, ConstraintType &ctype, int lenV, int &m
) {

    // Now that we know we have partitions, we need to determine if we are in a
    // mapping case. There are a few ways this can happen.
    //
    // 1. If the first element isn't zero or one.
    // 2. If the distance between elements is greater than 1.
    // 3. If the first element is zero or one and the distance between elements
    //    is 1 and the target isn't equal to the largest value in v.
    //
    // The comment starting with ***** and ending with ***** are here for
    // future versions that will determine m (i.e. mIsNull = TRUE) when the
    // user doesn't supply it. For right now, since we require that the
    // elements be spaced evenly (i.e cases such as c(0, 3:14) will not be
    // considered), these extra checks are superfluous.
    //
    // *****
    // For point 2, we need to check the difference between two elements of v.
    // If the first element is 0, we have satisfied the first point, and if the
    // next 10 elements are seq(1, 99, 10), then only checking the difference
    // between the first 2 elements would not reveal the nonstandard distance
    // between each element.
    // *****
    //
    // Note, we have already ensured above that if we have negative values and
    // the difference between every value isn't the same, then we don't meet
    // the partition scenario.

    // CheckPartition already established the exact integer slope.

    // When allOne = true with isMult = true, we can apply optimized
    // algorithms for counting distinct partitions of varying lengths.
    part.allOne = part.isMult && std::all_of(
        Reps.cbegin() + 1, Reps.cend(), [](int v_i) {return v_i == 1;}
    );

    // We need lenV == target + 1 because we could have a case where we have
    // zero and allOne, but we are missing at least one element in order to
    // guarantee we generate all possible partitions: E.g. v = 0, 1, 2, 3, 4;
    // Reps = c(4, rep(1, 4)); target = 6. This is equivalent to checking
    // v.back() == target
    //
    // When we have repetition or the distinct case, part.isMult will
    // be false as well as part.allOne will be false. When part.isMult is
    // true, the only way we are in the standard case is when part.allOne
    // is also true. Thus the expression below.
    const bool zero_or_one   = v.front() == 0 || v.front() == 1;
    const bool standard_dist = part.slope == 1;
    const bool standard_tar  = v.back() == part.target;
    const bool requestedWeak = part.isWeak;

    // Map repeated zeros to positive parts so the zero target cannot reduce
    // the width to zero in StandardDesign. The only result keeps its width.
    const bool zero_only_rep = part.isRep && lenV == 1 &&
        v.front() == 0 && part.target == 0;

    bool retry = true;

    for (int i = 0; i < 2 && retry; ++i) {

        part.isWeak = requestedWeak;
        const bool standard_freq =
            part.isMult ? v.front() == 0 && part.allOne : true;

        // General multiset cases intentionally continue through the mapping
        // path. The standard multiset branch is reserved for the all-one case,
        // which can be handled by the optimized distinct-partition machinery.
        if (zero_or_one && standard_dist && standard_tar &&
            standard_freq && !zero_only_rep) {
            // Remember, lenV is the length of the vector v, so we could have a
            // situation where v = c(0, 2, 3, 4, 5) -->> length(v) = 5. This
            // would cause a problem if we were to allow this. We have already
            // ensured that the distance between each element is the same. This
            // means for the example we gave, we would have
            // length(unique(diff(v))) > 1, which means PartitionCase would be
            // false, and thus the general algorithm would be executed.

            part.includeZero = (v.front() == 0);
            part.mapIncZero  = part.includeZero;
            part.isWeak      = part.isWeak && part.includeZero;
            part.mapTar      = MappingTarget(part.target);
            part.cap         = v.back();

            ctype = ConstraintType::PartStandard;
            StandardDesign(Reps, part, m, lenV);
            SetStartPartitionZ(Reps, part);
        } else {
            // We are now figuring out the length of m when mIsNull = true. In
            // the function GetTarget we are iteratively determining m/width.

            // We can only have weak compositions when zero is included. We
            // can't use part.includeZero for the reasons in the below comment
            const bool vHasZero = (v.front() == 0);
            part.isWeak = part.isWeak && vHasZero;

            const bool weakAllowed     = part.isComp && part.isWeak;
            const bool mappedZeroBased = !zero_only_rep && (part.allOne ||
                (part.isComp && vHasZero && !weakAllowed));

            part.includeZero = mappedZeroBased;
            part.mapIncZero  = part.includeZero;
            part.cap         = lenV - part.mapIncZero;

            ctype = ConstraintType::PartMapping;
            GetTarget(v, Reps, part, m, lenV);

            if (!part.solnExist) {
                part.ptype = PartitionType::NoSolution;
            } else if (part.isMult && part.isComp && part.isWeak) {
                part.ptype = PartitionType::CompMultisetWeak;
            } else if (part.isMult && part.isComp && vHasZero) {
                part.ptype = PartitionType::CompMultisetZero;
            } else if (part.isMult && part.isComp) {
                part.ptype = PartitionType::CompMultiset;
            } else if (part.isMult && part.isPerm) {
                part.ptype = PartitionType::PrmMultiset;
            } else if (part.isMult) {
                part.ptype = PartitionType::Multiset;
            } else if (part.isPerm && part.isDist) {
                part.ptype = PartitionType::PrmDstPrtCap;
            } else if (part.isComp && part.isDist && part.includeZero) {
                part.ptype = PartitionType::CompDistinctCapMZ;
            } else if (part.isComp && part.isDist) {
                part.ptype = PartitionType::CompDistinctCapped;
            } else if (part.isDist) {
                part.ptype = PartitionType::DistinctCapped;
            } else {
                part.ptype = PartitionType::NotMapped;
            }

            if (part.solnExist) {
                DiscoverPType(Reps, part, lenV, vHasZero);
            }
        }

        part.maxZeros = std::count(
            part.startZ.cbegin(), part.startZ.cend(), 0
        );

        // If the first result uses the minimum at most once, every result
        // is distinct: all other values already have multiplicity one.
        const bool convertMultisetToDistinct =
            part.maxZeros <= 1 &&
            part.solnExist     &&
            part.isMult        &&
            part.allOne;

        if (convertMultisetToDistinct) {
            part.isDist = true;
            part.isMult = false;
            part.allOne = false;
        } else {
            retry = false;
        }
    }

    if (part.solnExist && part.width == 1) {
        // Note: LengthOne may be skipped here since the width begins > 1
        // and is only identified as 1 after additional validation.
        part.ptype = PartitionType::LengthOne;
    }

    // countReps is the normalized multiplicity vector used by the multiset
    // counting routines. It is exactly the same thing as Reps except for when
    // we are dealing with multisets, zero exists, and the result is non-weak.
    // In this case, zero is only an internal padding value and is not part of
    // the counted composition. Remove its multiplicity so countReps aligns
    // with the positive DP domain 1..k.

    int res = 0;

    if (!Reps.empty() && part.ptype == PartitionType::CompMultisetZero) {
        const std::vector<int> countReps(Reps.begin() + 1, Reps.end());
        res = PartitionsCount(countReps, part, lenV);
    } else {
        res = PartitionsCount(Reps, part, lenV);
    }

    if (res == -1) {
        cpp11::stop("This should not happen. Please open an issue here:\n\t"
                    "https://github.com/jwood000/RcppAlgos/issues");
    } else if (res == 1 && part.count == 0) {
        part.ptype = PartitionType::NoSolution;
    }
}
