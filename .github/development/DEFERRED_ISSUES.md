# Deferred Investigations

## Maintenance to revisit after the combinatorics updates

* Review `tests/testthat/` for overlapping cases and unnecessary runtime
  while retaining regression coverage.
* Review `.github/development/` for outdated or overlapping notes and
  supporting scripts.
* Refresh `vignettes/HighPerformanceBenchmarks.Rmd` once the performance
  changes have settled.

## Constrained multiset setup can use inconsistent frequencies

Confirmed on `1547ce94` and `22bd25d9`. Both
`comboGeneral` and `permuteGeneral` returned two ones here, although
only one is available. Swapping the values and frequencies together
gives the expected first row, 1 and 2.

```r
comboGeneral(c(2L, 1L), 2L, freqs = c(2L, 1L), lower = 1L, upper = 1L,
             constraintFun = "sum", comparisonFun = ">=",
             limitConstraints = 1L, keepResults = FALSE)
```

`SetFinalValues` in `src/SetUpUtils.cpp` sorted values and multiplicities
together but only rebuilt the expanded indices after removing missing
values. `SetStartZ` reads those indices for the first candidate. The
same mismatch occurred with double inputs. The earlier [issue #12](https://github.com/jwood000/RcppAlgos/issues/12)
concerned a difference between integer and double inputs.

Separately, the length check followed indexed access to `Reps` during
missing-value removal and sorting. A short nontrivial frequency vector
could be accessed outside its bounds. This is a source inspection
finding. No invalid access was attempted on the old build.

The proposed fix checks the original length before reordering and builds
expanded indices from the final multiplicities. See the
[constrained multiset checks](testing.md#constrained-multiset-setup).

## Full multiset combination width at INT_MAX

Source inspection on `1547ce94` found that `MultisetCombRowNum` in
`src/ComboCount.cpp` forms `m + 1` as an int. With multiple values
and m equal to the frequency total INT_MAX, the sum overflows even
though there is exactly one full combination. Handle full selection
before sizing the count vector when reviewing compressed count setup.
The large allocation was not attempted.

## Fractional ranks for distinct and repeated combinations

Status: Open, confirmed on December 14, 2026
Discovered during: Repeated-combination unranking review

Both calls below give `520341450264091.0625` on `06f0d680` and the
repeated-lookup build. The exact rank is choose(54, 21) + 1.

```r
sprintf("%.4f", comboRank(c(1L, 3:24), v = 56L))
sprintf("%.4f", comboRank(c(1L, rep(2L, 22L)), v = 34L, repetition = TRUE))
```

`rankComb()` and `rankCombRep()` in `src/RankCombination.cpp` calculated
the skipped block with a double multiply and divide. `RankResults()`
in `src/RankCombPermMain.cpp` incremented that fractional value directly.
On `8589a5e9` two consecutive rows for 98 choose 85 also received
the same integer rank. Rounding the result would miss this case.

The proposed fix uses exact block counts, widens the repeated-selection
size before addition and avoids the unused last division. See the
[ranking checks and timings](testing.md#distinct-and-repeated-combination-ranking).

## Repeated combinations can round a block boundary upward

Status: Fix implemented, awaiting maintainer review
Discovered during: Distinct-combination unranking review, December 13, 2026

On `06f0d680`, `nthCombRep()` in `src/NthCombination.cpp` used double multiplication and
division for block sizes. For 23 choices from 34 items with repetition,
exactly choose(54, 21) rows start with two 1s. After the first 1, the
computed block size is 520341450264090.0625, one sixteenth too large.
At one-based rank 520341450264091 a bounded trace predicts
`c(1L, 1L, rep(34L, 21L))` instead of `c(1L, rep(2L, 22L))`.

Both repeated lookup paths now share the exact distinct-combination
recurrences. They track the transformed size in an unsigned type and
stop before the unused final division. See the
[checks and timings](testing.md#repeated-combination-unranking).

## Cartesian iterator rejects valid ranks between two GMP thresholds

Status: Fix implemented and approved for commit by the maintainer
Discovered during: Cartesian index sizing review, December 13, 2026

On `4dd9e064` and `322c4626`, `it <- expandGridIter(rep(list(0:1), 52L))`
followed by `it[[1L]]` reports
that the requested rank exceeds the number of results. The same check
succeeds at widths 51 and 54.

`CartesianClass::randomAccess()` in `src/CartesianClass.cpp` switched to
GMP validation above `SampleLimit` (4.5e15). Through 2^53 - 1 rows,
`CartClassNew()` selects native iterator state, so `src/Iterator.cpp`
leaves `computedRowsMpz` at zero. `SetIndexVecMpz()` compared ranks
against that zero. Both scalar and vector access now use the iterator's
`IsGmp` flag for validation and retrieval. See the
[threshold checks](testing.md#cartesian-iterator-rank-thresholds).

## Partition and composition iterator rank thresholds

Status: Fix implemented and approved for commit by the maintainer
Discovered during: Cartesian iterator threshold fix, December 13, 2026

In a diagnostic build of `12be04e7`, `partitionsIter(350, 30, repetition = TRUE)`
and `compositionsIter(57, 27, repetition = TRUE)` passed GMP validation
while the native vector needed for lookup was empty. The diagnostic
stopped before the read. `Partitions::randomAccess()` now uses the
constrained iterator's `IsGmp` flag throughout. See the
[threshold checks](testing.md#partition-and-composition-rank-thresholds).

## Group iterator rank thresholds

Status: Fix implemented and approved for commit by the maintainer
Discovered during: Cartesian iterator threshold fix, December 13, 2026

On `12be04e7`, `comboGroupsIter(56, grpSizes = c(26, 30))[[1L]]`
checked the requested rank against a zero GMP count.
`ComboGroupsClass::randomAccess()` now uses the iterator's `IsGmp` flag
throughout. The shared group paths also needed exact counts and protection
against narrowing local ranks to `int`. The old 26/30 split reported one
fewer row than choose(56, 26). See the
[checks and timings](testing.md#group-and-partition-rank-thresholds).

## Cartesian index table size can exceed a signed integer

Status: Per-pool offset fix implemented and approved for commit by the maintainer
Discovered during: `ProductPrepare()` optimization, December 13, 2026

At `4dd9e064`, `ExpandGridCpp()` in `src/ProductCartesian.cpp` and
`CartClassNew()` in `src/ExposeClass.cpp` used signed `int` arithmetic for the length
`maxLen * nCols` of `mat_idx` and for offsets `i + j * nCols`. One pool of
50,000 values and 49,999 singleton pools give only 50,000 possible rows,
yet the table would need 2,500,000,000 entries. Limiting the output to a
few rows leaves that product above `INT_MAX`.

The new representation keeps each pool's starting offset and its original
length. The checked sum of the lengths bounds every valid input index.
Output indexing uses wide strides, with a separate capacity check on the
data frame index buffer. See [Cartesian index checks](testing.md#cartesian-index-sizing)
for the bounded regression and measurements. The original overflowing
allocation was never attempted.

The [distinct-combination finding](#distinct-combination-offsets-for-long-matrices)
and the character-permutation case in [#38](https://github.com/jwood000/RcppAlgos/issues/38)
concern other indexing paths.

## Signed factorization interprets integer and logical NA as -2^31

Status: Fix implemented and approved for commit by the maintainer
Discovered during: Number-theory integration checks, December 11, 2026

On an ordinary build of `1438c459`, both `primeFactorize(NA_integer_)` and
`divisorsRcpp(NA_integer_)` returned the results for `-2^31`. The same holds
for logical `NA` and for the missing entry in `c(2L, NA_integer_)`.
`NA_real_` correctly produces an error. [Issue #93](https://github.com/jwood000/RcppAlgos/issues/93)
concerned zero-length vectors, a different case.

`GetVec<double>()` in `src/ConvertUtils.cpp` copies the integer or logical
missing-value sentinel into a double before `convertVector()` in
`src/StdConvert.cpp` checks for missing values. The numeric check now sees
a finite negative number, which `src/PollardRhoContainer.cpp` accepts for
signed factorization and divisor generation. This also affected signed
constraint limits: `comboGeneral(5, 2, constraintFun = "sum", comparisonFun = "<",
limitConstraints = NA_integer_)` returned zero rows instead of an error.

`convertVector()` now selects the integer missing-value check for integer
and logical inputs, even when the destination is numeric. Double inputs
keep their existing validation, including valid `-2^31` in signed numeric
vectors. The lower-level copy in `GetVec<double>()` is unchanged because
other callers preserve or filter missing source data. See the
[focused checks](testing.md#missing-values-in-vector-arguments).

## Empty group sizes can crash during group preparation

Status: Resolved; reviewed by the maintainer and fixed
Discovered during: Review of the Alpine/GCC 15.2 `-Wfree-nonheap-object`
warning in `ComboGroupsTemplate.cpp`, November 26, 2026

Both `comboGroupsCount(4, grpSizes = integer(0))` and the same call with
`numeric(0)` crashed installed RcppAlgos 2.10.4 with SIGSEGV at address zero
in separate R processes. The control with `grpSizes = c(2L, 2L)` returned 3.

The pre-fix source explains the failure. `GetVec<double>()` in
`src/ConvertUtils.cpp` returns an empty vector for empty numeric input;
`convertVector()` in `src/StdConvert.cpp` checks individual elements without
rejecting an empty result. In `GroupPrep()` at
`src/ComboGroupsTemplate.cpp:80-89`, both classification flags become false,
`IsSame` becomes true, and `vGrpSize.front()` accesses the empty vector before
the later group-total validation. Generation, counting, sampling, and iterator
construction share this preparation function; the public reproduction above
tested counting only. The focused fix and its validation are recorded below.

An exact extraction of the classification block independently triggered UBSan
on empty input. For nonempty inputs, 87,380 cases (lengths 1 through 8 over
`{1, 2, 3, INT_MAX}`) matched an independent `std::set` classification oracle,
preserved the source vector, and passed Apple Clang C++20 ASan/UBSan. This
checks the classification block, including vector destruction, rather than
the later group-size arithmetic or the full package. Diagnostic source and
logs are retained at
`/var/folders/fd/v2_r1ssx14jd6yww77jfvnmm0000gn/T/rcppalgos-group-classify-4wxpxb6v`.

The reported GCC warning refers to destruction of the independent `grpUni`
vector after valid copy/sort/unique/erase operations. Review found no invalid
deallocation in those operations; a compiler false positive is likely, but
was not confirmed in the initial investigation. The empty-vector access is a
real defect; its effect on GCC's diagnostic was initially untested.
Starting Docker for a matching compiler was declined. The initial investigation
did not include a full package build or cross-platform reproduction.

The maintainer authorized a minimal fix: `GroupPrep()` now rejects an empty
`vGrpSize` before classification. The guard follows the existing `numGroups`
compatibility check, preserving that error for explicitly incompatible inputs.
Eleven new expectations in `tests/testthat/testErrors.R` cover integer/numeric
empty sizes through all four public entry points, the prior incompatibility
error, and valid single-group/default-size controls. A clean isolated package
build passed all 818 expectations in `testErrors.R`, `testComboGroups.R`, and
`testComboGroupsClass.R`, with no failures, errors, warnings, or skips, using
R 4.6.1 / Apple Clang on macOS arm64 and at most two algorithm workers.
Logs and source hashes are in `/tmp/rcppalgos-empty-grpsizes-643ddmux`.
Full `R CMD check`, a sanitizer package rebuild, and GCC 15.2/musl validation
were not run during that initial guard-only validation.

The subsequent [GCC 15 musl reproduction](check-reproductions/musl-gcc15-combogroups-reproduction.md)
reproduced both `-Wfree-nonheap-object` warnings with GCC 15.2/C++20 and
`-O2 -mtune=native` on the 2.10.4 source. The 2.10.5 source compiled without
diagnostics under the same targeted compiler flags; the retained hot-fix
transcript records exit status zero. The empty-vector guard is the only
change to `ComboGroupsTemplate.cpp` between those versions. This establishes
that the reproduced warnings disappear with the existing fix; it does not
establish whether the original allocator diagnostics were false positives or
genuine invalid deallocations. The experiment compiles that translation unit
only and does not establish a full GCC 15/C++20 package build or runtime check.

The local deferred records contain no duplicate. A GitHub issue search could
not complete because network escalation was declined, so remote duplicate
status remains unknown. No GitHub issue was opened.

## Distinct-combination offsets for long matrices

Open for maintainer review. The proposed fix has bounded regression checks.
Discovered during: Distinct-combination performance exploration, November 21, 2026

The raw-pointer and character overloads in
`inst/include/Combinations/CombinationsDistinct.h` on `48a0a087` calculated
`count + j * nRows` entirely in signed `int`. `SetNumResults()` in
`src/SetUpUtils.cpp` limits the row count to `INT_MAX`, but not the total
matrix length; `GetCombPerms()` in `src/GetCombPerm.cpp` allocates the matrix
with those row and column dimensions. For example, full enumeration at
`n = 30, m = 15` has 155,117,520 rows, and the final column's starting offset
is 2,171,645,280, exceeding a 32-bit signed `int`.

The same expression appeared in `CombinationsRep.h`,
`CombinationsMultiset.h` and reverse character batches in
`src/GetPrevCombPerm.cpp`. The proposed fix uses `MatrixOffset` to widen
operands before multiplication. The parallel `RMatrix` accessor already
uses `std::size_t`. See the [long matrix checks](testing.md#long-matrix-offsets).

The deferred records and GitHub issues were searched for `overflow`.
[Closed issue #38](https://github.com/jwood000/RcppAlgos/issues/38) records
the analogous character-permutation failure. No new GitHub issue was opened.

On `60a608fe`, the character overloads of `SampleResults` in
`src/GetComboGroups.cpp` and `src/SampCombPermStd.cpp` computed the
offset in signed `int` for both native and GMP ranks. For 50,000 sampled
rows and 50,000 columns, the last offset is 2,499,999,999. The proposed
fix uses `MatrixOffset` at all four writes, including multi-rank
iterator lookups. See the [character sample checks](testing.md#character-sample-offsets).

## Allocation lengths for FUN.VALUE

On `e053a40c`, `src/GetCombPermApply.cpp`, `src/GetPrevCombPermApply.cpp`
and `src/SampleApply.cpp` multiplied two signed `int` values before calling
`Rf_allocVector`. For example, 50,000 results of length 50,000 need
2,500,000,000 entries. The proposed fix checks the product against
`R_XLEN_T_MAX` and uses `R_xlen_t` for the allocation length. Iterator
batches check the actual number of rows before changing position.
See the [bounded checks](testing.md#funvalue-allocation-lengths).

The issue search found [#16](https://github.com/jwood000/RcppAlgos/issues/16)
on adding `FUN.VALUE` and [#45](https://github.com/jwood000/RcppAlgos/issues/45)
on permutation dimensions. Neither describes this allocation.

### List-valued templates

On `2ab0e62b`, `FunAssign` in `src/FunAssign.cpp` treated every `VECSXP`
output as an untyped list. For example,
`comboGeneral(1:3, 2L, FUN = as.list, FUN.VALUE = vector("list", 2L))`
put three nested lists in the first column and left the second empty.
With an empty list template, the first write targeted element zero of an
empty vector. The proposed fix routes explicit lists through `VapplyAssign`
and preserves whole callback results for `FUN.VALUE = NULL`. See the
[list template checks](testing.md#list-templates-and-named-samples).

## Callbacks with atomic return types can retain a reused input row

Confirmed on `2ab0e62b` and with the list template fix. All six rows are
distinct, so comparing each row with the previous one should give six
`FALSE` values. The last five comparisons instead give `TRUE`.

```r
previous <- NULL
same <- function(x) {
    result <- identical(previous, x)
    previous <<- x
    result
}
comboGeneral(1:4, 2L, FUN = same, FUN.VALUE = logical(1))
```

In `src/FunAssign.cpp`, `FunAssign` passes the reusable input vector
directly to `FUN` for atomic outputs. Overwriting that vector changes
previously saved rows in generation, sampling and both iterator batch
directions. Compare copying each row with the current path for small
callbacks before choosing a fix. [Issue #16](https://github.com/jwood000/RcppAlgos/issues/16)
covers adding `FUN.VALUE`. The issue search found no report of this behavior.

## Duplicate values can corrupt iterator positions

An ordinary iterator without `FUN` can lose its position after a forward
batch. This forward-only example gives `B C` instead of `C C` on
`c2e309a3` and with the factor callback fix.

```r
v <- ordered(c("B", "C", "A", "B"))
it <- comboIter(v, 2L, repetition = TRUE)
it@nextNIter(4L)
it@nextIter()
```

On `16872942`, `Combo::MatForward` in `src/ComboClass.cpp` called `zUpdateIndex` in
`src/ClassUtils.cpp`. Matching each returned value to its first occurrence
reconstructs the fourth row as indices (0, 0) instead of (0, 3). A guarded
build confirmed this state for factors and integers before reversing.
`prevCombRepCpp` in `src/PrevCombinatorics.cpp` can then decrement the
first index to -1. A separate mixed traversal check with duplicate factor
values crashed in `prevNIter()` in an isolated R process. Avoid reversing
from this state on affected builds.

The ordinary combination and permutation writers now retain the indices
of the final row. See the [batch position checks](testing.md#iterator-positions-after-forward-batches).
The callback path already restores its position by rank. A GitHub issue
search found no matching report.

With `v <- c(1L, 2L, 3L, 1L)`, two other forward-only checks reproduced
the problem on `16872942`.

* For `comboIter(v, 2L, constraintFun = "sum")`, `nextNIter(3L)` followed
  by `nextIter()` returned `1 2 3` where row four is `2 3 5`. The
  [ComboRes patch](testing.md#combores-batch-positions) retains the
  writer's indices, including when filtering skips source rows.
* For `comboGroupsIter(v, 2L)`, `nextNIter(1L)` followed by `nextIter()`
  repeats `1 2 3 1` where row two is `1 3 2 1`. This still reproduced on
  `777544ee`. The [group iterator patch](testing.md#group-iterator-batch-positions)
  keeps the indices from the last row written.

## Follow-ups from the ComboRes position checks

These cases reproduced on `3486b597` independently of the batch fix.
The GitHub issue search found no matching report.

* **All-one frequencies.** For `permuteIter(1:3, 1L, freqs = rep(1L, 3L),
  constraintFun = "sum")`, requesting two rows then one reports exhaustion
  before row three. `ExpandFreqs` in `src/SetUpUtils.cpp` stores ones for
  this distinct input. `nextPermPartial` in `src/NextCombinatorics.cpp`
  interpreted a nonempty vector as expanded indices. At larger widths it
  could miss the last candidate and search past the start of the prefix.
  This risk was identified by inspection. Only width one was reproduced
  on the old build. The [partial permutation patch](testing.md#partial-permutation-termination)
  checks for a successor directly in the permutation.
* **Filtered position summaries.** For `comboIter(c(-3L, -2L, 1L, 1L, 2L),
  2L, constraintFun = "prod", comparisonFun = "<", limitConstraints = 0L)`,
  `nextNIter(100L)` returns six matches but `summary()$currentIndex` is
  -83. On `941d91ce`, `src/CnstrntsSpecialClass.cpp` subtracted the original
  request from a capped index and read `dblIndex` for GMP counts. The same
  filter on `permuteIter(c(-1L, rep(1L, 27L), 2L), 16L, ...)` reports
  zero after two matches. The [filtered summary patch](testing.md#filtered-iterator-summaries)
  counts the rows actually returned across calls.
* **Input order with repetition.** On `6f838a92`, with the same product
  filter and `repetition = TRUE`, `comboIter` returned two matches for
  `c(-3L, -2L, 1L, 1L)` and four for `c(-3L, 1L, -2L, 1L)` at width two.
  `SetFinalValues` in `src/SetUpUtils.cpp` called `std::unique` before
  sorting, so only adjacent duplicates disappeared. The
  [constrained repetition patch](testing.md#constrained-repetition-and-duplicate-values)
  sorts first and matches partition and composition ranks against the same
  choices. The notes also cover the extra step after the last capped pair.
* **Full permutation aggregates.** With `v <- c(1e16, -1e16, 1)` and
  `constraintFun = "sum"`, the second permutation has sum 1 in a
  three-row batch and 0 when evaluated by the second `nextIter()`.
  `src/PermuteResults.cpp` cached the first aggregate for middle rows
  in each batch or worker range. With `constraintFun = "prod"`, the
  first row's intermediate product can overflow or underflow even when
  the exact final product is representable. For `v <- 2^c(600, 500, -500)`,
  row two of `permuteIter(v, 3L, constraintFun = "prod")@nextNIter(3L)`
  reports `Inf`. Two successive `nextIter()` calls on a fresh iterator
  give `2^600` for the same row. Negating all three exponents gives
  `0` versus `2^-600`. The [full permutation patch](testing.md#full-permutation-aggregates)
  evaluates doubles as it writes each row. The checks cover individual
  rows, batch boundaries and thread counts for distinct and multiset
  permutations.

## Follow-ups from the capped composition writer review

Checked against `6f838a92` with the constrained repetition patch applied.
The related [upper bound issue](https://github.com/jwood000/RcppAlgos/issues/9),
[zero handling issue](https://github.com/jwood000/RcppAlgos/issues/41) and
[parallel iterator issue](https://github.com/jwood000/RcppAlgos/issues/70)
describe different cases.

* **Unwritten columns in padded distinct compositions.** For
  `compositionsGeneral(0:3, 4L, freqs = c(2L, 1L, 1L, 1L), target = 3L)`,
  the expected rows are (0, 0, 1, 2) and (0, 0, 2, 1). In
  `src/CompositionsDistinct.cpp`, `CompsDistinct` shortens the working
  row to (0, 1, 2). When the complement is empty, `CompsDistMZWorker`
  calls `PermutationsOnlyBranch` without the column offset for the removed
  padding. A direct call to the serial writer with a buffer initialized
  to -99 gave (0, 0, 2, -99) and (0, 0, 1, -99). The
  [padded composition checks](testing.md#padded-distinct-compositions)
  cover all four writers, including ranges starting partway through a block.
* **Single rows from standard composition iterators with double input.**
  On `a52b94f7`, create `it <- compositionsIter(as.numeric(0:3), 4L,
  freqs = c(2L, 1L, 1L, 1L), target = 3L)`. The first `it@nextIter()`
  errors because `ComboRes::VecReturn` in `src/ComboResClass.cpp` allocates
  a double vector but calls `INTEGER(res)` for `PartStandard`. The same
  input with integer storage works. See the
  [standard double checks](testing.md#standard-partitions-and-compositions-with-double-input).
* **Width-one lookups with zero in the source.** On `b67d6cba`,
  `it <- compositionsIter(0:6, 1L, target = 6L)` gives 6 from
  `it@nextIter()` but 5 from `it@front()`, `it@back()` and `it[[1L]]`.
  `compositionsSample` and `partitionsSample` also give 5 for rank 1.
  The [width-one checks](testing.md#width-one-partition-and-composition-lookups)
  cover both possible starting values of the mapped parts.
* **Factorial table size for constrained permutations.** By inspection,
  `PartsPermDistinct` and `PartsGenPermDistinct` in `src/PartitionsDistinct.cpp`
  prepare all `width!` permutations even with `upper = 1L`. At width 12,
  the table has 5,748,019,200 entries and the signed `myRow` offset cannot
  span it. At width 13, the count 6,227,020,800 itself exceeds `int`.
  No large allocation was attempted. Check the table bound and consider
  generating just the requested permutations when the table is too large.
* **Width-one filtered iterators.** For `comboIter(1:3, 1L, constraintFun =
  "sum", comparisonFun = "<", limitConstraints = 4L, keepResults = FALSE)`,
  three calls to `nextIter()` returned 1, 1, 1. After restart,
  `nextRemaining()` returned 1, 2, 3. The same happened with `permuteIter`.
  On `1e86c0e4`, `ConstraintsClass::GetSolutions` in `src/ConstraintsClass.cpp`
  initialized the width-one cursor to zero for every batch. The
  [width-one filter checks](testing.md#width-one-filtered-iterators)
  cover resuming at the next source position.
* **Description after switching comparisons.** On `1e86c0e4` and with the
  width-one fix, call `it <- comboIter(1:6, 1L, constraintFun = "sum",
  comparisonFun = c("<", ">"), limitConstraints = c(3L, 4L),
  keepResults = FALSE)` and then `it@nextNIter(3L)`. The rows are 1, 2, 6
  and the index is 3, but `it@summary()$description` changes from
  "< 3 or > 4" to "equal to 4". In `src/CnstrntsToRClass.cpp`,
  `GetNSolutions` removes the first limit and `summary` reads the
  remaining limit twice. Review using the original limits for display.
* **Unnecessary final advances.** On `22dc5ea7` the eight known-count partition writers
  in `src/PartitionsRep.cpp` and `src/PartitionsDistinct.cpp` and four
  uncapped writers in `src/CompositionsRep.cpp` advanced after the last row.
  Direct calls showed `PartsGenRep` changing indices (2, 2) to (3, 1)
  for `v = 1:3` and `CompsGenRep<1>` changing (0, 0, 1, 1) to
  (1, 1, 1, -1) for `v = 0:3`. The current callers discard or rebuild
  this state. No subsequent invalid access was observed in these cases.
  The [writer patch](testing.md#final-row-of-partition-and-composition-batches)
  checks the end of each range before taking another step.

## Restart can repeat the exhaustion message for general constraints

On `a284e2ff`, the general constraint iterator prints "No more results."
twice after this sequence.

```r
it <- comboIter(c(-3L, -2L, 1L, 1L, 2L), 2L, constraintFun = "sum",
                comparisonFun = "<", limitConstraints = 0L)
it@nextNIter(100L)
it@startOver()
for (i in 1:6) it@nextIter()
it@nextIter()
it@nextIter()
```

`CnstrntsToR::startOver` in `src/CnstrntsToRClass.cpp` resets the count
and `keepGoing` but leaves `exhaustionPending` set from the first traversal.
The first unsuccessful single step prints the message and the next call
prints the pending message. The index correctly stays at six. The
[restart patch](testing.md#general-constraint-iterator-restart) clears
the flag to preserve the one-message behavior introduced in `f5cb5e22`.

## A zero can hide integer overflow in a product

On `5adb2b6e`, `CheckIsInteger` in `src/ConstraintsUtils.cpp` tests
the product of the largest absolute values in ascending order for
distinct inputs. At full width, `c(50000L, 50001L, 0L)` passes that
test because the sorted product starts with zero. In the original
order, `prod<int>` in `src/UserConstraintFuns.cpp` multiplies the
first two values to obtain 2,500,050,000 before reaching zero. This
exceeds `INT_MAX`. The example was identified by inspection and run
only after the fix.

The [integer product patch](testing.md#integer-products-with-a-required-zero)
selects a constant zero when too few nonzero copies remain to fill
a row. It also avoids removing a zero factor by division in the
equality and range searches. This is separate from floating-point
caching and the input conversions in
[issue #89](https://github.com/jwood000/RcppAlgos/issues/89).

## Multiset partition batches can read past the last index

Source inspection on `43b93a99` found that `Partitions::MultisetMatrix`
in `src/PartitionsClass.cpp` reads `z[j]` for every output column.
With `keepResults = TRUE`, `ComboRes` sets `nCols = width + 1`, but
`z` holds only `width` indices. The last read is out of bounds for
both integer and double inputs. This can corrupt the result or crash R.

For `comboIter(1:3, 2L, freqs = c(1L, 2L, 1L), constraintFun = "sum",
comparisonFun = "==", limitConstraints = 4L, keepResults = TRUE)`,
either `nextNIter(2L)` or `nextRemaining()` on a fresh iterator should
return `(1, 3, 4)` and `(2, 2, 4)`. The design reports `Multiset` with
two indices and two solutions, and `comboGeneral()` returns those rows.
The original unsafe batch calls were not run. The [batch checks](testing.md#multiset-partition-batches)
cover writing `width` source columns and appending `part.target` separately.

## Multiset partition traversal can lose its place after a rank lookup

On `4c837102`, the lookup below returns `(1, 4, 4)` as expected.
The next row is `(2, 4, 3)`, but enumerating the available copies
with `combn()` gives `(2, 2, 5)` as the third partition.

```r
it <- partitionsIter(1:5, 3L, freqs = c(1L, 2L, 1L, 2L, 1L), target = 9L)
it[[2L]]
it@nextIter()
```

`Partitions::MoveZToIndex` in `src/PartitionsClass.cpp` replaced `z`
but retained the frequencies left after the previous row.
`PrepareMultisetPart` in `src/NextPartition.cpp` then subtracted the new
row from those counts. The [iterator checks](testing.md#multiset-partition-rank-lookups)
cover restoring the original frequencies on each repositioning.

## The multiset partition pivot can miss a newly available copy

While testing rank lookups on `9ed1ab4a` with the frequency reset,
`nextIter()` crashed in an isolated R process. A bounds-checked copy
of the traversal code in `src/NextPartition.cpp` identified a separate
problem in `NextMultisetGenPart`. For `1:5`, frequencies `c(1,1,1,2,1)`,
width 3 and target 10, the transition from `(1,4,5)` to `(2,3,5)`
frees a 4. The second position can now increase. The old pivot remains
at index zero, so the boundary can stay at zero and the edge becomes
negative. The next partition should be `(2,4,4)`.

With frequencies `c(2,1,1,2,1)`, width 4 and target 11, the same
problem gives `(2,2,3,4)` instead of `(1,2,4,4)` in the checked copy.
Guarding the negative edge alone would miss this wrong row. The
[multiset pivot checks](testing.md#multiset-partition-pivot) cover
iterators, generation and the brute-force count checker.

## Permutation and combination ranges can report sums for mean filters

With the candidate filter from `43b93a99`, the following call returns
`(1, 2, 3)`. Omitting `lower` gives the expected `(1, 2, 1.5)`.

```r
comboGeneral(1:3, 2L, lower = 1L, upper = 1L, constraintFun = "mean",
             comparisonFun = "<=", limitConstraints = 2L, keepResults = TRUE)
```

`GetMainFun` and `AdjustTargetVals` compare each sum with the limit
multiplied by the width. `ConstraintsVector` in `src/GetConstraints.cpp`
passes only the internal operation to `ConstraintsSpecial`, so
`CnstrntLowerWorker` in `src/ConstraintsSpecial.cpp` saves the sum.
The proposed fix divides the retained sums by the width after the
workers finish. See the [mean range checks](testing.md#means-in-candidate-ranges).

## General constraint storage and cumulative batch limits

Source inspection on `4ee14c7f` identified two signed integer expressions
in general constraints. Neither boundary case was executed.

* With an explicit `upper`, `ConstraintsGeneral` in
  `src/ConstraintsGeneral.cpp` calls `cnstrntVec.reserve(m * maxRows)`.
  Both operands are `int`. A width and cap of 50,000 give 2,500,000,000
  entries before the conversion to the vector's size type, even if few
  candidates match.
* `GetNSolutions` in `src/CnstrntsToRClass.cpp` adds `GetCount() + nRows`
  in `int`. Once one match has been returned, requesting `INT_MAX`
  more exceeds the range before the search checks how many remain.
  Review the cumulative count and limit together. This is separate from
  the [special iterator summaries](#follow-ups-from-the-combores-position-checks).

The [matrix offset checks](testing.md#long-matrix-offsets) cover writes
to allocated matrices. These calculations happen before those writes.

## GMP iterator lookups can pass an uninitialized native rank

Source inspection on `16872942` found that `Iterator::dblTemp` in
`inst/include/ClassUtils/Iterator.h` had no initial value. The GMP paths
in `Combo::randomAccess`, `front` and `back` set only `mpzTemp` before
passing both arguments to `nthResFun`. The same pattern appears in
`src/ComboApplyClass.cpp`. Passing the double by value reads it even if
the GMP implementation ignores it. The base iterator now initializes
`dblTemp` to `0.0`. See the [fresh iterator checks](testing.md#fresh-gmp-iterators-and-singleton-factors).

## One-element factors can be expanded as integer sequences

On `c2e309a3`, for `v <- factor("c", levels = letters[1:3])`,
`comboCount(v, 1L)` returns 3 and
`comboGeneral(v, 1L, FUN = as.character, FUN.VALUE = "")` returns all
three labels. With `freqs = 1L`, only the supplied value is used.
`SetBasic` and `GetLength` in `src/SetUpUtils.cpp` treated the factor code
as a numeric endpoint. `CopyRv` in `src/GetClassVals.cpp` retained the
original length-one factor. With width two, setup counted three rows
while the iterator saw only one input position. Tracing the forward
writer showed that its third row could read beyond the stored codes.
The setup change keeps factors on the ordinary vector path, including
when `freqs` is supplied. See the [singleton checks](testing.md#fresh-gmp-iterators-and-singleton-factors).
[Issue #71](https://github.com/jwood000/RcppAlgos/issues/71)
concerns skipped callbacks. The issue search found no singleton factor report.

## Empty inputs can reach writers that assume a positive width

Source inspection during the singleton factor review identified two
separate cases. Neither unsafe path was executed on the old build.

* With an empty vector, omitted `m` and a callback, the distinct combination
  count is one for width zero. `ComboDistinctApplyFun` in
  `inst/include/Combinations/ComboDistinctApply.h` reads `z[m - 1]` before
  emitting that row.
* For an empty source and one group, `GroupPrep` in
  `src/ComboGroupsTemplate.cpp` can accept a group of size zero. Explicit
  sampling can then reach `ComboGroupsSame::nthComboGroup` in
  `src/ComboGroupsSame.cpp`, where the divisor is `nChooseK(-1, -1)`, or zero.

The maintainer chose to reject empty sources for combinations,
permutations and groups, including counts. The proposed fix checks
`v` before computing widths or group sizes and preserves scalar zero
as one value. See the [validation notes](testing.md#empty-sources).
The earlier empty `grpSizes` issue concerned the sizes themselves.

## Group size validation can overflow before checking the total

On `0ce456e9`, `GroupPrep` in `src/ComboGroupsTemplate.cpp` summed
`grpSizes` with `std::accumulate` starting from an `int` zero.
For example, `c(.Machine$integer.max, 1L)` passes the per-element
checks but its sum exceeds `INT_MAX`. The signed overflow occurs
before the comparison with the source length. The invalid inputs
were tested only after widening the accumulator.

The proposed fix compares the 64-bit total with the source length
before computing offsets. See the [validation notes](testing.md#group-size-totals).
This is separate from the empty sizes in
[issue #94](https://github.com/jwood000/RcppAlgos/issues/94).

## Distinct group counts at the maximum source length

In `src/ComboGroupsUnique.cpp`, `numCmbGrpUni` evaluates `n + 1` as
an `int` before calling `std::tgamma`. At `n == INT_MAX` this would
overflow even for valid sizes such as `1` and `INT_MAX - 1`. The scalar
expansion limit in `SetBasic` does not apply to an existing raw vector.
This is a source inspection finding. No large vector was allocated.
Investigate the factorial fallback as well, since the count for that
split is simply `n`.

## Unsafe floating-point to integer conversions

Status: Resolved; reviewed by the maintainer and merged into `main`
Priority: High
Discovered during: PartitionType refactoring

### Observation

`SetTolerance()` and `CheckPartition()` cast unbounded numeric source values
to `std::int64_t` while testing integrality. `IsDecimal()` does the same for
scalar numeric input before normal validation. `CheckIsInteger()` uses the
same pattern, although its current callers bound the values before that cast.

### Confirmed failures, November 18, 2026

An isolated build of `3da5ad74` with
`-fsanitize=undefined,float-cast-overflow -fno-sanitize-recover=all` confirmed
nine invalid-conversion probes and one signed-overflow probe among 14 small
public-call checks. These included infinite/large source-vector elements,
non-finite scalar inputs, and a mean target scaled beyond `int64_t` at width
1025 (the neighboring width 1024 passed).

The investigation also confirmed two related partition-mapping failures:

- Individually representable values can have an unrepresentable spacing or
  overflowing intermediate sums. For example, repeated pairs from
  `c(2^62, 2^62 + 1024)` overflowed while preparing a search with target 1.
- The exact spacing of `c(-(2^53 - 1), 2)` is `2^53 + 1`. Computing it in
  double rounded it and caused a valid width-two partition with target
  `-(2^53 - 3)` to fail with "Strange mapping!!!".

### Implemented fix

The maintainer approved addressing both conversion and mapping arithmetic.
Whole-number tests now use finite/trunc checks; actual conversions require
the half-open range `[-2^63, 2^63)`. Non-finite numeric scalars reach existing
validation, while large numeric vectors retain general constraint handling.

`CheckPartition()` computes integer spacing exactly. Partition mapping keeps
its original `int64_t` search. An upfront check requires
`m * max(abs(v)) + abs(target) <= INT64_MAX`, evaluated by division without
signed absolute-value overflow. The initial width bounds later searches if
the width decreases. Cases outside this conservative bound produce a clear
range error; some mathematically valid cases are deliberately outside the
supported native arithmetic range.

Mapped-target storage remains limited to `int`. The shift calculation checks
its native multiplication and subtraction before evaluating them. No GMP
source vector, templated search, or wide-intermediate fallback is added.
Existing GMP counting/ranking functionality is unchanged. The target's
existing `abs(target) < 2^53` validation also remains unchanged; this is a
native arithmetic limit, not a new source-vector magnitude restriction.

The maintainer also approved retiring the obsolete large-product chunking
fallback in `PollardRhoUtils.cpp` and its `my63Max`/`Sqrt63Max` constants.
Native primality multiplication now uses exact integer arithmetic: residues
below a modulus at most `INT_MAX` have products below `2^62`. `IsPrime()`
enforces that upper bound with a native exception, and its installed header
documents the existing small-factor trial-division precondition. R-facing
native/GMP dispatch remains unchanged.

Validation uses macOS arm64, Apple Clang 17 / R 4.6.1. Earlier revisions
passed the full UBSan package suite (43,591 expectations) and independent
mapping/primality comparisons; those results apply to the recorded earlier
snapshots, not the final guard-only mapping revision.

Final guard-only validation:

- A fresh UBSan build passed 2,064 R expectations across 16 relevant files,
  including all 88 numeric regressions, and all 20 native assertions. There
  were no failures, warnings, or sanitizer diagnostics; the existing
  unsupported-multiset-composition test was skipped. Existing GMP counting,
  ranking, sampling, iterator, and two-thread cases remain covered.
- C++11 ASan/UBSan checks passed 4,862 guard-boundary cases against exact GMP
  reference calculations, including 870 diagnostic reconstructions. GMP is
  used as a test oracle here, not in partition preparation.
- The two native search helpers and all of `PartitionsDesign.cpp` match
  baseline `3da5ad74` exactly. Source/test hashes for that guard-only revision
  matched its tested package snapshot; later zero-only validation is recorded
  below.

Permanent public regressions are in `tests/testthat/testNumericConstraints.R`.
The package sanitizer recipe is in
[testing.md](testing.md#package-floating-conversion-and-mapping-checks).
Baseline failures and earlier validation logs are retained under
`/tmp/rcppalgos-float-probe-w90bjvot`,
`/tmp/rcppalgos-float-fixed-_ss_s7et`, and
`/tmp/rcppalgos-mapping-dispatch-1rp58mtj`.
The bounded-input overflow example from the domain review is recorded under
`/tmp/rcppalgos-supported-range-oupxzbda`.
Final build/test logs, source hashes, and an index of native guard checks are
under `/tmp/rcppalgos-native-mapping-y6co4ddt`. Primality-retirement checks are
retained separately under `/tmp/rcppalgos-native-primality-l49ftkjg`.
No cross-platform check or performance benchmark was run for this change.

### Decision

The maintainer reviewed the fix and validation evidence. The fix was merged
into `main` in [PR #90](https://github.com/jwood000/RcppAlgos/pull/90), addressing
[Issue #89](https://github.com/jwood000/RcppAlgos/issues/89).

## Zero-only repeated partitions can divide by zero during setup

Status: Resolved; reviewed by the maintainer and merged into `main`
Discovered during: Review of partition-mapping arithmetic, November 18, 2026

`partitionsGeneral(0, 2, repetition = TRUE)` reaches integer division by zero.
`StandardDesign()` in `src/PartitionsUtils.cpp` reduces the requested width
to the zero target before calculating the mapping shift. The original shift
expression and the guarded `MappingShift()` both require a positive divisor.

Isolated UBSan processes reproduced this on baseline `3da5ad74` and the prior
floating-conversion fix, with verified loaded-library paths. Both stopped on
division by zero; this predates the upfront native/GMP dispatch change.
Reproduction scripts and logs are under
`/tmp/rcppalgos-zero-width-probe-yzvvc534`.

The maintainer approved a focused fix. Repeated zero-only inputs with target
zero now use the existing positive mapping path instead of `StandardDesign()`.
Mapping each zero to one makes the mapped target equal to the positive width:
there is exactly one mapped result, consisting entirely of ones. Mapping back
gives one all-zero result at the requested width, consistent with the existing
finite-frequency zero-only cases. No search or enumeration algorithm changes.
Other domains retain their existing routing.

A fresh UBSan build passed 1,417 R expectations across seven related files and
all 20 native assertions, with no failures, warnings, skips, or sanitizer
diagnostics. The 59 new expectations in `tests/testthat/testZeroPartitions.R`
cover partitions, compositions with both weak settings, counting, sampling,
ranking, iterator exhaustion/random access, integer/numeric results, and
constrained combinations/permutations. The original target-omitted reproducer
also returned one row of two zeros under UBSan. Build/test logs and snapshot
hashes are under `/tmp/rcppalgos-zero-fix-1b0mpvpj`.

Validation used macOS arm64, Apple Clang 17 / R 4.6.1. Full `R CMD check` and
cross-platform checks were not rerun for this routing-only change. The local
deferred records were checked for a duplicate; GitHub was not consulted and no
issue was published. The fix was reviewed by the maintainer and merged into
`main` in [PR #90](https://github.com/jwood000/RcppAlgos/pull/90).

## Prime sieve worker and thread-launch exception handling

Status: Resolved; reviewed by the maintainer and merged into `main`
Discovered during: Considering native prime-sieve reuse in nthPrime

### Observation

Before the fix, `PrimeSieveMain()` in `src/Eratosthenes.cpp` launched workers
directly with `std::thread` and joined them after the launch loop. Unlike the
prime-counting paths, it did not use `ThreadBatch` or catch worker exceptions. Worker sieve
and result-vector allocations can throw. An uncaught worker exception would
terminate the process; a later launch failure could also unwind through
earlier joinable threads.

### Focused review, November 12, 2026

The November 1 sieve review covered boundary correctness, serial/parallel
equivalence, sanitizers, and benchmarks. The recorded 28 worker/launch-failure
scenarios were added for Legendre in commit `9832e53`; that commit did not
change the sieve launcher.

Eight isolated native cases were run against an instrumented temporary copy
of `Eratosthenes.cpp` (SHA256
`98904804fb7c2f79d31cb1161d4313e6c2c7e7f99089730694bfb019c67275c7`):

- Serial and two-thread controls both matched an independent sieve through
  `1e6` (78,498 primes).
- Injected `std::bad_alloc` and `std::runtime_error` at worker entry were
  caught on the calling thread in serial mode; both reached `std::terminate`
  in parallel mode.
- An injected `std::system_error` before the first launch was caught normally.
  The same simulated failure before the second launch, after a barrier proved
  the first worker was active, reached `std::terminate` during unwinding.

The terminate handler exited the child process without a core dump. No actual
memory/thread-resource exhaustion was attempted. These tests establish the
exception-control-flow behavior, not the probability of resource failures.
That initial review did not test a fixed variant. Its temporary source, harness, build log and results
are under the directory recorded by `/tmp/rcppalgos-sieve-launch-probe-path`.

### Implemented fix, November 12, 2026

The maintainer approved replacing this launch/join block with the existing
`ThreadBatch`. Interval boundaries, worker selection, output slots, and sieve
kernels are unchanged. Mutable interval bounds and loop indices are captured
by value; shared data outlives the batch on normal and exceptional exits.

The durable sieve failure harness passed ASan/UBSan and TSan: 16 injected
failure scenarios, 14 gated join-before-propagation checks, and 19 independent
reference/recovery sieves. The cpp11 bridge translated 19 errors into R errors
and completed a subsequent sieve after each one. All 1,003 relevant R test
expectations passed. A bounded before/after comparison found no consistent
parallel slowdown. See [testing.md](testing.md#prime-sieve-worker-exception-handling)
for commands and measurement details.

### Decision

The maintainer reviewed the fix and validation evidence; the fix is merged
into `main`. No separate GitHub issue was opened for this finding.
The known sieve issues listed below concern separate endpoint and coverage
defects, not exception propagation.

## Package thread launchers and worker-side R errors

Status: Resolved; reviewed by the maintainer and merged into `main`

Sixteen raw launch regions could terminate R on worker or partial-launch
failures. They now use `RcppAlgos::ThreadBatch`, declared after borrowed storage
so unwinding joins workers before that storage is destroyed. Starting states
are captured by value, then moved into workers. Worker-reachable R errors throw
native exceptions with the original messages; cpp11 translates them on the calling thread.

Validation, November 17, 2026 (macOS arm64):

- 43,519 R expectations passed; a temporary runtime guard verified that no
  test batch exceeded two workers.
- ASan/UBSan and TSan passed 282 launcher failure scenarios (18 preparation)
  at two workers, plus callable-transfer, Phi and sieve failure checks.
- Earlier `R CMD check` reported no errors and two warnings for deliberately
  unbuilt vignettes. Tests ran separately; manual/vignette rebuilds were omitted.

Retained checks: `package-thread-check.cpp` plus its preparer, and focused
regressions in the existing family-specific R tests. Commands are in
[testing.md](testing.md#package-wide-launchers). The native fixture uses real
launchers with stand-in mathematical kernels; R tests exercise real native/GMP
results. This is not cross-platform validation or proof of kernel race freedom.
One-off guard/bridge diagnostics and detailed logs are kept outside the repo.
Tracked in [GitHub issue #87](https://github.com/jwood000/RcppAlgos/issues/87).

## Prime sieve hardware-sizing arithmetic on high-core-count hosts

Status: Resolved; reviewed by the maintainer and merged into `main` with the
PiPrime refactor. Ordinary hardware sizing is preserved.
Discovered during: Production integration of the refined nthPrime cost model,
November 13, 2026.

At discovery, `PrimeSieveMain()` in `src/Eratosthenes.cpp` computed
`maxCores * (1024 * 1024) * 6` using `int` intermediates before assigning it
to `std::int_fast64_t`. With a 32-bit `int`, 341 cores produces 2,145,386,496,
but 342 produces 2,151,677,952, beyond `INT_MAX`. Signed overflow therefore
occurs before the wider destination can help. The later Big-sieve expression
`(maxThreads / nThreads) * 2 * 1024 * 1024` similarly overflows when that
integer ratio reaches 1024, if that path executes.

These expressions predate the nthPrime integration. That integration reached
the launcher through a native sieve finish; it was subsequently rolled back
to the original local sieve. `primeSieve()` still reaches this launcher with
R's detected hardware limits. Ordinary ten-core validation does not exercise
these values.
The evidence here is the operand types and exact arithmetic, not a failed
end-to-end run on high-core hardware. Wider intermediates and subsequent size
and square calculations needed to be checked together when developing the fix.

The deferred records and known sieve issues #82–#84 were checked. A GitHub
issue search for `sieve overflow` returned only the separate bucket-boundary
issue #83; no matching hardware-sizing record was found. No issue was opened.
On November 15, 2026, the maintainer approved the narrow arithmetic fix while
sharing this launcher with PiPrime. The shared `SieveMain()` now widens both
hardware products, avoids squaring above the supported numeric range, and
caps Big segments so their next marking offsets fit `int`. Bucket construction
uses wide positions and a checked bucket-count conversion. The ordinary sizing
formulas are unchanged.

Review also confirmed an out-of-bounds access with independently supplied
native budgets: `PiPrimeRange(2, 50000, INT_MAX, INT_MAX, 1)` put the Medium
cutoff below the Small cutoff and ran Small beyond its prepared base primes.
The launcher now enforces Small <= Medium, preserving the transition order.
Regression checks cover these synthetic budgets without allocating huge sieve
segments; this remains synthetic validation, not a run on high-core hardware.

## Findings transferred to GitHub

The following sieve fixes and regression coverage were reviewed by the
maintainer and merged into `main` in
[PR #85](https://github.com/jwood000/RcppAlgos/pull/85). The issues preserve the
original reproductions and sanitizer evidence; follow GitHub for issue-closure
status.

- [Issue #82: Precomputed prime-table endpoint read](https://github.com/jwood000/RcppAlgos/issues/82).
  Commit [`204b6f9`](https://github.com/jwood000/RcppAlgos/commit/204b6f9)
  bounds table traversal in `PrimeSieveSmall()`, including the final prime,
  31627.
- [Issue #83: Scheduling past the final bucket](https://github.com/jwood000/RcppAlgos/issues/83).
  Commit [`3b8e620`](https://github.com/jwood000/RcppAlgos/commit/3b8e620)
  restricts `PrimeSieveBig()` scheduling to `idx < myRange`, preserving the
  inclusive upper endpoint without admitting offsets beyond it.
- [Issue #84: Insufficient base primes for an extended range](https://github.com/jwood000/RcppAlgos/issues/84).
  Commit [`11d464c`](https://github.com/jwood000/RcppAlgos/commit/11d464c)
  makes `sqrtBigPrimes()` prepare base primes using `myUpper`, including the
  extension needed by `bAddExtraPrime`.

The implementations are in `src/Eratosthenes.cpp`; permanent regression tests
are in `tests/testthat/testPrimeSieve.R`.
