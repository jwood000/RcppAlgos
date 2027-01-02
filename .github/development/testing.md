# Testing workflows

Run commands from the repository root. Use an isolated source copy and library
so validation neither replaces the installed package nor reuses stale objects.
This guide describes current tools. Architecture, mathematical invariants,
memory estimates, and retained performance decisions are in
[number-theory.md](number-theory.md); study entry points are in
[README.md](README.md).

## Package installation and focused tests

Package tests must use at most two threads, including automatic parallel paths.
Wider concurrency checks belong in the CRAN-excluded development fixtures.

The following exports the **Git index**, including staged changes and excluding
unstaged edits. To test other contents, prepare that source snapshot explicitly
and use its path as `package_source`. Neither building the working tree nor
loading an already installed package verifies the index.

```sh
validation_root=$(mktemp -d)
package_source="$validation_root/source"
package_library="$validation_root/library"
mkdir "$package_source" "$package_library"
git checkout-index --all --prefix="$package_source/"
MAKEFLAGS=-j4 R CMD INSTALL --preclean --no-multiarch \
    --library="$package_library" "$package_source"
Rscript --vanilla - "$package_library" "$package_source" <<'RS'
args <- commandArgs(TRUE)
package_library <- normalizePath(args[1])
package_source <- normalizePath(args[2])
library(RcppAlgos, lib.loc = package_library)
dll <- normalizePath(getLoadedDLLs()[["RcppAlgos"]][["path"]])
stopifnot(startsWith(dll, paste0(package_library, "/")))
files <- c("testPrimeCount.R", "testNthPrime.R", "testPartialSieve.R",
           "testPrimeSieve.R", "testPrimeFactorize.R", "testPrimeFactorizeSieve.R",
           "testEulerPhiSieve.R", "testNumDivisorSieve.R", "testIsPrimeRcpp.R",
           "testDivisorsRcpp.R", "testDivisorsSieve.R", "testErrors.R",
           "testCombPermSample.R", "testPartitionsSampleRank.R",
           "testPermuteGeneral.R", "testExpandGrid.R", "testComboGroups.R")
for (file in files) {
    testthat::test_file(file.path(package_source, "tests/testthat", file),
                       reporter = "summary", stop_on_failure = TRUE,
                       package = "RcppAlgos", load_package = "installed")
}
registered <- getDLLRegisteredRoutines("RcppAlgos")$.Call
stopifnot(registered$`_RcppAlgos_PrimeCountCpp`$numParameters == 4L,
          registered$`_RcppAlgos_PrimeSieveCpp`$numParameters == 6L,
          registered$`_RcppAlgos_NthPrimeCpp`$numParameters == 4L,
          !"run_testthat_tests" %in% names(registered))
for (name in c("primeCount", "primePhi", "semiPrimeCount", "triPrimeCount",
               "primeSieve", "nthPrime")) {
    stopifnot(length(tools::checkRd(file.path(package_source, "man",
                                             paste0(name, ".Rd")))) == 0L)
    example(name, character.only = TRUE, package = "RcppAlgos",
            lib.loc = package_library, ask = FALSE, echo = FALSE)
}
stopifnot(length(tools::checkRd(file.path(package_source, "inst/NEWS.Rd"))) == 0L,
          length(tools::codoc(package = "RcppAlgos",
                             lib.loc = package_library)) == 0L)
RS
```

`MAKEFLAGS=-j4` controls compilation, not algorithm workers. Dependencies must
already be installed. Run tests from the chosen snapshot, and retain its revision
or source hashes with the logs. Prime-count tests run first in a fresh R process
because earlier calls can populate the shared Phi cache. Use separate processes
when a particular test requires an initially empty cache.

These focused tests do not constitute a full `R CMD check` or cross-platform
validation. Run broader package checks when the change's scope warrants them;
record their actual results separately. Examples and `codoc` check interface and
documentation consistency, not performance or race freedom.

## Integer-boundary sieve checks

After preparing and installing the source snapshot as above, the focused
ordinary-build checks for sieve integer boundaries are:

```sh
Rscript --vanilla - "$package_library" "$package_source" <<'RS'
args <- commandArgs(TRUE)
.libPaths(c(normalizePath(args[1]), .libPaths()))
library(RcppAlgos)
dll <- normalizePath(getLoadedDLLs()[["RcppAlgos"]][["path"]])
stopifnot(startsWith(dll, paste0(normalizePath(args[1]), "/")))
pkgEnv <- get("pkgEnv", asNamespace("RcppAlgos"))
pkgEnv$maxThreads <- min(pkgEnv$maxThreads, 2L)
files <- c("testNumberTheoryIntegerBounds.R", "testEulerPhiSieve.R",
           "testPrimeFactorizeSieve.R", "testDivisorsSieve.R",
           "testNumDivisorSieve.R")
for (file in files) {
    testthat::test_file(file.path(args[2], "tests/testthat", file),
                       reporter = "summary", stop_on_failure = TRUE,
                       package = "RcppAlgos", load_package = "installed")
}
RS
```

On December 10, 2026, an isolated build of the working source with
`MAKEFLAGS=-j2` passed all 146 expectations on macOS arm64 / R 4.6.1, with no
compiler warnings or final test failures, errors, warnings, or skips. The
87 boundary expectations check independent values, types, names, reversed
bounds, and worker offsets around `INT_MAX`. A 200,000-entry count-only case
covers an intermediate offset sum that exceeds `INT_MAX` before subtraction.
The four existing sieve test files contribute the other 59 expectations.

No sanitizers, crash probes, full package check, or performance benchmark were
run. Full-prefix allocations near `INT_MAX` were not attempted; their terminal
marking increments were checked by source review. This validation concerns
integer-boundary arithmetic, not the separate known large-bound square-root
rounding or totient prime-power endpoint defects.

## Divisor-sieve square boundaries

Use the isolated installation and two-worker cap above with:

```r
files <- c("testNumberTheoryIntegerBounds.R", "testNumDivisorSieve.R",
           "testDivisorsSieve.R")
```

For the large rounding case, run from the repository root:

```sh
Rscript --vanilla .github/development/divisor-sieve-bounds.R
```

For `k = 67108865`, the floating-point square root of `k^2 - 1` can round
up to `k`. The cpp11 fixture compiles a temporary copy of the counting and
filling kernels with both divisor loops starting at `k - 1`. It checks the
integer root, the final divisor pairs and untouched neighboring slots for
upper bounds `k^2 - 1`, `k^2` and `k^2 + 1`. It does not run the full sieve
at these bounds. The R tests check complete lists and counts around `65536^2`
against known factorizations, including a split between two workers.

On December 11, 2026, the ordinary isolated build (`MAKEFLAGS=-j2`) compiled
without warnings on macOS arm64 / R 4.6.1. The three native cases and all
126 R expectations passed with no test warnings or skips.

## Trial-prime endpoint checks

Use the same isolated installation and two-worker cap as above, replacing the
focused file list with:

```r
files <- c("testPrimeFactorize.R", "testIsPrimeRcpp.R",
           "testDivisorsRcpp.R", "testNumberTheoryIntegerBounds.R")
```

On December 10, 2026, a fresh ordinary build with `MAKEFLAGS=-j2` passed all
208 expectations on macOS arm64 / R 4.6.1, with no compiler warnings, test
failures, errors, warnings, or skips. This includes 54 new trial-table endpoint
expectations and the 87 integer-boundary expectations above. The new cases
check exact factors, primality, complete sorted divisors, integer/double output,
signed factorization/divisors, singletons, and one/two-worker vectors.

The trial loops now process the current prime before checking whether another
gap exists, so 3989 is tested and all its multiplicity is removed. The retained
regressions include `3989^2`, `3989^3`, and `3989^2 * 4001`; the last case also
checks the previously missing divisors 4001 and `3989^2`. A separate bounded
trial-division check verified that the gap table contains every prime through
3989 and that the first omitted prime is 4001. No sanitizers, crash probes,
full package check, or benchmarks were run.

## Prime-power endpoint checks

Use the isolated installation and two-worker cap from the integer-boundary
checks with:

```r
files <- c("testEulerPhiSieve.R", "testPrimeFactorizeSieve.R",
           "testNumberTheoryIntegerBounds.R")
```

On December 11, 2026, an ordinary isolated build with `MAKEFLAGS=-j2` passed
all 130 expectations on macOS arm64 / R 4.6.1, with no compiler warnings,
test failures, errors, warnings, or skips. The 15 new expectations check
totients and factor multiplicities at prime powers and neighboring values,
including `3^20` above the integer limit. Over `[49050, 69049]`, the first of
two workers ends at `3^10`. The installed 2.10.5 returned 26244 there with
two workers and 39366 with one. The corrected build returned 39366 in both
cases and the complete vectors were identical.

## Number-theory integration and help

Use the isolated library, DLL check and two-worker cap in the integer-boundary
recipe above. Replace its file list with the following and run the same
`test_file()` loop:

```r
set.seed(104729)
files <- c("testNumberTheoryIntegration.R", "testNumberTheoryIntegerBounds.R",
           "testEulerPhiSieve.R", "testPrimeFactorizeSieve.R",
           "testNumDivisorSieve.R", "testDivisorsSieve.R",
           "testPrimeFactorize.R", "testDivisorsRcpp.R", "testIsPrimeRcpp.R")
```

Check the help and run the examples against that installation. Pass
`character.only = TRUE` so `example()` looks up the value of the loop variable.

```r
lib <- normalizePath(args[1])
topics <- c("eulerPhiSieve", "primeFactorizeSieve", "numDivisorSieve",
            "divisorsSieve", "primeFactorize", "divisorsRcpp", "isPrimeRcpp")
for (topic in topics) {
    path <- help(topic, package = "RcppAlgos", lib.loc = lib)
    stopifnot(length(path) == 1L, !length(tools::checkRd(utils:::.getHelpFile(path))))
    example(topic, character.only = TRUE, package = "RcppAlgos",
            lib.loc = lib, ask = FALSE, echo = FALSE, local = TRUE)
}
stopifnot(!length(tools::codoc(package = "RcppAlgos", lib.loc = lib)))
```

On December 11, 2026, an isolated ordinary build (`MAKEFLAGS=-j2`, macOS
arm64, R 4.6.1) passed all 320 expectations, all seven help and example
checks, and `codoc()`. The 30 integration expectations use direct enumeration
on `1:1000`, signed and mixed inputs around the integer limit, vector inputs
at `2^53 - 1`, fractional input rejection, and reversed bounds with an uneven
two-worker split. The three bounded native divisor cases passed separately.
No sanitizers, full package check or performance benchmarks were run.

## Missing values in vector arguments

Use the same isolated build and two-worker cap as the number-theory
integration checks, with the following file list:

```r
files <- c("testErrors.R", "testNumberTheoryIntegration.R",
           "testPrimeFactorize.R", "testDivisorsRcpp.R", "testIsPrimeRcpp.R",
           "testNumericConstraints.R", "testCombPermSample.R")
```

On December 11, 2026, the ordinary macOS arm64 / R 4.6.1 build passed all
1,041 expectations without warnings or skips. The 21 new checks exercise
typed missing values in the three vector functions, a constraint limit,
sample positions and iterator indices. The integration tests distinguish
these missing values from valid double `-2^31` inputs. The three updated
help pages, examples and `codoc()` also passed.

## Number-theory optimization checks

On December 11, 2026, each change was timed separately against `7348508f`
on macOS arm64 with R 4.6.1 and the same ordinary clang++ build flags.
Each of ten pairs ran the installed R functions in fresh processes with
alternating order. Each process checked `identical()` against the saved
baseline result, warmed up, ran `gc()` and timed a batch with `Sys.time()`.
Batch sizes were fixed per case using the baseline, targeting 25 ms.
The table shows median milliseconds per call and the median of the paired
percentage changes. Negative changes mean less elapsed time.

| Call | Baseline ms | Changed ms | Change |
| --- | ---: | ---: | ---: |
| `isPrimeRcpp(mixed)` | 1.222 | 1.116 | −8.1% |
| `isPrimeRcpp(primes)` | 1.322 | 0.736 | −44.9% |
| `primeFactorize(mixed)` | 10.250 | 9.703 | −5.3% |
| `eulerPhiSieve(1e6)` | 2.938 | 2.647 | −8.8% |
| `eulerPhiSieve(200001, nThreads = 2)` | 0.531 | 0.536 | +1.6% |
| `divisorsSieve(2, 50000)` | 11.828 | 11.913 | +0.1% |
| `divisorsSieve(1e12, 1e12 + 100)` | 8.480 | 1.444 | −82.9% |
| `divisorsSieve(2147483647, 2147483647)` | 0.113 | 0.066 | −41.7% |
| `divisorsRcpp(1:4096)` | 2.183 | 2.078 | −5.5% |
| `divisorsRcpp(powers)` | 0.632 | 0.571 | −9.6% |

```r
mixed <- as.integer(9e8 + seq_len(10000L))
primes <- rep(as.integer(c(167772161, 469762049, 754974721, 998244353)), 128L)
powers <- rep(as.integer(c(2^30, 3^19, 5^13, 7^10)), 256L)
```

The primes deliberately have many repeated factors in `p - 1`. For the
divisor sieve, skipping divider construction when no multiple exists
accounted for the sparse interval gains. Incrementing the quotient as
well gave 1.451 ms on the 101-value interval and no consistent advantage
on denser intervals. Large double divisor inputs showed little timing change.

Serial totients starting at 1 save one residual per result (4,000,000 bytes
of vector storage at one million). In a 12-pair follow-up, the combined
build took 1.5% longer with two workers at 200,001 values, was about even at
one million and took 7.9% less time serially at one million. Restoring the
first worker's residual writes did not remove the small slowdown.

The clean combined build matched all 21 baseline cases and passed 324
expectations in the [nine focused files](#number-theory-integration-and-help)
and all three [native boundary cases](#divisor-sieve-square-boundaries).
Additional checks compared primality and factorization to direct trial
division on 643 inputs and checked totients at 19,999, 20,000 and 20,001
values with one and two requested workers.

## Factor and divisor list conversion

On December 12, 2026, an ordinary macOS arm64 build with R 4.6.1 and
cpp11 0.5.5 was compared with `450cb8b2`. Both versions returned identical
results on all 12 workloads. Eight pairs of fresh R processes alternated
version order. Each case ran once to warm up, followed by `gc()` and a
timed batch using `Sys.time()`. The table gives median milliseconds per
call. Each batch used one sieve call or two vector calls.

| Call | Before | Shared helper |
| --- | ---: | ---: |
| `divisorsSieve(1e5, 1e5 + 2e5)` | 48.36 | 18.78 |
| `divisorsSieve(1e11, 1e11 + 2e5)` | 65.59 | 34.20 |
| `primeFactorizeSieve(1e5, 1e5 + 2e5)` | 42.04 | 13.60 |
| `primeFactorizeSieve(1e11, 1e11 + 2e5)` | 44.82 | 15.79 |
| `primeFactorize(1:50000)` | 15.06 | 8.14 |
| `divisorsRcpp(1:50000)` | 27.04 | 19.94 |
| `primeFactorize(v, namedList = TRUE, nThreads = 2)` | 5.74 | 2.91 |
| `divisorsRcpp(v, namedList = TRUE, nThreads = 2)` | 8.74 | 5.70 |

The named cases used `v <- c(-10000:9999, 2^32)`. The helper was faster
in all eight pairs for each case above. Four short calls (2,500 per batch)
also showed no median regression. In a separate comparison against 2.4.3,
ten alternating pairs in one process with `gc()` before each call gave
17.24 vs 17.32 ms and 33.47 vs 33.28 ms for the two divisor intervals.
Those differences were smaller than the variation between pairs.

The [nine focused files](#number-theory-integration-and-help) passed 330
expectations, including named empty integer vectors and a prime above
`INT_MAX` in all four lists. Additional checks retained named integer and
double results across garbage collection and compared two-worker sieves
with serial vector calls. The three native divisor boundary cases passed.

## Sample rank names

On December 13, 2026, the ordinary macOS arm64 build (R 4.6.1, cpp11 0.5.5)
passed 364 expectations in `testCombPermSample.R`, `testExpandGrid.R`,
`testComboGroups.R` and `testPartitionsSampleRank.R`. The new checks cover
decimal ranks through `10^15` on the native path, GMP ranks above `2^64`,
duplicate names on list and scalar `FUN` results, and data-frame row names.
Another 52 results matched `576d08ce` after garbage collection, with names
on and off and up to two workers.

The table gives median milliseconds per call for eight pairs of fresh
R processes, alternating version order. Each case checked `identical()`
against a saved baseline, warmed up, ran `gc()` and timed two calls with
`Sys.time()`. All rows used `sampleVec = 1:50000`.

| Call | Before | Batched names |
| --- | ---: | ---: |
| `comboSample(100, 4, namedSample = TRUE)` | 22.76 | 15.61 |
| `comboSample(100, 4, namedSample = FALSE)` | 14.21 | 14.11 |
| `permuteSample(100, 3, namedSample = TRUE, nThreads = 2)` | 10.85 | 3.74 |
| `expandGridSample(1:300, 1:200, namedSample = TRUE)` | 9.68 | 2.66 |
| Same grid with `return_df = TRUE` | 9.76 | 2.76 |

All named cases improved in every pair. The unnamed difference was within
timing variation. For `comboSample(100, 15)` with 1,000 named GMP ranks
starting at `9007199254741009` (500 consecutive ranks repeated twice),
six calls per batch gave 1.32 vs 1.18 ms. Absolute gains depend on how
much of the call is spent generating the samples.

## Cartesian character inputs

On December 13, 2026, the ordinary macOS arm64 build (R 4.6.1, cpp11 0.5.5)
passed 183 expectations in `testExpandGrid.R` and `testCartesianClass.R`.
Check `Encoding()` separately from `identical()` because equivalent strings
can compare equal across encodings. Another 31 results matched `b60419a1`
after garbage collection with one and two threads requested, including
mixed columns, iterator endpoints and named GMP samples.

The table gives median milliseconds per call for eight pairs of fresh R
processes, alternating version order. Each case checked the result against
the saved baseline, warmed up, ran `gc()` and timed a batch with `Sys.time()`.
Here `x <- paste0("x", 1:50000)` and `y <- c("a", "b")`.

| Call | Calls per batch | Before | One protected pass |
| --- | ---: | ---: | ---: |
| `expandGrid(x, y, upper = 10L)` | 10 | 1.264 | 0.284 |
| `expandGrid(x, y)` | 4 | 2.177 | 1.190 |
| `expandGrid(x[1:1000], x[1:100])` with subsets prepared in advance | 6 | 0.857 | 0.833 |
| `expandGridSample(x, y, sampleVec = c(1L, 2L, 99999L, 100000L))` | 10 | 1.305 | 0.287 |
| `expandGridIter(x, y)` and the first four rows | 4 | 1.418 | 0.467 |
| `expandGrid(x, 1:2, upper = 10L)` | 10 | 1.299 | 0.275 |
| 100 one-string pools prepared in advance | 50 | 0.0598 | 0.0579 |

The two full character grids both return 100,000 rows. The copy cost
depends on the 50,002 vs 1,100 input strings. A separate protected call
per pool slowed the 100-column case by 16.5%, so `ProductPrepare()` makes
one pass across the pools when any column is character.

The integer control `expandGrid(1:1000, 1:100)` took 0.241 vs 0.243 ms.
In isolation over 12 pairs of 150 calls it took 0.269 vs 0.272 ms.
The small slowdown persisted even though integer inputs skip the new pass.
With the same integer pools and `upper = 10L`, 400 calls per batch gave
0.0170 vs 0.0169 ms.

## Cartesian index sizing

Run the arithmetic checks from the repository root. They compile the
production sizing helpers and exercise both sides of the signed integer
limit and the index buffer capacity without allocating those buffers.

```sh
Rscript --vanilla .github/development/cartesian-index-bounds.R
```

On December 13, 2026, these checks passed on macOS arm64 with R 4.6.1
and cpp11 0.5.5. The ordinary build passed 274 expectations across
`testExpandGrid.R`, `testCartesianClass.R` and `testParallelIterators.R`.
The unequal-pool regression uses 16,384 columns and a longest pool of
131,073 values. Its last local position used to scale to exactly 2^31.
It now needs only 147,456 input values and at most three output rows.
Another case puts an empty pool after 1,024 binary pools to check that
the row count is zero even when the preceding product exceeds double range.

Additional local checks compared 120 shapes (one to four pools of lengths
one to three) with base R's `expand.grid()` using reversed inputs and
reversed output columns. All 1,554 rows matched. Direct checks covered
3,375 forward and reverse position pairs and wraparound at `INT_MAX`.
With one and two threads requested, 31 results matched `4dd9e064`,
including encoding marks. For 54 binary pools, the carry from rank 2^53
to 2^53 + 1 and the final rank matched independently constructed rows.

Median milliseconds per call from eight pairs of fresh R processes follow.
Version order alternated, with an `identical()` comparison to saved results,
warm-up and `gc()` before timing each batch with `Sys.time()`. For `p`,
pool 32 was `1:20000` and the other 63 pools each held `1L`. This limited
the old table to 1,280,000 entries. Character pools were prepared in advance.

| Call | Calls per batch | `4dd9e064` | Pool offsets |
| --- | ---: | ---: | ---: |
| `expandGrid(p, upper = 10L)` | 6 | 0.3694 | 0.0968 |
| `expandGridSample(p, sampleVec = c(20000L, 1L, 2L))` | 6 | 0.3920 | 0.0873 |
| Create `expandGridIter(p)` and call `back()` | 4 | 0.7610 | 0.1838 |
| `expandGrid(1:1000, 1:100)` | 20 | 0.2526 | 0.2270 |
| Same integer grid with `nThreads = 2L` | 15 | 0.1824 | 0.1686 |
| Character matrix, 50,000 by 2 input values | 5 | 1.2498 | 1.0612 |
| Integer and character data frame, 1,000 by 100 | 5 | 0.6658 | 0.6411 |
| 500 consecutive GMP ranks from 9007199254741009 in 17 pools of `1:10` | 4 | 0.4411 | 0.4305 |

An earlier version slowed two-column data frames by 5–8%. With the carry
loop available for inlining and the pool start loaded once per column,
all five data frame cases improved in a separate eight-pair comparison.
The mixed integer and character case took 0.6825 vs 0.6416 ms over batches
of 20 calls. The data frame path still stores one local position per output
cell, so its temporary storage scales with the requested result.

## Cartesian iterator rank thresholds

On December 13, 2026, the new `testCartesianClass.R` regression failed
on `322c4626` at rank 1 of a 52-pool binary grid. Explicit ranks should
use the iterator's count representation, which stays native through
2^53 - 1. The lower `SampleLimit` of 4.5e15 applies to random sampling.

The ordinary macOS arm64 build (R 4.6.1, cpp11 0.5.5) passed 314 expectations
across `testCartesianClass.R`, `testExpandGrid.R` and `testParallelIterators.R`.
The regression covers totals of 4.5e15, 2^52, 2^53 - 2 and 2^53 with small
input pools. It checks scalar positioning, repeated and reordered decimal
and `bigz` ranks, rejection past the last rank, and the next row after
multi-rank access.

Additional checks decoded ranks independently by taking GMP remainders and
integer quotients from the rightmost pool. All 72 vector results matched
across seven shapes, matrix and data frame output, and one and two threads
requested. The largest grid had 10^20 rows. Only selected ranks were read.

## Partition and composition rank thresholds

The focused `testPartitionsClass.R` regressions passed 29 expectations
on December 13, 2026. They check totals on both sides of the sampling
and precision limits, first and last rows, and iterator state after vector
lookups. For compositions of 57 into 27 positive parts the first
choose(55, 25) rows begin with 1. The next row begins with 2.

## Group and partition rank thresholds

On December 13, 2026, a clean ordinary build on macOS arm64 with R 4.6.1
and cpp11 0.5.5 passed 1,902 expectations with no warnings or failures.
One existing skip covers unsupported multiset compositions. Use the focused
workflow above with at most two threads and these files.

```r
files <- c("testComboGroupsClass.R", "testPartitionsClass.R", "testComboGroups.R",
           "testPartitionsSampleRank.R", "testCartesianClass.R",
           "testParallelIterators.R", "testPartitionsMultisetUnrank.R",
           "testPartitionsGmp.R", "testPartitionsParallel.R", "testErrors.R")
```

The regressions cover counts below 4.5e15, between 4.5e15 and 2^53, and
above 2^53. Explicit ranks use the iterator's representation. Random group
draws above 4.5e15 use the GMP sampler. Counts above `INT_MAX` are checked
with exact group arithmetic. For equal groups of size g, fixing the least
remaining element leaves at most choose(n - 1, g - 1) choices at each step.
When this fits in an `int`, native unranking can still handle a much larger
total stored as a double.

Independent integer calculations recovered the requested ranks of 322 group
rows, 58 partitions and 58 compositions across 24 cases. The group check
counted earlier subsets and completions by minimum element within each set
of equal sizes. The partition check used p(n, k) = p(n - 1, k - 1) +
p(n - k, k) for exactly k positive parts. The composition check used
binomial coefficients. All rows agreed with one and two threads requested.
For six group layouts, serial generation, two-thread generation and
`nextNIter()` agreed on the final 20,001 rows, including the worker boundary.

### Cost of exact group lookups

These are median times per call across 11 batches in separate R sessions,
alternating the build order. Each session warmed up before timing. Outputs
were identical to `12be04e7` before timing. The comparison excludes invalid
baseline accesses and uses one thread. Batches used 3,000 counts, 2,000
scalar lookups, eight generation calls or 8–30 calls returning 1,000 rows.

| Group sizes and operation | Before (ms) | After (ms) |
| --- | ---: | ---: |
| 26/29 count | 0.00124 | 0.00154 |
| 26/29 generate first 10,000 | 0.441 | 0.442 |
| 26/29 iterator rank 997 | 0.00163 | 0.00213 |
| 8/12 iterator ranks 1–1,000 | 0.361 | 0.363 |
| 26/29 iterator ranks 1–1,000 | 0.509 | 0.961 |
| 26/30 explicit sample ranks 1–1,000 | 0.537 | 0.961 |
| 26/31 iterator ranks 1–1,000 | 1.268 | 1.033 |
| 7/7/40 explicit sample ranks 1–1,000 | 0.995 | 2.155 |
| 14 pairs, 1,000 evenly spaced ranks | 1.131 | 1.111 |

The extra cost is concentrated in lookups that now use GMP for intermediate
group ranks. The 26/31 case already used GMP and now skips a factorial ratio
for the forced last group. The interquartile ranges overlapped for sequential
generation, the 8/12 layout and the pair layout.

### Recovering group lookup performance

The comparison below uses the corrected `a65ce642` as the baseline. The
two-group lookup specializes the existing binomial recurrence. With q items
remaining and g first-group slots, T = choose(q, g) completions remain.
Exactly T × g / q include the next item. The zero-based rank selects this
block or skips it, in which case the block size is subtracted from the rank.
Writing each item to its chosen group also produces the sorted complement.
Both T and g are nonincreasing, so checking T ≤ UINT64_MAX / g initially
protects every multiplication. The GMP entry point also checks that the
count fits `unsigned long` before extracting the count and rank. Platforms
with a 32-bit `unsigned long` consequently use GMP more often.

For two equal sizes within a mixed layout, both local choice counts are
bounded by choose(q, g). When this fits in an `int`, their product fits in
`int64_t`. For g ≥ 2, q ≥ 2g implies choose(q, 2) ≤ choose(q, g), so q ≤ 65,536.
The products in the `nthComb()` implementation at `6dbf3472` were then below
2^47 and the integer quotients were exact in a double. Singletons use direct
indexing. The GMP path also
requires the set rank to fit through 2^53 − 1 before converting via double.

On December 13, 2026, a clean macOS arm64 build passed 2,438 expectations
with the same skip and no warnings or failures. The 10 files above were
supplemented by `testCombPermSample.R`, `testCombPermRank.R`,
`testCombPermParallel.R`, `testComboClass.R` and `testComboGeneral.R`.
All 94,417 rows from 51 small layouts agreed with sequential generation.
All 8,178 nonempty distinct combinations for n = 1 through 12 agreed with
`utils::combn()`. Independent ranking recovered 1,703 group ranks with
one and two threads requested, including ranks beyond 2^64. The last
20,001 rows also agreed across the six serial and parallel checks above.

The timing protocol used 11 alternating batches as above, checking identical
outputs before timing. Times are medians per call in milliseconds for 1,000
rows. Spread ranks run from the first to the last row at even intervals.

| Group sizes and operation | Corrected | Optimized |
| --- | ---: | ---: |
| 8/12 iterator ranks 1–1,000 | 0.360 | 0.093 |
| 26/29 iterator ranks 1–1,000 | 0.938 | 0.212 |
| 26/30 explicit sample ranks 1–1,000 | 0.949 | 0.230 |
| 26/30 iterator, spread ranks | 1.405 | 0.307 |
| 26/31 iterator, spread ranks | 1.510 | 0.381 |
| 7/7/40 explicit sample ranks 1–1,000 | 2.131 | 0.875 |
| 7/7/40 iterator, spread ranks | 3.350 | 1.370 |
| 31/32 iterator ranks 1–1,000, GMP fallback | 1.070 | 1.074 |
| 14 pairs, spread ranks | 1.105 | 1.106 |

The 26/29 scalar lookup at rank 997 went from 2.13 to 1.32 microseconds.
Interquartile ranges overlapped for counting, generating the first 10,000
rows, the GMP fallback and the 14-pair control.

## Distinct combination unranking

On `6dbf3472`, one-based rank 520341450264091 for 56 choose 23
returned `c(1L, 2L, 36:56)` in `comboGeneral()`, `comboSample()` and
`comboIter()`. Exactly choose(54, 21) rows start with 1, 2, so the
requested row must be `c(1L, 3:24)`. Computing choose(55, 22) × 22 / 55
in double rounded the integer product up by two and the final block
length up by 1/16. The rank itself was exact.

The initial integer implementation in `06f0d680` tracked the total.
For q candidates and g places remaining, let T = choose(q, g).
The first T × g / q completions include the next candidate. For dense
choices compute this as T − T × (q − g) / q. Selecting the formula once
using the smaller initial side bounds the multiplier by min(m, n − m).
The product is divisible by q in either formula. Both the multiplier
and T are nonincreasing. For native counts the smaller side is at most
28 because choose(58, 29) exceeds 2^53. For GMP counts, check that the
count fits `unsigned long` before extraction and that the initial product
fits `uint64_t`. Wider cases stay in GMP. This keeps the existing count
types, sample limits and one-based R ranks.

The December 13, 2026 clean macOS arm64 build passed 2,747 expectations
across the 15 files in the group checks above plus `testCombPermResults.R`,
`testConstraintsClass.R` and `testNumericConstraints.R`. There were no
failures or warnings and one existing multiset-composition skip. The new
`testCombPermSample.R` cases cover selecting and skipping a candidate,
a worker starting exactly at the failing rank, and product and count
limits. The dense case chooses 3,695 out of 3,700.

All 8,178 nonempty distinct combinations through n = 12 matched
`utils::combn()`. Independent integer arithmetic recovered 1,503 ranks
across 27 shapes, with one and two threads requested. For the increasing
one-based row x the check used choose(n, m) minus the sum of
choose(n − x[i], m + 1 − i) over i = 1 through m. For six shapes,
generation and iterator chunks of 20,001 rows matched across worker
boundaries. The group enumeration and independent ranking checks above
also passed with the new shared lookup.

The table shows median milliseconds per iterator call over 11 alternating
batches in separate R sessions on one thread. Each build was warmed up.
Only calls with identical outputs were timed. Unless marked otherwise,
each call looked up 1,000 ranks spread from the first to the last.

| n choose m | 6dbf3472 | Bounded integer lookup |
| --- | ---: | ---: |
| 25 choose 10 | 0.142 | 0.127 |
| 50 choose 25, ranks 1–1,000 | 0.219 | 0.169 |
| 50 choose 25 | 0.243 | 0.246 |
| 56 choose 26 | 0.982 | 0.329 |
| 57 choose 26 | 0.994 | 0.332 |
| 62 choose 30 | 1.080 | 0.379 |
| 63 choose 31 | 1.086 | 1.053 |
| 100 choose 35 | 1.695 | 1.699 |
| 1,000 choose 1 | 1.629 | 0.020 |
| 1,000 choose 2 | 2.182 | 0.957 |
| 1,000 choose 998, 100 ranks | 0.377 | 0.222 |

The largest gain comes from using the rank directly for a single element.
Interquartile ranges overlapped for spread ranks at 50 choose 25 and
100 choose 35, and for generating 10,000 consecutive rows at 50 choose 25.
The GMP entry point will retain arbitrary precision more often on platforms
where `unsigned long` is 32 bits.

## Repeated combination unranking

For a nondecreasing row x of length m, adding k to x[k] at each zero-based
position gives a strictly increasing row from n + m − 1 items. Subtracting
the same offsets reverses this map. The first differing position has the
same offset in both rows, so the map preserves lexicographic rank.

`NthComb64` and `NthCombExact` specialize on `IsRep`. For repetition,
the current value stays available after selection and advances only when
skipped. This emits x directly. At rank zero the suffix repeats the current
value. The product bound above uses min(m, n − 1) for repetition. Counting
and lookup widen the effective size before addition. Even with 32-bit
`unsigned long`, two positive 32-bit `int` arguments give an effective
size at most 2^32 − 3.

The December 14, 2026 clean build on macOS arm64 with R 4.6.1 and cpp11
0.5.5 passed 2,764 expectations across the same 18 files as the distinct
checks, with no failures or warnings and the existing multiset-composition
skip. `testCombPermSample.R` exercises both sides of the rounding error,
a worker boundary, the 64-bit limits and counts with m = INT_MAX. Those
last tests use n = 1, 2 and 3 and never allocate rows.

All 24,301 rows with n and m independently ranging from 1 to 8 matched
Python's `itertools.combinations_with_replacement`. All 8,178 distinct
combinations through n = 12 matched `utils::combn()`. Applying the binomial
rank formula above to the transformed rows recovered 1,335 repeated ranks,
alongside 1,335 distinct ranks, with one and two threads requested. Serial
generation, two-thread generation and iterator chunks of 20,001 rows agreed
on 12 shapes. The independent checks avoid the separate
[ranking error](DEFERRED_ISSUES.md#fractional-ranks-for-distinct-and-repeated-combinations).

Median milliseconds per one-thread iterator call across 11 alternating
batches in separate R sessions are shown below. Both builds returned
identical outputs before timing. Each call looked up 1,000 spread ranks
unless marked otherwise. For native repeated cases the comparison excluded
rows ending in n to avoid the old unused final division by zero.

| Available values | Selections with repetition | 06f0d680 | Updated |
| ---: | ---: | ---: | ---: |
| 16 | 10 | 0.140 | 0.122 |
| 26 | 25 | 0.296 | 0.236 |
| 31 | 26 | 0.981 | 0.323 |
| 32 | 26 | 0.994 | 0.323 |
| 33 | 30 | 1.075 | 0.360 |
| 33 | 31 | 1.086 | 1.049 |
| 66 | 35 | 1.723 | 1.652 |
| 999 | 2 | 2.243 | 0.962 |
| 6 | 3,695 (100 ranks) | 2.665 | 1.215 |

The 33/31 case needed the GMP fallback in those builds. Its interquartile
ranges overlapped, as did those for generating 10,000 consecutive rows at
26/25 and the three distinct-combination controls at 50/25, 56/26 and 63/31.

## Complementary recurrence for distinct and repeated lookups

`NthComb64` now carries the first block size as in `6dbf3472`. With
`n1` positions after the current candidate and `r1` more picks after
taking it, `temp = choose(n1, r1)` and `s = n1 − r1`. Skipping the
candidate gives a new first block of size `temp * s / n1`. Taking it
gives the complement `temp − temp * s / n1` by Pascal's identity.
Both updates use the same exact quotient. The loop stops at rank zero
or one remaining pick, so it never divides by zero.

Initially the total T and first block I satisfy I = T × m / (m + s).
Consequently I × s ≤ T × min(m, s). Neither factor of I × s increases
during traversal. Native callers compute I directly. For the comparison
below the GMP entry still checked the total and derived I in GMP before
narrowing it.
For 14,996 picks from 15,000, the old product choose(14999, 4) × 14995
exceeds 2^64 even though T is below the sampling limit. The regression
checks both sides of the second inclusion boundary for this case and
for 14,996 picks from five values with repetition.

The same 18 test files passed 2,781 expectations with no warnings or
failures and one existing multiset-composition skip. Exhaustive checks
against `utils::combn()` and its offset transform matched 8,178 distinct
and 24,301 repeated rows. Independent Python binomial ranks matched
1,948 lookups across 48 shapes. Serial generation, two-thread generation
and two-thread iterator chunks agreed across 12 ranges of 20,001 rows.

### Comparison with the preceding NthComb64

Both builds used the same working tree, including the pending multiset
work. The baseline used the previous `dense` and `includeCount` loop.
Each cell shows median milliseconds before → after for a single-thread
`comboIter` vector lookup on macOS arm64 with R 4.6.1. Each of 12 batches
used separate warmed R sessions, rotating build order. All outputs were
checked for equality. Ranks span the first through last row, except for
the early case. Repeated inputs use n = N − m + 1 for the same effective
size N as the distinct input.

| N | m | Ranks per call | Distinct | Repeated |
| ---: | ---: | ---: | ---: | ---: |
| 25 | 10 | 1,000 | 0.123 → 0.115 | 0.121 → 0.119 |
| 50 | 25 | First 1,000 | 0.169 → 0.171 | 0.154 → 0.156 |
| 50 | 25 | 1,000 | 0.233 → 0.215 | 0.236 → 0.197 |
| 56 | 23 | 1,000 | 0.249 → 0.232 | 0.257 → 0.207 |
| 56 | 26 | 1,000 | 0.306 → 0.312 | 0.309 → 0.284 |
| 62 | 30 | 1,000 | 0.347 → 0.342 | 0.379 → 0.346 |
| 63 | 31 | 1,000 | 1.026 → 1.026 | 1.021 → 1.026 |
| 1,000 | 2 | 1,000 | 0.955 → 0.874 | 0.960 → 0.881 |
| 1,000 | 998 | 100 | 0.221 → 0.220 | 0.254 → 0.246 |
| 3,700 | 3,695 | 40 | 0.472 → 0.466 | 0.466 → 0.468 |
| 15,000 | 14,996 | 10 | 0.408 → 0.414 | 0.364 → 0.371 |

The interquartile ranges overlapped for every increase in median time.
With seeded irregular ranks, median time at N = 50 and m = 25 fell by
9.3% for distinct and 16.8% for repeated lookups. In a separate C++11
comparison with the two starting counts precomputed (Apple Clang 17,
`-O3`), the first 1,000 ranks at that shape took 0.063 → 0.068 ms for
distinct and 0.062 → 0.068 ms for repeated lookups. The very dense
shapes and the GMP fallback at N = 63 and m = 31 saw little change.

### Computing the first block directly in NthCombExact

For m > 0, let N = n for distinct combinations and N = n + m − 1
with repetition. The GMP entry now computes I = choose(N − 1, m − 1)
directly. It checks that both I and the zero-based index fit
`unsigned long` before extracting them. A valid index can exceed I.
For example, the last index for 35 choose 17 exceeds 2^32 while
choose(34, 16) fits. The group iterator test exercises this subproblem.

With s = N − m, the largest product in `NthComb64` is bounded by I × s.
Check I ≤ UINT64_MAX / s unless s is zero. At N = 63 and m = 31 the old
bound T × 31 exceeds 2^64, while I × 32 fits. At N = 64 and m = 32 even
I × 32 exceeds 2^64. In GMP, taking a candidate uses the exact quotient
`temp * r1 / n1` directly. Both loops fill the suffix at index zero and
use a remaining index as the offset for the last pick.

The baseline already included the complementary `NthComb64` above.
The two isolated package builds produced identical results for all 22
workloads. The table uses the same one-thread iterator procedure and
effective N as above, with 12 alternating batches on macOS arm64,
R 4.6.1 and Apple Clang 17. Times are median milliseconds per call.

| N | m | Ranks per call | Distinct before → after | Repeated before → after |
| ---: | ---: | ---: | ---: | ---: |
| 50 | 25 | 1,000 | 0.224 → 0.225 | 0.194 → 0.194 |
| 56 | 26 | 1,000 | 0.315 → 0.286 | 0.286 → 0.261 |
| 62 | 30 | 1,000 | 0.341 → 0.312 | 0.304 → 0.291 |
| 63 | 31 | 1,000 | 1.030 → 0.329 | 1.029 → 0.293 |
| 63 | 31 | First 1,000 | 0.506 → 0.222 | 0.508 → 0.222 |
| 64 | 32 | 1,000 | 1.052 → 1.024 | 1.051 → 1.014 |
| 64 | 32 | First 1,000 | 0.513 → 0.498 | 0.514 → 0.495 |
| 68 | 33 | 1,000 | 1.119 → 1.104 | 1.132 → 1.104 |
| 100 | 35 | 1,000 | 1.624 → 1.612 | 1.626 → 1.606 |
| 1,000 | 10 | 1,000 | 9.154 → 9.165 | 9.022 → 9.434 |
| 1,000 | 992 | 100 | 0.748 → 0.650 | 0.751 → 0.653 |

At N = 1,000 and m = 10, a separate 12-batch comparison with 12 calls
per timing gave 9.156 → 9.246 ms distinct and 9.187 → 9.304 ms repeated.
The interquartile ranges overlapped in both runs. Keeping s as an `int`
and widening before adding r1 reduced the slowdown seen with an
`unsigned long` skip counter in the longer batches.

A separate C++11 comparison (`-O3`, 12 alternating batches) timed 1,000
direct calls to the GMP entry points. At N = 64 and m = 32, spread ranks
took 0.969 → 0.937 ms distinct and 0.987 → 0.944 ms repeated. Alternating
zero-based indices 0 and I made the suffix shortcut applicable on every
lookup and took 0.296 → 0.098 ms distinct and 0.303 → 0.099 ms repeated.

The same 18 test files passed 2,796 expectations with no failures or
warnings and one existing multiset-composition skip. The independent row
and rank checks above passed again, along with 14 ranges of 20,001 rows.
A temporary C++ harness compared both the normal and forced GMP paths
with 65,532 exhaustive rows through N = 14, including empty selections.
It also checked the handoff at 800 spread ranks and simulated 32-bit
extraction on either side of 2^32. The host had 64-bit `unsigned long`.

## Distinct and repeated combination ranking

The baseline is `8589a5e9` with the existing relocation of `RankCombMult`.
The regression cases in `testCombPermRank.R` use `expect_identical()`.
Relative tolerances can hide both the extra 1/16 at 56 choose 23 and
the collision at 98 choose 85. For the latter, the last row starting
with 1 and the first starting with 2 both ranked 4660989191504121.
The first rank should be choose(97, 84) = 4660989191504120.

Let N = n for distinct rows and N = n + m − 1 with repetition.
`RankComb64` adds the blocks that `NthComb64` subtracts. Initially
s = N − m. Each skip decreases s by one and each selection leaves it
unchanged. For either variant, the final number of unused positions
above the last zero-based value is `finalS = n - 1 - iter[m - 1]`.
Once s reaches finalS the remaining suffix adds nothing. With one pick
left, s − finalS counts the remaining unit blocks directly.

Both the largest native product and the accumulated zero-based rank
are bounded by the initial block times s. Each of at most s skipped
blocks contributes at most the initial block. The native count bound
above therefore suffices. `RankCombExact` also checks that this product
fits `unsigned long` before using native arithmetic and converting the
rank back to GMP. The one-based increment still happens in GMP.

Both rankers read `iter[m - 1]` and rely on `SetUpRank()` to enforce
m ≥ 1. Separate R checks confirmed that empty vectors and zero-column
matrices are rejected before dispatch. Calling `comboRank()` without
arguments returns `integer(0)`. Zero-row matrices with positive width
return an empty vector of the appropriate rank type.

Eight of the 20 new expectations failed on the baseline. The updated
build passed 1,886 expectations across 12 files without warnings or
skips. Independent enumeration matched all 8,178 distinct rows through
n = 12 and 24,301 repeated rows through n, m = 8. An additional 2,400
shuffled rows matched exact binomial sums with one and two threads.

A C++11 harness checked all 65,504 nonempty rows across both variants
for 1 ≤ m ≤ N ≤ 14 through the native, GMP entry and forced GMP paths.
It also checked 12 product boundaries and four repeated cases with
n = INT_MAX and m = 3, including simulated 32-bit limits. In those
repeated cases, the initial `n1` is INT_MAX + 1. In `RankComb64`,
`s` is already `std::uint64_t`, so `s + (m - 1)` widens the second
operand before addition. In `RankCombExact`, both `s` and `r1` are
`int`, so the cast to `unsigned long` must precede the addition.

Python integer binomial sums verified the ranks of 27,440 input rows.
The updated R results matched all of them on one and two threads. For
each of the distinct and repeated variants, the baseline missed 410 of
1,000 at (N, m) = (56, 23), 432 of 500 at (98, 85) and 18 of 20 at
(3616, 3611). All six workloads were excluded from timings.

The table gives median milliseconds before → after across 12 alternating
batches on macOS arm64 with R 4.6.1 and Apple Clang 17. Timings predate
the final changes to integer types, loop variable scope and the removal
of the redundant m = 0 checks. Each R timing uses one single-threaded
`comboRank()` call on a prepared matrix in a warmed session. Direct
C++11 timings (`-O3`) rank the same zero-based rows without R input
preparation or output conversion. Rows span the first through last
rank unless marked otherwise. For repeated rows use n = N − m + 1.

| N | m | Rows | R distinct | R repeated | C++ distinct | C++ repeated |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 25 | 10 | 1,000 | 0.692 → 0.690 | 0.130 → 0.120 | 0.070 → 0.057 | 0.055 → 0.044 |
| 50 | 25 | 1,000 | 1.700 → 1.663 | 0.308 → 0.293 | 0.094 → 0.091 | 0.095 → 0.090 |
| 50 | 25 | First 1,000 | 1.356 → 1.338 | 0.369 → 0.346 | 0.083 → 0.063 | 0.082 → 0.062 |
| 1,000 | 1 | 1,000 | 1.553 → 0.062 | 1.514 → 0.016 | 1.474 → 0.001 | 1.487 → 0.001 |
| 1,000 | 2 | 1,000 | 2.106 → 0.886 | 2.025 → 0.812 | 2.002 → 0.798 | 2.000 → 0.798 |
| 1,000 | 998 | 50 | 2.526 → 2.458 | 0.617 → 0.611 | 0.158 → 0.087 | 0.158 → 0.087 |
| 57 | 26 | 1,000 | 2.282 → 1.871 | 0.802 → 0.417 | 0.506 → 0.109 | 0.512 → 0.105 |
| 63 | 31 | 1,000 | 2.566 → 2.183 | 0.891 → 0.466 | 0.546 → 0.126 | 0.556 → 0.124 |
| 64 | 32 | 1,000 | 2.655 → 2.580 | 1.083 → 1.092 | 0.563 → 0.549 | 0.572 → 0.571 |
| 68 | 33 | 1,000 | 2.826 → 2.771 | 0.964 → 0.954 | 0.602 → 0.603 | 0.611 → 0.597 |
| 100 | 35 | 1,000 | 3.372 → 3.320 | 1.552 → 1.519 | 0.912 → 0.928 | 0.935 → 0.912 |
| 1,000 | 10 | 1,000 | 8.448 → 7.567 | 7.835 → 7.055 | 7.396 → 6.711 | 7.531 → 6.878 |
| 1,000 | 992 | 50 | 2.646 → 2.544 | 0.699 → 0.659 | 0.312 → 0.221 | 0.272 → 0.257 |
| 100 | 35 | First 1,000 | 2.373 → 2.164 | 0.918 → 0.677 | 0.569 → 0.338 | 0.571 → 0.330 |
| 500 | 200 | 100 | 2.020 → 2.014 | 1.270 → 1.119 | 0.668 → 0.663 | 0.683 → 0.672 |

The GMP entry could switch to native arithmetic at (63, 31) on this
host. At (64, 32) it stayed in GMP. Interquartile ranges overlapped
for all increases in median time, including the 0.9% increase for the
repeated R call at (64, 32).

## Multiset combination ranking and unranking

On `474ca8f7`, let `f <- c(1L, rep(2L, 36L))` and choose 72 items.
Each row omits one copy of a value, in order from 37 down to 1. The
first 36 rows contain 1. The old fast counter returned 33 for this
block because rounding near the middle of (1 + x + x²)^36 propagated
through the sliding sums to degree 71. Looking up row 34 returned row
37, and ranking row 37 returned 34. A round trip missed both errors.

A bounded arithmetic trace also showed the opposite error. With 56
singletons followed by a pair and m = 57, the old first block came to
57 instead of 56. At the last rank this would accept 1, then skip blocks
of 55 and 1, leaving too few copies for the requested suffix. The old
counter assumed enough copies and could then read past its frequency
vector. Only the replacement was run on that last rank.

For frequencies f and S = sum(f), multiply the factors 1 + x + … + x^f
through degree d = min(m, S − m). `MultisetBlocks` stores these d + 1
coefficients in one vector. If A = B (1 + x + … + x^f), then

    A[j] = B[j] + B[j−1] + … + B[j−f].

Adding a factor proceeds from high to low so the preceding coefficients
are still available. Removing it proceeds from low to high, subtracting
the previous f recovered coefficients of B. Missing terms are zero.
After removing a value, the block using t copies of it has size B[m−t].
Larger t comes first. Lookup subtracts blocks until one contains the
zero-based rank. Ranking sums the blocks before the observed multiplicity.

**Why the native arithmetic fits.** The product is symmetric and unimodal.
Multiplying a symmetric unimodal polynomial B by one factor preserves
symmetry. Up to the new midpoint, A[j] − A[j−1] = B[j] − B[j−f−1] is
nonnegative because j is at least as close to the midpoint of B as
j−f−1. Starting with 1 proves the claim by induction. Every partial
product is bounded coefficient by coefficient by the full product since
the other factors have constant term 1. Thus every stored coefficient is
at most the full count at d, equal to the count at m. Each window drops
the outgoing term before adding the next. Its sum stays nonnegative and
bounded by the corresponding coefficient.

Fixing t copies reduces the number selected by t and the number omitted
by f − t. The smaller of the two can only decrease. Complement symmetry
therefore supplies every needed block from the retained degrees. For n
values, each row takes O(n(d + 1) + m) arithmetic and output operations
and O(d + 1) scratch coefficients. The existing dispatch selects
`uint64_t` or GMP. The initial public count is unchanged.

The December 14, 2026 clean macOS arm64 build with R 4.6.1 and cpp11
0.5.5 passed 2,779 expectations across the 18 files used for repeated
combinations, with no failures or warnings and the same multiset
composition skip. The new tests cover the 37 rows above, the opposite
rounding direction, and boundaries between using two, one and zero
copies of 1 when every other frequency is one. Each such block is a
binomial coefficient, including cases above 2^64.

Independent Python checks enumerated all multiplicity vectors for one
to five values, frequencies 1 through 3 excluding the all-ones case,
and every nonempty width. All 66,009 sorted rows matched generation,
sampling and ranking. A separate recursive sum over feasible multiplicities
checked 999 selected ranks across 21 additional cases, including iterator
lookups with one and two threads requested. Serial generation, two-thread
generation and iterator chunks agreed on 12 ranges of 20,001 rows.

Median milliseconds per one-thread call over 11 alternating batches in
separate R sessions are below. Each build was warmed up and checked for
identical outputs before timing. Iterator lookups used evenly spread ranks
from first to last. `comboRank()` used the corresponding matrices.

| Frequencies | m | Rows | Lookup 474ca8f7 | Lookup updated | Rank 474ca8f7 | Rank updated |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1, 2, 1, 2, 1 | 3 | 12 | 0.0049 | 0.0023 | 0.0093 | 0.0066 |
| 1–4 twice | 8 | 500 | 0.437 | 0.075 | 0.587 | 0.221 |
| 1–4 four times | 36 | 500 | 2.644 | 0.095 | 3.167 | 0.592 |
| 200 pairs | 1 | 200 | 0.210 | 0.005 | 0.222 | 0.018 |
| 200 pairs | 2 | 200 | 4.038 | 0.177 | 4.070 | 0.193 |
| 35 pairs | 35 | 100 | 1.537 | 0.087 | 1.696 | 0.242 |
| 36 pairs | 36 | 30 | 7.164 | 0.476 | 7.128 | 0.533 |
| 50 pairs | 50 | 15 | 8.907 | 0.465 | 8.909 | 0.516 |
| 50 pairs | 70 | 15 | 11.922 | 0.304 | 11.879 | 0.356 |
| 1–4 repeated 25 times | 20 | 10 | 6.916 | 0.318 | 6.991 | 0.335 |

The last four cases use GMP. The interquartile ranges were disjoint
for every lookup and ranking comparison. Generating the first 10,000
rows with m = 14 and frequencies 1–4 repeated four times took 0.125
and 0.108 ms respectively. This control bypasses the changed lookup.

## Partial multiset permutation counts, ranks and lookups

On `08c31108`, `permuteCount(2L, 24L, freqs = c(24L, 1L))` returned 24.
There are 25 rows, allowing a single 2 in any position or none at all.
The factorial calculation gave 24.999999999999996. With 25 ones and
width 25, the same error in the first block gave the last two rows rank
25, and looking up 25 returned row 26. Looking up 26 could advance past
the frequency vector, so only the updated build ran that lookup.
Rounding would still fail at width 55 with 28 copies of each value.
The baseline returned choose(56, 28) + 1, already a whole number.

**Exact counts.** For each length j, `counts[j]` counts permutations
of the values processed so far. Inserting k copies of the next value
contributes `counts[j] * choose(j + k, k)` to length j + k. Starting
with `block = counts[j]`, multiplying by j + k and dividing by k gives
each successive term exactly. Descending j preserves the source counts.
Any length that already omits more than sum(freqs) − m copies cannot
reach m. Starting with the most frequent value shortens the insertion
loops and leaves the public enumeration order unchanged.

With two values, sum choose(m, k) directly over feasible numbers k of
the rarer value. The first feasible k is at most floor(m / 2), so even
an earlier binomial above the limit implies the total exceeds it.
This avoids allocating a vector and computing shorter rows.

For the general recurrence, each distinct length-j prefix can be
extended to a distinct length-m row using remaining copies. Every
partial sum is nonnegative and bounded by the final count. Before
each addition the helper checks the remaining room up to 2^53 − 1.
An excess returns 2^53 to request GMP. Since the previous block fits
and the multiplier is at most m, the largest safe width for this bound
is floor((2^64 − 1) / (2^53 − 1)) = 2,048. Wider inputs use the existing
GMP routine even when the result is small. Full permutations retain
their original multinomial path.

**Checks.** The 11 focused files passed 2,096 expectations with no
warnings or skips. Independent integer counts matched all 5,882 cases
(346 baseline mismatches), plus 90 cases around the old and new width
cutoffs. Filtering Cartesian products by multiplicity verified 146,905
rows across 654 small cases. A separate Python recursion choosing one
value at a time checked 4,229 ranks and lookups with one and two threads.
Three 20,001-row ranges agreed with independent binary rows when the
second worker started just before, at or just after rank 55,455.

**Timings.** The table gives median time per call before → after over
12 alternating batches in separate warmed R sessions on macOS arm64
with R 4.6.1 and Apple Clang 17. Each build had to match the independent
count, rows and ranks before timing. Counts are in microseconds. Ranking
the prepared matrix and looking up explicit `sampleVec` positions are
in milliseconds per batch of rows, using one thread. Positions span
the first through last row unless marked otherwise.

| Frequencies | m | Rows | permuteCount (µs) | permuteRank (ms) | permuteSample (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 5 pairs | 6 | 1,000 | 2.840 → 2.757 | 3.947 → 2.526 | 3.828 → 2.360 |
| 5 triples | 8 | 600 | 2.455 → 2.359 | 3.613 → 2.433 | 3.610 → 2.300 |
| 8 pairs | 10 | 300 | 2.949 → 2.715 | 3.655 → 2.377 | 3.627 → 2.284 |
| 4 sets of 5 | 15 | 300 | 2.578 → 2.425 | 2.807 → 1.605 | 3.098 → 1.732 |
| 2, 1, 3, 4, 2, 3 | 14 | 300 | 2.548 → 2.342 | 3.795 → 2.022 | 3.790 → 1.953 |
| 18, 2 | 18 | 100 | 2.805 → 2.607 | 0.322 → 0.122 | 0.299 → 0.103 |
| 2, 18 | 18 | 100 | 2.484 → 2.350 | 0.423 → 0.158 | 0.410 → 0.142 |
| 9, 4, 2, 1 | 8 | 700 | 2.482 → 2.371 | 2.473 → 1.469 | 2.315 → 1.320 |
| 8 pairs | 15 | 200 | 2.979 → 2.736 | 3.403 → 1.939 | 3.362 → 1.848 |
| 180, 2 | 180 | First 12 | 43.426 → 2.505 | 5.683 → 0.138 | 5.712 → 0.119 |
| 100 pairs | 6 | 24 | 3.891 → 3.757 | 6.910 → 5.007 | 6.855 → 5.042 |
| 20, 20 | 18 | 150 | 2.903 → 2.698 | 0.817 → 0.296 | 0.815 → 0.287 |
| 15 triples | 10 | 120 | 3.097 → 2.903 | 3.715 → 2.890 | 3.673 → 2.898 |
| 5 sets of 7 | 12 | 200 | 2.897 → 2.861 | 1.982 → 1.521 | 1.951 → 1.507 |
| 12 pairs | 3 | 450 | 2.526 → 2.428 | 2.357 → 1.804 | 2.303 → 1.715 |
| 50, 50 | 50 | First 40 | 2.969 → 2.809 | 0.481 → 0.225 | 0.470 → 0.209 |
| 52, 52 | 52 | First 20 | 2.647 → 2.517 | 0.263 → 0.121 | 4.343 → 4.339 |
| 6 pairs | 12 | 400 | 2.979 → 2.950 | 5.516 → 5.404 | 5.331 → 5.259 |
| 29, 28 | 56 | 12 | 9.049 → 8.835 | 2.975 → 2.937 | 3.017 → 2.866 |

The median reductions across the 19 workloads were 5.4% for counting,
40.6% for ranking and 38.3% for lookup. Width 180 benefits from avoiding
factorial-based GMP calls. The first 12 rows were timed because the
baseline misranked two of ten positions spread over that range. At width
52, lookup already uses GMP above the sampling limit while ranking stays
native. Lookup interquartile ranges overlapped for that case and for
both controls (full permutations and GMP) in the final two rows.

A C++ harness timed the same 16 remaining partial native workloads
directly over 12 alternating batches. Median reductions were 69.9%,
43.8% and 42.9% respectively. For five pairs at width six, the counter
alone took 162 → 45 ns. R setup accounts for most of a single count
call, while ranking and lookup count many candidate suffixes per row.

## Multiset frequency and GMP table sizes

`SetRepsAndM` checks the total S in `int64_t` before expanding any
nontrivial multiset. Widths and indices use `int`, so S must be at most
INT_MAX. The check applies to the supplied frequencies before any
constrained filtering. In the partial permutation branch m < S, so
m + 1 fits. The factorial table needs indices 0 through min(m, maxFreq).
The previous extra slot would overflow an int when m and maxFreq were
both INT_MAX − 1 and one more occurrence was available.

The isolated R build passed 5,007 expectations across 23 files with
no warnings and one existing multiset composition skip. The public
checks in `testErrors.R` and a separate set of 24 oversized calls
verified rejection before expansion. A C++11 harness checked the
size expressions around INT_MAX without allocating the tables. It also
called the GMP counter directly on 45 compressed multisets with total
INT_MAX and widths from 1 to 2,049. A single rare value gives m + 1
rows and two distinct singletons give 1 + 2m + m(m − 1).

To measure setup cost, hold m = 2 and use `freqs = c(a, 1L)`. Every
a ≥ 2 gives two combinations and three permutations. Median times per
R call over 11 warmed batches on macOS arm64 with R 4.6.1 follow.

| a | comboCount (µs) | permuteCount (µs) |
| ---: | ---: | ---: |
| 2 | 1.64 | 1.90 |
| 1,000 | 2.02 | 2.27 |
| 100,000 | 48.04 | 48.20 |
| 1,000,000 | 677.42 | 701.43 |

With the same inputs, direct C++ calls using compressed frequencies
took about 61 ns for combinations and 3 ns for permutations throughout.
The R timings include expansion. Both measurements use the sizing fix.

## Constrained multiset setup

For each retained value at position i, the expanded indices must contain
exactly `Reps[i]` copies of i. Check the original length before indexing
`Reps`, subtract each discarded multiplicity from the total, then expand
once after sorting the pairs. On `22bd25d9`, sorting `v = c(2L, 1L)` with
`freqs = c(2L, 1L)` left indices 0, 0, 1. The correct indices are 0, 1, 1.
An explicit `lower = 1L` exposes the difference in the first candidate.

The isolated build passed 5,033 expectations in 23 files with no warnings
and one existing multiset composition skip. Regression tests cover integer
and double ranges, default widths after removing missing values, negative
product iterator restarts, mismatched lengths and all-missing inputs.

An independent R check filtered Cartesian products by multiplicity and,
for combinations, nondecreasing order. It covered every ordering of two
or three values, frequencies 1 through 3 except all ones, and feasible
widths through four. All 5,472 full ranges and 5,360 later ranges matched
with integer and double inputs, with and without an extra missing value.
All 1,368 unconstrained cases preserved input order.

For width five and sorted multiplicities `c(1L, rep(2L, 7L))`, move value
8 and its two copies to the front of the input. Filtering permutation
candidates 1–20,001 and 83–20,083 by sum ≥ 23 gave the same 9,788 and
9,842 rows as the independent grid with one and two threads. For width
20 and 65 values with the same multiplicity pattern, both counts exceed
2^53. The first and final candidates matched the expected extremes of
the sorted multiset for both combinations and permutations.

## Long matrix offsets

The serial combination writers and reverse character batches use
`MatrixOffset` in `inst/include/PopulateUtils.h`. Its C++11 compile-time
checks use 155,117,520 rows, the value of choose(30, 15). The last element
of zero-based column 13 has offset 2,171,645,279. Only the addition exceeds
INT_MAX there. The next column starts at 2,171,645,280, where the product
alone exceeds INT_MAX. On platforms with 64-bit `std::size_t`, a third
assertion checks an offset of 5,000,000,000 to catch accidental narrowing
to unsigned 32-bit arithmetic. None of the checks allocate a matrix.

The isolated build passed 5,048 expectations in 23 files with no warnings
and one existing multiset composition skip. A separate C++11 check compared
243 offsets with 64-bit arithmetic. Independent R checks used `combn()`
to verify 27,132 distinct, 27,132 repeated and 30,192 multiset rows of
width six. They covered one and two threads, ranges starting at row 63,
and reverse character, complex, double and raw batches.

### Character sample offsets

Both character `SampleResults` overloads use `MatrixOffset(row, j, sampSize)`
for native and GMP ranks. The sample size is the number of rows even
when a group result is reshaped into a three-dimensional array. The
rank representation does not determine the width of a matrix offset.

An isolated build passed 1,596 expectations in nine files with no
warnings or skips. The new cases in `testCombPermSample.R` and
`testComboGroups.R` check the last, first and last rows in that order
for sources of length 10 and 60. A separate check with repeated and
missing strings compared 40 named samples and iterator lookups with
the corresponding source positions and with `60a608fe`. All matched.

The small R cases verify layout. To check the arithmetic without a
large allocation, a temporary C++11 check extracted each of the four
offset expressions from the character writes and evaluated it with
`int` arguments. All 404 compile-time comparisons passed against
integer references, including addition and multiplication across the
signed and unsigned 32-bit limits and the last element of a 50,000 by
50,000 matrix.

## FUN.VALUE allocation lengths

```sh
Rscript --vanilla .github/development/apply-result-bounds.R
```

The script calls `ApplyResultSize` from `inst/include/FunAssign.h` without
allocating results. Both dimensions fit in `int`. For positive template
lengths, the row count must be at most `R_XLEN_T_MAX / commonLen` before
multiplying in `R_xlen_t`. A zero-length template needs zero elements.
The checks include products above INT_MAX and UINT32_MAX. With long-vector
support, (2^26 − 1)(2^26 + 1) and 2^26 × 2^26 must succeed, while
2^26 × (2^26 + 1) must fail.

`testComboClass.R` requests 2^30 rows with a template of length 2^22 + 4.
Generation must reject this size before evaluating the callback. Iterator
batches must reject it before moving either the current row or its index.
Small cases check array dimensions for generation, duplicate sample positions,
forward and reverse batches, random access and empty atomic templates.

The isolated build passed 5,073 expectations across 23 files with no warnings
and one existing multiset composition skip. An independent R check compared
176 small results against `combn()` and filtered `expand.grid()` rows, covering
six atomic output types and requests exceeding the remaining rows.

## List templates and named samples

For each input row `x`, a callback returning `list(x)` contributes a whole
`list(x)` when `FUN.VALUE = NULL` and just `x` when `FUN.VALUE = list(NULL)`.
Both paths duplicate the input row because a result may retain it while
the next iteration reuses the buffer. For `FUN.VALUE = list()`, every
callback still runs and must return an empty list. The batch has zero
columns and no elements to assign.

The regression tests compare batches with `vapply()` on rows from `combn()`,
moving the last dimension to the front for matrices and arrays. Direct
iterator methods return the callback value itself. For a one-element
list template, compare that value to `batch[i]` to preserve the list wrapper.
Sample dimensions must be set before `SetSampleNames` so rank labels apply
to rows even when there are no columns.

`ApplyValueLength` checks the type and length of each non-NULL template.
It explicitly rejects expressions because `Rf_isVector` accepts them.
Iterators validate at construction because single positions bypass batch
allocation. All six entry points rejected environments, symbols and both
empty and nonempty expressions before calling `FUN` for integer and
character inputs. The closure regression calls each saved function after
generation finishes to verify that it still sees its own row.
Single-row batches keep their matrix dimensions in both directions.
When the second callback changes its return length or type, the error
must identify `FUN(X[[2]])`.

Independent checks used a filtered Cartesian product of three indices over
four values for distinct, repeated and multiset combinations and permutations.
They covered five input types, both traversal directions, repeated sample
positions, GMP ranks and a callback returning a closure over its input.
All 1,935 comparisons passed. Another 140 named sample comparisons covered
all seven result types, including zero-width matrices and arrays. The
isolated build passed 5,119 expectations across 23 test files with no
warnings and one existing multiset composition skip.

### Callback dispatch

`commonType` records the type of `FUN.VALUE`. Both `NILSXP` and `VECSXP`
produce lists, but only `NILSXP` keeps each callback result intact. The
repeated-permutation regression mixes `NULL`, an integer vector and a nested
list in one batch. It checks generation, sampling with a repeated position
and iteration in both directions.

With `FUN.VALUE = NULL`, the caller allocates a list. Otherwise it allocates
the template's type. This makes `commonType` sufficient to identify both
kinds of list output without passing `TYPEOF(res)` into `FunAssign`.

After simplifying dispatch and removing `retType`, 3,768 results matched
an isolated build of `d0e22971` exactly, including attributes and error
messages. The comparison covered distinct, repeated and multiset
combinations and permutations, integer and character inputs, all seven
template types, numeric promotions and empty results. The same 23 files
passed 5,123 expectations with no warnings and the same skip.

### Retaining inputs to callbacks with atomic results

A callback can save its argument even when it returns a scalar. The
regression in `testComboGeneral.R` compares each row with the previous
one and saves closures that read their arguments after sampling or
iteration has finished. All three expectations failed with a reused
input and passed with a separate copy for each call.

The generator overwrites the elements of an atomic vector. A shallow
copy gives each callback its own elements while allowing the copies to
share attributes such as factor levels. Tests with ordered factors also
checked that changing a level inside the callback left the input intact.

On macOS arm64 with R 4.6.1, six pairs of fresh R sessions alternated
the build order. Each session timed seven batches per case after warmup.
The median of the paired changes in median time was +15% for `sum` and
+1% for `mean` on all 19,600 combinations of 50 integers taken three at
a time. For `sum` on the first 10,000 combinations of 100 integers taken
50 at a time, the change was +37%. With a 250-level factor and `is.factor`
on 4,000 triples, median time rose from 0.64 to 0.83 ms with a shallow
copy. A full copy took 3.46 ms in a separate comparison.

The isolated build passed 5,128 expectations across 23 files with no
warnings and one existing skip. Of 494 independent checks of saved
arguments, 433 failed on `73c5ee42`. All 494 passed with the fix,
including delayed evaluation and GMP sample indices. Another 3,768
comparisons matched `73c5ee42` exactly, including attributes and errors.

### Factor inputs to callbacks

Compare the input to `FUN` with a subset of the original factor selected
by position. Nonalphabetical levels distinguish labels from integer codes.
Unused levels, missing values and ordered factors check that building a row
does not silently rebuild the factor. Sampling must call `FUN` once per
requested position, including duplicates. A one-row forward batch followed
by `currIter()` must give the callback the same input both times.

Of the 20 new expectations, 17 failed on `c2e309a3` and all passed after
the fix. The isolated build passed 5,148 expectations across 23 files with
one existing skip and no warnings. All 880 independent factor comparisons
passed across combinations and permutations, including repeated and
multiset inputs, saved closures, named samples and GMP positions.
Another 624 comparisons matched the previous build for ordinary factor
operations with distinct input values, forward callback attributes and
direct non-factor iterator calls.

## Fresh GMP iterators and singleton factors

The base iterator initializes `dblTemp` because dispatch passes the native
rank by value even when the GMP rank is active. Check `front()`, `back()`
and single-position access on separate, newly created iterators. For
100 choose 20 and permutations of 30 taken 15 at a time, the first,
penultimate and last rows are known directly from lexicographic order.
All 36 checks passed across ordinary iterators, `FUN = identity` and
`constraintFun = "sum"`, including continuation after random access.
Output comparisons alone cannot detect an uninitialized argument.

Run `tests/testthat/testSingletonFactors.R` against an isolated build.
The factor `ordered("c", levels = letters[1:4])` has one position and
integer code three. A distinct width of two must fail at construction.
With repetition or two available copies, the only pair is `c c`. Check
class, unused levels and missing codes, plus the numeric control `3L`,
which still expands to `1:3`.

All 30 new expectations passed. The broader run passed 5,876 expectations
across 30 files with one existing skip and no warnings. Another 2,000
comparisons covered ordered and unordered factors, missing values,
explicit frequencies, sampling, ranking, callbacks, traversal and both
group output formats. All nine updated help pages rendered and `codoc`
passed. The 24 existing `checkRd` lost-brace diagnostics were unchanged
apart from line numbers.

## Iterator positions after forward batches

For ordinary `comboIter()` and `permuteIter()` calls, the writers leave
`z` at the last row they emitted. Two rows can have identical values and
different successors. With `ordered(c("B", "C", "A", "B"))` and repetition,
positions (1, 1) and (1, 4) both give B B. Only (1, 4) is followed by C C.
See the [original failure and related paths](DEFERRED_ISSUES.md#duplicate-values-can-corrupt-iterator-positions).

The combination writers check the row limit before advancing the final
index or starting a new prefix. Partial permutations retain the unused
indices in sorted order. Swapping the last selected index with the first
larger unused index preserves that order. When no such index exists, the
lexicographic advance sorts the new suffix. After all workers join, the
last range supplies the state even if another worker finished later.

Run `testComboClass.R` and `testParallelIterators.R` against an isolated
build. Cover one-row batches, missing and nearly equal doubles, reversing
after gathering or overshooting, and a 20,001-row batch ending one row
before the final combination of 100 choose 20.

An independent R check built lexicographic tuples of input positions
using `expand.grid()`, filtered them for order and multiplicities, then
substituted the input values. It passed 12,903 comparisons across 308
inputs and 1,551 batch boundaries. Another 12 cases checked uneven
two-thread batches at native and GMP positions. A temporary build checked
the entire saved index vector against unranking at the starting zero-based
rank plus the number of rows emitted minus one before allowing traversal
to continue. Both builds also passed the original mixed-direction sequence
with ordered factors, integers, doubles and strings.

The clean build passed 5,201 expectations across 23 files, including 53
new expectations. There were no warnings and one existing skip for
multiset compositions. Another 624 comparisons matched `16872942` for
ordinary factor operations with distinct values and callback inputs.

### Batch timings

Compare the two optimized builds on identical inputs with distinct
values. Check the returned rows and continuation before timing. On
Apple silicon with R 4.6.1 and Apple Clang 17, six fresh process pairs
alternated build order. Each process warmed up and took the median of
seven runs of consecutive batches, excluding construction and restart.
The table gives the median time per batch across processes in microseconds.

| Iterator | Rows per batch | Batches per run | `16872942` | Retained indices |
|---|---:|---:|---:|---:|
| `comboIter(40, 4)` | 10 | 400 | 0.68 | 0.61 |
| `permuteIter(40, 4)` | 10 | 400 | 1.04 | 0.68 |
| `permuteIter(1000, 3)` | 10 | 35 | 132.51 | 1.11 |
| `comboIter(40, 6)` | 30,001 | 8 | 111.86 | 85.50 |
| `comboIter(40, 5, repetition = TRUE)` | 30,001 | 8 | 97.75 | 72.51 |
| `comboIter(20, 8, freqs = rep(3L, 20))` | 30,001 | 8 | 158.56 | 128.57 |
| `comboIter(40, 6, nThreads = 2)` | 30,001 | 8 | 88.95 | 77.43 |
| `permuteIter(40, 5)` | 30,001 | 8 | 259.50 | 260.62 |

Rebuilding the unused indices in `TopOffPerm` searched a growing vector
for every possible index. Retaining that suffix saves the most work when
the input is large and batches are small. In a second run of 75 batches
of ten triples from 1,000 inputs, the median fell from 131.99 to 1.61
microseconds. Large distinct permutation batches varied by less than 1%
in either direction. For combinations, the single row loop also improved
standalone `comboGeneral(40, 6, lower = 17, upper = 30017)` by 21–23%
across both runs.

## ComboRes batch positions

On `3486b597`, the third row of `comboIter(c(1L, 2L, 3L, 1L), 2L,
constraintFun = "sum")` used positions (1, 4). Looking up the two ones
after `nextNIter(3L)` lost the second position. The next row must be
`2 3 5`. For a filtered example, take pairs from `c(-3L, -2L, 1L, 1L, 2L)`
with product below zero. After skipping the first candidate and returning
two identical pairs, the next pair must be `-3 2`.

The combination writers increment the last index after each row. At the
batch boundary they undo that increment before changing the prefix.
Permutation writers keep the entire index vector, including the sorted
unused suffix. Full permutations now use the common last-row write even
for a single row. Previously `permuteGeneral(1:3, 3L, upper = 1L,
constraintFun = "sum")` returned the second permutation. At the final rank
there was no successor to request. Parallel batches take the last range's
indices after all workers join.

For negative products, `CnstrntSpcWorker` already stops on the requested
match. An incomplete batch exhausts the forward-only iterator. The number
of matches cannot tell us how many candidates were examined.

Run `testComboClass.R`, `testCombPermResults.R`, `testConstraintsClass.R`
and `testParallelIterators.R`. A clean isolated build passed 5,918
expectations across 30 files, including 42 new expectations. There were
no warnings and one existing skip for multiset compositions.

Independent R checks enumerated position tuples with `expand.grid()` before
applying values and filters. For filtered repetition, the reference used
the three positions remaining after setup collapsed adjacent duplicates.
Both the normal build and a temporary build
passed 5,865 comparisons without filtering and 4,044 with filtering.
The temporary build compared the entire unfiltered index vector against
unranking after each batch. Both builds passed 12 uneven two-thread cases
with native and GMP ranks and 20 single-permutation cases across all five
functions. Lowering the parallel cutoff for two-row requests in the
temporary build exercised one-row workers for distinct and multiset
permutations. The native launcher fixture also passed the six two-worker
success cases for result matrices and Cartesian products. Compiling the
fixture required removing an obsolete argument from its Cartesian call
and stand-in after the switch to per-pool offsets.

### Result-column timings

Use the [batch timing procedure](#batch-timings) with `constraintFun = "sum"`
and distinct input values. Check all returned rows and continuation before
timing. The table gives median microseconds per call across six alternating
process pairs on Apple silicon. Each process used seven timed runs.

| Call | Rows per call | Calls per run | `3486b597` | Retained indices |
|---|---:|---:|---:|---:|
| `comboIter(40, 4)` | 10 | 400 | 1.07 | 1.00 |
| `permuteIter(40, 4)` | 10 | 400 | 1.45 | 1.07 |
| `permuteIter(1000, 3)` | 10 | 35 | 135.68 | 3.29 |
| `comboIter(40, 6)` | 30,001 | 8 | 155.37 | 157.62 |
| `comboIter(40, 5, repetition = TRUE)` | 30,001 | 8 | 128.31 | 128.75 |
| `comboIter(20, 8, freqs = rep(3L, 20))` | 30,001 | 8 | 212.31 | 209.18 |
| `permuteIter(40, 5)` | 30,001 | 8 | 311.94 | 313.57 |
| `permuteIter(10, 10)` | 30,001 | 8 | 195.68 | 194.00 |
| `comboIter(40, 6, nThreads = 2)` | 30,001 | 8 | 113.52 | 113.76 |
| `permuteIter(40, 5, nThreads = 2)` | 30,001 | 8 | 192.51 | 191.00 |
| `comboGeneral(20, 10)` | 184,756 | 3 | 1,948.48 | 1,784.64 |

Retaining the unused indices saves the most work for short permutation
batches from large inputs. Flattening the combination loops initially
cost 3–7% on large serial batches, so the patch keeps the original loops.
Handling the first full permutation inside the loop removed a slowdown
at width ten. In a separate run of 24 batches of 30,001 full multiset
permutations with six values repeated twice, the median rose from
283.06 to 293.54 microseconds. See the
[separate findings](DEFERRED_ISSUES.md#follow-ups-from-the-combores-position-checks)
for differences in setup, summaries and floating-point arithmetic.

## Filtered iterator summaries

For special constraints such as products with negative factors,
`currentIndex` counts matches delivered since construction or restart.
On `941d91ce`, an oversized request for 100 rows among ten candidates
advanced the parent index to 11. Subtracting the 94 unfilled rows gave
-83 instead of six. With GMP candidate counts, the native index stayed
at zero even as matches were returned.

`CnstrntsSpecial` adds one for a successful single step or the number
of returned rows for a batch or gather. Calls returning no matches
leave the count unchanged. The exact counter is updated once per
successful call. Its value determines the R type independently of the
size of the candidate space. Restart also clears any pending exhaustion
message from the previous traversal.

Eight expectations in the new `testConstraintsClass.R` cases failed on
`941d91ce`. All 38 passed with the patch. An independent enumeration
of index tuples checked 4,896 summaries across 864 traversals, including
empty and complete matches, repetition, multisets and both settings of
`keepResults`. The isolated build passed 6,273 expectations across
30 files with no warnings and one existing multiset composition skip.

A separate temporary build initialized the match count just below
`INT_MAX`, `2^53 - 1` and `2^64` without generating those rows. All 30
checks passed for increments, batches and restart. Positions remained
integers through `INT_MAX`, doubles through `2^53 - 1` and `bigz` above.

Six alternating pairs of fresh R sessions timed a negative product
filter on `comboIter(c(-1L, rep(1L, 49L)), 6L, ...)`. Each session used
the median of three runs of 12,000 calls. Median microseconds per call
went from 0.476 to 0.482 for single steps, 0.788 to 0.778 for batches
of ten and 1.304 to 1.351 for a single step followed by a summary.
The observed ranges overlapped in all three cases.

## Width-one filtered iterators

`50c0e81f` introduced a local index in `ConstraintsClass::GetSolutions`.
The iterator added in `4896386e` calls this function for each request.
On `1e86c0e4`, three single steps over `1:3` with a sum below 4 gave
1, 1, 1 even though one batch returned 1, 2, 3.

At width one, `z[0]` records the next position in the sorted source.
It advances for each value examined, while `count` advances only for
matches. `Prepare()` resets the position on restart and when switching
to the second of two disjoint comparisons. Use ordinary preparation at
width one because the partition-style lower-bound search can place
`z[0]` at the last copy of an inclusive endpoint. Filtering 1, 2, 2, 3, 4
to the closed interval [2, 3] must retain both copies of 2.

Fourteen of the 24 new expectations failed on `1e86c0e4`. All passed
with the fix. Independent R filters matched 5,240 rows in 1,560 cases
across both iterator families, all five aggregates, distinct inputs,
repetition and multisets. One-shot generation was identical across
builds. The 30-file run passed 6,454 expectations with one existing
multiset composition skip and no warnings.

## General constraint iterator restart

A short batch defers the exhaustion message until the next access.
If `startOver()` comes first, `CnstrntsToR` must clear that pending
message. Otherwise the first unsuccessful single step prints the new
message and the next access prints the old one.

The filtered iterator test in `testConstraintsClass.R` uses negative
sums for the general iterator and negative products for the special
iterator. On `a284e2ff`, only the two silence checks for sums failed.
All 56 expectations passed after the reset. The five focused files
passed 1,332 expectations with no warnings or skips. An additional
96 restart sequences checked the rows, positions and messages after
oversized batches and `nextRemaining()`, using integer and double inputs
and both settings of `keepResults`.

## Constrained repetition and duplicate values

With unlimited repetition, the choices for a filtered row are the
distinct non-missing values in increasing order. On `6f838a92`, the
negative product test in `testConstraintsClass.R` gave two combinations
and four permutations when the two copies of 1 were adjacent, but four
and eight when separated. Sorting before `std::unique` puts every copy
in the same run. The default width is still set before filtering.
Supplying `freqs` disables unlimited repetition. Unfiltered calls,
including those that only append an aggregate, keep the original positions.

`GetRankPart()` must put the source in the same order before `match()`.
Changing the source after matching would change what the indices mean.
Both R ranking wrappers already expand scalar inputs with `GetV()`, so
native ranking uses the matched vector directly. In particular, removing
duplicates from `c(3e9, 3e9)` leaves one choice. Treating it as a new
scalar request would try to expand a sequence of length three billion.

The first independent enumeration crashed R during the composition checks.
With `v = c(1L, 2L, 1L, 3L)`, width two and target five, the sorted choices
now select the capped writer. Its two rows are (2, 3) and (3, 2). After
the second row, the old loop called `NextCompositionRep` with the first
index already at its cap. The fallback sets `j = lastCol - 2`, which
is -1 at width two, then increments `z[j]`. This extra step was also
possible with `v = 1:3`. Both writers start on a valid row and now take
exactly one step between successive rows in their own range.

The isolated build passed 6,360 expectations in 30 files with one existing
multiset composition skip and no warnings. The two focused regression
files are `testConstraintsClass.R` and `testPartitionsSampleRank.R`.
Additional checks on the same sources passed.

* Base R Cartesian products supplied independent rows for 576 filtered
  cases and 1,116 partition, composition and weak composition cases.
  These included all 12 orders of each four-element source with one
  duplicate, missing values, candidate ranges, batch restarts, counts,
  reverse-order samples, matrix ranks and separate row arguments.
* A temporary C++11 driver checked both capped writers over 2,856
  contiguous intervals of pairs, including single rows. It compared
  the output and final `z` against the expected pairs for caps 2 through
  10, both minimum values and integer and double matrices.
* Serial and two-thread generation agreed on the last 150,001 rows for
  each capped composition type at width six and target 36. Samples and
  ranks agreed around the worker boundary and at both ends. GMP samples
  from repeated partitions of 500 and compositions of 65 at width 30
  ranked back to 1, `2^53 + 1` and the final rank.
* `tools::codoc()` reported no mismatches. The four edited help pages
  had the same 19 existing `checkRd` lost-braces diagnostics as the
  baseline after accounting for shifted line numbers.

## Final row of partition and composition batches

The 14 serial and worker matrix writers in `PartitionsRep.cpp`,
`PartitionsDistinct.cpp` and `CompositionsRep.cpp` start with `z` on the
first requested row. Each worker owns `[strt, nRows)`, where `nRows` is
the exclusive end of its range. Empty ranges return before setup. Each
nonempty range of N rows needs N - 1 advances. After writing a row,
`if (++count == nRows) break;` leaves `z` on the last row written.
The iterator still reconstructs its position because parallel writers
have independent copies of `z`.

The [native regression](native-regressions/partition-writers.cpp) checks
both the output and the final indices, including empty ranges, single
rows, padded compositions and workers starting at a nonzero offset.
On `22dc5ea7` the first single-row check failed because `PartsRep`
advanced after writing. The patched build passed all eight native
checks and 6,360 R expectations across 30 files. There was one existing
multiset composition skip and no test warnings. Independent enumeration
passed 576 filtered cases and 1,116 partition and composition cases.
A separate native check verified 2,856 capped pair ranges in both writers.

For each case below, the first 150,001 rows at width six were identical
on both builds with one and two threads. An initial `microbenchmark`
run warned about reduced timer precision. The table uses a separate
`Sys.time()` run with 12 pairs of fresh R sessions, alternating the build
order. Each session timed 31 calls per case and thread count in shuffled
order. Entries are median paired changes in elapsed time relative to
`22dc5ea7`. Positive values indicate slower generation.

| Case | Source | Target | One thread | Two threads |
| --- | --- | ---: | ---: | ---: |
| Distinct partitions | `1:180` | 180 | -0.5% | -1.6% |
| Mapped distinct partitions | `1:50` | 150 | -0.8% | +2.3% |
| Repeated partitions | `1:120` | 120 | +0.2% | +1.6% |
| Mapped repeated partitions | `1:45` | 130 | -1.4% | +1.2% |
| Repeated compositions | `1:36` | 36 | -1.7% | +0.3% |
| Mapped repeated compositions | `1:50` | 36 | +0.2% | -1.8% |
| Capped repeated compositions | `1:20` | 36 | +0.7% | -0.6% |

Two-thread mapped distinct partitions were slower in 11 of 12 pairs.
The median session times were 0.692 ms before and 0.716 ms after.

## Width-one partition and composition lookups

`dc5c251e` introduced `nthLengthOne` with a fixed offset of one. At
width one the only part equals the mapped target. If the mapped parts
start at `a`, position `i` holds `a + i`, so the zero-based position is
`mapTar - a`. The lookup uses `mapIncZero` to select `a = 0` or `a = 1`.
On `6100d0c9`, rank 1 for target 6 returned 5 on `0:6` and 6 on `1:6`.

The same source can use either origin. For compositions of 3 on `0:6`,
the ordinary mapping gives `3 - 0` and the weak mapping gives `4 - 1`.
With `compositionsIter(0:1, repetition = TRUE, weak = TRUE)`, the inferred
width is one and the target shifts to 2. Here `includeZero` is true
while `mapIncZero` is false. The correct position is `2 - 1 = 1`.

Independent checks used the requested target as the expected value for
864 integer and double cases, including negative values, non-unit steps,
repetition and multiplicities. Another 78 cases checked repeated ranks
with two threads. Both dispatch functions require `mapIncZero` explicitly.
`testRankCoverage()` checks that a mapped target of 6 gives position 6
on `0:6` and 5 on `1:6` in both native and GMP mode. A single solution
never requires GMP from R, so the test calls the lookup directly.

## Standard partitions and compositions with double input

On `b67d6cba`, `nextIter()` used `INTEGER()` on a double vector. For
`as.double(1:6)`, width 2 and target 6, the batch writer used (1, 5) as
indices and returned (2, 6). Standard `z` holds actual parts. Copy them
into the requested R type and add one to zero-based positions after
unranking or restoring a batch only when the standard source starts at 1.
Zero-based standard sources can use the existing double writers for the
types listed in `CanMapStandardParts`. Other standard doubles use the
integer writer followed by `Rf_coerceVector`.

The cap for ranking and unranking depends on `mapIncZero`. For distinct
weak compositions of 4 into two parts, shifting `0:4` to `1:5` raises the
target to 6. A cap of 4 drops (1, 5) and (5, 1), leaving only two of four
rows. An isolated R process crashed during `back()` in the restricted
count used by `nthCompsDistinct`. The regression checks all four ranks
through sampling and ranking, a slice, and the final iterator position.

The clean build passed 6,402 expectations across 30 files with one
existing multiset composition skip and no warnings. Independent R
enumeration matched 1,611 rows across 130 cases, including their ranks.
Separate checks covered six two-thread ranges and GMP lookups at both
ends of 19! compositions.

For 150,001 rows, converting every standard double matrix added 90–91%
to serial times on two zero-based inputs. Retaining direct writes for
distinct `0:45` at width 10 and repeated `0:30` at width 8 kept median
times within 2% of `b67d6cba` with one and two threads. For positive
sources the old rows were incorrect. Relative to integer output, double
output cost 0.92–0.98 ms for distinct `1:45` at width 9 and 0.79–0.80 ms
for repeated `1:30` at width 8. Each target was the source maximum.
The final comparisons used 11 pairs of fresh R sessions with alternating
build order and 21 timed calls per case per session in shuffled order.
`Rprofmem` confirmed the temporary integer matrix costs four bytes per
cell plus its header. Direct writes avoid that allocation.

## Padded distinct compositions

In `src/CompositionsDistinct.cpp`, a block with `nz` padding zeros and
`r` positive parts uses a working row of length `r + 1`. It keeps just
one leading zero. The caller fills columns `[0, nz)`. The writer must
copy `z[1]` through `z[r]` into columns `[nz, nz + r)`, including when
the only remaining steps are permutations. A weak composition treats
zero as a part and permutes the entire row.

For positive width `r`, the largest candidate is
`M = min(cap, target - r * (r - 1) / 2)`. If fewer than two candidates
are unused, then `M` is `r` or `r + 1`. The sum determines the omitted
value, if any. A longer block is impossible. If the cap binds, there
are either too few values or taking all of them exceeds the target.
Otherwise the target is at most `r * (r + 1) / 2 + 1`, below the minimum
sum for `r + 1` parts. Permuting the positive suffix from its supplied
order therefore suffices through the last requested row.

Each worker starts counting from its own `strt`. A full block count
only bounds the rows remaining when the range starts inside a block.
In the general step the block ends as soon as `z[0]` changes. On
`a52b94f7`, ranks 4 and 5 of `compositionsGeneral(0:5, 3L, target = 7L)`
requested together gave (0, 5, 2) and (0, 2, 4). The next working row
was (1, 2, 4), so testing `z[1]` incorrectly kept the old padding.

The [native checks](native-regressions/partition-writers.cpp) prefill
the matrix with -1 and check both the requested cells and the untouched
rows around a worker's range. The R regressions cover weak zeros, slices,
iterator batches and an 80,001-row slice split inside the final block.
An independent R enumeration used `combn` to select positive parts,
permuted them recursively, prepended zeros and sorted the rows. For
caps 3 through 7 and widths 3 through 6, 1,899 cases (191,748 rows),
9,240 slices and 1,539 pairs of iterator batches matched. Separate checks
covered 18 weak composition cases, capped two-thread slices of 150,001
rows and the first and last two rows of blocks with 19! permutations
using GMP ranks. All eight native checks and 6,378 R expectations across
30 files passed, with one existing multiset composition skip and no
test warnings.

Timings compare only cases with identical output on `a52b94f7` and the
patch. Each size used ten pairs of fresh R sessions, alternating build
order. Each session timed the first 150,001 or 300,001 rows with
`Sys.time()` in shuffled order, 21 or 25 calls per case respectively.
Entries are median paired changes in elapsed time. Negative means faster.

| Source, width, target | 150,001 serial | 150,001 two threads | 300,001 serial | 300,001 two threads |
| --- | ---: | ---: | ---: | ---: |
| `1:45`, 9, 45 | +1.0% | -1.7% | -1.1% | -0.7% |
| `0:45`, 10, 45 | -8.5% | -11.0% | -8.5% | -11.1% |
| `2 * (0:45)`, 10, 90 | -4.6% | -29.1% | -0.3% | -15.9% |

## Full permutation aggregates

On `5adb2b6e`, `permuteGeneral(c(1e16, -1e16, 1), 3L, constraintFun = "sum")`
reused the first row's sum of 1 for the second row. In the second row,
adding 1 to `1e16` rounds back to `1e16`, so subtracting `1e16` gives 0.
Moving a batch or worker boundary could change which sum was copied.

For full distinct and multiset permutations, `src/PermuteResults.cpp`
selects the double operation once per worker. It accumulates each row
from left to right as it writes the values, following the scalar functions
in `src/UserConstraintFuns.cpp`. Divide the completed sum by the width for
the mean. For extrema, keep the first value on ties, including signed
zeros. Each worker uses the entire matrix's row count as its column
stride and stops on the last permutation it writes. Integer results
retain their cache. Partial permutations and repetition use their
existing paths.

The 50 new expectations in `testCombPermResults.R` cover cancellation,
intermediate product overflow and underflow, signed zeros, iterator
continuation and uneven two-thread ranges. On `5adb2b6e`, 26 failed.
For both distinct and multiset inputs, 10,002 of 20,003 sums changed
between one and two threads. Both fixes passed all 50 expectations
and gave identical sums across thread counts.

The clean build passed 3,072 expectations in ten files without warnings
or skips. A separate recursive enumeration with column-by-column R
arithmetic passed 9,360 comparisons across 330 cases, including partial
rows, reverse batches, lookups and bounded ranges. Another 160 checks
compared one and two threads, iterator positions and continuation for
all five operations at native and GMP ranks. The GMP checks started
after position `9007199254741011` at width 21.

### Full permutation timings

Compare the original cache, a temporary build calling `myFun(vPass, m)`
on every double row (Option 1), and the combined write and arithmetic
loop (Option 2). Use `permuteGeneral((1:9) / 16, 9L, upper = 30001L,
constraintFun = ...)` with one thread unless indicated. For multisets,
use `(1:6) / 16`, width 12 and `freqs = rep(2L, 6L)`. These inputs have
exactly representable sums and products. Check all three matrices for
identity before timing. Iterator calls include `startOver()` followed by
`nextNIter()`, excluding construction.

Median microseconds per call on Apple silicon with R 4.6.1 and Apple
Clang 17 at `-O3`. Run all six build orders twice in fresh R processes,
reversing the workload order on the second pass. Each process warms up
and takes the median of five runs of 15 calls, or 2,500 calls for the
one- and ten-row batches. Take the median across the 12 processes per
build.

| Workload | `5adb2b6e` | Option 1 | Option 2 |
|---|---:|---:|---:|
| Sum | 275.30 | 317.93 | 281.23 |
| Mean | 279.33 | 325.57 | 298.30 |
| Product | 287.00 | 378.43 | 289.27 |
| Minimum | 274.51 | 363.63 | 278.27 |
| Maximum | 280.16 | 365.64 | 275.80 |
| Multiset sum | 334.89 | 386.49 | 338.67 |
| Multiset product | 326.70 | 440.70 | 327.40 |
| Sum, two threads | 215.73 | 228.93 | 216.27 |
| Multiset sum, two threads | 271.97 | 296.30 | 273.32 |
| Iterator sum | 234.20 | 279.83 | 231.89 |
| Iterator sum, ten rows | 0.980 | 0.983 | 0.952 |
| Iterator maximum, one row | 0.888 | 0.875 | 0.890 |
| Integer sum, `1:9` | 186.94 | 188.37 | 186.00 |
| Partial sum, width eight | 246.14 | 261.06 | 250.27 |

Option 2 took 8–26% less time than Option 1 on the full serial double
generation workloads. The mean took 6.8% longer than the cache and
was slower in all 12 rounds. Other full serial generation medians were
within 2.2% of the cache and varied in both directions across rounds.
The mean still requires one division per row. Multiplying by a rounded
reciprocal can change the result.

## Integer products with a required zero

Generation and iterator setup call `GetMainFun` after validating the
public name in `funTest`. For an integer product, count the nonzero
copies available to fill a row of width `m`. Count each position once
for distinct inputs and use its multiplicity for multisets. With
repetition, one nonzero value can fill the entire row. Stop as soon
as there are enough copies.

If fewer than `m` copies are available, every row includes zero.
The internal `mainFun` selects `ZeroProduct` for both the size check
and the actual computation. It returns zero without evaluating any
prefix. The iterator summary still displays `prod`. For example,
`50000L * 50001L` would exceed `INT_MAX` before the zero in
`c(50000L, 50001L, 0L)`. Even a double accumulator reaches infinity
before the zero for 69 copies of `50000L` followed by one zero. At
width 70 this multiset now returns integer zero. At width 69 it can
omit the zero and still requires doubles.

Otherwise the largest `m` magnitudes are all at least one. Their product
bounds every nonzero prefix, including prefixes of rows that later
encounter a zero. The existing bound for repetition and multisets uses
the largest magnitude `m` times, which is also sufficient.

The general filter handles integer rows that must include zero. This
avoids dividing by zero when the lower-bound search removes a factor,
for example with `c(0L, 0L, 2L)`, width three and equality to zero.
Candidate filters still handle negative factors and explicit lower
bounds. A fractional or out-of-range limit requires double comparisons
and output. The filter and `currIter()` retain the operation chosen
before that promotion. Only a partition can switch back to
integer output after the tolerance adjustment. A fractional target
of 0.5 with tolerance 0.5 produces whole endpoints but leaves the
integer limit vector empty.

The R regressions are in `testCombPermResults.R` and
`testNumericConstraints.R`. Because a wrapped product can also appear
to give zero, a separate C++11 check compared the selected function
pointer against `ZeroProduct<int>` before evaluating any risky row.
It passed 10,188 small cases against expanded multiplicities and four
boundary checks, including compact frequencies totaling `INT_MAX`.
The native launcher fixture passed all four normal special-constraint
cases with two and three threads.

An independent recursive enumerator supplied 4,620 checks of generation,
filtering and iteration. Another 40 checks covered uneven 20,003-row
ranges with one and two threads at native and GMP ranks. A further 48
cases covered long positive and negative prefixes with integer,
fractional and out-of-range limits. The final build passed 6,161
expectations across 30 files, with no warnings and one existing skip
for multiset compositions. Sixteen additional comparisons checked
fractional limits adjusted to whole numbers for products, sums and
extrema. All 348 workloads matched the earlier patch that passed a
separate flag, including summaries, single rows and batches.

### Integer product timings

Use only safe products on `8e5c0b38` and check identical output before
timing. The table gives median microseconds per serial call on Apple
silicon with R 4.6.1 and Apple Clang 17 at `-O3`. Run all six build
orders twice in fresh processes, reversing the workload order on
the second pass. Each process took the median of five runs of 15
calls with `upper = 30001L`, or 500 calls for ten rows.

| Input and width | `8e5c0b38` | Separate flag | `GetMainFun` |
|---|---:|---:|---:|
| Permutations of `1:9`, width 9 | 192.07 | 191.53 | 193.03 |
| Permutations of `1:9`, width 7 | 240.56 | 240.80 | 243.59 |
| Permutations of `0:8`, width 6 | 217.33 | 217.41 | 220.53 |
| Permutations of `0:8`, width 9 | 189.96 | 187.94 | 194.60 |
| Combinations of `1:30`, width 5 | 140.80 | 141.36 | 140.40 |
| Same, product at most 1,000,000 | 369.66 | 364.56 | 362.93 |
| Same, sum at most 90 | 374.03 | 357.47 | 357.77 |
| Combinations of `1:9`, width 4, ten rows | 4.23 | 4.26 | 4.23 |

The largest median increase over the separate flag was 3.5% for
full permutations of `0:8`. The simpler version was faster in five
of the twelve rounds for that workload. The other medians differed
by at most 1.5% between the two fixes.

## Partial sums in permutation searches

On `43b93a99`, `ConstraintSetup` could restore integer arithmetic for
a partition before deciding whether to evaluate candidate rows. For
`c(-1800000000L, -600000000L, 600000000L, 1800000000L)`, the first three
values sum to -1,800,000,000 but the first two sum to -2,400,000,000.
The original bound on the sum of magnitudes selects doubles, so only
the double comparison limits have been prepared. Switching back to
integers leaves the candidate search without integer limits as well.

`CheckIsInteger` now always checks the row bound. After dispatch, a
partition writer that uses the known target directly can return integers
when the source was integer and the target is in
`[-.Machine$integer.max, .Machine$integer.max]`. Known-empty results
preserve the same convention. An explicit `lower` on permutations and
nonempty permutation partition iterators retain the original bound
because they evaluate candidates.

The regression cases in `testNumericConstraints.R` include candidate
ranges, iterator batches and restart, fixed-target generation, empty
results and both integer boundaries. Candidate 24 has a partial sum of
2,400,000,000 with `keepResults = FALSE`. The isolated build passed 6,175
expectations across 30 files with no warnings and one existing skip for
multiset compositions. A separate `expand.grid` enumeration filtered
index tuples by multiplicity and checked 2,400 generation and iterator
results for widths two through four, including both settings of
`keepResults`. Another 24 checks used base-five digits to reconstruct
20,003 candidates at two starting positions with one and two threads.

## Means in candidate ranges

On `4ee14c7f`, `comboGeneral` and `permuteGeneral` both returned
`(1, 2, 3)` for the first candidate from `1:3` at width two with
`lower = 1L`, `upper = 1L`, a mean at most 2 and `keepResults = TRUE`.
The correct row is `(1, 2, 1.5)`.

`ConstraintsSpecial` compares sums with scaled limits. After it returns,
`ConstraintsVector` divides only the retained sums by the width. This
leaves the comparisons, tolerance and worker boundaries unchanged.
The general search already converts sums in `FilterProspects`.

The regression in `testNumericConstraints.R` covers both families,
equality with a tolerance on the scaled limit, disjoint comparisons
and both settings of `keepResults`. All six expectations for retained
means failed on the previous build. The two without a result column
passed on both builds.

An independent enumeration of index tuples checked 1,152 filters for
widths one through four, including distinct, repeated and multiset
inputs. Another 32 checks compared filtered results with `rowMeans`
on candidate ranges of 20,003 rows using one and two threads, native
ranks starting at 19 and GMP ranks starting at `2^53 + 19`.

## Multiset partition batches

For a multiset partition, `z` contains exactly `width` source indices.
`Partitions::MultisetMatrix` allocates `nCols` columns but only looks up
the first `width` columns. With `keepResults = TRUE`, `AddResultToParts`
writes the original target into the last column. It needs no extra
iterator step. The final row remains available through `currIter()`
after an exact-size batch.

The regression in `testPartitionsClass.R` covers the two partitions
of 4 from `c(1L, 2L, 2L, 3L)`, then scales the inputs by a billion
to distinguish the mapped target from the requested sum. Both settings
of `keepResults` exercise full and single-row batches, continuation,
restart and exhaustion. The isolated build passed 6,203 expectations
across 30 files with no warnings and one existing multiset composition skip.

For an independent reference, enumerate `unique(t(combn(rep(v, freqs), m)))`
and select rows by sum. Widths two through five, three frequency vectors,
signed and positive integers, scaled doubles and both output shapes gave
4,674 passing checks across 666 cases. Another 16 checks compared batches
and current rows with explicit `partitionsSample()` ranks 1 through 8 for
GMP counts, using `1:100`, width 20, target 500 and frequencies cycling
through 2, 3 and 4, with and without scaling by ten million.

## Multiset partition rank lookups

`PrepareMultisetPart` subtracts the current row from the supplied
multiplicities. After setup, `rpsCnt[i]` must equal `myReps[i]` minus
the number of occurrences of index `i` in `z`. The multiset branch of
`Partitions::SetPartValues` restores the original counts before the
subtraction on construction, restart, single-rank lookup, `front()`
and `back()`. Sequential steps update the remaining counts in place.
Looking up several ranks at once leaves the current position unchanged.

The tests in `testPartitionsClass.R` check repeated jumps, batches,
restart and a GMP example in which the next row needs three copies
of 99. An additional 25 checks compared positions and continuation
with explicit sampling at five GMP ranks, including `2^53 + 1` and
four rows before the end.

An independent comparison with `unique(t(combn(rep(v, freqs), m)))`
exposed a [separate pivot issue](DEFERRED_ISSUES.md#the-multiset-partition-pivot-can-miss-a-newly-available-copy)
after the frequency reset alone. With both changes, all 43,988 checks
passed across 2,688 cases and 4,748 nonfinal ranks. These included the
four frequency vectors that failed in the checked traversal.

## Multiset partition pivot

On entry to `NextMultisetGenPart`, no position to the right of `p` can
increase. After the transfer, the rightmost possible increase lies in
`[v, max(p, v)]`. The [successor proof](multiset-partitions.md#the-pivot-invariant)
explains why the search finds the exact pivot before balancing and why
the next call needs only an upper bound.

The three-row examples in `testPartitionsMultisetCount.R` cover a
negative edge and a skipped partition. A temporary C++11 fixture used
checked vector access and recursively enumerated all legal rows grouped
by sum. From each starting row it verified every successor, remaining
multiplicities and the brute-force stopping rule. It checked 6,408,896
steps for (source size, maximum width, maximum frequency) of (5, 5, 2),
(6, 9, 3), (8, 10, 2) and (5, 12, 4), excluding the all-one suffix
handled separately in partition setup.

In R, an independent enumeration of ordered index tuples gave 16,470
passing generation and count checks across 3,294 datasets. Four ranges
of 40,003 rows agreed for one and two threads, with sampled rows on
both sides of the worker split. Integer and scaled double inputs used
native ranks starting at 12,589 and GMP ranks starting at `2^53 + 1`.
The isolated build passed 6,227 expectations across 30 files with no
warnings and one existing skip for multiset compositions.

For a local timing check, compare rows and remaining counts at every
step before timing. On four matching ranges of 40,002 transitions,
the previous step took 7.1–8.6 ns and the revised step took 6.8–7.7 ns.
These are medians of 22 alternating runs of 12 traversals each at
`-O3` for widths 12 and 20. They exclude lookup and R matrix writes.

## Partial permutation termination

On `6fd99306`, three calls to `nextIter()` on
`permuteIter(1:3, 1L, freqs = rep(1L, 3L))` returned 1, 2, 2, including
with `FUN = identity`. With `constraintFun = "sum"`, requesting two rows
then one reported exhaustion before row three. The all-ones vector
describes multiplicities. Reading it as zero-based indices made index 1
look like the last position. At larger widths, a distinct prefix could
never match a vector of ones. Those exhaustion cases were tested only
after bounding the pivot search.

The unused indices in `z` are sorted. If one exceeds the last selected
index, swapping with the first such index gives the next row. Otherwise
the last selection is at least as large as every unused index. A
nonincreasing selected prefix then contains the largest available indices
in descending order. Return false without changing `z`. If the prefix
has an ascent, its rightmost ascent gives the pivot for the existing
lexicographic step. This works with repeated indices as well. The
constraint workers can borrow `freqs` without manufacturing indices for
distinct permutations.

Run `testComboClass.R` and `testConstraintsClass.R` against an isolated
build. Include a rejected last candidate, equal final indices, explicit
lower bounds and missing-value removal that leaves one copy per value.
The 26 new expectations passed. The broader run passed 5,944 expectations
across 30 files with one existing skip and no warnings.

A separate C++11 check enumerated all ordered multiplicities of total
size 2 through 8 and every partial width. Keeping the first full
`std::next_permutation` ordering for each distinct prefix also gives the
expected sorted unused suffix. All 1,264,231 transitions matched, and
1,594 final states were unchanged after two further calls. Independent
R enumeration passed 24,324 comparisons. Another 24 serial and two-thread
checks filtered the final 20,003 candidates at native and GMP ranks.

For timings, compare only inputs with correct results on both builds.
Six pairs of R processes alternated build order, each taking the median
of seven runs. For `v = c(-1L, 1:3999)` at width two, filtering for
negative products, the first 1,000 calls to `nextIter()` fell from 0.97
to 0.61 microseconds per call. Unfiltered `permuteIter(20L, 5L)` stayed
at 0.32 microseconds per call. Generating all negative-product rows of
width six from `c(-1L, 1:9)` went from 2.05 to 1.94 milliseconds.

## Empty sources

On `0ce456e9`, `comboCount(integer(0))` returned one and adding
`repetition = TRUE` returned zero. Both permutation counts and
`comboGroupsCount(integer(0), 1L)` returned one. Explicit `m = 0L`
was already invalid. Only safe counts and nonempty controls were run
on the old build. The callback and group sampling cases were first
run after adding the guard.

`SetType` rejects empty sources before width and group setup. This
also gives `logical(0)` with `m = 1L` the source error before width
validation. The R methods check before reducing a list to its length,
extracting table names or matching rows for ranking. Passing `0L`
still supplies one value. Calling `comboRank()` or `permuteRank()`
without arguments still returns `integer(0)`.

Run `testErrors.R` against an isolated build, then include generation,
sampling, ranking, groups, iterators, constraints and partitions. On
R 4.6.1 with Apple Clang 17 on macOS arm64, 807 expectations passed in
`testErrors.R`. The 30-file run passed 6,000 expectations, including
those 807, with one existing skip for multiset compositions and no
warnings. Separate checks verified 521 empty-source errors with no
callback invocations. All 54 sets of nonempty controls matched the old
build, including zero-row matrices and zero-length callback templates.
All nine updated help pages parsed and rendered.

## Group size totals

`GroupPrep` must check the sum of `grpSizes` before using it for
offsets. Both the number of sizes and each size are bounded by
`INT_MAX`, so the largest possible sum is below 2^62. Starting
`std::accumulate` with `std::int64_t(0)` widens the additions as well
as the result. Once the total equals `n`, positivity bounds every
prefix by `n`. Collapsing singleton groups preserves that invariant.

In `testErrors.R`, all four group APIs reject a total of `INT_MAX + 1`.
The count test also uses `2 * INT_MAX + 6` with four source values.
The low 32 bits equal four, so this catches narrowing before comparison
even when the first test would still give the expected error.

An isolated build passed all 1,092 expectations in `testErrors.R`,
`testComboGroups.R`, `testComboGroupsClass.R`, `testSingletonFactors.R`
and `testParallelIterators.R` with no warnings or skips. Separately,
all 1,023 ordered positive size vectors summing to 1 through 10 matched
the factorial count after dividing out permutations within groups and
among groups of equal size. Another 52 checks covered oversized integer
and double inputs and the order of validation errors.

## Group iterator batch positions

With `v = c(1L, 2L, 3L, 1L)`, matching the first row's values back
to `v` gave zero-based indices `0 1 2 0` instead of `0 1 2 3`.
Each `GroupWorker` already stops at the last row it writes.
`GeneralReturn` passes the iterator's `z` by reference. In parallel,
earlier workers capture private copies before the next starting position
is computed. The final worker updates `z` directly and all workers join
before the iterator resumes. Multi-rank lookups use separate storage.
If generation throws after advancing `z`, the iterator does not roll
back its position.

The isolated build passed all 1,116 expectations in `testComboGroupsClass.R`,
`testComboGroups.R`, `testErrors.R`, `testSingletonFactors.R` and
`testParallelIterators.R` with no warnings or skips. The new tests include
one-row batches, character arrays, lookups between steps and uneven
20,003-row batches ending at a known group boundary for native and GMP
ranks. The C++11 launcher fixture passed its four group success cases
with two and three workers.

An independent reference enumerated permutations of source positions
for all 43 group-size patterns of totals 2 through 7. It kept positions
increasing within each group and first positions increasing among groups
of equal size, then substituted the values. All 18,100 comparisons passed
across 580 cases, including ordered factors, missing integers and nearly
equal doubles. Another 189 comparisons covered 21 uneven two-thread
cases using serial position matrices as references.

Six rounds covered all six orders of three builds on distinct inputs
with identical results. The intermediate build copied `z` once per
iterator batch and swapped it back on success. Each build ran in a
separate R process per round. The table shows median microseconds per
call across processes, each using the median of five timed loops.

| Workload | `777544ee` | Batch copy | Direct reference |
| --- | ---: | ---: | ---: |
| 50,000 rows, three equal groups of five | 907 | 915 | 913 |
| 50,000 rows, sizes 2, 2, 2, 9, two workers | 515 | 516 | 521 |
| First 1,000 explicit ranks, sizes 2, 2, 2, 9 | 571 | 589 | 579 |
| Iterator and 50 batches of 100 rows, three groups of five | 382 | 356 | 355 |
| Iterator and 50 batches of two rows, sizes 1, 299 | 3,349 | 2,637 | 2,663 |

The direct version beat `777544ee` in every round for both iterator
workloads. Removing the batch copy changed their medians by about 1%
or less, with overlapping ranges. Generation and sampling timings
overlapped across all three builds.

## Full-suite timing and CRAN test workloads

Use the isolated library above to time the complete test suite. For test-only
changes, the same compiled package can serve both runs; pass the original and
modified source directories separately. Run each in a fresh R process, with no
other builds or benchmarks running, and keep the seed and reporter consistent.

```sh
Rscript --vanilla - "$package_library" "$package_source" <<'RS'
args <- commandArgs(TRUE)
package_library <- normalizePath(args[1])
.libPaths(c(package_library, .libPaths()))
library(RcppAlgos)
stopifnot(startsWith(normalizePath(getLoadedDLLs()[["RcppAlgos"]][["path"]]),
                    paste0(package_library, "/")))
set.seed(104729)
elapsed <- system.time(results <- testthat::test_dir(
    file.path(args[2], "tests/testthat"), reporter = "silent",
    package = "RcppAlgos", load_package = "installed", stop_on_failure = TRUE
))
results <- as.data.frame(results)
timings <- aggregate(real ~ file, results, sum)
print(timings[order(-timings$real), ], row.names = FALSE)
print(elapsed)
print(colSums(results[c("failed", "error", "warning", "skipped")]))
RS
```

Keep expensive checks tied to the behavior they exercise. The exhaustive
multiset oracle retains every frequency, width, target, and rank, but compares
named batches to reduce testthat overhead. Partition iterator fixtures retain
full native traversal and state checks, with bounded endpoint/interior random
access and 5,000-row traversal windows at both ends of GMP-sized result spaces
(the small multiset fixture retains its original 12-row window). Parallel
iterator batches must still reach the production worker thresholds: 20,000
rows generally and 40,000 for the uncapped partition/composition fixtures in
`testParallelIterators.R`. Capped partition paths elsewhere can require 150,000;
verify the dispatch before reducing their sizes. Small data alone does not
establish parallel coverage.

On November 19, 2026, the test-only reductions were measured against
`f2359a5d`, using the same isolated optimized build on macOS arm64 / R 4.6.1.
Fresh processes used seed 104729 and the same ListReporter timing harness:

| Workload | Original | Reduced |
| --- | ---: | ---: |
| Complete suite, wall time | 115.39 s | 59.70 s |
| Partition iterator tests | 45.60 s | 12.51 s |
| Exhaustive multiset oracle | 19.91 s | 0.97 s |
| Parallel iterator tests | 3.23 s | 0.16 s |

Both full runs exercised the same 247 test blocks in 42 files, with no failures
or warnings and one existing multiset-composition specification skip.
These are local test timings, not Windows measurements or an overall
`R CMD check` time.
The partition iterator timing combines reduced random-access sampling, shorter
GMP traversal windows, and removal of forced garbage collections; it does not
isolate the benefit of shortening sequential traversal.

On November 20, the original `lenCheck = 5000` traversal lengths were restored
while keeping the bounded sampling and removal of forced garbage collections.
The table above describes the earlier reduced fixtures, not the current suite;
there was no isolated measurement supporting the `lenCheck` reduction.

A separate covr/gcov comparison ran both complete suites in fresh processes
against one instrumented build, resetting native counters between runs. Both
exercised exactly the same 18,995 of 19,847 instrumented production lines:
17,466 C++ lines, 900 header lines, and 629 R lines. Generated registration and
native test sources were excluded from those totals. No previously covered
lines were lost, and both instrumented runs passed. Line coverage complements
the fixture/dispatch review; it does not establish identical branch coverage
or constitute a correctness proof. Instrumented runtimes are not used in the
timing comparison above.

That coverage comparison predates moving the direct native regressions out of
the package on November 20. Those internal checks now run separately using the
optional development workflow below; an ordinary package check does not run
them.

## Optional native regressions outside the package build

The direct C++ regressions live in
[native-regressions/](native-regressions/README.md), excluded from package
archives by `.Rbuildignore`. They preserve the raw GMP conversion, poisoned
buffer/storage reuse, forced-GMP counting/ranking, and native primality guard
checks. They also check final indices in partition and composition writers.
Run them explicitly when changing these internals and before release.

```sh
Rscript --vanilla .github/development/native-regressions/run.R
```

The runner compiles a fresh temporary bridge from the current production
sources using cpp11 and GMP, and retains its source hashes and results. It uses
ordinary exceptions for assertions, with no Catch/testthat C++ dependency.
Normal package installation no longer compiles these direct native regressions
or Catch, or exports `run_testthat_tests`; `testthat` remains in `Suggests` for
the R tests. `xml2` is no longer needed for native test report parsing or
coverage CI. It is declared under `Config/Needs/website` for `dev/build_site.R`.

On November 20, a clean `R CMD INSTALL --preclean --no-multiarch --install-tests`
comparison on the same macOS/R setup with `MAKEFLAGS=-j4` took 23.43 s before
this removal and 19.04 s after. The installed shared library decreased from
2,788,736 to 2,143,184 bytes. These single-run measurements include package
compilation, linking, and installation checks, with dependencies already
installed; they do not measure dependency provisioning or CRAN's total check
time. The development bridge separately passed all seven retained checks.

## Package archive and broader check

From the temporary validation directory, build the selected source snapshot
with rendered vignettes, then check the resulting archive:

```sh
MAKEFLAGS=-j4 R CMD build --no-manual "$package_source"
MAKEFLAGS=-j4 R CMD check --no-manual RcppAlgos_2.10.3.tar.gz
```

Use the filename printed by `R CMD build` when the version changes. These
commands require Pandoc for the R Markdown vignettes. On this macOS host it is
bundled with RStudio; command-line R can find it with the temporary setting
`RSTUDIO_PANDOC=/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools/aarch64`.
Skipping vignette creation produces missing-`inst/doc` warnings, so that
shortcut cannot establish a clean archive check. `--no-manual` omits the PDF
reference manual; it does not omit the R tests, examples, or vignette rebuilds.

On November 20, the final archive passed `R CMD check --no-manual` with
`Status: OK`, including examples and vignette rebuilding. The R suite reported
5,669 passing expectations, no failures or warnings, and its one existing skip.
Remote CRAN/Bioconductor index lookups were unavailable in the sandbox;
dependency checks against the installed libraries passed. The PDF manual and
Windows checks were not run.

## Native correctness and sanitizer checks

### Package floating-conversion and mapping checks

Run the numeric regressions and the prime-sieve R boundary tests against a
package built with UBSan, including `float-cast-overflow`. Ordinary R results
can remain correct despite undefined behavior, and passing testthat assertions
do not establish that a run had no sanitizer diagnostics. Use the isolated
source snapshot and library described above; preserve any existing user
Makevars settings in the temporary file before appending these flags:

```make
PKG_CXXFLAGS += -fsanitize=undefined,float-cast-overflow -fno-sanitize-recover=all
PKG_LIBS += -fsanitize=undefined,float-cast-overflow -fno-sanitize-recover=all
```

```sh
R_MAKEVARS_USER="$validation_root/Makevars.ubsan" MAKEFLAGS=-j4 \
    R CMD INSTALL --preclean --no-multiarch \
    --library="$package_library" "$package_source"
UBSAN_OPTIONS=halt_on_error=1 Rscript --vanilla - \
    "$package_library" "$package_source" <<'RS'
args <- commandArgs(TRUE)
library(RcppAlgos, lib.loc = args[1])
stopifnot(startsWith(normalizePath(getLoadedDLLs()[["RcppAlgos"]][["path"]]),
                    paste0(normalizePath(args[1]), "/")))
files <- c("testGmpConvert.R", "testNumericConstraints.R", "testZeroPartitions.R",
           "testPrimeSieve.R", "testIsPrimeRcpp.R", "testPrimeFactorize.R",
           "testDivisorsRcpp.R", "testPartitionsDesign.R",
           "testPartitionTypeRefactor.R")
for (file in files) {
    testthat::test_file(file.path(args[2], "tests/testthat", file),
                       reporter = "summary", stop_on_failure = TRUE,
                       package = "RcppAlgos", load_package = "installed")
}
RS
```

The original configuration was verified with Apple Clang 17 and R 4.6.1 on
macOS arm64; its focused file list did not include `testPrimeSieve.R`. The
sanitizer runtime linked and loaded without preloading. Do not substitute an
ordinary installed package for the instrumented library.

Before release, and after changes to shared input preparation, run the complete
R suite against that instrumented library in a fresh process:

```sh
UBSAN_OPTIONS=halt_on_error=1 Rscript --vanilla - \
    "$package_library" "$package_source" <<'RS'
args <- commandArgs(TRUE)
package_library <- normalizePath(args[1])
.libPaths(c(package_library, .libPaths()))
library(RcppAlgos)
stopifnot(startsWith(normalizePath(getLoadedDLLs()[["RcppAlgos"]][["path"]]),
                    paste0(package_library, "/")))
set.seed(104729)
testthat::test_dir(file.path(args[2], "tests/testthat"), reporter = "summary",
                   package = "RcppAlgos", load_package = "installed",
                   stop_on_failure = TRUE)
RS
```

Retain the install and test output, including stderr, with the tested source
revision or hashes, R version, architecture, compiler version, standard library
and sanitizer flags. Inspect the actual compilation commands to verify that
the intended compiler and flags were used. A clean run establishes evidence
for that configuration: when investigating a CRAN sanitizer report, also use
the reported compiler and standard-library combination, or the closest
available newer Clang/libc++ pair, and record any remaining differences.

The November 23 CRAN report illustrates why the standard library matters.
The serial prime-sieve wrapper passed the data pointer of a zero-length R
vector to `std::copy` or `std::move`. On this R 4.6.1 host, both `INTEGER()`
and `REAL()` returned the sentinel address `0x1` for those empty vectors;
that address is not aligned for either element type. The local Apple libc++
implementation skipped its memory operation when the element count was zero.
The inspected LLVM 23 libc++ implementation instead reaches
`__builtin_memmove` for that case, exposing the pointer to UBSan checks even
though no elements need copying. Empty results must return before obtaining
and passing the data pointer; empty parallel sections must also skip copying.
An ordinary result assertion can pass on both implementations.

Keep the empty integer and double generation cases in `testPrimeSieve.R` in
the package sanitizer run. The standalone sieve fixtures use native vectors
and do not execute the R allocation and result-copy boundary. A newer Clang
executable alone does not select newer libc++ headers or libraries: check all
three when reproducing this report. Matching a local newer Clang/libc++ pair
still does not reproduce CRAN's Linux architecture and R-devel build exactly.

The numeric regressions cover native mapping and its range errors, including
widths 1024/1025 with source values below `2^53`, `INT64_MIN` source values,
and positive/negative mapping-product overflow. The original native search
runs only when a conservative bound guarantees safe arithmetic; it has no
GMP fallback. Existing GMP counting, ranking, and sampling remain separate.
When changing the search arithmetic, also run `testPartitions*.R`,
`testConstraintsClass.R`, `testCombPermResults.R`, and `testCombPermRank.R`
against the same instrumented library to cover counting, generation,
sampling/ranking, iterators, and parallel dispatch.

The zero-only regressions cover repeated partitions and compositions (including
weak compositions), retaining the requested width and integer/numeric result
type across generation, counting, sampling, ranking, and iterator exhaustion
and random access. They also check the constrained combination/permutation
routes and nearby frequency-based and positive-target cases.

The primality and factorization regressions cover the native/GMP dispatch
boundaries in serial and with two requested workers. The optional
`native-regressions/primality.cpp` checks also exercise the `IsPrime()`
upper-bound guard directly; R-facing calls route large inputs to GMP before
reaching that guard. Native
modular products rely on nonnegative residues below a modulus at most `INT_MAX`,
so their product is below `2^62` and needs no floating-point chunking fallback.

#### Reproducing the empty-result report with newer libc++

The November 23 reproduction used Homebrew LLVM 23.1.5, libc++ version 230105,
R 4.6.1 and macOS arm64. These commands assume that LLVM installation and do
not change the default toolchain. In the temporary Makevars file, retain
required local include/library settings, then use the following compiler and
sanitizer settings instead of the generic flags above:

```make
LLVM_ROOT = /opt/homebrew/opt/llvm
CXX = $(LLVM_ROOT)/bin/clang++ -arch arm64 -std=gnu++20 -stdlib=libc++ -nostdinc++ -isystem $(LLVM_ROOT)/include/c++/v1 -D_LIBCPP_DISABLE_AVAILABILITY
CXXFLAGS = -O1 -g -Wall -pedantic
PKG_CXXFLAGS += -fsanitize=undefined,float-cast-overflow -fno-sanitize-recover=all -fno-omit-frame-pointer
PKG_LIBS += -fsanitize=undefined,float-cast-overflow -fno-sanitize-recover=all -L$(LLVM_ROOT)/lib/c++ -Wl,-rpath,$(LLVM_ROOT)/lib/c++
```

This example matches that host's `R CMD config CXX`, including its selected
GNU++20 mode; it does not change the package's required C++ standard. Adapt the
compiler variable, architecture and paths to the actual R configuration.
`-nostdinc++` plus the explicit include path selects the newer headers, and the
linker path/rpath selects the accompanying library. The availability define
permits this independently supplied libc++ on macOS. Use the isolated install
command above, then inspect the installed library's dependencies:

```sh
/opt/homebrew/opt/llvm/bin/clang++ --version
R CMD config CXX
otool -L "$package_library/RcppAlgos/libs/RcppAlgos.so"
```

The recorded build linked `/opt/homebrew/opt/llvm/lib/c++/libc++.1.dylib` and
LLVM 23's UBSan runtime. Run each empty-result probe in its own R process so
one expected baseline abort does not hide the other cases:

```sh
for probe in \
    'primeSieve(14, 16, nThreads = 1L)' \
    'primeSieve(2147483648, 2147483649, nThreads = 1L)' \
    'primeSieve(31625, 31626, nThreads = 1L)' \
    'primeSieve(4295098368, 4295098389, nThreads = 1L)'
do
    if UBSAN_OPTIONS=halt_on_error=1 Rscript --vanilla - \
        "$package_library" "$probe" <<'RS'
args <- commandArgs(TRUE)
package_library <- normalizePath(args[1])
library(RcppAlgos, lib.loc = package_library)
stopifnot(startsWith(normalizePath(getLoadedDLLs()[["RcppAlgos"]][["path"]]),
                    paste0(package_library, "/")))
print(eval(parse(text = args[2])))
RS
    then
        printf 'Completed: %s\n' "$probe"
    else
        printf 'Failed (inspect the diagnostic): %s\n' "$probe"
    fi
done
```

All four probes with the unpatched `PrimeSieve.cpp` from `bb357654` reproduced
the CRAN diagnostic and terminated with SIGABRT: libc++'s
`constexpr_c_functions.h:227:25` reported a store to misaligned address `0x1`
for `int *` or `double *`. The latter two probes also occur in the existing
prime-sieve tests. With the empty-result guards, all four probes exited
successfully without sanitizer diagnostics. The source snapshots share the
new regression tests; only the baseline production source is unchanged from
`bb357654`. Logs, source hashes, the temporary Makevars and `toolchain.json`
are under `/tmp/rcppalgos-empty-copy-clang23-JxRVtW`.

The complete fixed UBSan R suite finished in 135.86 seconds with 5,673 passing
expectations, no failures, errors, warnings or sanitizer diagnostics, and the
one existing unsupported-multiset-composition skip. The reporting script
subsequently failed while exporting a list column to CSV, after printing the
test summary. The complete text log is retained; the exporter was corrected
to omit list columns. This is a completed test suite, not a clean exit of that
original reporting command.

Both builds emitted the same GMP-header literal-operator deprecation warnings
and a constant integer-to-double conversion warning in `SetUpUtils.cpp`.
The R runtime and dependencies were not rebuilt with sanitizers. This was not
a full `R CMD check` or a run on CRAN's Linux/R-devel configuration.

#### Repeating the comparison with Docker

[R-hub's `clang-ubsan` image](https://r-hub.github.io/containers/) supplies
R-devel, Clang, libc++ and UBSan configuration. Its `latest` tag changes;
retain the image digest and inspect `R CMD config CXX` for the actual compiler,
`-stdlib=libc++` and sanitizer flags. On Apple Silicon, use `linux/amd64` for
the x86_64 comparison; emulation is slower than the native macOS run above.
These instructions follow the [R-hub local workflow](https://r-hub.github.io/containers/local.html).
The isolated-copy recipe below was syntax-checked but has not been executed
locally as written. A separate Docker reproduction using the mounted repository
is documented in the [Clang UBSan guide](check-reproductions/clang-ubsan-reproduction.md),
with retained baseline and hot-fix logs. The [check reproduction index](check-reproductions/README.md)
also links the musl and Valgrind evidence.

With Docker Desktop running, prepare two source copies from the repository
root. Both use the same baseline; the second receives the wrapper fix and its
regressions from the working tree. No checkout or installed host package changes:

```sh
docker_checks=$(mktemp -d /tmp/rcppalgos-docker-XXXXXX)
mkdir "$docker_checks/baseline" "$docker_checks/fixed"
git archive bb357654 | tar -xf - -C "$docker_checks/baseline"
cp -R "$docker_checks/baseline/." "$docker_checks/fixed/"
cp src/PrimeSieve.cpp "$docker_checks/fixed/src/PrimeSieve.cpp"
cp tests/testthat/testPrimeSieve.R "$docker_checks/fixed/tests/testthat/testPrimeSieve.R"
docker pull --platform linux/amd64 ghcr.io/r-hub/containers/clang-ubsan:latest
docker image inspect --format '{{json .RepoDigests}}' \
    ghcr.io/r-hub/containers/clang-ubsan:latest > "$docker_checks/image-digest.txt"
docker run --rm -it --platform linux/amd64 --cpus=2 \
    --mount "type=bind,source=$docker_checks,target=/check" \
    ghcr.io/r-hub/containers/clang-ubsan:latest bash
```

Inside the container, install dependencies, build the unpatched package, and
run the two empty-result cases in separate R processes. Each should report
the misaligned `0x1` diagnostic; inspect the logs rather than treating an
arbitrary nonzero exit as reproduction. The interactive shell stays open:

```sh
R --version > /check/R-version.txt
R CMD config --all > /check/R-config.txt
R CMD config CXX
R -q -e 'pak::pkg_install("deps::/check/fixed", dependencies = TRUE, ask = FALSE)'
mkdir /check/lib-baseline /check/lib-fixed
export UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
MAKEFLAGS=-j2 R CMD INSTALL --preclean --no-multiarch \
    --library=/check/lib-baseline /check/baseline > /check/baseline-build.log 2>&1
Rscript --vanilla -e 'library(RcppAlgos, lib.loc="/check/lib-baseline"); primeSieve(14, 16, nThreads=1L)' \
    > /check/baseline-integer.log 2>&1
Rscript --vanilla -e 'library(RcppAlgos, lib.loc="/check/lib-baseline"); primeSieve(2147483648, 2147483649, nThreads=1L)' \
    > /check/baseline-double.log 2>&1
```

Then build the fixed source and run the full R suite, including the four new
empty/neighboring-result assertions. The following command must succeed and
the log must contain no sanitizer diagnostics:

```sh
MAKEFLAGS=-j2 R CMD INSTALL --preclean --no-multiarch \
    --library=/check/lib-fixed /check/fixed > /check/fixed-build.log 2>&1
Rscript --vanilla - > /check/fixed-tests.log 2>&1 <<'RS'
.libPaths(c("/check/lib-fixed", .libPaths()))
library(RcppAlgos)
stopifnot(startsWith(normalizePath(getLoadedDLLs()[["RcppAlgos"]][["path"]]),
                    "/check/lib-fixed/"))
set.seed(104729)
testthat::test_dir("/check/fixed/tests/testthat", reporter = "summary",
                   package = "RcppAlgos", load_package = "installed",
                   stop_on_failure = TRUE)
RS
```

All logs remain in the host directory printed by `echo "$docker_checks"`
after leaving the container. A clean result here validates this image's
configuration; it does not establish an exact match to CRAN's Fedora build.

### Standalone native fixtures

The standalone fixtures need a C++11 compiler and thread support, but no R
runtime. Compile in a temporary directory. ASan/UBSan and TSan require separate
binaries; do not combine their flags. The following shell helper keeps flags
consistent without changing any production sources:

```sh
native_checks=$(mktemp -d)
check_sanitizers=address,undefined
build_check() {
    check_name="$1"
    shift
    clang++ -std=c++11 -O1 -g -pthread -Wall -Wextra -Wpedantic \
        -fsanitize="$check_sanitizers" -fno-omit-frame-pointer \
        -Iinst/include "$@" -o "$native_checks/$check_name"
}
```

Choose the relevant builds below. All paths refer to the source tree in which
the commands run; for an exact snapshot, first change to that snapshot's root.

```sh
build_check phi .github/development/phi-check.cpp \
    src/Phi.cpp src/Eratosthenes.cpp
build_check phi-parallel .github/development/phi-parallel-check.cpp \
    src/PhiParallel.cpp src/Phi.cpp src/Eratosthenes.cpp
build_check cache .github/development/prime-count-cache-check.cpp \
    src/PiLegendre.cpp src/PhiParallel.cpp src/PiPrime.cpp src/Eratosthenes.cpp
build_check partial-sieve .github/development/partial-sieve-check.cpp \
    src/P2.cpp src/P3.cpp src/Phi.cpp src/Eratosthenes.cpp
build_check methods .github/development/prime-count-methods-check.cpp \
    src/PiMeissel.cpp src/PiLehmer.cpp src/PiLegendre.cpp src/PiAuto.cpp \
    src/PhiParallel.cpp src/P2.cpp src/P3.cpp src/Phi.cpp src/Eratosthenes.cpp
build_check pi-prime .github/development/pi-prime-check.cpp src/PiPrime.cpp
build_check nth-prime .github/development/nth-prime-check.cpp \
    src/PiAuto.cpp src/PiLegendre.cpp src/PiMeissel.cpp src/PiLehmer.cpp \
    src/PiPrime.cpp src/Phi.cpp src/PhiParallel.cpp src/P2.cpp src/P3.cpp \
    src/Eratosthenes.cpp
```

The cache fixture includes `Phi.cpp` directly, the PiPrime fixture includes
`Eratosthenes.cpp`, and the nthPrime fixture includes `NthPrime.cpp`. **Do not
link those included sources a second time.** This exposes private boundaries
without adding test hooks to the package.

Run each selected binary with halt-on-error enabled, including the alternate
Phi/cache modes when relevant:

```sh
ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 "$native_checks/phi"
ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 "$native_checks/phi" --no-cache
ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 "$native_checks/cache" 4
ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 "$native_checks/cache" 4 --allocation-failure
ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 "$native_checks/nth-prime"
```

Other binaries take no required arguments. For race checks, set
`native_checks` to a **new** temporary directory, set `check_sanitizers=thread`,
repeat the selected builds, and run with `TSAN_OPTIONS=halt_on_error=1`.
On the recorded macOS toolchain, `:symbolize=0` suppresses external-symbolizer
warnings without disabling detection. Cache checks accept a worker count;
exercise more than one count when changing concurrency.

| Fixture | Independent evidence and special coverage |
| --- | --- |
| `phi` | Exhaustive partial sieves, inclusion-exclusion, tiny-table boundaries, invalid inputs, cache-disabled behavior, concurrent evaluations |
| `phi-parallel` | General cutoffs versus independent references and serial Phi; shared-table callers; basic `ThreadBatch` lifetimes |
| `cache` | Every populated cell versus independent partial sieves; page boundaries, allocation failure/recovery, concurrent Legendre calls |
| `partial-sieve` | P2/P3 enumeration including repeated factors, roots, table coverage, invalid budgets, concurrent callers and counting identities |
| `methods` | Independent prime sieve, known counts, square/cube/fourth-power neighbors, prepared-table reuse and insufficient coverage |
| `pi-prime` | Inclusive intervals, all sieve kernels, output types/order, synthetic hardware budgets, supported-domain boundaries |
| `nth-prime` | Exact interval updates, forward/backward selection, composite plateaus, multiple bounded windows, fixed budgets and table reuse |

`pi-prime --wide` additionally crosses the billion-position count-window limit.
Use a separate optimized build for that expensive integration check; the normal
fixture deliberately avoids it. Passing known-value tests does not detect data
races; use TSan for that purpose.

`phi-parallel --batch-only` checks callable transfers and exception-safe batch
lifetimes with at most two workers, without running the broader Phi cases.

Validation on November 18, 2026 (macOS arm64, `cd688747`): all 34 native runs
passed under ASan/UBSan and TSan without diagnostics. Temporary fixture-only
budget changes limited execution to two workers. Wider concurrency,
six-worker automatic Lehmer execution, and `pi-prime --wide` were not run;
direct Lehmer and policy-selection checks remained covered.

## Scheduler bounds and worker failures

The preparers verify expected production structure, then create instrumented
copies under the supplied temporary directory. They never modify production
files. A rejected pattern means the fixture must be reviewed against the new
source, not that an unchecked replacement should be forced.

### Phi scheduler and worker exception handling

```sh
phi_checks=$(mktemp -d)
python3 .github/development/prepare-prime-count-schedule-check.py "$phi_checks"
python3 .github/development/prepare-prime-count-thread-check.py "$phi_checks"
build_check schedule -I"$phi_checks" \
    .github/development/prime-count-schedule-check.cpp src/Phi.cpp src/Eratosthenes.cpp
build_check phi-failures -I"$phi_checks" \
    .github/development/prime-count-thread-check.cpp src/Phi.cpp src/Eratosthenes.cpp
ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 "$native_checks/schedule"
ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 "$native_checks/phi-failures" --threads 2
Rscript --vanilla .github/development/prime-count-thread-check.R "$phi_checks/r-bridge"
```

These commands assume the ASan/UBSan helper configuration above. Build a
separate TSan worker-failure binary too. The scheduler substitutes synchronous
workers to verify once-only interval coverage and extreme budgets without
launching hundreds of OS threads; it is not a concurrency test. The failure
fixture uses real workers and gated joins, testing worker exceptions, later
launch failures, exception precedence, scratch lifetimes, and recovery. Both
preparers follow current `PhiParallel.cpp`, `PiLegendre.cpp`, and `ThreadBatch.h`.

### Prime sieve worker exception handling

```sh
sieve_checks=$(mktemp -d)
python3 .github/development/prepare-prime-sieve-thread-check.py "$sieve_checks"
build_check sieve-failures -I"$sieve_checks" \
    .github/development/prime-sieve-thread-check.cpp
ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 "$native_checks/sieve-failures" --threads 2
Rscript --vanilla .github/development/prime-sieve-thread-check.R "$sieve_checks/r-bridge"
```

Also build/run this fixture with TSan separately. Its generated source already
contains the sieve and modified helper; no separate production `.cpp` is linked.
Coverage includes generation and count-only worker failures, partial creation,
join-before-propagation, recovery, and synthetic hardware-sizing guards.

The R bridges compile temporary cpp11 wrappers and check error translation plus
successful subsequent calls. They require installed cpp11/build dependencies.
Native exceptions are propagated only after joining; R APIs must still run on
the calling R thread.

### Package-wide launchers

```sh
package_threads=$(mktemp -d)
python3 .github/development/prepare-package-thread-check.py "$package_threads"
build_check package-failures -Wno-unused-parameter -I"$package_threads" \
    .github/development/package-thread-check.cpp
ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 \
    "$native_checks/package-failures" --threads 2
```

Repeat with the TSan build configuration above. The fixture retains the actual
16 launchers and gates real threads to check failure propagation and scratch
lifetimes; mathematical kernels are stand-ins. The family-specific R tests
above check real native/GMP results and attributes.
Recorded outcomes are in [DEFERRED_ISSUES.md](DEFERRED_ISSUES.md).

## P2 private policy and stream checks

```sh
python3 .github/development/p2-hybrid/production-integration/validate.py \
    /absolute/path/to/new-validation-output
```

The current-source runner snapshots the required sources/headers and runs
ASan/UBSan and TSan checks for independent P2/P3/count identities, the dynamic
queue, selector agreement, actual worker budgets, and private streaming windows.
It uses small retained reference fixtures, not an installed historical package
or the discarded variant-replay framework. See the
[validation README](p2-hybrid/production-integration/README.md) for the output
contract and [P2 findings](p2-hybrid/CONSOLIDATED.md) for policy rationale.

## R method routing and result conversion

```sh
Rscript --vanilla .github/development/prime-count-dispatch-check.R \
    /absolute/path/to/new-dispatch-output
```

This copies the real R wrapper, adapter and conversion sources, but substitutes
sentinel counters. It tests routing, hardware-capped budgets, validation order,
cpp11 translation and integer/numeric conversion. It does not test counting
mathematics or worker safety. The temporary bridge requires cpp11 and the
package's existing GMP build dependency.

## Native registration

When a registered signature changes, run `cpp11::cpp_register()` on an isolated
source copy. Review and retain the generated `src/cpp11.cpp`. The generator also
creates `R/cpp11.R`;
this package uses handwritten R wrappers and intentionally does not track that
file. Preserve any pre-existing local file or edits instead of deleting them
blindly. Update the handwritten wrapper, help, exports and arity checks together.

```sh
Rscript --vanilla - "$package_source" <<'RS'
cpp11::cpp_register(commandArgs(TRUE)[1], quiet = FALSE)
RS
```

Generation in the isolated copy is a verification step, not permission to
replace unrelated working-tree edits. Install and smoke-test the selected
wrapper/registration contents together.

## Performance measurements and the sieve inspector

Use optimized, unsanitized binaries. Keep setup and kernel timing distinct,
verify results, separate first and warmed calls using fresh processes, alternate
variant order, and finish builds/tests before timing. Requested workers may be
reduced; report effective budgets where available. Payload/capacity and process
peak RSS answer different memory questions.

Three small native drivers remain useful:

| Driver | Arguments | Linked sources |
| --- | --- | --- |
| `prime-count-check.cpp` | `n threads repetitions expected_count` | `PiLegendre.cpp PhiParallel.cpp Phi.cpp PiPrime.cpp Eratosthenes.cpp` |
| `prime-count-methods-benchmark.cpp` | `legendre\|meissel\|lehmer n threads repetitions expected_count` | `PiMeissel.cpp PiLehmer.cpp PiLegendre.cpp PhiParallel.cpp P2.cpp P3.cpp Phi.cpp Eratosthenes.cpp` |
| `partial-sieve-benchmark.cpp` | `p2\|p3\|reference\|verify x root_power threads repetitions expected` | `P2.cpp P3.cpp Phi.cpp Eratosthenes.cpp` |

Compile the selected driver from `.github/development/` with those `src/` inputs,
`-std=c++11 -O3 -pthread -Iinst/include`. The first two report whole-call timing;
the partial-sieve driver reports table setup separately. `reference` is a
straightforward serial-Phi P2 baseline, not an optimized external library.

The optional [sieve inspector](prime-sieve-inspector/README.md) creates an
isolated diagnostic package. It measures phases and storage estimates, not
hardware cache misses. Follow its current build recipe and interpret results
using [cache-inspector.md](cache-inspector.md). Retained studies and their limits
are indexed in [README.md](README.md); historical successful checks are evidence
for their recorded snapshots, not a substitute for rerunning the relevant tools.
