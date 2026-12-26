# Changelog

## RcppAlgos 2.10.6

### Bug Fixes

- Prevented integer overflow near `.Machine$integer.max` in
  [`eulerPhiSieve()`](https://jwood000.github.io/RcppAlgos/reference/eulerPhiSieve.md),
  [`primeFactorizeSieve()`](https://jwood000.github.io/RcppAlgos/reference/primeFactorizeSieve.md),
  [`divisorsSieve()`](https://jwood000.github.io/RcppAlgos/reference/divisorsSieve.md),
  and
  [`numDivisorSieve()`](https://jwood000.github.io/RcppAlgos/reference/numDivisorSieve.md),
  including during parallel execution.
- Fixed rounding errors at prime-power endpoints in
  [`eulerPhiSieve()`](https://jwood000.github.io/RcppAlgos/reference/eulerPhiSieve.md)
  and
  [`primeFactorizeSieve()`](https://jwood000.github.io/RcppAlgos/reference/primeFactorizeSieve.md).
  These errors could cause
  [`eulerPhiSieve()`](https://jwood000.github.io/RcppAlgos/reference/eulerPhiSieve.md)
  to return different results for different thread counts.
- Fixed a potential out-of-bounds write in
  [`numDivisorSieve()`](https://jwood000.github.io/RcppAlgos/reference/numDivisorSieve.md)
  and
  [`divisorsSieve()`](https://jwood000.github.io/RcppAlgos/reference/divisorsSieve.md)
  when an interval ends one below a large perfect square.
- Fixed incorrect primality results, incomplete factorizations, and
  missing divisors for certain multiples of 3989 in
  [`isPrimeRcpp()`](https://jwood000.github.io/RcppAlgos/reference/isPrimeRcpp.md),
  [`primeFactorize()`](https://jwood000.github.io/RcppAlgos/reference/primeFactorize.md),
  and
  [`divisorsRcpp()`](https://jwood000.github.io/RcppAlgos/reference/divisorsRcpp.md).
- Fixed handling of integer and logical `NA` values in number-theory
  functions, constraint limits, sampling positions, and iterator
  indices. In particular,
  [`primeFactorize()`](https://jwood000.github.io/RcppAlgos/reference/primeFactorize.md)
  and
  [`divisorsRcpp()`](https://jwood000.github.io/RcppAlgos/reference/divisorsRcpp.md)
  could mistake missing values for `-2^31`. Both functions still accept
  `-2^31` as a double.

### Improvements

- Updated the number-theory help pages and examples to clarify input
  requirements, return types, interval ordering, primality testing, and
  the handling of negative values and zero.

### Performance

- Reduced the time spent building large R lists of prime factors and
  divisors in
  [`primeFactorize()`](https://jwood000.github.io/RcppAlgos/reference/primeFactorize.md),
  [`primeFactorizeSieve()`](https://jwood000.github.io/RcppAlgos/reference/primeFactorizeSieve.md),
  [`divisorsRcpp()`](https://jwood000.github.io/RcppAlgos/reference/divisorsRcpp.md),
  and
  [`divisorsSieve()`](https://jwood000.github.io/RcppAlgos/reference/divisorsSieve.md).
- Sped up
  [`divisorsSieve()`](https://jwood000.github.io/RcppAlgos/reference/divisorsSieve.md)
  for narrow intervals of large integers.
- Sped up primality testing in
  [`isPrimeRcpp()`](https://jwood000.github.io/RcppAlgos/reference/isPrimeRcpp.md)
  and
  [`primeFactorize()`](https://jwood000.github.io/RcppAlgos/reference/primeFactorize.md)
  for values of `n` where `n - 1` has repeated prime factors.
- Sped up divisor generation in
  [`divisorsRcpp()`](https://jwood000.github.io/RcppAlgos/reference/divisorsRcpp.md),
  particularly for prime powers.
- Reduced memory use and improved serial performance in
  [`eulerPhiSieve()`](https://jwood000.github.io/RcppAlgos/reference/eulerPhiSieve.md)
  for intervals starting at 1.

## RcppAlgos 2.10.5

CRAN release: 2026-12-01

### Bug Fixes

- Fixed a compilation failure on musl-based Linux systems caused by a
  `PAGE_SIZE` macro collision in the prime-counting cache.
- Empty `grpSizes` now produce an error instead of crashing
  [`comboGroups()`](https://jwood000.github.io/RcppAlgos/reference/comboGroups.md),
  [`comboGroupsCount()`](https://jwood000.github.io/RcppAlgos/reference/comboGroupsCount.md),
  [`comboGroupsSample()`](https://jwood000.github.io/RcppAlgos/reference/comboGroupsSample.md),
  and
  [`comboGroupsIter()`](https://jwood000.github.io/RcppAlgos/reference/comboGroupsIterator.md)
  ([Issue](https://github.com/jwood000/RcppAlgos/issues/94)
  [\#94](https://github.com/jwood000/RcppAlgos/issues/94)). This also
  eliminates the `-Wfree-nonheap-object` warnings reproduced with GCC
  15.2/C++20 on musl.
- Fixed undefined behavior in
  [`primeSieve()`](https://jwood000.github.io/RcppAlgos/reference/primeSieve.md)
  for intervals containing no primes
  ([Issue](https://github.com/jwood000/RcppAlgos/issues/93)
  [\#93](https://github.com/jwood000/RcppAlgos/issues/93)).
- Fixed uninitialized constraint state in partition and composition
  counting and design paths, detected by Valgrind.
- Fixed empty-input handling in
  [`primeFactorize()`](https://jwood000.github.io/RcppAlgos/reference/primeFactorize.md),
  [`divisorsRcpp()`](https://jwood000.github.io/RcppAlgos/reference/divisorsRcpp.md),
  [`isPrimeRcpp()`](https://jwood000.github.io/RcppAlgos/reference/isPrimeRcpp.md),
  [`expandGrid()`](https://jwood000.github.io/RcppAlgos/reference/expandGrid.md),
  and
  [`expandGridIter()`](https://jwood000.github.io/RcppAlgos/reference/expandGridIterator.md).
- Empty sampling and iterator index vectors now produce clear errors.
- Fixed validation of combination and permutation widths for empty
  logical inputs.
- Fixed `bigz` decoding and prevented unsafe memory access from
  malformed inputs.

## RcppAlgos 2.10.4

CRAN release: 2026-11-23

Includes the changes listed under unreleased version 2.10.3, with
further reductions in package build and check overhead.

### Other

- Reduced test overhead by batching exhaustive multiset comparisons and
  reducing repeated iterator sampling and oversized test workloads,
  while retaining parallel-dispatch and iterator-state checks.
- Removed the Catch-based C++ test harness from package builds and
  removed `testthat` from `LinkingTo`. R tests continue to use
  `testthat` through `Suggests`; direct native regression checks are
  retained as optional development fixtures excluded from package
  distributions.
- Moved `xml2` from `Suggests` to website-only dependencies and removed
  its explicit installation from coverage CI.

## RcppAlgos 2.10.3 (unreleased)

### New Features

- Added `nthPrime(n, nThreads = NULL)` to find the prime at a one-based
  position. The calculation uses at most two whole-range prime counts,
  then reuses the optimized sieve for interval counting and bounded
  final selection. Results are exact throughout the supported range;
  requested threads apply to counting and sieving.
- Added `countOnly = TRUE` to
  [`primeSieve()`](https://jwood000.github.io/RcppAlgos/reference/primeSieve.md)
  for counting primes in an inclusive interval without constructing the
  result vector. The default continues to generate primes, and existing
  positional calls are unchanged.
- Added
  [`primePhi()`](https://jwood000.github.io/RcppAlgos/reference/primePhi.md),
  [`semiPrimeCount()`](https://jwood000.github.io/RcppAlgos/reference/semiPrimeCount.md),
  and
  [`triPrimeCount()`](https://jwood000.github.io/RcppAlgos/reference/triPrimeCount.md)
  for exploring the partial sieve functions used in prime counting. The
  optional cutoff in the product counters excludes an initial set of
  primes; repeated prime factors are included. Each function documents
  its mathematical definition, supported inputs, and memory
  requirements.
- Added `method = "auto"`, `"legendre"`, `"meissel"`, and `"lehmer"` to
  [`primeCount()`](https://jwood000.github.io/RcppAlgos/reference/primeCount.md).
  Explicit choices use the named algorithm for all accepted inputs. The
  new argument follows `nThreads`, preserving existing positional calls.
  The `"auto"` policy uses lookup/sieve counting below 100000, Legendre
  below 1e10, and Meissel for larger inputs, except that inputs of at
  least 1e12 with at least six usable threads select Lehmer. Usable
  threads are the requested count capped by the available hardware.
- Added ranking, sampling, and iterator random access for supported
  multiset partitions, including GMP support for large ranks.
- Added parallel generation of supported multiset partitions. `lower`
  and `upper` now index matching partitions in lexicographical order,
  including equivalent sum/equality calls to
  [`comboGeneral()`](https://jwood000.github.io/RcppAlgos/reference/combinatoricsGeneral.md).
  Previously, supplying `lower` could select ordinary combination
  candidates instead of matching partitions, so existing bounded calls
  may return different results.

### Bug Fixes

- Fixed a division by zero when preparing repeated zero-only partitions
  and compositions. The single all-zero result now retains the requested
  width across generation, counting, sampling, ranking, and iteration.
- Fixed unsafe floating-point-to-integer checks in combinatorial input
  preparation and constraints. Non-finite numeric scalars now reach the
  existing input validation, while large numeric vector elements and
  scaled mean targets are checked without integer casts
  ([Issue](https://github.com/jwood000/RcppAlgos/issues/89)
  [\#89](https://github.com/jwood000/RcppAlgos/issues/89)).
- Fixed rounded spacing and guarded integer overflow in partition
  mapping. Preparation retains the native search and exact integer
  spacing; cases outside a conservative native arithmetic bound,
  overflowing mapping calculations, and unsupported mapped targets now
  produce explicit range errors.
- Fixed generic constrained searches with explicit `lower = 1` to use
  candidate-range semantics consistently. Constrained
  [`permuteGeneral()`](https://jwood000.github.io/RcppAlgos/reference/combinatoricsGeneral.md)
  calls with `lower` supplied filter ordinary permutation ranks; `upper`
  alone continues to cap matching results.
- Fixed partial multiset permutations being treated as full permutations
  when the requested width equals the number of distinct values rather
  than the total multiplicity.
- Fixed out-of-bounds writes when `upper` stops constrained
  distinct-permutation generation within a partition’s permutation
  block.
- Unsupported composition generation and iteration now raise an error
  instead of falling back to algorithms that do not preserve composition
  semantics.
- Fixed handling of empty constrained results, preserving matrix type
  and the additional column requested by `keepResults`. Explicit
  positive bounds for empty supported partition and composition result
  sets now raise an error; constrained permutations retain
  candidate-bound validation.
- Fixed validation of zero-valued `bigz` ranks, bounds, and seeds where
  positive values are required.
- Fixed classification of certain multiset cases where the repeated
  minimum value cannot occur in any result.
- Fixed an out-of-bounds read in
  [`primeSieve()`](https://jwood000.github.io/RcppAlgos/reference/primeSieve.md)
  when the upper bound equals the final precomputed prime, 31627
  ([Issue](https://github.com/jwood000/RcppAlgos/issues/82)
  [\#82](https://github.com/jwood000/RcppAlgos/issues/82)).
- Fixed out-of-bounds bucket scheduling in
  [`primeSieve()`](https://jwood000.github.io/RcppAlgos/reference/primeSieve.md)
  near segment boundaries for large intervals
  ([Issue](https://github.com/jwood000/RcppAlgos/issues/83)
  [\#83](https://github.com/jwood000/RcppAlgos/issues/83)).
- Fixed insufficient base-prime preparation for extended sieve bounds,
  which could cause
  [`primeSieve()`](https://jwood000.github.io/RcppAlgos/reference/primeSieve.md)
  to hang or access memory out of bounds for intervals such as
  `primeSieve(1.5e9, 1.5e9 + 1e5)`
  ([Issue](https://github.com/jwood000/RcppAlgos/issues/84)
  [\#84](https://github.com/jwood000/RcppAlgos/issues/84)).
- Fixed potential R session termination when parallel workers encounter
  errors or threads cannot be started. Failures are now safely reported
  as R errors after active workers finish
  ([Issue](https://github.com/jwood000/RcppAlgos/issues/87)
  [\#87](https://github.com/jwood000/RcppAlgos/issues/87)).

### Improvements

- Corrected the
  [`primeCount()`](https://jwood000.github.io/RcppAlgos/reference/primeCount.md)
  help’s inclusive endpoint, Legendre cutoff, and Phi recurrence, and
  documented the Meissel and Lehmer formulas, threading behavior, exact
  result types, and memory requirements.
- Documented that supported sum/equality permutation calls without
  `lower` generate matching partitions followed by each partition’s
  permutations. Supplying `lower` selects ordinary permutation
  candidates instead. Supported partitions and compositions use
  lexicographical matching-result order.
- Clarified that zeros in permutations are actual elements, unlike
  padding in non-weak compositions.

### Performance

- Reduced allocation overhead in multiset partition and composition
  counting by reusing working storage.
- Known-empty constrained permutation generation and iteration now avoid
  unnecessary candidate searches, including GMP-sized search spaces.
- Improved
  [`primeSieve()`](https://jwood000.github.io/RcppAlgos/reference/primeSieve.md)
  extraction with reusable buffers and avoided marking outside the
  requested interval in the small, medium, and large sieve
  implementations.
- Reduced sieve setup allocation and copying overhead, and simplified
  segment-offset updates by reusing the marking loop’s final offset.

### Other

- Retired the unused large-product chunking fallback and its constants
  from native primality testing. Direct C++ calls to `IsPrime()` now
  reject values above `INT_MAX`; R-facing primality and factorization
  functions retain their existing GMP routing for large inputs.
- Added `testthat` to `LinkingTo`, making it a dependency when building
  the package from source.
- Installed C++ partition/composition ranking and unranking signatures
  now include a `Reps` argument. Direct C++ callers must update their
  calls and function-pointer types and rebuild. The R function
  signatures are unchanged.
- Added a developer-only prime sieve inspector and reproducible
  benchmark materials under `.github/development/`, excluded from
  package distributions.

## RcppAlgos 2.10.2

CRAN release: 2026-10-17

### New Features

- Added exact dynamic-programming counting for multiset partitions and
  compositions, including weak compositions and non-weak compositions
  with zero padding. Large counts use GMP-backed `bigz` arithmetic where
  needed.

### Bug Fixes

- Fixed overflow in large multiset permutation counts. For example,
  `permuteCount(2, 2000, freqs = c(1000, 1000))` now returns the correct
  `bigz` result
  ([Issue](https://github.com/jwood000/RcppAlgos/issues/72)
  [\#72](https://github.com/jwood000/RcppAlgos/issues/72),
  [PR](https://github.com/jwood000/RcppAlgos/pull/74)
  [\#74](https://github.com/jwood000/RcppAlgos/issues/74)).
- Fixed `FUN` being ignored for factor inputs in
  [`comboGeneral()`](https://jwood000.github.io/RcppAlgos/reference/combinatoricsGeneral.md)
  and
  [`permuteGeneral()`](https://jwood000.github.io/RcppAlgos/reference/combinatoricsGeneral.md).
  Factors passed to `FUN` retain their levels and class, including
  ordered-factor status
  ([Issue](https://github.com/jwood000/RcppAlgos/issues/71)
  [\#71](https://github.com/jwood000/RcppAlgos/issues/71),
  [PR](https://github.com/jwood000/RcppAlgos/pull/75)
  [\#75](https://github.com/jwood000/RcppAlgos/issues/75)).
- Fixed incomplete or unsupported generation of certain multiset
  compositions with positive input values. When the minimum input value
  maps internally to zero, it is now correctly treated as an actual part
  rather than zero padding. This also fixes related iterator,
  random-access, ranking, and sampling behavior.

The following five fixes are covered by
[Issue](https://github.com/jwood000/RcppAlgos/issues/70)
[\#70](https://github.com/jwood000/RcppAlgos/issues/70) and
[PR](https://github.com/jwood000/RcppAlgos/pull/73)
[\#73](https://github.com/jwood000/RcppAlgos/issues/73):

- Fixed product constraints involving negative values: explicitly
  supplying `lower = 1` now correctly restricts testing to the requested
  candidate range. Without `lower`, generation searches for the
  requested number of matching results and remains serial, even when
  multiple threads are requested.
- Fixed parallel iterator batches starting from an incorrect position
  when `constraintFun` is supplied without filtering.
- Corrected iterator positioning after oversized batch requests and
  exhaustion reporting for constrained iterators.
- Multi-index access to partition and composition iterators no longer
  alters subsequent traversal.
- Improved handling of non-finite count estimates by switching to
  arbitrary-precision arithmetic. Invalid non-finite numeric arguments
  are rejected before conversion.

### Improvements

- Updated `partition_type` labels returned by design functions to use
  clearer names, such as `DistinctNoZero` and `CompRepZero`. Multiset
  composition designs now distinguish weak and zero-padded cases.
- Multiset partition generation now validates `upper` against the
  computed result count.
- Improved errors for unsupported partition and composition ranking or
  sampling, and for cases with no solution.
- Clarified threading restrictions for special constraints and
  documented calling `startOver()` before reusing an iterator after a
  generation error.
- Improved handling of unsupported multiset compositions. Counting
  remains available where supported, while generation now provides
  clearer errors and guidance about permutation-based alternatives.
- Enhanced `compositionsDesign()` and `partitionsDesign()` diagnostics.
  Unknown counts are now reported as `NA` rather than preventing design
  inspection. Design output also includes additional classification
  metadata, improved GMP count formatting, and `NA` for unavailable
  equation checks.

### Performance

- Replaced enumeration-based multiset partition and composition counting
  with dynamic programming.
- Improved GMP-backed multiset counting with specialized partition and
  composition implementations that reduce intermediate allocation and
  arbitrary-precision arithmetic overhead.
- Reduced intermediate allocation and copying when generating multiset
  partitions and sum-constrained multiset permutations.

## RcppAlgos 2.10.1

CRAN release: 2026-06-08

This is a maintenance release with targeted correctness and portability
fixes.

### Bug Fixes:

- Fixed
  [`compositionsCount()`](https://jwood000.github.io/RcppAlgos/reference/partitionsCount.md)
  for multiset inputs using both `freqs` and `target` when zero is not
  included in the input.

### Improvements:

- Improved startup-time core detection by removing platform-specific
  shell-command fallbacks and using safer fallbacks when physical core
  information is unavailable.
- Simplified repeated-composition successor logic by replacing a suffix
  reversal with direct assignment of the affected entries.

### Other:

- Added linux-arm64 continuous-integration coverage.

## RcppAlgos 2.10.0

CRAN release: 2026-03-08

This release introduces major enhancements to the compositions
framework, including support for distinct and repetition-restricted
compositions, parallel ranking, and performance improvements across
several combinatorial algorithms.

These enhancements integrate fully with the existing counting, ranking,
sampling, and iterator infrastructure, and have been validated for
correctness and consistency across supported combinatorial families.

### New Features:

- Added parallel capabilities to all ranking functions via a new
  `nThreads` argument
  (e.g. [`comboRank()`](https://jwood000.github.io/RcppAlgos/reference/combinatoricsRank.md),
  [`partitionsRank()`](https://jwood000.github.io/RcppAlgos/reference/partitionsRank.md),
  [`compositionsRank()`](https://jwood000.github.io/RcppAlgos/reference/partitionsRank.md)),
  enabling faster ranking of large combinatorial results.

- Implemented a next-lexicographical algorithm for generating **distinct
  integer compositions**, enabling efficient generation of large
  problems such as `compositionsGeneral(50, 8)`.

- Added full support for distinct compositions across the compositional
  framework, including:

  - [`compositionsGeneral()`](https://jwood000.github.io/RcppAlgos/reference/partitionsGeneral.md)
  - [`compositionsSample()`](https://jwood000.github.io/RcppAlgos/reference/partitionsSample.md)
  - [`compositionsRank()`](https://jwood000.github.io/RcppAlgos/reference/partitionsRank.md)
  - [`compositionsIter()`](https://jwood000.github.io/RcppAlgos/reference/partitionsIterator.md)

- Added support for **compositions with repetition subject to a maximum
  part constraint** (“capped compositions”), including weak and non-weak
  cases, with full support for counting, ranking, sampling, and
  iteration.

- Enhanced
  [`permuteCount()`](https://jwood000.github.io/RcppAlgos/reference/combinatoricsCount.md)
  to count permutations of partitions when called with
  `constraintFun = "sum"` and `comparisonFun = "=="`, enabling faster
  counting when problems reduce to partition/composition counting.

### Improvements:

- Added validation at package load time to ensure the loaded shared
  library matches the installed package version, producing a clear error
  message instead of potential crashes caused by stale compiled code.
- Improved handling of certain constrained and ranking cases involving
  singleton inputs.
- Added internal tooling to support partition and composition counting
  workflows.

### Performance:

- Improved performance of ranking and generation algorithms, including
  support for parallel ranking.
- Improved performance and scalability of composition-related
  algorithms, particularly for constrained and distinct composition
  problems.

### Bug Fixes:

- Fixed an issue in
  [`permuteIter()`](https://jwood000.github.io/RcppAlgos/reference/combinatoricsIterator.md)
  affecting cases that reduce to permutations of partitions, which could
  previously produce incorrect iteration results.
- Improved input validation for constraint-based calls, producing
  clearer error messages for invalid inputs.
- Fixed edge-case issues affecting certain partition and composition
  iteration scenarios.

## RcppAlgos 2.9.5

CRAN release: 2026-01-29

### Other:

- Fixed CITATION metadata so it can be read during CRAN incoming checks.
- Corrected a malformed GitHub issue URL and updated redirected/broken
  links.

## RcppAlgos 2.9.4

### Other:

- Replaced non-API use of `ATTRIB` in C++ internals to satisfy CRAN
  checks.
- Improved handling and diagnostics for classed raw-vector inputs
  (e.g. bigz/mpfr).
- Refreshed documentation URLs to current canonical links.

## RcppAlgos 2.9.3

CRAN release: 2025-02-03

### Other:

- Corrected spelling in DESCRIPTION

## RcppAlgos 2.9.2

### Bug Fixes:

- Fixed clang-ASAN issue arising from calling vector::front on empty
  container.

## RcppAlgos 2.9.1

CRAN release: 2025-01-27

### Other:

- Fixed urls

## RcppAlgos 2.9.0

### New Features:

- Added Cartesian product functions: `expandGrid`, `expandGridCount`,
  `expandGridSample`, and `expandGridIter`.

### Bug Fixes:

- Fixed issue in `comboGroup` when groups of size 1 are passed. See
  [Issue](https://github.com/jwood000/RcppAlgos/issues/53)
  [\#53](https://github.com/jwood000/RcppAlgos/issues/53).

## RcppAlgos 2.8.5

CRAN release: 2024-10-11

### Other

- Updated Author field and removed Maintainer field in DESCRIPTION file
  per W.R.E.

### Bug Fixes:

- Fixed LLVM-19 error occurring in libdivide header. See
  [PR](https://github.com/ridiculousfish/libdivide/pull/113)
  [\#113](https://github.com/jwood000/RcppAlgos/issues/113).

## RcppAlgos 2.8.4

### New Features:

- Can now pass integer convertible results to the sample functions for
  the `n` parameter.

### Bug Fixes:

- Fixed bug with iterator when multithreading and exhausting the
  iterator.
- Enforced values being converted to a primitive to be of length 1.

## RcppAlgos 2.8.3

CRAN release: 2023-12-10

### New Features:

- Now the combination and permutation functions are more flexible with
  S3 methods.
- Added `...` to allow for passing additional arguments to `FUN`. For
  example: `comboGeneral(letters, 3, FUN = paste, collapse = ", ")`.

### Bug Fixes:

- Added explicit type conversion to `Rprintf`.

## RcppAlgos 2.8.2

CRAN release: 2023-10-02

### New Features:

- We have added `comboGroupsIter`. This a flexible iterator for
  iterating over partitions of groups. Offers random access, the ability
  to retrieve the next group or the next `n` groups at a time while
  keeping memory low.

## RcppAlgos 2.8.1

CRAN release: 2023-08-14

### Bug Fixes:

- Fixed integer overflow bug when converting vector size to number of
  rows in a matrix. See
  [Issue](https://github.com/jwood000/RcppAlgos/issues/45)
  [\#45](https://github.com/jwood000/RcppAlgos/issues/45).

- Fixed constraint permutation iterator. Before this fix, if a user
  requested a certain number of results such that the
  `std::next_permutation` algorithm was not exhausted, the next
  iteration requested would be nonsensical.

## RcppAlgos 2.8.0

CRAN release: 2023-07-10

### New Features:

- `comboGroups` can now handle groups of different sizes.

## RcppAlgos 2.7.2

CRAN release: 2023-02-11

### Other:

- Using a copy of `gmpxx.h` source in order to easily build on all
  platforms.

## RcppAlgos 2.7.1

CRAN release: 2023-02-06

### Other:

- Updated default C++ specification.

## RcppAlgos 2.7.0

### Other:

- Now using `gmpxx.h` instead of `gmp.h`.

## RcppAlgos 2.6.0

CRAN release: 2022-08-15

### New Features:

- Added integer composition functions: `compositionsCount`,
  `compositionsGeneral`, `compositionsSample`, `compositionsIter`, and
  `compositionsRank`.

## RcppAlgos 2.5.5

### New Features:

- Added ranking functions: `comboRank`, `permuteRank`, and
  `partitionsRank`.

- Added back the ability to interrupt general constraint problems via
  `cpp11::check_user_interrupt()`.

### Other:

- Corrected `if()` conditions comparing
  [`class()`](https://rdrr.io/r/base/class.html) to string. Changed to
  `is.character`.

### Bug Fixes:

- Now checking class of input vector for partition functions.

- Now when `partitionsCount` returns 0, the number of results is zero.
  Before, we were checking for count of partitions to be greater than
  zero, otherwise we would use the standard combinatorial counting
  functions to determine the number of results. This lead to strange
  results with elements not present in the original vector.

- For `partitionsSample`, in cases when we would rely on generating the
  partitions one at a time until there are no more (e.g. with
  `partitionsGeneral`), the number of partitions isn’t calculated. This
  leads to the error: “n exceeds the maximum number of possible
  results”. This is now fixed.

## RcppAlgos 2.5.4

### Other:

- Added missing includes

## RcppAlgos 2.5.3

CRAN release: 2022-03-31

### Other:

- Fixed urls

## RcppAlgos 2.5.2

### Bug Fixes:

- Fixed valgrind memory issue with package `cpp11`. Now using
  `cpp11::stop` instead of `Rf_error` so as to avoid `longjmp` (the root
  cause of the memory issues).

## RcppAlgos 2.5.1

### Bug Fixes:

- Fixed memory issue when the number of results under contraint is less
  than the requested number.

## RcppAlgos 2.5.0

CRAN release: 2022-03-16

### New Features:

- Added partition specific functions: `partionsGeneral`,
  `partitionsCount`, `partitionsIter`, and `partitionsSample`

- `comboIter` and `permuteIter` now work with constraints.

- Dropped `Rcpp` and `RcppThread` as a dependency to reduce compile time
  and binary size. As a result, there is no longer the ability to
  interrupt long running processes. Will investigate in next release.

- We have added the parameter `FUN.VALUE` to `comboGeneral` and
  `permuteGeneral`. It acts as a template for the return value of `FUN`.
  The implementation is modeled after `vapply`.

### Enhancements:

- Improved underlying algorithm for `comboGrid` to be more memory
  efficient.

- Made minor changes to make data types more consistent in `primeCount`
  and `primeSieve`.

### Bug Fixes:

- When `permuteGeneral` is used with multisets and the width is
  maximized, multithreading would fail. This is fixed in 2.5.0.

- Fixed bug in retreiving the nth result in `comboGroup` and
  `comboGroupSample` when the number of results was greater than
  `2^31 - 1` and less than `2^53 - 1`. E.g.
  `comboGroupsSample(27, 9, seed = 4, sampleVec = 1606990240475839)`
  gives incorrect results in the 5th group in prior versions. Now
  fixed!.

### Other:

- In this version we no longer output lexicographical composititions in
  very special circumstances outlined in older documentation using
  `permuteGeneral`. This was done for consistency as we felt that the
  output diverged too much from the general constrained output of
  `permuteGeneral` (See [Output Order with
  permuteGeneral](https://jwood000.github.io/RcppAlgos/articles/CombPermConstraints.html#output-order-with-permutegeneral)).
  Research is in the initial stage that is focused on implementing a new
  family of functions similar to the partition family of functions, but
  for compositions.

## RcppAlgos 2.4.3

CRAN release: 2021-05-30

### Other:

- Fixed urls

## RcppAlgos 2.4.2

### New Features:

- Added function `comboGrid` for efficiently generating the Cartesian
  product where order does not matter.

### Enhancements:

- Refactored code base to reduce binary size

### Other:

- Removed LazyData from DESCRIPTION. Also added `rmarkdown` to Suggests.

## RcppAlgos 2.4.1

CRAN release: 2020-03-24

### Other:

- Fixed urls

## RcppAlgos 2.4.0

### New Features:

- Added `comboIter` and `permuteIter`. These functions return iterators
  for iterating over combinations and permutations. They have a similar
  interface to `comboGeneral` and `permuteGeneral` and currently only
  work with standard combinations and permutations. They do not yet work
  with constraints (This will be the focus of the next release).

- Added “High Performance Benchmarks” and “Combinatorial Iterators in
  RcppAlgos” vignettes

### Enhancements:

- Now able to interrupt general constraint problems (See [Interrupt
  Execution](https://jwood000.github.io/RcppAlgos/articles/CombPermConstraints.html#safely-interrupt-execution-with-cpp11check_user_interrupt))

### Bug Fixes:

- In 2.3.5 and 2.3.6, we mistakenly allowed a `constraintFun` to be
  applied to a logical vector which was crashing R. We have corrected
  this in 2.4.0.

- Changed the data type for sizing the index matrix in `permuteGeneral`.
  Originally, we were using `int` and when the output was large enough,
  it was causing an integer overflow thus causing the index matrix to be
  improperly sized. We have since changed the data type to the
  recommended `std::size_t` (See [Is there a max array length limit in
  C++?](https://stackoverflow.com/q/216259/4408538))

## RcppAlgos 2.3.6

CRAN release: 2020-01-29

### Bug Fixes:

- Fixed bug associated with integer vectors, multisets, and constraints.
  See [Issue](https://github.com/jwood000/RcppAlgos/issues/12)
  [\#12](https://github.com/jwood000/RcppAlgos/issues/12) for more
  information.

## RcppAlgos 2.3.5

CRAN release: 2020-01-26

### New Features:

- Added `comboGroups`, `comboGroupsCount`, and `comboGroupsSample`.
  These functions deal with partitioning a vector/set into groups of
  equal size. See [Combinations in R by
  Groups](https://stackoverflow.com/q/57732672/4408538Create). See the
  related integer sequences A025035-A025042 at <https://oeis.org> (E.g.
  <https://oeis.org/A025036A025036> for Number of partitions of
  `(1, 2, ..., 4n)` into sets of size 4.)

- Added vignettes (First version with vignettes)

- Added website via the excellent package `pkgdown`

- Now using C++11 instead of C++14. See
  [Issue](https://github.com/jwood000/RcppAlgos/issues/10)
  [\#10](https://github.com/jwood000/RcppAlgos/issues/10) for more
  information.

### Enhancements:

- Extended general partitions algorithm to multisets. E.g.
  `comboGeneral(10, 8, freqs = rep(1:5, 2), constraintFun = "sum", comparisonFun = "==", limitConstraints = 55)`

- Improved constraint algorithm for the general case.

- Added support for complex and raw types for all combinatorial
  functions.

- Improved permutation algorithm for all cases (I.e. no rep, with rep,
  and with multisets).

- Added loop unrolling to prime sieve algorithm for improved efficiency.

### Bug Fixes:

- Corrected checks for total number of partitions and assignment of
  number of rows when `upper` is applied in `{combo|permute}General`.
  See [Issue](https://github.com/jwood000/RcppAlgos/issues/9)
  [\#9](https://github.com/jwood000/RcppAlgos/issues/9) for more
  information.

- `permuteGeneral` no longer alters source vector. See
  [Issue](https://github.com/jwood000/RcppAlgos/issues/11)
  [\#11](https://github.com/jwood000/RcppAlgos/issues/11) for more
  information.

## RcppAlgos 2.3.4

CRAN release: 2019-07-03

- Fixed clang/gcc-ASAN and valgrind issues in `2.3.3`. These issues were
  arising from finding the first vector to meet the criteria in
  PartitionRep/Distinct. We also found further issues in the standard
  functions when the length of the partition was 2. The algorithm would
  eventually try and access an element of a vector at index -1. These
  fixes were confirmed by successful Rdevel CMD check under
  ‘r-devel-ubsan-clang’ via docker using the advice found here:
  <https://knausb.github.io/2017/06/reproducing-a-clang-ubsan-issue/>
  and
  [http://dirk.eddelbuettel.com/code/sanitizers.html](http://dirk.eddelbuettel.com/code/sanitizers.md).

## RcppAlgos 2.3.3

CRAN release: 2019-06-30

- Fixed clang-UBSAN issue in `2.3.2`. It was caused by populating a
  vector of ints with values larger than `2^31 - 1`.

- Added optimized algorithm to `{combo|permute}General` when
  `constraintFun = "sum"`, `comparisonFun = "=="`, and the vector passed
  has a special form. This problem is a special case of the subset sum
  problem.

- Using `std::vector` and `push_back` member function instead of
  pre-allocating matrix when constraint is applied in
  `{combo|permute}General`. This alleviates the need to guess the upper
  limit and subsequently subset as only elements that meet the
  constraints are added.

- Fixed error in `PollardRho.cpp` when number passed had factors close
  to the limit in the predefined lookup table
  (i.e. `constexpr int64_t FirstOmittedPrime = 3989`)

## RcppAlgos 2.3.2

CRAN release: 2019-04-14

- Fixed clang-UBSAN issue in `2.3.1`. It was caused by casting extremely
  large values to `int64_t`.

- Corrected handling of small values in `PrimeSieveBig`.

## RcppAlgos 2.3.1

CRAN release: 2019-03-21

- Explicitly casted to double for sqrt to silence Solaris

- Corrected handling of `NaNs`

## RcppAlgos 2.3.0

CRAN release: 2019-03-17

- All functions now have parallel capabilities via `RcppThread`.

- Utilizes `RMatrix.h` from `RcppParallel` for thread safe matrix class.

- Major overhaul of primeSieve for large primes.

- Added `stdThreadMax` for obtaining the number of threads available on
  a machine

## RcppAlgos 2.2.0

CRAN release: 2018-09-14

- Disabled `Parallel` argument as it was causing unpredictable errors on
  certain platforms. Research is ongoing to correct this for use in
  future versions. The development version will retain this feature.

- Corrected `UBSAN` error that caused by filling a vector of integers
  with numbers larger than `2^31 - 1`.

## RcppAlgos 2.1.0

CRAN release: 2018-09-11

- Added argument `Parallel` to general and sampling functions for
  increased gains in efficiency.

  - `comboGeneral(30, 10, Parallel = TRUE)`

  - `permuteGeneral(12, 7, TRUE, constraintFun = "sum", Parallel = TRUE)`

- Logical class is now preserved in combinatorial functions

- Added gmp support to combinatorial functions. Now, one can accurately
  and quickly work with combinations/permutations of large vectors
  *E.g.*:

  - `comboSample(runif(10000), 100, n = 10, seed = 42, Parallel = TRUE)`

  - `permuteGeneral(factor(state.name), 20, lower = 1e15, upper = 1e15 + 1000)`

- Added `FUN` argument to all combinatorial functions. Allows user to
  pass custom functions to be applied to combinations/permutations.

## RcppAlgos 2.0.3

CRAN release: 2018-06-30

- Corrected clang `UBSAN` error identified by two different unit tests.
  In both situations, the problem was occurring as a result of
  populating a vector of integers with values from a vector of doubles
  that contained a NaN (Not-a-Number). Most information was obtained
  from Brian J. Knaus’s blog titled : “Reproducing a clang-UBSAN issue”
  (<https://knausb.github.io/2017/06/reproducing-a-clang-ubsan-issue/>)

## RcppAlgos 2.0.2

CRAN release: 2018-06-14

- Corrected divide by zero in `divisorsRcpp` unit test.

## RcppAlgos 2.0.1

CRAN release: 2018-06-10

- Corrected spelling in `DESCRIPTION`

## RcppAlgos 2.0.0

- Changed max value and explicitly casted a few values to `int64_t` in
  PollardRho.cpp for efficiency while still maintaining accuracy from
  `2^60` to `2^62` (`isPrimeRcpp` is roughly 10% faster now).

- Updated core permutation algorithm for greater efficiency and
  generality

- Added capability of generating specific combinations/permutations

- Changed arguments to `comboGeneral/permuteGeneral`. `rowCap` is now
  `upper`.

- Added `comboSample`, `permuteSample`, `comboCount`, and `permuteCount`

- Fixed bug with `numDivisorSieve` and `divisorSieve` when the lower
  bound was greater than 1 and less than the `sqrt` of the upper bound.
  In the previous version, the numbers in this range would have
  duplicated values/counts.

- Increased efficiency of `numDivisorSieve` by a factor of 2.

- Updated unit tests for greater coverage. See the function
  `package_coverage` from the package `covr`.

## RcppAlgos 1.0.1

CRAN release: 2018-03-10

- Corrected precision limits in documentation from `2^64` to `2^63`.

- Changed const type in `PollardRho.cpp` from `int64_t` to `double` to
  correct “UndefinedBehaviorSanitizer”

- Changed examples in `primeFactorizeSieve` to reduce check time

- Added `RcppAlgos-package` man file.

## RcppAlgos 1.0.0

CRAN release: 2018-03-07

- Added the following functions: `primeFactorize` (vectorized pollard
  rho factorization), `divisorsRcpp` (vectorized factoring (complete)),
  `isPrimeRcpp` (vectorized primality testing using Miller-Rabin
  algorithm), & `primeCount` (based on the primecount algorithm by Kim
  Walisch)

- Completely revamped the `primeSieve` function. It is now a segmented
  sieve of Eratosthenes with wheel factorization based on primesieve by
  Kim Walisch.

- Renamed `divisorsList` to `divisorsSieve` (reason for the major
  version update to `1.0.0`)

- Renamed `primeFactorizationList` to `primeFactorizeSieve`

- Made the sieving functions more flexible. They are now able to
  generate results over a range and can also produce named objects.

- All number theoretic functions have been made more efficient. Some
  make use of the fast integer division library `libdivide` by
  ridiculousfish.

## RcppAlgos 0.2.5

CRAN release: 2018-01-04

- Added unit tests.

- Removed unnecessary files.

- Fixed bug in primeSieve that occurred when a number with a decimal was
  passed (e.g. 2.01).

- Adjusted accepted lower bound for `numDivisorSieve`, `eulerPhiSieve`,
  `divisorsList`, `primeSieve`, and `primeFactorizationList`.

- Fixed bug when non-unique elements are present with factors.

## RcppAlgos 0.2.4

CRAN release: 2017-12-18

- Fixed bug that occurs when non-unique elements are present for
  combinations with replacement.

## RcppAlgos 0.2.3

- Fixed segmentation fault error highlighted by valgrind check in
  version `0.2.2`.

- Updated `DESCRIPTION` file.

## RcppAlgos 0.2.2

CRAN release: 2017-12-15

- Fixed bug in constraint functions that occurred when `m = 1` and the
  constraint limit was equal to the last element in `v`. It was
  returning a 2x1 matrix with the same value twice. It is now correctly
  returning a 1x1 matrix with the correct value 1 time.

- Reorganized source code such that all utility functions for the
  combinatoric functions are now in their own file. Additionally added
  header for this file.

- All combinatoric functions can now utilize the rowCap argument.
  Before, rowCap only applied to the combinatorial functions with
  constraints.

- `comboGeneral` can now find all combinations of multisets.

- Both `comboGeneral` and `permuteGeneral` can utilize the argument `m`
  when dealing with multisets. Before, `permuteGeneral` would simply
  return all permutations of a multiset. Now you can specify the lengths
  of the output.

## RcppAlgos 0.2.1

CRAN release: 2017-11-29

- Fixed bug that would occur in two edge cases involving the constraint
  functions.

- Slightly modified formatting for `primeSieve.Rd`

## RcppAlgos 0.2.0

CRAN release: 2017-11-28

- Updated combination algorithms. They are now more than twice as fast.

- Updated constraint functions so that memory access is always within
  container bounds

- Consolidated redundant code for outputting different `Rcpp` types
  (e.g. `IntegerMatrix`, `CharacterMatrix`, etc.) via a templated
  approach.

- Added the function permuteGeneral that is analogous to comboGeneral
  only instead of combinations, it gives all permutations. It has an
  additional argument (i.e. ‘freqs’) that is used to generate
  permutations of multisets.

- All combinatoric functions now support factor types.

## RcppAlgos 0.1.2

CRAN release: 2017-11-03

- Corrected minor typo in `README` file.

- Fixed minor error regarding explicitly comparing variables to large
  numbers that are typed out. Simply adding a decimal along with a zero
  remedies the situation.

## RcppAlgos 0.1.1

CRAN release: 2017-11-03

- Improved `ComboConstraint` function by removing unnecessary
  subsetting.

- Improved `PrimeSieve` internal `C++` algorithm.

- Corrected the errors with respect to the math functions in `C++`.
  Explicitly overloaded the parameters of these functions by casting
  them to the `double` type.

## RcppAlgos 0.1.0

CRAN release: 2017-10-26

- Initial Release
