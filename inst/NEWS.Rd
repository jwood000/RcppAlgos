\name{NEWS}
\title{News for Package \pkg{RcppAlgos}}

\section{Changes in RcppAlgos version 2.10.6}{

    \subsection{Bug Fixes}{
        \itemize{
          \item Prevented integer overflow near \code{.Machine$integer.max} in \code{eulerPhiSieve()}, \code{primeFactorizeSieve()}, \code{divisorsSieve()}, and \code{numDivisorSieve()}, including during parallel execution.
          \item Fixed rounding errors at prime-power endpoints in \code{eulerPhiSieve()} and \code{primeFactorizeSieve()}. These errors could cause \code{eulerPhiSieve()} to return different results for different thread counts.
          \item Fixed a potential out-of-bounds write in \code{numDivisorSieve()} and \code{divisorsSieve()} when an interval ends one below a large perfect square.
          \item Fixed incorrect primality results, incomplete factorizations, and missing divisors for certain multiples of 3989 in \code{isPrimeRcpp()}, \code{primeFactorize()}, and \code{divisorsRcpp()}.
          \item Fixed handling of integer and logical \code{NA} values in number-theory functions, constraint limits, sampling positions, and iterator indices. In particular, \code{primeFactorize()} and \code{divisorsRcpp()} could mistake missing values for \code{-2^31}. Both functions still accept \code{-2^31} as a double.
        }
    }

    \subsection{Improvements}{
        \itemize{
          \item Updated the number-theory help pages and examples to clarify input requirements, return types, interval ordering, primality testing, and the handling of negative values and zero.
        }
    }

    \subsection{Performance}{
        \itemize{
          \item Reduced the time spent building large R lists of prime factors and divisors in \code{primeFactorize()}, \code{primeFactorizeSieve()}, \code{divisorsRcpp()}, and \code{divisorsSieve()}.
          \item Sped up \code{divisorsSieve()} for narrow intervals of large integers.
          \item Sped up primality testing in \code{isPrimeRcpp()} and \code{primeFactorize()} for values of \code{n} where \code{n - 1} has repeated prime factors.
          \item Sped up divisor generation in \code{divisorsRcpp()}, particularly for prime powers.
          \item Reduced memory use and improved serial performance in \code{eulerPhiSieve()} for intervals starting at 1.
        }
    }
}

\section{Changes in RcppAlgos version 2.10.5}{

    \subsection{Bug Fixes}{
        \itemize{
          \item Fixed a compilation failure on musl-based Linux systems caused by a \code{PAGE_SIZE} macro collision in the prime-counting cache.
          \item Empty \code{grpSizes} now produce an error instead of crashing \code{comboGroups()}, \code{comboGroupsCount()}, \code{comboGroupsSample()}, and \code{comboGroupsIter()} (\href{https://github.com/jwood000/RcppAlgos/issues/94}{Issue #94}). This also eliminates the \code{-Wfree-nonheap-object} warnings reproduced with GCC 15.2/C++20 on musl.
          \item Fixed undefined behavior in \code{primeSieve()} for intervals containing no primes (\href{https://github.com/jwood000/RcppAlgos/issues/93}{Issue #93}).
          \item Fixed uninitialized constraint state in partition and composition counting and design paths, detected by Valgrind.
          \item Fixed empty-input handling in \code{primeFactorize()}, \code{divisorsRcpp()}, \code{isPrimeRcpp()}, \code{expandGrid()}, and \code{expandGridIter()}.
          \item Empty sampling and iterator index vectors now produce clear errors.
          \item Fixed validation of combination and permutation widths for empty logical inputs.
          \item Fixed \code{bigz} decoding and prevented unsafe memory access from malformed inputs.
        }
    }
}

\section{Changes in RcppAlgos version 2.10.4 (Release date: 2026-11-23)}{

    Includes the changes listed under unreleased version 2.10.3, with further reductions in package build and check overhead.

    \subsection{Other}{
        \itemize{
          \item Reduced test overhead by batching exhaustive multiset comparisons and reducing repeated iterator sampling and oversized test workloads, while retaining parallel-dispatch and iterator-state checks.
          \item Removed the Catch-based C++ test harness from package builds and removed \code{testthat} from \code{LinkingTo}. R tests continue to use \code{testthat} through \code{Suggests}; direct native regression checks are retained as optional development fixtures excluded from package distributions.
          \item Moved \code{xml2} from \code{Suggests} to website-only dependencies and removed its explicit installation from coverage CI.
        }
    }
}

\section{Changes in RcppAlgos version 2.10.3 (Release date: Never Released)}{

    \subsection{New Features}{
        \itemize{
          \item Added \code{nthPrime(n, nThreads = NULL)} to find the prime at a one-based position. The calculation uses at most two whole-range prime counts, then reuses the optimized sieve for interval counting and bounded final selection. Results are exact throughout the supported range; requested threads apply to counting and sieving.
          \item Added \code{countOnly = TRUE} to \code{primeSieve()} for counting primes in an inclusive interval without constructing the result vector. The default continues to generate primes, and existing positional calls are unchanged.
          \item Added \code{primePhi()}, \code{semiPrimeCount()}, and \code{triPrimeCount()} for exploring the partial sieve functions used in prime counting. The optional cutoff in the product counters excludes an initial set of primes; repeated prime factors are included. Each function documents its mathematical definition, supported inputs, and memory requirements.
          \item Added \code{method = "auto"}, \code{"legendre"}, \code{"meissel"}, and \code{"lehmer"} to \code{primeCount()}. Explicit choices use the named algorithm for all accepted inputs. The new argument follows \code{nThreads}, preserving existing positional calls. The \code{"auto"} policy uses lookup/sieve counting below 100000, Legendre below 1e10, and Meissel for larger inputs, except that inputs of at least 1e12 with at least six usable threads select Lehmer. Usable threads are the requested count capped by the available hardware.
          \item Added ranking, sampling, and iterator random access for supported multiset partitions, including GMP support for large ranks.
          \item Added parallel generation of supported multiset partitions. \code{lower} and \code{upper} now index matching partitions in lexicographical order, including equivalent sum/equality calls to \code{comboGeneral()}. Previously, supplying \code{lower} could select ordinary combination candidates instead of matching partitions, so existing bounded calls may return different results.
        }
    }

    \subsection{Bug Fixes}{
        \itemize{
          \item Fixed a division by zero when preparing repeated zero-only partitions and compositions. The single all-zero result now retains the requested width across generation, counting, sampling, ranking, and iteration.
          \item Fixed unsafe floating-point-to-integer checks in combinatorial input preparation and constraints. Non-finite numeric scalars now reach the existing input validation, while large numeric vector elements and scaled mean targets are checked without integer casts (\href{https://github.com/jwood000/RcppAlgos/issues/89}{Issue #89}).
          \item Fixed rounded spacing and guarded integer overflow in partition mapping. Preparation retains the native search and exact integer spacing; cases outside a conservative native arithmetic bound, overflowing mapping calculations, and unsupported mapped targets now produce explicit range errors.
          \item Fixed generic constrained searches with explicit \code{lower = 1} to use candidate-range semantics consistently. Constrained \code{permuteGeneral()} calls with \code{lower} supplied filter ordinary permutation ranks; \code{upper} alone continues to cap matching results.
          \item Fixed partial multiset permutations being treated as full permutations when the requested width equals the number of distinct values rather than the total multiplicity.
          \item Fixed out-of-bounds writes when \code{upper} stops constrained distinct-permutation generation within a partition's permutation block.
          \item Unsupported composition generation and iteration now raise an error instead of falling back to algorithms that do not preserve composition semantics.
          \item Fixed handling of empty constrained results, preserving matrix type and the additional column requested by \code{keepResults}. Explicit positive bounds for empty supported partition and composition result sets now raise an error; constrained permutations retain candidate-bound validation.
          \item Fixed validation of zero-valued \code{bigz} ranks, bounds, and seeds where positive values are required.
          \item Fixed classification of certain multiset cases where the repeated minimum value cannot occur in any result.
          \item Fixed an out-of-bounds read in \code{primeSieve()} when the upper bound equals the final precomputed prime, 31627 (\href{https://github.com/jwood000/RcppAlgos/issues/82}{Issue #82}).
          \item Fixed out-of-bounds bucket scheduling in \code{primeSieve()} near segment boundaries for large intervals (\href{https://github.com/jwood000/RcppAlgos/issues/83}{Issue #83}).
          \item Fixed insufficient base-prime preparation for extended sieve bounds, which could cause \code{primeSieve()} to hang or access memory out of bounds for intervals such as \code{primeSieve(1.5e9, 1.5e9 + 1e5)} (\href{https://github.com/jwood000/RcppAlgos/issues/84}{Issue #84}).
          \item Fixed potential R session termination when parallel workers encounter errors or threads cannot be started. Failures are now safely reported as R errors after active workers finish (\href{https://github.com/jwood000/RcppAlgos/issues/87}{Issue #87}).
        }
    }

    \subsection{Improvements}{
        \itemize{
          \item Corrected the \code{primeCount()} help's inclusive endpoint, Legendre cutoff, and Phi recurrence, and documented the Meissel and Lehmer formulas, threading behavior, exact result types, and memory requirements.
          \item Documented that supported sum/equality permutation calls without \code{lower} generate matching partitions followed by each partition's permutations. Supplying \code{lower} selects ordinary permutation candidates instead. Supported partitions and compositions use lexicographical matching-result order.
          \item Clarified that zeros in permutations are actual elements, unlike padding in non-weak compositions.
        }
    }

    \subsection{Performance}{
        \itemize{
          \item Reduced allocation overhead in multiset partition and composition counting by reusing working storage.
          \item Known-empty constrained permutation generation and iteration now avoid unnecessary candidate searches, including GMP-sized search spaces.
          \item Improved \code{primeSieve()} extraction with reusable buffers and avoided marking outside the requested interval in the small, medium, and large sieve implementations.
          \item Reduced sieve setup allocation and copying overhead, and simplified segment-offset updates by reusing the marking loop's final offset.
        }
    }

    \subsection{Other}{
        \itemize{
          \item Retired the unused large-product chunking fallback and its constants from native primality testing. Direct C++ calls to \code{IsPrime()} now reject values above \code{INT_MAX}; R-facing primality and factorization functions retain their existing GMP routing for large inputs.
          \item Added \code{testthat} to \code{LinkingTo}, making it a dependency when building the package from source.
          \item Installed C++ partition/composition ranking and unranking signatures now include a \code{Reps} argument. Direct C++ callers must update their calls and function-pointer types and rebuild. The R function signatures are unchanged.
          \item Added a developer-only prime sieve inspector and reproducible benchmark materials under \file{.github/development/}, excluded from package distributions.
        }
    }
}

\section{Changes in RcppAlgos version 2.10.2 (Release date: 2026-10-17)}{

    \subsection{New Features}{
        \itemize{
          \item Added exact dynamic-programming counting for multiset partitions and compositions, including weak compositions and non-weak compositions with zero padding. Large counts use GMP-backed \code{bigz} arithmetic where needed.
        }
    }

    \subsection{Bug Fixes}{
        \itemize{
          \item Fixed overflow in large multiset permutation counts. For example, \code{permuteCount(2, 2000, freqs = c(1000, 1000))} now returns the correct \code{bigz} result (\href{https://github.com/jwood000/RcppAlgos/issues/72}{Issue #72}, \href{https://github.com/jwood000/RcppAlgos/pull/74}{PR #74}).
          \item Fixed \code{FUN} being ignored for factor inputs in \code{comboGeneral()} and \code{permuteGeneral()}. Factors passed to \code{FUN} retain their levels and class, including ordered-factor status (\href{https://github.com/jwood000/RcppAlgos/issues/71}{Issue #71}, \href{https://github.com/jwood000/RcppAlgos/pull/75}{PR #75}).
          \item Fixed incomplete or unsupported generation of certain multiset compositions with positive input values. When the minimum input value maps internally to zero, it is now correctly treated as an actual part rather than zero padding. This also fixes related iterator, random-access, ranking, and sampling behavior.
        }
    }

    \subsection{Additional Bug Fixes}{
        The following five fixes are covered by \href{https://github.com/jwood000/RcppAlgos/issues/70}{Issue #70} and \href{https://github.com/jwood000/RcppAlgos/pull/73}{PR #73}:

        \itemize{
          \item Fixed product constraints involving negative values: explicitly supplying \code{lower = 1} now correctly restricts testing to the requested candidate range. Without \code{lower}, generation searches for the requested number of matching results and remains serial, even when multiple threads are requested.
          \item Fixed parallel iterator batches starting from an incorrect position when \code{constraintFun} is supplied without filtering.
          \item Corrected iterator positioning after oversized batch requests and exhaustion reporting for constrained iterators.
          \item Multi-index access to partition and composition iterators no longer alters subsequent traversal.
          \item Improved handling of non-finite count estimates by switching to arbitrary-precision arithmetic. Invalid non-finite numeric arguments are rejected before conversion.
        }
    }

    \subsection{Improvements}{
        \itemize{
          \item Updated \code{partition_type} labels returned by design functions to use clearer names, such as \code{DistinctNoZero} and \code{CompRepZero}. Multiset composition designs now distinguish weak and zero-padded cases.
          \item Multiset partition generation now validates \code{upper} against the computed result count.
          \item Improved errors for unsupported partition and composition ranking or sampling, and for cases with no solution.
          \item Clarified threading restrictions for special constraints and documented calling \code{startOver()} before reusing an iterator after a generation error.
          \item Improved handling of unsupported multiset compositions. Counting remains available where supported, while generation now provides clearer errors and guidance about permutation-based alternatives.
          \item Enhanced \code{compositionsDesign()} and \code{partitionsDesign()} diagnostics. Unknown counts are now reported as \code{NA} rather than preventing design inspection. Design output also includes additional classification metadata, improved GMP count formatting, and \code{NA} for unavailable equation checks.
        }
    }

    \subsection{Performance}{
        \itemize{
          \item Replaced enumeration-based multiset partition and composition counting with dynamic programming.
          \item Improved GMP-backed multiset counting with specialized partition and composition implementations that reduce intermediate allocation and arbitrary-precision arithmetic overhead.
          \item Reduced intermediate allocation and copying when generating multiset partitions and sum-constrained multiset permutations.
        }
    }
}

\section{Changes in RcppAlgos version 2.10.1 (Release date: 2026-06-08)}{

    This is a maintenance release with targeted correctness and portability fixes.

    \subsection{Bug Fixes}{
        \itemize{
          \item Fixed \code{compositionsCount()} for multiset inputs using both \code{freqs} and \code{target} when zero is not included in the input.
        }
    }

    \subsection{Improvements}{
        \itemize{
          \item Improved startup-time core detection by removing platform-specific shell-command fallbacks and using safer fallbacks when physical core information is unavailable.
          \item Simplified repeated-composition successor logic by replacing a suffix reversal with direct assignment of the affected entries.
        }
    }

    \subsection{Other}{
        \itemize{
          \item Added linux-arm64 continuous-integration coverage.
        }
    }
}

\section{Changes in RcppAlgos version 2.10.0 (Release date: 2026-03-08)}{
    This release introduces major enhancements to the compositions framework, including support for distinct and repetition-restricted compositions, parallel ranking, and performance improvements across several combinatorial algorithms.

    These enhancements integrate fully with the existing counting, ranking, sampling, and iterator infrastructure, and have been validated for correctness and consistency across supported combinatorial families.

    \subsection{New Features}{
        \itemize{
            \item Added parallel capabilities to all ranking functions via the new \code{nThreads} argument (e.g. \code{comboRank()}, \code{partitionsRank()}, \code{compositionsRank()}), enabling faster ranking of large combinatorial results.
            \item Implemented a next-lexicographical algorithm for generating distinct integer compositions, enabling efficient generation of large problems such as \code{compositionsGeneral(50, 8)}.
            \item Added full support for distinct compositions across the compositional framework, including \code{compositionsGeneral()}, \code{compositionsSample()}, \code{compositionsRank()}, and \code{compositionsIter()}.
            \item Added support for compositions with repetition subject to a maximum part constraint ("capped compositions"), including weak and non-weak cases, with full support for counting, ranking, sampling, and iteration.
            \item Enhanced \code{permuteCount()} to count permutations of partitions when called with \code{constraintFun = "sum"} and \code{comparisonFun = "=="}, enabling faster counting when problems reduce to partition/composition counting.
        }
    }

    \subsection{Improvements}{
        \itemize{
            \item Added validation at package load time to ensure the loaded shared library matches the installed package version, producing a clear error message instead of potential crashes caused by stale compiled code.
            \item Improved handling of certain constrained and ranking cases involving singleton inputs.
            \item Added internal tooling to support partition and composition counting workflows.
        }
    }

    \subsection{Performance}{
        \itemize{
            \item Improved performance of ranking and generation algorithms, including support for parallel ranking.
            \item Improved performance and scalability of composition-related algorithms, particularly for constrained and distinct composition problems.
        }
    }

    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed an issue in \code{permuteIter()} affecting cases that reduce to permutations of partitions, which could previously produce incorrect iteration results.
            \item Improved input validation for constraint-based calls, producing clearer error messages for invalid inputs.
            \item Fixed edge-case issues affecting certain partition and composition iteration scenarios.
        }
    }
}

\section{Changes in RcppAlgos version 2.9.5 (Release date: 2026-01-29)}{
    \subsection{Other}{
        \itemize{
            \item Fixed CITATION metadata so it can be read during CRAN incoming checks.
            \item Corrected a malformed GitHub issue URL and updated redirected/broken links.
        }
    }
}

\section{Changes in RcppAlgos version 2.9.4 (Release date: Never Released)}{
    \subsection{Other}{
        \itemize{
            \item Replaced non-API use of \code{ATTRIB} in C++ internals to satisfy CRAN checks.
            \item Improved handling and diagnostics for classed raw-vector inputs (e.g. bigz/mpfr).
            \item Refreshed documentation URLs to current canonical links.
        }
    }
}

\section{Changes in RcppAlgos version 2.9.3 (Release date: 2025-02-03)}{
    \subsection{Other}{
        \itemize{
            \item Corrected spelling in DESCRIPTION
        }
    }
}

\section{Changes in RcppAlgos version 2.9.2 (Release date: Never Released)}{
    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed clang-ASAN issue arising from calling vector::front on empty container.
        }
    }
}

\section{Changes in RcppAlgos version 2.9.1 (Release date: 2025-01-27)}{
    \subsection{Other}{
        \itemize{
            \item Fixed urls
        }
    }
}

\section{Changes in RcppAlgos version 2.9.0 (Release date: Never Released)}{
    \subsection{New Features}{
        \itemize{
            \item Added Cartesian product functions: \code{expandGridCount}, \code{expandGrid}, \code{expandGridSample}, and \code{expandGridIter}.
        }
    }
    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed issue in \code{comboGroup} when groups of size 1 are passed. See \href{https://github.com/jwood000/RcppAlgos/issues/53}{Issue #53}.
        }
    }
}

\section{Changes in RcppAlgos version 2.8.5 (Release date: 2024-10-11)}{
    \subsection{Other}{
        \itemize{
            \item Updated Author field and removed Maintainer field in DESCRIPTION file per W.R.E.
        }
    }
    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed LLVM-19 error occurring in libdivide header. See \href{https://github.com/ridiculousfish/libdivide/pull/113}{PR #113}
        }
    }
}

\section{Changes in RcppAlgos version 2.8.4 (Release date: Never Released)}{
    \subsection{New Features}{
        \itemize{
            \item Can now pass integer convertible results to the sample functions for the \code{n} parameter.
            \item Added \code{...} to allow for passing additional arguments to \code{FUN}. For example: \code{comboGeneral(letters, 3, FUN = paste, collapse = ", ")}.
        }
    }
    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed bug with iterator when multithreading and exhausting the iterator.
            \item Enforced values being converted to a primitive to be of length 1.
            \item Fixed clang19 error in libdivide.
        }
    }
}

\section{Changes in RcppAlgos version 2.8.3 (Release date: 2023-12-10)}{
    \subsection{New Features}{
        \itemize{
            \item Now the combination and permutation functions are more flexible with S3 methods.
            \item Added \code{...} to allow for passing additional arguments to \code{FUN}. For example: \code{comboGeneral(letters, 3, FUN = paste, collapse = ", ")}.
        }
    }
    \subsection{Bug Fixes}{
        \itemize{
            \item Added explicit type conversion to \code{Rprintf}.
        }
    }
}

\section{Changes in RcppAlgos version 2.8.2 (Release date: 2023-10-02)}{
    \subsection{New Features}{
        \itemize{
            \item We have added \code{comboGroupsIter}. This a flexible iterator for iterating over partitions of groups. Offers random access, the ability to retrieve the next group or the next \eqn{n} groups at a time while keeping memory low.
        }
    }
}

\section{Changes in RcppAlgos version 2.8.1 (Release date: 2023-08-14)}{
    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed integer overflow bug when converting vector size to number of rows in a matrix. See \href{https://github.com/jwood000/RcppAlgos/issues/45}{Issue #45}.
            \item Fixed constraint permutation iterator. Before this fix, if a user requested a certain number of results such that the \code{std::next_permutation} algorithm was not exhausted, the next iteration requested would be nonsensical.
        }
    }
}

\section{Changes in RcppAlgos version 2.8.0 (Release date: 2023-07-11)}{
    \subsection{New Features}{
        \itemize{
            \item \code{comboGroups} can now handle groups of different sizes.
        }
    }
}

\section{Changes in RcppAlgos version 2.7.2 (Release date: 2023-02-11)}{
    \subsection{Other}{
        \itemize{
            \item Using a copy of \code{gmpxx.h} source in order to easily build on all platforms.
        }
    }
}

\section{Changes in RcppAlgos version 2.7.1 (Release date: 2023-02-06)}{
    \subsection{Other}{
        \itemize{
            \item Updated default C++ specification.
        }
    }
}

\section{Changes in RcppAlgos version 2.7.0 (Release date: Never Released)}{
    \subsection{Other}{
        \itemize{
            \item Now using \code{gmpxx.h} instead of \code{gmp.h}.
        }
    }
}

\section{Changes in RcppAlgos version 2.6.0 (Release date: 2022-08-15)}{
    \subsection{New Features}{
        \itemize{
            \item Added integer composition functions: \code{compositionsCount}, \code{compositionsGeneral}, \code{compositionsSample}, \code{compositionsIter}, and \code{compositionsRank}.
        }
    }
}

\section{Changes in RcppAlgos version 2.5.5 (Release date: Never Released)}{
    \subsection{New Features}{
        \itemize{
            \item Added ranking functions: \code{comboRank}, \code{permuteRank}, and \code{partitionsRank}
            \item Added back the ability to interrupt general constraint problems via \code{cpp11::check_user_interrupt()}.
        }
    }
    \subsection{Other}{
        \itemize{
            \item Corrected \code{if()} conditions comparing \code{class()} to string. Changed to \code{is.character}.
        }
    }
    \subsection{Bug Fixes}{
        \itemize{
            \item Now checking class of input vector for partition functions.
            \item Now when \code{partitionsCount} returns 0, the number of results is zero. Before, we were checking for the count of partitions to be greater than zero, otherwise we would use the standard combinatorial counting functions to determine the number of results. This lead to strange results with elements not present in the original vector.
            \item For \code{partitionsSample}, in cases when we would rely on generating the partitions one at a time until there are no more (e.g. with \code{partitionsGeneral}), the number of partitions isn't calculated. This leads to the error: "n exceeds the maximum number of possible results". This is now fixed.
        }
    }
}

\section{Changes in RcppAlgos version 2.5.4 (Release date: Never Released)}{
    \subsection{Other}{
        \itemize{
            \item Added missing includes
        }
    }
}

\section{Changes in RcppAlgos version 2.5.3 (Release date: 2022-03-31)}{
    \subsection{Other}{
        \itemize{
            \item Fixed urls
        }
    }
}

\section{Changes in RcppAlgos version 2.5.2 (Release date: Never Released)}{
    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed valgrind memory issue with package cpp11. Now using \code{cpp11::stop} instead of \code{Rf_error} so as to avoid \code{longjmp} (the root cause of the memory issues).
        }
    }
}

\section{Changes in RcppAlgos version 2.5.1 (Release date: Never Released)}{
    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed memory issue when the number of results under contraint is less than the requested number.
        }
    }
}

\section{Changes in RcppAlgos version 2.5.0 (Release date: 2022-03-16)}{
    \subsection{New Features}{
        \itemize{
            \item Added partition specific functions: \code{partionsGeneral}, \code{partitionsCount}, \code{partitionsIter}, and \code{partitionsSample}
            \item \code{comboIter} and \code{permuteIter} now work with constraints.
            \item Dropped Rcpp and RcppThread as a dependency to reduce compile time and binary size. As a result, there is no longer the ability to interrupt long running processes. Will investigate in next release.
            \item We have added the parameter \code{FUN.VALUE} to \code{comboGeneral} and \code{permuteGeneral}. It acts as a template for the return value of \code{FUN}. The implementation is modeled after \code{vapply}.
        }
    }
    \subsection{Enhancements}{
        \itemize{
            \item Improved underlying algorithm for \code{comboGrid} to be more memory efficient.
            \item Made minor changes to make data types more consistent in \code{primeCount} and \code{primeSieve}.
        }
    }
    \subsection{Bug Fixes}{
        \itemize{
            \item When \code{permuteGeneral} is used with multisets and the width is maximized, multithreading would fail. This is fixed in 2.5.0.
            \item Fixed bug in retreiving the \eqn{n^{th}}{nth} result in \code{comboGroup} and \code{comboGroupSample} when the number of results was greater than \eqn{2^{31} - 1}{2^31 - 1} and less than \eqn{2^{53} - 1}{2^53 - 1}. \emph{E.g.} \code{comboGroupsSample(27, 9, seed = 4, sampleVec = 1606990240475839)} gives incorrect results in the \eqn{5^{th}}{5th} group in prior versions. Now fixed!.
        }
    }
    \subsection{Other}{
        \itemize{
            \item In this version we no longer output lexicographical composititions in very special circumstances outlined in older documentation using \code{permuteGeneral}. This was done for consistency as we felt that the output diverged too much from the general constrained output of \code{permuteGeneral} (See \href{https://jwood000.github.io/RcppAlgos/articles/CombPermConstraints.html#output-order-with-permutegeneral}{Output Order with permuteGeneral}). Research is in the initial stage that is focused on implementing a new family of functions similar to the partition family of functions, but for compositions.
        }
    }
}

\section{Changes in RcppAlgos version 2.4.3 (Release date: 2021-05-30)}{
    \subsection{Other}{
        \itemize{
            \item Fixed urls
        }
    }
}

\section{Changes in RcppAlgos version 2.4.2 (Release date: Never Released)}{
    \subsection{New Features}{
        \itemize{
            \item Added function \code{comboGrid} for efficiently generating the Cartesian product where order does not matter.
        }
    }
    \subsection{Enhancements}{
        \itemize{
            \item Refactored code base to reduce binary size
        }
    }
    \subsection{Other}{
        \itemize{
            \item Removed LazyData from DESCRIPTION. Also added \code{rmarkdown} to Suggests.
        }
    }
}

\section{Changes in RcppAlgos version 2.4.1 (Release date: 2020-03-24)}{
    \subsection{Other}{
        \itemize{
            \item Fixed urls
        }
    }
}

\section{Changes in RcppAlgos version 2.4.0 (Release date: Never Released)}{
    \subsection{New Features}{
        \itemize{
            \item Added \code{comboIter} and \code{permuteIter}. These functions return iterators for iterating over combinations and permutations. They have a similar interface to \code{comboGeneral} and \code{permuteGeneral} and currently only work with standard combinations and permutations. They do not yet work with constraints (This will be the focus of the next release).
            \item Added "High Performance Benchmarks" and "Combinatorial Iterators in RcppAlgos" vignettes
        }
    }
    \subsection{Enhancements}{
        \itemize{
            \item Now able to interrupt general constraint problems (See \href{https://jwood000.github.io/RcppAlgos/articles/CombPermConstraints.html#safely-interrupt-execution-with-cpp11check_user_interrupt}{Interrupt Execution})
        }
    }
    \subsection{Bug Fixes}{
        \itemize{
            \item In 2.3.5 and 2.3.6, we mistakingly allowed a \code{constraintFun} to be applied to a logical vector which was crashing R. We have corrected this in 2.4.0+.
            \item Changed the data type for sizing the index matrix in \code{permuteGeneral}. Originally, we were using \code{int} and when the output was large enough, it was causing an integer overflow thus causing the index matrix to be improperly sized. We have since changed the data type to the recommended \code{std::size_t}.
        }
    }
}

\section{Changes in RcppAlgos version 2.3.6 (Release date: 2020-01-29)}{
    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed bug associated with integer vectors, multisets, and constraints. See \href{https://github.com/jwood000/RcppAlgos/issues/12}{Issue #12} for more information.
        }
    }
}

\section{Changes in RcppAlgos version 2.3.5 (Release date: 2020-01-27)}{
    \subsection{New Features}{
        \itemize{
            \item Added \code{comboGroups}, \code{comboGroupsCount}, and \code{comboGroupsSample}. These functions deal with partitioning a vector/set into groups of equal size. See \href{https://stackoverflow.com/q/57732672/4408538}{Create Combinations in R by Groups}. See the related integer sequences A025035-A025042 at \href{https://oeis.org}{OEIS} (E.g. \href{https://oeis.org/A025036}{A025036} for Number of partitions of \eqn{ 1, 2, ..., 4n } into sets of size 4.)
            \item Added vignettes (First version with vignettes)
            \item Added website via the excellent package pkgdown
            \item Now using C++11 instead of C++14. See \href{https://github.com/jwood000/RcppAlgos/issues/10}{Issue #10} for more information.
        }
    }
    \subsection{Enhancements}{
        \itemize{
            \item Extended general partitions algorithm to multisets. E.g. \code{comboGeneral(10, 8, freqs = rep(1:5, 2), constraintFun = "sum", comparisonFun = "==", limitConstraints = 55)}
            \item Improved constraint algorithm for the general case.
            \item Added support for complex and raw types for all combinatorial functions.
            \item Improved permutation algorithm for all cases (I.e. no rep, with rep, and with multisets).
            \item Added loop unrolling to prime sieve algorithm for improved efficiency.
        }
    }
    \subsection{Bug Fixes}{
        \itemize{
            \item Corrected checks for total number of partitions and assignment of number of rows when \code{upper} is applied in \code{{combo|permute}General}. See \href{https://github.com/jwood000/RcppAlgos/issues/9}{Issue #9} for more information.
            \item \code{permuteGeneral} no longer alters source vector. See \href{https://github.com/jwood000/RcppAlgos/issues/11}{Issue #11} for more information.
        }
    }
}

\section{Changes in RcppAlgos version 2.3.4 (Release date: 2019-07-02)}{
    \itemize{
        \item Fixed clang/gcc-ASAN and valgrind issues in 2.3.3. These issues were arising from finding the first vector to meet the criteria in PartitionRep/Distinct. We also found further issues in the standard functions when the length of the partition was 2. The algorithm would eventually try and access an element of a vector at index -1. These fixes were confirmed by successful Rdevel CMD check under 'r-devel-ubsan-clang' via docker using the advice found here: https://knausb.github.io/2017/06/reproducing-a-clang-ubsan-issue/ and http://dirk.eddelbuettel.com/code/sanitizers.html.
    }
}

\section{Changes in RcppAlgos version 2.3.3 (Release date: 2019-06-30)}{
    \itemize{
        \item Fixed clang-UBSAN issue in 2.3.2. It was caused by populating a vector of ints with values larger than 2^31 - 1.
        \item Added optimized algorithm to \code{{combo|permute}General} when constraintFun = "sum", comparisonFun = "==", and the vector passed has a special form. This problem is a special case of the subset sum problem.
        \item Using std::vector and push_back member function instead of pre-allocating matrix when constraint is applied in \code{{combo|permute}General}. This alleviates the need to guess the upper limit and subsequently subset as only elements that meet the constraints are added.
        \item Fixed error in PollardRho.cpp when number passed had factors close to the limit in the predefined lookup table (i.e. constexpr int64_t FirstOmittedPrime = 3989)
    }
}

\section{Changes in RcppAlgos version 2.3.2 (Release date: 2019-04-10)}{
    \itemize{
        \item Fixed clang-UBSAN issue in 2.3.1. It was caused by casting extremely large values to int64_t.
        \item Corrected handling of small values in PrimeSieveBig.
    }
}

\section{Changes in RcppAlgos version 2.3.1 (Release date: 2019-03-20)}{
    \itemize{
        \item Explicitly casted to double for sqrt to silence Solaris
        \item Corrected handling of NaNs
    }
}

\section{Changes in RcppAlgos version 2.3.0 (Release date: 2019-03-17)}{
    \itemize{
        \item All functions now have parallel capabilites via RcppThread.
        \item Utilizes RMatrix.h from RcppParallel for thread safe matrix class.
        \item Major overhaul of primeSieve for large primes.
        \item Added stdThreadMax for obtaining the number of threads available on a machine
    }
}

\section{Changes in RcppAlgos version 2.2.0 (Release date: 2018-09-15)}{
    \itemize{
        \item Disabled \code{Parallel} argument as it was causing unpredictable errors on certain platforms. Research is ongoing to correct this for use in future versions. The development version will retain this feature.
        \item Corrected UBSAN error that caused by filling a vector of integers with numbers larger than 2^31 - 1.
    }
}

\section{Changes in RcppAlgos version 2.1.0 (Release date: 2018-09-11)}{
    \itemize{
        \item Added argument \code{Parallel} to general and sampling functions for increased gains in efficiency.
            \itemize{
                \item \code{comboGeneral(30, 10, Parallel = TRUE)}
                \item \code{permuteGeneral(12, 7, TRUE, constraintFun = "sum", Parallel = TRUE)}
            }
        \item Logical class is now preserved in combinatorial functions
        \item Added gmp support to combinatorial functions. Now, one can accurately and quickly work with combinations/permutations of large vectors. \emph{E.g.}:

        \itemize{
            \item \code{comboSample(runif(10000), 100, n = 10, seed = 42, Parallel = TRUE)}
            \item \code{permuteGeneral(factor(state.name), 20,
                        lower = 1e15, upper = 1e15 + 1000)}
        }
        \item Added \code{FUN} argument to all combinatorial functions. Allows user to pass custom functions to be applied to combinations/permutations.
    }
}

\section{Changes in RcppAlgos version 2.0.3 (Release date: 2018-06-30)}{
    \itemize{
        \item Corrected clang UBSAN error identified by two different unit tests. In both situations, the problem was occurring as a result of populating a vector of integers with values from a vector of doubles that contained a nan (Not-a-Number). Most information was obtained from Brian J. Knaus's blog titled : "Reproducing a clang-UBSAN issue" (https://knausb.github.io/2017/06/reproducing-a-clang-ubsan-issue/)
    }
}

\section{Changes in RcppAlgos version 2.0.2 (Release date: 2018-06-15)}{
    \itemize{
        \item Corrected divide by zero in divisorsRcpp unit test.
    }
}

\section{Changes in RcppAlgos version 2.0.1 (Release date: 2018-06-10)}{
    \itemize{
        \item Corrected spelling in DESCRIPTION
    }
}

\section{Changes in RcppAlgos version 2.0.0 (Release date: Never Released)}{
    \itemize{
        \item Changed max value and explicitly casted a few values to (int64_t) in PollardRho.cpp for efficiency while still maintaining accuracy from 2^60 to 2^62 (isPrimeRcpp is roughly 10\% faster now).
        \item Updated core permutation algorithm for greater efficiency and generality
        \item Added capability of generating specific combinations/permutations
        \item Changed arguments to comboGeneral/permuteGeneral. rowCap is now upper.
        \item Added comboSample, permuteSample, comboCount, and permuteCount
        \item Fixed bug with numDivisorSieve and divisorSieve when the lower bound was greater than 1 and less than the sqrt of the upper bound. In the previous version, the numbers in this range would have duplicated values/counts.
        \item Increased efficiency of numDivisorSieve by a factor of 2.
        \item Updated unit tests for greater coverage. See the function package_coverage from the package 'covr'.
    }
}

\section{Changes in RcppAlgos version 1.0.1 (Release date: 2018-03-09)}{
    \itemize{
        \item Corrected precision limits in documentation from 2^64 to 2^63.
        \item Changed const type in PollardRho.cpp from (int64_t) to (double) to correct "UndefinedBehaviorSanitizer"
        \item Changed examples in primeFactorizeSieve to reduce check time
        \item Added RcppAlgos-package man file.
    }
}

\section{Changes in RcppAlgos version 1.0.0 (Release date: 2018-03-07)}{
    \itemize{
        \item Added the following functions: primeFactorize (vectorized pollard rho factorization), divisorsRcpp (vectorized factoring (complete)), isPrimeRcpp (vectorized primality testing using Miller-Rabin algorithm), & primeCount (based on the primecount algorithm by Kim Walisch)
        \item Completely revamped the primeSieve function. It is now a segmented sieve of Eratosthenes with wheel factorization based on primesieve by Kim Walisch.
        \item Renamed divisorsList to divisorsSieve (reason for the major version update to 1.0.0)
        \item Renamed primeFactorizationList to primeFactorizeSieve
        \item Made the sieving functions more flexible. They are now able to generate results over a range and can also produce named objects.
        \item All number theoretic functions have been made more efficient. Some make use of the fast integer division library 'libdivide' by ridiculousfish.
    }
}

\section{Changes in RcppAlgos version 0.2.5 (Release date: 2018-01-04)}{
    \itemize{
        \item Added unit tests.
        \item Removed unnecessary files.
        \item Fixed bug in primeSieve that occurred when a number with a decimal was passed (e.g. 2.01).
        \item Adjusted accepted lower bound for numDivisorSieve, eulerPhiSieve, divisorsList, primeSieve, and primeFactorizationList.
        \item Fixed bug when non-unique elements are present with factors.
    }
}

\section{Changes in RcppAlgos version 0.2.4 (Release date: 2017-12-18)}{
    \itemize{
        \item Fixed bug that occurs when non-unique elements are present for combinations with replacement.
    }
}

\section{Changes in RcppAlgos version 0.2.3 (Release date: 2017-12-18)}{
    \itemize{
        \item Fixed segmentation fault error highlighted by valgrind check in version 0.2.2.
        \item Updated DESCRIPTION file.
    }
}

\section{Changes in RcppAlgos version 0.2.2 (Release date: 2017-12-15)}{
    \itemize{
        \item Fixed bug in constraint functions that occurred when m = 1 and the constraint limit was equal to the last element in v. It was returning a 2x1 matrix with the same value twice.  It is now correctly returning a 1x1 matrix with the correct value 1 time.
        \item Reorganized source code such that all utility functions for the combinatoric functions are now in their own file. Additionally added header for this file.
        \item All combinatoric functions can now utilize the rowCap argument. Before, rowCap only applied to the combinatorial functions with constraints.
        \item comboGeneral can now find all combinations of multisets.
        \item Both comboGeneral and permuteGeneral can utilize the argument m when dealing with multisets.  Before, permuteGeneral would simply return all permutations of a multiset. Now you can specify the lengths of the output.
    }
}

\section{Changes in RcppAlgos version 0.2.1 (Release date: 2017-11-29)}{
    \itemize{
        \item Fixed bug that would occur in two edge cases involving the constraint functions.
        \item Slightly modified formatting for primeSieve.Rd
    }
}

\section{Changes in RcppAlgos version 0.2.0 (Release date: 2017-11-28)}{
    \itemize{
        \item Updated combination algorithms. They are now more than twice as fast.
        \item Updated constraint functions so that memory access is always within container bounds
        \item Consolidated redundant code for outputting different Rcpp types (e.g. IntegerMatrix, CharacterMatrix, etc.) via a templated approach.
        \item Added the function permuteGeneral that is analogous to comboGeneral only instead of combinations, it gives all permutations. It has an additional argument (i.e. 'freqs') that is used to generate permutations of multisets.
        \item All combinatoric functions now support factor types.
    }
}

\section{Changes in RcppAlgos version 0.1.2 (Release date: 2017-11-03)}{
    \itemize{
        \item Corrected minor typo in README file.
        \item Fixed minor error regarding explicitly comparing variables to large numbers that are typed out. Simply adding a decimal along with a zero remedies the situation.
    }
}

\section{Changes in RcppAlgos version 0.1.1 (Release date: 2017-11-03)}{
    \itemize{
        \item Improved ComboConstraint function by removing unnecessary subsetting.
        \item Improved PrimeSieve internal C++ algorithm.
        \item Corrected the errors with respect to the math functions in C++. Explicitly overloaded the parameters of these functions by casting them to the double type.
    }
}

\section{RcppAlgos version 0.1.0 (Release date: 2017-10-26)}{
    \itemize{
        \item Initial Release
    }
}
