test_that("scalar sequence detection preserves finite input semantics", {
    cases <- list(
        list(v = 0, expected = 0L),
        list(v = 3, expected = 1:3),
        list(v = -3, expected = -3:-1),
        list(v = 3.5, expected = 3.5),
        list(v = -3.5, expected = -3.5)
    )

    for (case in cases) {
        expect_identical(comboGeneral(case$v, 1),
                         matrix(case$expected, ncol = 1L))
        expect_identical(comboCount(case$v, 1), length(case$expected))
    }
})

test_that("invalid numeric scalars reach the existing input errors", {
    for (fun in list(comboGeneral, comboCount, comboIter)) {
        for (value in c(NA_real_, NaN)) {
            expect_error(fun(value, 1), "cannot be NA or NaN")
        }
        for (value in c(Inf, -Inf, 2^53, -2^53, 2^63, -2^63)) {
            expect_error(fun(value, 1), "must be less than 2\\^53")
        }
    }
})

test_that("constrained ranges keep frequencies paired with sorted values", {
    # Only 2 can occur twice. An explicit lower bound uses candidate order.
    for (v in list(c(2L, 1L), c(2, 1))) {
        args <- list(v, 2L, freqs = c(2L, 1L), constraintFun = "sum",
                     comparisonFun = ">=", limitConstraints = 1L,
                     keepResults = FALSE)
        rows <- rbind(c(1L, 2L), c(2L, 1L), c(2L, 2L))
        storage.mode(rows) <- typeof(v)

        check <- function(fun, expected) {
            expect_identical(do.call(fun, c(args, list(lower = 1L))), expected)
            expect_identical(do.call(fun, c(args, list(lower = 2L))),
                             expected[-1L, , drop = FALSE])
        }
        check(comboGeneral, rows[-2L, ])
        check(permuteGeneral, rows)
    }
})

test_that("missing values remove all their copies from the default width", {
    args <- list(c(3L, NA_integer_, 1L), freqs = c(2L, 4L, 1L), lower = 1L,
                 constraintFun = "sum", comparisonFun = ">=",
                 limitConstraints = 1L, keepResults = FALSE)
    rows <- rbind(c(1L, 3L, 3L), c(3L, 1L, 3L), c(3L, 3L, 1L))
    expect_identical(do.call(comboGeneral, args), rows[1L, , drop = FALSE])
    expect_identical(do.call(permuteGeneral, args), rows)
})

test_that("constraints preserve large and infinite vector elements", {
    cases <- list(
        list(v = c(-1e100, 0, 1e100), comparison = "<=",
             expected = c(-1e100, 0)),
        list(v = c(0, Inf), comparison = ">=", expected = Inf),
        list(v = c(-Inf, 0), comparison = "<=", expected = c(-Inf, 0)),
        list(v = c(1, 1e20), comparison = "==", expected = 1),
        # Exactly 2^63 must remain outside the int64 partition path.
        list(v = c(1, 2^63), comparison = "==", expected = 1),
        list(v = c(1, Inf), comparison = "==", expected = 1)
    )

    for (case in cases) {
        for (tolerance in list(NULL, 0)) {
            args <- list(case$v, 1, constraintFun = "sum",
                         comparisonFun = case$comparison,
                         limitConstraints = 1, keepResults = FALSE,
                         tolerance = tolerance)
            expected <- matrix(case$expected, ncol = 1L)
            expect_identical(do.call(comboGeneral, args), expected)
            iter <- do.call(comboIter, args)
            expect_identical(iter@nextNIter(nrow(expected)), expected)
        }
    }
})

test_that("constraint targets preserve the integer output boundary", {
    expected <- rbind(c(1L, 1L, 2L), c(1L, 2L, 3L), c(2L, 2L, 4L))
    for (target in c(2^31 - 1, 2^31)) {
        actual <- comboGeneral(1:2, 2, repetition = TRUE,
                               constraintFun = "sum", comparisonFun = "<=",
                               limitConstraints = target, keepResults = TRUE)
        if (target == 2^31) {
            storage.mode(expected) <- "double"
        }
        expect_identical(actual, expected)
    }
})

test_that("permutation searches allow partial sums larger than the target", {
    v <- c(-1800000000L, -600000000L, 600000000L, 1800000000L)
    args <- list(v, 3L, constraintFun = "sum", comparisonFun = "==",
                 limitConstraints = v[1L], keepResults = TRUE)

    ## Only the first three values sum to the target. The first two
    ## sum to -2,400,000,000, outside the integer range.
    expected <- cbind(permuteGeneral(v[1:3], 3L), v[1L])
    expect_identical(do.call(permuteGeneral, args), expected)
    expect_identical(do.call(comboGeneral, c(args, list(lower = 1L))),
                     expected[1L, , drop = FALSE])

    ## An explicit lower bound selects candidate ranks, even for lower = 1.
    storage.mode(expected) <- "double"
    expect_identical(do.call(permuteGeneral, c(args, list(lower = 1L))), expected)
    expect_identical(do.call(permuteGeneral, c(args, list(lower = 2L, upper = 4L))),
                     expected[2L, , drop = FALSE])

    ## The last candidate starts with a sum of 2,400,000,000.
    ## Filtering still needs doubles when the result column is omitted.
    expect_identical(
        permuteGeneral(v, 3L, lower = 24L, upper = 24L,
                       constraintFun = "sum", comparisonFun = "==",
                       limitConstraints = v[4L], keepResults = FALSE),
        matrix(as.double(v[4:2]), 1L)
    )

    it <- do.call(permuteIter, args)
    expect_identical(it@nextNIter(2L), expected[1:2, ])
    expect_identical(it@currIter(), expected[2L, ])
    expect_identical(it@nextRemaining(), expected[3:6, ])
    it@startOver()
    expect_identical(it@nextIter(), expected[1L, ])

    ## A known-empty partition skips the search altogether.
    args$limitConstraints <- 1L
    expect_identical(do.call(permuteGeneral, c(args, list(lower = 1L))),
                     matrix(integer(), 0L, 4L))
})

test_that("fixed partition targets respect both R integer boundaries", {
    for (sign in c(-1L, 1L)) {
        v <- sign * c(1073741823L, 1073741824L, 1073741825L)
        fixed <- function(target) {
            comboGeneral(v, 2L, constraintFun = "sum", comparisonFun = "==",
                         limitConstraints = target, keepResults = TRUE)
        }
        target <- sign * .Machine$integer.max
        expect_identical(fixed(target), matrix(c(sort(v[1:2]), target), 1L))

        ## -2^31 is reserved for NA_integer_.
        target <- sign * 2^31
        expect_identical(fixed(target), matrix(c(sort(v[c(1L, 3L)]), target), 1L))
    }
})

test_that("integer product filters handle rows that must contain zero", {
    check <- function(v, m, freqs = NULL, repetition = FALSE) {
        expected <- cbind(permuteGeneral(v, m, repetition, freqs = freqs), 0L)
        args <- list(v = v, m = m, freqs = freqs, repetition = repetition,
                     constraintFun = "prod", keepResults = TRUE)
        for (filter in list(
            list(comparisonFun = "==", limitConstraints = 0L),
            list(comparisonFun = c(">=", "<"), limitConstraints = c(0L, 1L))
        )) {
            expect_identical(do.call(permuteGeneral, c(args, filter)), expected)
            it <- do.call(permuteIter, c(args, filter))
            expect_identical(it@nextNIter(nrow(expected)), expected)
            it@startOver()
            expect_identical(it@nextIter(), expected[1L, ])
        }
    }

    ## The lower-bound search would remove a zero factor by division.
    check(c(0L, 0L, 2L), 3L)
    check(c(0L, 2L), 3L, freqs = c(2L, 1L))
    check(0L, 3L, repetition = TRUE)

    v <- c(0L, 50000L, 50001L)
    ## Descending order puts the only zero after the overflowing prefix.
    expect_identical(comboGeneral(v, 3L, constraintFun = "prod",
                                  comparisonFun = ">=", limitConstraints = 0L,
                                  keepResults = TRUE),
                     matrix(c(rev(v), 0L), nrow = 1L))
    expect_identical(comboGeneral(v, 3L, constraintFun = "prod",
                                  comparisonFun = "==", limitConstraints = 1L,
                                  tolerance = 2, keepResults = TRUE),
                     matrix(integer(), 0L, 4L))

    ## Explicit lower bounds and negative factors use the candidate filter.
    for (x in list(v, c(-50000L, 0L, 50001L))) {
        expected <- cbind(permuteGeneral(x, 3L, lower = 3L, upper = 5L), 0L)
        expect_identical(permuteGeneral(x, 3L, lower = 3L, upper = 5L,
                                        constraintFun = "prod", keepResults = TRUE,
                                        comparisonFun = "==", limitConstraints = 0L),
                         expected)
    }
})

test_that("a required zero keeps multiset products exact across limit types", {
    args <- list(v = c(50000L, 0L), freqs = c(69L, 1L), constraintFun = "prod")
    expected <- matrix(c(rep(50000L, 69L), 0L, 0L), nrow = 1L)
    expect_identical(do.call(comboGeneral, args), expected)
    expect_identical(do.call(comboIter, args)@nextIter(), expected[1L, ])

    ## At width 69 the row without a zero is possible.
    shorter <- do.call(comboGeneral, c(args, list(m = 69L)))
    expect_type(shorter, "double")
    expect_identical(shorter[1L, 70L], Inf)

    ## Filtering sorts the source. A large or fractional limit still
    ## requires a double matrix, but the product remains exactly zero.
    expected <- matrix(c(0L, rep(50000L, 69L), 0L), nrow = 1L)
    for (limit in list(0L, 2^31, 0.5)) {
        if (limit > 0) storage.mode(expected) <- "double"
        filtered <- c(args, list(m = 70L, comparisonFun = "<=",
                                 limitConstraints = limit, keepResults = TRUE))
        expect_identical(do.call(comboGeneral, filtered), expected)
        expect_identical(do.call(comboIter, filtered)@nextNIter(1L), expected)
    }

    ## Adjusting a fractional target to [0, 1] still uses double comparisons.
    adjusted <- c(args, list(m = 70L, comparisonFun = "==", tolerance = 0.5,
                             limitConstraints = 0.5, keepResults = TRUE))
    expect_identical(do.call(comboGeneral, adjusted), expected)
    expect_identical(do.call(comboIter, adjusted)@nextNIter(1L), expected)

    ## The negative factor selects the candidate filter. Its current row
    ## is evaluated separately, with the zero in the last position.
    it <- comboIter(c(-50000L, 0L), 70L, freqs = c(69L, 1L),
                    constraintFun = "prod", comparisonFun = "<=",
                    limitConstraints = 0.5, keepResults = TRUE)
    first <- it@nextIter()
    expect_identical(first, c(rep(-50000, 69L), 0, 0))
    expect_identical(it@currIter(), first)
})

test_that("candidate ranges report means for matching rows", {
    for (generate in list(comboGeneral, permuteGeneral)) {
        first <- generate(1:3, 2L, lower = 1L, upper = 1L,
                          constraintFun = "mean", comparisonFun = "<=",
                          limitConstraints = 2L, keepResults = TRUE)
        expect_identical(first, matrix(c(1, 2, 1.5), nrow = 1L))

        ## Tolerance applies to the scaled target. Of sums 3 and 4,
        ## only 3 is within 0.375 of 2 * 1.625.
        filtered <- generate(1:3, 2L, lower = 1L, upper = 2L,
                             constraintFun = "mean", comparisonFun = "==",
                             limitConstraints = 1.625, tolerance = 0.375,
                             keepResults = TRUE)
        expect_identical(filtered, matrix(c(1, 2, 1.5), nrow = 1L))

        ## The two disjoint comparisons use a separate worker loop.
        v <- c(-1.5, 0, 0.5, 2)
        rows <- generate(v, 2L, lower = 2L, upper = 6L)
        means <- rowMeans(rows)
        keep <- means <= -0.5 | means >= 1
        args <- list(v, 2L, lower = 2L, upper = 6L, constraintFun = "mean",
                     comparisonFun = c("<=", ">="), limitConstraints = c(-0.5, 1))
        expect_identical(do.call(generate, c(args, list(keepResults = TRUE))),
                         unname(cbind(rows, means)[keep, , drop = FALSE]))
        expect_identical(do.call(generate, c(args, list(keepResults = FALSE))),
                         rows[keep, , drop = FALSE])
    }
})

test_that("mean targets can scale beyond the signed 64-bit range", {
    # The finite mean limit is accepted even when conversion to a sum limit
    # crosses 2^63. The first candidate is independently known to be all ones.
    for (width in c(1024L, 1025L)) {
        for (tolerance in list(NULL, 0)) {
            actual <- comboGeneral(1:2, width, repetition = TRUE,
                                   constraintFun = "mean", comparisonFun = "<=",
                                   limitConstraints = 2^53 - 1, upper = 1,
                                   keepResults = FALSE, tolerance = tolerance)
            expect_identical(actual, matrix(1, nrow = 1L, ncol = width))
        }
    }
})

test_that("large mapped partitions retain an exact slope", {
    # Both endpoints and the target are exact doubles, but their difference
    # 2^53 + 1 is not. Of the three repeated pairs, only the mixed pair matches.
    v <- c(-(2^53 - 1), 2)
    target <- -(2^53 - 3)
    expected <- matrix(v, nrow = 1L)

    for (tolerance in list(NULL, 0)) {
        expect_identical(
            partitionsGeneral(v, 2, repetition = TRUE, target = target,
                              tolerance = tolerance),
            expected
        )
        expect_identical(
            comboGeneral(v, 2, repetition = TRUE, constraintFun = "sum",
                         comparisonFun = "==", limitConstraints = target,
                         keepResults = FALSE, tolerance = tolerance),
            expected
        )
    }
    expect_identical(partitionsCount(v, 2, repetition = TRUE, target = target), 1L)
    expect_identical(
        partitionsSample(v, 2, repetition = TRUE, target = target, sampleVec = 1),
        expected
    )
    expect_identical(
        partitionsRank(expected, v = v, repetition = TRUE, target = target), 1L
    )

    iter <- partitionsIter(v, 2, repetition = TRUE, target = target)
    expect_identical(iter@nextIter(), v)
    iter@startOver()
    expect_identical(iter@nextNIter(1), expected)
    expect_identical(iter[[1]], v)
})

test_that("mapped searches reject aggregates outside the native range", {
    # Individual values fit int64_t, whereas even the smallest pair sums to
    # 2^63. Reject the search before evaluating those aggregates.
    v <- c(2^62, 2^62 + 1024)
    for (tolerance in list(NULL, 0)) {
        expect_error(
            partitionsGeneral(v, 2, repetition = TRUE, target = 1,
                              tolerance = tolerance),
            "partition mapping search exceeds the supported integer range"
        )
        expect_error(
            comboGeneral(v, 2, repetition = TRUE, constraintFun = "sum",
                         comparisonFun = "==", limitConstraints = 1,
                         keepResults = FALSE, tolerance = tolerance),
            "partition mapping search exceeds the supported integer range"
        )
    }
})

test_that("mapped searches retain the supported aggregate boundary", {
    # Each value is below 2^53. The largest width-1024 aggregate fits int64_t;
    # every width-1025 aggregate exceeds it. Both have no sum equal to one.
    v <- c(2^53 - 2, 2^53 - 1)
    expect_identical(
        partitionsGeneral(v, 1024, repetition = TRUE, target = 1),
        matrix(numeric(), nrow = 0L, ncol = 1024L)
    )
    expect_error(
        partitionsGeneral(v, 1025, repetition = TRUE, target = 1),
        "partition mapping search exceeds the supported integer range"
    )
})

test_that("unspecified widths are checked before searching smaller widths", {
    a <- 2^60
    v <- c(-3 * a, 0, 3 * a, 6 * a)
    # All four elements sum to 6*a. Of the four triples, only the first
    # three sum to zero, but the initial search exceeds the native range.
    expect_error(
        partitionsGeneral(v, target = 0),
        "partition mapping search exceeds the supported integer range"
    )
    expect_error(
        partitionsCount(v, target = 0),
        "partition mapping search exceeds the supported integer range"
    )
})

test_that("mapping range checks handle the minimum signed integer", {
    # abs(INT64_MIN) cannot be represented in int64_t. Reject its source
    # range without first attempting to take that absolute value.
    v <- c(-2^63, -2^63 + 2048)
    expect_error(
        partitionsGeneral(v, 1, target = 0),
        "partition mapping search exceeds the supported integer range"
    )
})

test_that("mapping arithmetic rejects overflowing intermediates", {
    v <- c(-2^61, 0, 2^61)
    # The search fits, but slope * mapped_target is 6 * 2^61. The supported
    # arithmetic range excludes this intermediate even though its quotient fits.
    expect_error(
        partitionsGeneral(v, 3, target = 0),
        "partition mapping arithmetic exceeds the supported integer range"
    )
    expect_error(
        partitionsDesign(v, 3, target = 0),
        "partition mapping arithmetic exceeds the supported integer range"
    )
    # Ranking can preserve descending source order and a negative slope.
    descending <- rev(v)
    expect_error(
        partitionsRank(matrix(descending, nrow = 1L),
                       v = descending, target = 0),
        "partition mapping arithmetic exceeds the supported integer range"
    )
    # The product itself fits here: slope * mapped_target is 2^63 - 2048.
    # Subtracting the negative target would then produce 2^63.
    v <- c(-2^61 - 512, -1024, 2^61 - 1536)
    expect_error(
        partitionsGeneral(v, 2, repetition = TRUE, target = -2048),
        "partition mapping arithmetic exceeds the supported integer range"
    )
})

test_that("large mapped multisets retain their multiplicities and order", {
    a <- 2^60
    v <- c(-a, 0, a, 2 * a)
    expected <- rbind(c(-a, -a, 2 * a), c(-a, 0, a))
    expect_identical(
        partitionsGeneral(v, 3, freqs = c(2, 1, 1, 1), target = 0),
        expected
    )
})

test_that("unrepresentable partition spacing retains generic constraint results", {
    v <- c(-2^62, 2^62)
    # Both values fit int64_t, but their positive spacing of 2^63 does not.
    expect_identical(
        comboGeneral(v, 2, constraintFun = "sum", comparisonFun = "==",
                     limitConstraints = 0, keepResults = FALSE),
        matrix(v, nrow = 1L)
    )
})

test_that("partition mapping reports unsupported search and target ranges", {
    expect_error(
        partitionsGeneral(c(-2^62, 2^61), 3, repetition = TRUE, target = 0),
        "partition mapping search exceeds the supported integer range"
    )
    # The mapped target is 50000 * 50001, exceeding INT_MAX. Preparation
    # reaches the range check without attempting to enumerate these results.
    expect_error(
        partitionsGeneral(seq.int(-50000L, 50000L), 50000L,
                          repetition = TRUE, target = 0),
        "mapped partition target exceeds the supported integer range"
    )
    # Standard weak-composition mapping adds the width to the target. Use a
    # double source so validation reaches the guard without an integer row.
    expect_error(
        compositionsCount(c(0, 1), .Machine$integer.max,
                          repetition = TRUE, weak = TRUE),
        "mapped partition target exceeds the supported integer range"
    )
})
