zero_partition_cases <- list(
    list(name = "partitions", general = partitionsGeneral,
         count = partitionsCount, sample = partitionsSample,
         rank = partitionsRank, iter = partitionsIter, extra = list()),
    list(name = "compositions", general = compositionsGeneral,
         count = compositionsCount, sample = compositionsSample,
         rank = compositionsRank, iter = compositionsIter,
         extra = list(weak = FALSE)),
    list(name = "weak compositions", general = compositionsGeneral,
         count = compositionsCount, sample = compositionsSample,
         rank = compositionsRank, iter = compositionsIter,
         extra = list(weak = TRUE))
)

for (case in zero_partition_cases) {
    test_that(paste("width-one", case$name, "return the target by rank"), {
        for (v in list(0:6, 1:6)) {
            args <- c(list(v = v, m = 1L, target = 6L), case$extra)
            it <- do.call(case$iter, args)
            expect_identical(it@front(), 6L)
            expect_identical(it@back(), 6L)
            expect_identical(it[[1L]], 6L)
            expect_identical(
                do.call(case$sample, c(args, list(sampleVec = 1L))),
                matrix(6L, 1L, 1L)
            )
        }
    })

    test_that(paste("zero-only", case$name, "retain their requested width"), {
        common <- c(list(v = 0L, repetition = TRUE, target = 0L), case$extra)
        args <- c(common, list(m = 3L))
        expected <- matrix(0L, nrow = 1L, ncol = 3L)

        expect_identical(do.call(case$general, args), expected)
        expect_identical(do.call(case$count, args), 1L)
        expect_identical(
            do.call(case$sample, c(args, list(sampleVec = 1L))), expected
        )
        expect_identical(do.call(case$rank, c(list(expected), common)), 1L)

        iter <- do.call(case$iter, args)
        expect_identical(iter@nextIter(), expected[1L, ])
        invisible(capture.output(exhausted <- iter@nextIter()))
        expect_null(exhausted)

        iter@startOver()
        invisible(capture.output(batch <- iter@nextNIter(2L)))
        expect_identical(batch, expected)
        invisible(capture.output(exhausted <- iter@nextIter()))
        expect_null(exhausted)

        iter@startOver()
        expect_identical(iter[[1L]], expected[1L, ])
        invisible(capture.output(exhausted <- iter@nextIter()))
        expect_null(exhausted)
    })

    test_that(paste("zero-only", case$name, "preserve defaults and output type"), {
        args <- c(list(v = 0L, repetition = TRUE, target = 0L), case$extra)
        expect_identical(do.call(case$general, args), matrix(0L, 1L, 1L))
        expect_identical(do.call(case$count, args), 1L)

        # Duplicate input values collapse to one repeatable zero while the
        # numeric input type and explicit width remain part of the result.
        args$v <- c(0, 0)
        args$m <- 2L
        expected <- matrix(0, nrow = 1L, ncol = 2L)
        expect_identical(do.call(case$general, args), expected)
        expect_identical(
            do.call(case$sample, c(args, list(sampleVec = 1L))), expected
        )
        iter <- do.call(case$iter, args)
        expect_identical(iter@nextIter(), expected[1L, ])

        args$target <- 1L
        expect_identical(
            do.call(case$general, args), matrix(numeric(), 0L, 2L)
        )
        expect_identical(do.call(case$count, args), 0L)
    })
}

test_that("width-one lookups follow the mapped origin", {
    # The mapped target is 3 on 0:6 and 4 on 1:7. Both select the fourth value.
    for (weak in c(FALSE, TRUE)) {
        it <- compositionsIter(0:6, 1L, target = 3L, weak = weak)
        expect_identical(it[[1L]], 3L)
    }
    expect_identical(
        compositionsSample(as.double(0:6), 1L, target = 0L, sampleVec = 1L),
        matrix(0, 1L, 1L)
    )

    # With inferred width, weak repetition shifts 0:1 to 1:2 before lookup.
    it <- compositionsIter(0:1, repetition = TRUE, weak = TRUE)
    expect_identical(it[[1L]], 1L)
})

test_that("adjacent zero domains retain their existing semantics", {
    expected <- matrix(0L, nrow = 1L, ncol = 3L)
    expect_identical(partitionsGeneral(0L, 3L, freqs = 3L, target = 0L),
                     expected)
    expect_identical(partitionsCount(0L, 3L, freqs = 3L, target = 0L), 1L)
    expect_identical(partitionsGeneral(0:1, 3L, repetition = TRUE, target = 0L),
                     expected)
    expect_identical(
        compositionsGeneral(0:1, 3L, repetition = TRUE,
                            target = 0L, weak = TRUE),
        expected
    )

    # The non-weak width is capped at the positive target. Weak compositions
    # retain the requested width, with zero allowed in either position.
    expect_identical(
        compositionsGeneral(0:1, 2L, repetition = TRUE,
                            target = 1L, weak = FALSE),
        matrix(1L, nrow = 1L, ncol = 1L)
    )
    expect_identical(
        compositionsGeneral(0:1, 2L, repetition = TRUE,
                            target = 1L, weak = TRUE),
        rbind(c(0L, 1L), c(1L, 0L))
    )
})

test_that("distinct compositions permute the parts after the padding", {
    freqs <- c(2L, 1L, 1L, 1L)
    expected <- rbind(c(0L, 0L, 1L, 2L), c(0L, 0L, 2L, 1L))

    for (scale in list(1L, 1, 2)) {
        v <- scale * (0:3)
        target <- scale * 3L
        expect_identical(
            compositionsGeneral(v, 4L, freqs = freqs, target = target),
            scale * expected
        )
        expect_identical(
            compositionsGeneral(v, 4L, freqs = freqs, target = target, lower = 2L),
            scale * expected[2L, , drop = FALSE]
        )
        it <- compositionsIter(v, 4L, freqs = freqs, target = target)
        expect_identical(it@nextNIter(1L), scale * expected[1L, , drop = FALSE])
        expect_identical(it@nextIter(), scale * expected[2L, ])
    }

    # In weak compositions the zeros can move to any position.
    weak <- compositionsGeneral(0:3, 4L, freqs = freqs, target = 3L, weak = TRUE)
    expect_identical(nrow(weak), 12L)
    expect_identical(weak[8L, ], c(1L, 0L, 2L, 0L))
})

test_that("weak distinct lookups can use the largest part after mapping", {
    # Shifting 0:4 to positive parts raises the target to 6 and the cap to 5.
    for (v in list(0:4, as.double(0:4))) {
        rows <- cbind(v[-3L], rev(v[-3L]))
        expect_identical(
            compositionsGeneral(v, 2L, target = 4L, weak = TRUE, lower = 3L),
            rows[3:4, ]
        )
        expect_identical(
            compositionsSample(v, 2L, target = 4L, weak = TRUE, sampleVec = 1:4),
            rows
        )
        expect_identical(compositionsRank(rows, v = v, target = 4L, weak = TRUE),
                         1:4)
        it <- compositionsIter(v, 2L, target = 4L, weak = TRUE)
        expect_identical(it@back(), rows[4L, ])
    }
})

test_that("distinct composition slices change padding at block boundaries", {
    # The first row with three positive parts has no zero in its second column.
    expect_identical(
        compositionsGeneral(0:5, 3L, target = 7L, lower = 4L, upper = 5L),
        rbind(c(0L, 5L, 2L), c(1L, 2L, 4L))
    )

    freqs <- c(3L, rep(1L, 6L))
    expected <- rbind(c(0L, 0L, 0L, 5L, 1L), c(0L, 0L, 1L, 2L, 3L),
                      c(0L, 0L, 1L, 3L, 2L))
    expect_identical(
        compositionsGeneral(0:6, 5L, freqs = freqs, target = 6L,
                            lower = 4L, upper = 6L),
        expected
    )
    it <- compositionsIter(0:6, 5L, freqs = freqs, target = 6L)
    expect_identical(it@nextNIter(4L)[4L, ], expected[1L, ])
    expect_identical(it@nextNIter(2L), expected[2:3, ])
})

test_that("constrained combinations and permutations retain repeated zeros", {
    expected <- matrix(0L, nrow = 1L, ncol = 3L)
    for (fun in list(comboGeneral, permuteGeneral)) {
        expect_identical(
            fun(0L, 3L, repetition = TRUE, constraintFun = "sum",
                comparisonFun = "==", limitConstraints = 0L,
                keepResults = FALSE),
            expected
        )
    }
})
