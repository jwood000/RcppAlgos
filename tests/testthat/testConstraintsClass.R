context("testing ConstraintsClass")

test_that("width-one filters resume across calls and restart after exhaustion", {
    for (iter in list(comboIter, permuteIter)) {
        it <- iter(1:3, 1L, constraintFun = "sum", comparisonFun = "<",
                   limitConstraints = 4L, keepResults = FALSE)
        expect_identical(c(it@nextIter(), it@nextIter(), it@nextIter()), 1:3)
        expect_identical(it@currIter(), 3L)
        expect_output(expect_null(it@nextIter()), "No more results")

        it@startOver()
        expect_identical(it@nextNIter(2L), matrix(1:2, ncol = 1L))
        expect_identical(it@nextRemaining(), matrix(3L, 1L, 1L))
    }
})

test_that("width-one filters preserve duplicates and switch comparisons", {
    for (iter in list(comboIter, permuteIter)) {
        # Skip 1 and keep both copies of the inclusive lower bound.
        it <- iter(c(1L, 2L, 2L, 3L, 4L), 1L, constraintFun = "sum",
                   comparisonFun = c(">=", "<="), limitConstraints = 2:3,
                   keepResults = FALSE)
        expect_identical(it@nextIter(), 2L)
        expect_identical(it@nextRemaining(), matrix(2:3, ncol = 1L))

        # The second comparison scans the source in descending order.
        it <- iter(as.double(1:6), 1L, freqs = c(2L, rep(1L, 5L)),
                   constraintFun = "sum", comparisonFun = c("<", ">"),
                   limitConstraints = c(3, 4), keepResults = TRUE)
        expect_identical(it@nextNIter(3L), matrix(c(1, 2, 6), 3L, 2L))
        expect_identical(it@nextIter(), c(5, 5))
        expect_identical(it@summary()$currentIndex, 4L)
        it@startOver()
        expect_identical(it@nextRemaining(), matrix(c(1, 2, 6, 5), 4L, 2L))
    }
})

test_that("partial permutations stop at the final candidate when filtering", {
    v <- c(-2L, 1L, 3L)
    f <- rep(1L, 3L)
    expect_identical(
        permuteGeneral(v, 1L, freqs = f, lower = 2L, upper = 3L,
                       constraintFun = "prod", comparisonFun = ">",
                       limitConstraints = 0L, keepResults = FALSE),
        matrix(c(1L, 3L), ncol = 1L)
    )

    rows <- rbind(c(-2L, 1L), c(-2L, 3L), c(1L, -2L), c(3L, -2L))
    check <- function(v, freqs) {
        args <- list(v, 2L, freqs = freqs, constraintFun = "prod",
                     comparisonFun = "<", limitConstraints = 0L,
                     keepResults = FALSE)
        # The last candidate has a positive product. The search must
        # detect exhaustion even when it cannot fill the requested batch.
        expect_identical(do.call(permuteGeneral, args), rows)
        it <- do.call(permuteIter, args)
        expect_identical(it@nextNIter(3L), rows[1:3, ])
        expect_identical(it@nextRemaining(), rows[4L, , drop = FALSE])
        it@startOver()
        expect_identical(it@nextNIter(10L), rows)
    }

    check(v, f)
    check(v, c(1L, 1L, 2L)) # The last candidate is (3, 3).
    # Removing the missing value leaves one copy of each retained value.
    check(c(3L, NA_integer_, -2L, 1L), c(1L, 2L, 1L, 1L))
})

test_that("filtered batches resume after the last matching position", {
    # (-3, -2) fails. The next two candidates both give (-3, 1).
    for (iter in list(comboIter, permuteIter)) {
        for (keep in c(FALSE, TRUE)) {
            it <- iter(c(-3L, -2L, 1L, 1L, 2L), 2L, constraintFun = "prod",
                       comparisonFun = "<", limitConstraints = 0L,
                       keepResults = keep)
            first <- c(-3L, 1L, if (keep) -3L)
            third <- c(-3L, 2L, if (keep) -6L)
            expect_identical(it@nextNIter(2L), unname(rbind(first, first)))
            expect_identical(it@currIter(), first)
            expect_identical(it@nextIter(), third)
        }
    }
})

test_that("filtered repetition uses each distinct value regardless of input order", {
    rows <- rbind(c(-3L, 1L), c(-2L, 1L))
    for (v in list(c(-3L, -2L, 1L, 1L), c(-3L, 1L, -2L, 1L))) {
        args <- list(v, repetition = TRUE, constraintFun = "prod",
                     comparisonFun = "<", limitConstraints = 0L,
                     keepResults = FALSE)
        check <- function(general, iter, expected) {
            inputs <- c(args, list(m = 2L))
            expect_identical(do.call(general, inputs), expected)
            it <- do.call(iter, inputs)
            expect_identical(it@sourceVector(), c(-3L, -2L, 1L))
            expect_identical(it@nextIter(), expected[1L, ])
            expect_identical(it@nextRemaining(), expected[-1L, , drop = FALSE])
        }

        check(comboGeneral, comboIter, rows)
        check(permuteGeneral, permuteIter, rbind(rows, rows[, 2:1]))

        # The default width still comes from the original input.
        expect_identical(do.call(comboGeneral, c(args, list(upper = 1L))),
                         matrix(c(-3L, -3L, -3L, 1L), nrow = 1L))

        # Supplying frequencies or just computing sums retains both copies.
        expect_identical(
            do.call(comboGeneral, c(args, list(m = 2L, freqs = rep(1L, 4L)))),
            rows[c(1L, 1L, 2L, 2L), ]
        )
        it <- comboIter(v, 2L, TRUE, constraintFun = "sum")
        expect_identical(it@sourceVector(), v)
    }
})

test_that("filtered iterators count matches and report exhaustion once after restart", {
    check <- function(iter, fun, total) {
        it <- iter(c(-3L, -2L, 1L, 1L, 2L), 2L, constraintFun = fun,
                   comparisonFun = "<", limitConstraints = 0L)
        expect_identical(it@summary()$currentIndex, 0L)
        expect_identical(nrow(it@nextNIter(100L)), total)
        info <- it@summary()
        expect_identical(info$currentIndex, total)
        expect_true(is.na(info$totalResults) && is.na(info$totalRemaining))

        # Restart with a pending exhaustion message, then use only single
        # steps. Exhausting the new traversal should print just once.
        it@startOver()
        expect_identical(it@summary()$currentIndex, 0L)
        for (i in seq_len(total)) it@nextIter()
        expect_identical(it@summary()$currentIndex, total)
        expect_output(expect_null(it@nextIter()), "No more results")
        expect_silent(expect_null(it@nextIter()))
        expect_identical(it@summary()$currentIndex, total)

        it@startOver()
        it@nextIter()
        it@nextNIter(2L)
        expect_identical(it@summary()$currentIndex, 3L)
        expect_identical(nrow(it@nextRemaining()), total - 3L)
        expect_identical(it@summary()$currentIndex, total)
    }

    # Negative products use the special iterator. Negative sums use the
    # general iterator and replace (-2, 2) with (-3, -2) among the matches.
    for (fun in c("prod", "sum")) {
        check(comboIter, fun, 6L)
        check(permuteIter, fun, 12L)
    }
})

test_that("filtered summaries preserve small positions with GMP candidate counts", {
    # Both candidate counts exceed 2^53. The first rows all include -1.
    v <- c(-1L, rep(1L, 59L))
    for (iter in list(comboIter, permuteIter)) {
        it <- iter(v, 28L, constraintFun = "prod", comparisonFun = "<",
                   limitConstraints = 0L, keepResults = TRUE)
        expect_identical(nrow(it@nextNIter(2L)), 2L)
        expect_identical(it@summary()$currentIndex, 2L)
        third <- it@nextIter()
        expect_identical(it@currIter(), third)
        expect_identical(it@summary()$currentIndex, 3L)
        it@startOver()
        expect_identical(it@summary()$currentIndex, 0L)
    }
})

test_that("negative product iterators restart with sorted multiplicities", {
    # A negative value makes the product constraint traverse candidate rows.
    args <- list(c(2L, -1L), 2L, freqs = c(2L, 1L), constraintFun = "prod",
                 comparisonFun = ">=", limitConstraints = -10L,
                 keepResults = FALSE)
    rows <- rbind(c(-1L, 2L), c(2L, -1L), c(2L, 2L))
    check <- function(fun, expected) {
        iter <- do.call(fun, args)
        expect_identical(iter@nextIter(), expected[1L, ])
        expect_identical(iter@nextRemaining(), expected[-1L, , drop = FALSE])
        iter@startOver()
        expect_identical(iter@nextRemaining(), expected)
    }
    check(comboIter, rows[-2L, ])
    check(permuteIter, rows)
})

test_that("ConstraintsClass produces correct results", {

    constraintsClassTest <- function(v_pass, m_pass = NULL, rep = FALSE,
                                     fr = NULL, tar, fun, comp,
                                     keep = FALSE, tol = NULL,
                                     expect_zero_res = FALSE, IsComb = TRUE) {

        myResults <- vector(mode = "logical")

        if (IsComb) {
            a <- comboIter(v_pass, m_pass, rep, fr, constraintFun = fun,
                           comparisonFun = comp, limitConstraints = tar,
                           keepResults = keep, tolerance = tol)
            b <- comboGeneral(v_pass, m_pass, rep, fr, constraintFun = fun,
                              comparisonFun = comp, limitConstraints = tar,
                              keepResults = keep, tolerance = tol)
        } else {
            a <- permuteIter(v_pass, m_pass, rep, fr, constraintFun = fun,
                             comparisonFun = comp, limitConstraints = tar,
                             keepResults = keep, tolerance = tol)
            b <- permuteGeneral(v_pass, m_pass, rep, fr, constraintFun = fun,
                                comparisonFun = comp, limitConstraints = tar,
                                keepResults = keep, tolerance = tol)

            if (fun == "sum" && length(comp) == 1 && comp == "==") {
                parts <- partitionsGeneral(
                    v_pass, m_pass, rep, freqs = fr, target = tar
                )

                res <- do.call(
                    rbind,
                    lapply(
                        seq_len(nrow(parts)), function(i) {
                            permuteGeneral(table(parts[i, ]))
                        }
                    )
                )

                myResults <- c(myResults, identical(res, b))
            }
        }

        myRows <- nrow(b)
        myResults <- c(myResults,
                       if (expect_zero_res) myRows == 0 else myRows > 0)
        myResults <- c(myResults, is.na(a@summary()$totalResults))

        if (length(v_pass) == 1) {
            myResults <- c(myResults, isTRUE(
                all.equal(abs(v_pass), length(a@sourceVector()))
            ))
        } else {
            myResults <- c(myResults, isTRUE(
                all.equal(sort(v_pass), a@sourceVector())
            ))
        }

        a1 <- b

        if (myRows) {
            a@nextIter()
            myResults <- c(myResults, all.equal(a@currIter(), b[1, ]))
            a@startOver()

            for (i in 1:myRows) {
                a1[i, ] <- a@nextIter()
            }

            myResults <- c(myResults, isTRUE(all.equal(a1, b)))
        }

        msg <- capture.output(noMore <- a@nextIter())
        myResults <- c(myResults, is.null(noMore))
        myResults <- c(myResults, msg[1] == "No more results.")
        myResults <- c(myResults, is.null(a@nextNIter(1)))
        myResults <- c(myResults, is.null(a@nextRemaining()))
        myResults <- c(myResults, is.null(a@nextIter()))
        a@startOver()

        if (myRows) {
            numTest <- as.integer(myRows / 3);

            s <- 1L
            e <- numTest

            for (i in 1:3) {
                myResults <- c(myResults, isTRUE(all.equal(a@nextNIter(numTest),
                                                           b[s:e, ])))
                s <- e + 1L
                e <- e + numTest
            }
        }

        idx <- a@summary()$currentIndex

        while (idx < myRows) {
            a@nextNIter(1)
            idx <- idx + 1L
        }

        capture.output(noMore <- a@nextNIter(1))
        myResults <- c(myResults, is.null(noMore))

        if (myRows) {
            a@startOver()
            stage_one <- a@nextNIter(n = 2 * numTest)
            exhaust   <- a@nextNIter(n = 3 * numTest)
            myResults <- c(myResults, identical(exhaust, b[(2 * numTest + 1L):myRows, ]))
            msg       <- capture.output(noMore <- a@currIter())
            myResults <- c(myResults, is.null(noMore))
            myResults <- c(myResults, grepl("No more results", msg[1]))
            rm(stage_one, exhaust)
        }

        a@startOver()

        if (myRows) {
            myResults <- c(myResults, isTRUE(all.equal(a@nextRemaining(), b)))
        }

        a@startOver()
        if (myRows) tmp <- a@nextNIter(myRows)
        msg <- capture.output(noMore <- a@nextNIter(1))
        myResults <- c(myResults, is.null(noMore))
        myResults <- c(myResults, msg[1] == "No more results.")

        a@startOver()
        if (myRows) tmp <- a@nextNIter(myRows)
        msg <- capture.output(noMore <- a@nextRemaining())
        myResults <- c(myResults, is.null(noMore))
        myResults <- c(myResults, msg[1] == "No more results.")

        a@startOver()
        if (myRows) tmp <- a@nextNIter(numTest)

        if (myRows) {
            myResults <- c(
                myResults,
                isTRUE(all.equal(a@nextRemaining(), b[(numTest + 1L):myRows, ]))
            )
        }

        myResults <- c(myResults, is.null(noMore))

        rm(a, a1, b)
        gc()
        all(myResults)
    }

    ## no viable results 1st
    expect_true(constraintsClassTest(10, 7, fun = "sum",
                                     comp = c(">","<"), tar = c(49, 51),
                                     expect_zero_res = TRUE))
    expect_true(constraintsClassTest(10, 7, fun = "sum",
                                     comp = c(">","<"), tar = c(40, 45)))

    set.seed(13)
    rSet = 1:10 + rnorm(10)
    ## no viable results 1st
    expect_true(constraintsClassTest(rSet, 7, TRUE, fun = "sum",
                                     comp = ">=", tar = 100,
                                     expect_zero_res = TRUE))
    expect_true(constraintsClassTest(rSet, 7, TRUE, fun = "sum",
                                     comp = c(">=","<="),
                                     tar = c(42.50001, 45.76277)))
    expect_true(constraintsClassTest(rSet, 7, TRUE, fun = "sum",
                                     comp = c("<=",">="),
                                     tar = c(20.05669, 60.93901), keep = TRUE))

    ## This test fails for version prior to 2.8.1
    expect_true(constraintsClassTest(rSet, 7, TRUE, fun = "sum",
                                     comp = c("<=",">="),
                                     tar = c(20.05669, 60.93901), keep = TRUE,
                                     IsComb = FALSE))

    ## no viable results 1st
    expect_true(constraintsClassTest(10, 7, fr = rep(2:3, 5), fun = "sum",
                                     comp = ">", tar = 100,
                                     expect_zero_res = TRUE))

    expect_true(constraintsClassTest(10, 7, fr = rep(3, 10), fun = "sum",
                                     comp = c("<=",">"),
                                     tar = c(50, 47), keep = TRUE))

    ## This test fails for version prior to 2.8.1
    expect_true(constraintsClassTest(10, 7, fr = rep(3, 10), fun = "sum",
                                     comp = c("<=",">"),
                                     tar = c(50, 47), keep = TRUE,
                                     IsComb = FALSE))

    expect_true(constraintsClassTest(10, 7, fr = rep(3, 10), fun = "max",
                                     comp = c("<=",">"), tar = c(9, 7)))

    expect_true(constraintsClassTest(10, 7, fr = rep(3, 10), fun = "min",
                                     comp = "==", tar = 3))

    ## no viable results 1st
    expect_true(constraintsClassTest(5, 7, TRUE, fun = "prod",
                                     comp = "<", tar = -1,
                                     expect_zero_res = TRUE))
    expect_true(constraintsClassTest(5, 7, TRUE, fun = "prod",
                                     comp = c(">=","<="),
                                     tar = c(2000, 5000)))
    ## Need special
    expect_true(constraintsClassTest(-5, 7, TRUE, fun = "prod",
                                     comp = c(">=","<="),
                                     tar = c(2000, 5000),
                                     keep = TRUE, expect_zero_res = TRUE))
    expect_true(constraintsClassTest(-5, 7, TRUE, fun = "prod",
                                     comp = c("<=",">="),
                                     tar = c(-2000, -5000),
                                     keep = TRUE))

    set.seed(42)
    s <- runif(10, -5, 5)
    expect_true(constraintsClassTest(
        s, 5, fr = rep(2:3, 5), fun = "prod",
        comp = ">", tar = 1000, keep = TRUE
    ))

    expect_true(constraintsClassTest(
        s, 5, fun = "prod", comp = "==", tar = 100, tol = 10, keep = TRUE
    ))

    ## Testing sums in a range
    expect_true(constraintsClassTest(
        c(NA, 1:10), 8, TRUE, fun = "sum", comp = c("=>","=<"), tar = c(72, 78)
    ))

    ## This test fails for version prior to 2.8.1
    expect_true(constraintsClassTest(
        c(NA, 1:10), 8, TRUE, fun = "sum",
        comp = c("=>","=<"), tar = c(72, 78), IsComb = FALSE
    ))

    ## This test fails for version prior to 2.8.1
    expect_true(constraintsClassTest(0:10, 8, TRUE, fun = "sum",
                                     comp = c(">","<"), tar = c(9, 11),
                                     IsComb = FALSE))

    ## Permutation Partition tests
    ## "PrmRepPartNoZ"
    expect_true(
        constraintsClassTest(
            20, 5, TRUE, fun = "sum", comp = "==", tar = 20, IsComb = FALSE
        )
    )

    ## "PrmRepPart"
    expect_true(
        constraintsClassTest(
            0:20, 5, TRUE, fun = "sum", comp = "==", tar = 20, IsComb = FALSE
        )
    )

    ## "PrmRepCapped"
    expect_true(
        constraintsClassTest(
            12, 5, TRUE, fun = "sum", comp = "==", tar = 30, IsComb = FALSE
        )
    )

    ## "PrmDstPartNoZ"
    expect_identical(permutePartsDesign(8, 3, target = 8)$partition_type,
                     "PrmDstPartNoZ")
    expect_true(
        constraintsClassTest(
            8, 3, fun = "sum", comp = "==", tar = 8, IsComb = FALSE
        )
    )

    ## "PrmDstPrtOneZ"
    expect_true(
        constraintsClassTest(
            0:25, 5, fun = "sum", comp = "==", tar = 25, IsComb = FALSE
        )
    )

    ## "PrmDstPartMZ"
    expect_true(
        constraintsClassTest(
            0:25, 5, fr = c(3, rep(1, 25)),
            fun = "sum", comp = "==", tar = 25, IsComb = FALSE
        )
    )

    ## Test table method
    expect_identical(
        permuteGeneral(0:25, 5, freqs = c(3, rep(1, 25)),
                       constraintFun = "sum", comparisonFun = "==",
                       limitConstraints = 25),
        permuteGeneral(table(c(0L, 0L, 0L, 1:25)), 5,
                       constraintFun = "sum", comparisonFun = "==",
                       limitConstraints = 25)
    )

    ## "PrmDstPrtCap"
    expect_true(
        constraintsClassTest(
            0:15, 5, fun = "sum", comp = "==", tar = 35, IsComb = FALSE
        )
    )

    ## "PrmDstPrtCap"
    expect_true(
        constraintsClassTest(
            15, 5, fun = "sum", comp = "==", tar = 35, IsComb = FALSE
        )
    )

    ## "PrmDstPrtCapMZ"
    expect_true(
        constraintsClassTest(
            0:15, 5, fr = c(3, rep(1, 15)),
            fun = "sum", comp = "==", tar = 35, IsComb = FALSE
        )
    )

    ## Test table method
    expect_identical(
        permuteGeneral(0:15, 5, freqs = c(3, rep(1, 15)),
                       constraintFun = "sum", comparisonFun = "==",
                       limitConstraints = 35),
        permuteGeneral(table(c(0L, 0L, 0L, 1:15)), 5,
                       constraintFun = "sum", comparisonFun = "==",
                       limitConstraints = 35)
    )

    ## "PrmMultiset"
    expect_true(
        constraintsClassTest(
            0:20, 6, fr = c(5, rep(1:4, 5)),
            fun = "sum", comp = "==", tar = 20, IsComb = FALSE
        )
    )

    ## "PrmMultiset"
    expect_true(
        constraintsClassTest(
            20, 6, fr = rep(1:4, 5),
            fun = "sum", comp = "==", tar = 20, IsComb = FALSE
        )
    )

    ## "PrmMultiset"
    expect_true(
        constraintsClassTest(
            12, 5, fr = rep(1:4, 3),
            fun = "sum", comp = "==", tar = 30, IsComb = FALSE
        )
    )

    ## "PrmMultiset"
    expect_true(
        constraintsClassTest(
            0:12, 5, fr = c(4, rep(1:4, 3)),
            fun = "sum", comp = "==", tar = 30, IsComb = FALSE
        )
    )

    expect_true(constraintsClassTest(0:10, 8, TRUE, fun = "sum",
                                     comp = c(">","<"), tar = c(9, 11),
                                     IsComb = FALSE))


    comp1 = c("<", "<=")
    comp2 = c(">", ">=")

    ## Test that unsorted vector is being handled properly
    ## for both numeric and integer type vectors
    # identical(sort(scrambled), 1:10)
    # [1] TRUE
    scrambled = as.integer(c(8, 2, 5, 1, 6, 3, 4, 7))
    scramFreqs = rep(1:5, 2)[scrambled]
    funs <- c("sum", "prod", "mean", "max", "min")
    m <- 7

    allCombs1 = lapply(funs, function(f) {
        comboGeneral(8, m, freqs = rep(1:4, 2), constraintFun = f)
    })

    ## ensure the left bound is in the solution space
    tars = lapply(allCombs1, function(x) {
        vals <- sort(x[, m + 1])
        t <- quantile(as.numeric(names(table(vals))),
                      c(0.25, 0.75), names = FALSE)
        t[1] <- vals[findInterval(t[1], vals)]
        t
    })

    for (f in seq_along(funs)) {
        for (i in 1:2) {

            if (i == 1) {
                a = comp1
                b = comp2
            } else {
                a = comp2
                b = comp1
            }

            for (j in a) {
                for (k in b) {
                    expect_true(constraintsClassTest(scrambled, m,
                                                     fr = scramFreqs,
                                                     fun = funs[f],
                                                     comp = c(j, k),
                                                     tar = tars[[f]],
                                                     tol = 0))
                }
            }
        }
    }

    allCombs1 = lapply(funs, function(f) {
        comboGeneral(8, m, TRUE, constraintFun = f, keepResults = TRUE)
    })

    ## ensure the right bound is in the solution space
    tars = lapply(allCombs1, function(x) {
        vals <- sort(x[, m + 1])
        t <- quantile(as.numeric(names(table(vals))),
                      c(0.25, 0.75), names = FALSE)
        t[2] <- vals[findInterval(t[2], vals)]
        t
    })

    for (f in seq_along(funs)) {
        for (i in 1:2) {

            if (i == 1) {
                a = comp1
                b = comp2
            } else {
                a = comp2
                b = comp1
            }

            for (j in a) {
                for (k in b) {
                    expect_true(constraintsClassTest(8, m, TRUE,
                                                     fun = funs[f],
                                                     comp = c(j, k),
                                                     tar = tars[[f]],
                                                     tol = 0))
                }
            }
        }
    }

    allCombs1 = lapply(funs, function(f) {
        comboGeneral(15, m, constraintFun = f, keepResults = TRUE)
    })

    ## ensure the both bounds are in the solution space
    tars = lapply(allCombs1, function(x) {
        vals <- sort(x[, m + 1])
        t <- quantile(as.numeric(names(table(vals))),
                      c(0.25, 0.75), names = FALSE)
        t <- vals[findInterval(t, vals)]
        t
    })

    for (f in seq_along(funs)) {
        for (i in 1:2) {

            if (i == 1) {
                a = comp1
                b = comp2
            } else {
                a = comp2
                b = comp1
            }

            for (j in a) {
                for (k in b) {
                    expect_true(constraintsClassTest(15, m,
                                                     fun = funs[f],
                                                     comp = c(j, k),
                                                     tar = tars[[f]],
                                                     tol = 0))
                }
            }
        }
    }
})
