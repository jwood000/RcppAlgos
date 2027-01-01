test_that("group counts and ranks agree across both precision thresholds", {
    # With two distinct sizes a row is determined by its first 26 elements.
    # For n = 56, choose(56, 26) lies between SampleLimit and 2^53.
    for (n in 55:57) {
        sizes <- c(26L, n - 26L)
        total <- gmp::chooseZ(n, 26L)
        count <- comboGroupsCount(n, grpSizes = sizes)
        it <- comboGroupsIter(n, grpSizes = sizes, nThreads = 2L)
        expect_identical(inherits(count, "bigz"), n == 57L)
        expect_identical(gmp::as.bigz(count), total)
        expect_identical(it@summary()$totalResults, count)

        # Cross from the last first group containing 1 to the first without it.
        boundary <- gmp::chooseZ(n - 1L, 25L)
        left <- c(1L, (n - 24L):n, 2L:(n - 25L))
        right <- c(2:27, 1L, 28:n)
        last <- c((n - 25L):n, seq_len(n - 26L))
        expect_identical(unname(it[[as.character(boundary)]]), left)
        expect_identical(unname(it@nextIter()), right)
        expect_identical(unname(it[[total]]), last)
        before <- it@summary()

        ranks <- c(total, gmp::as.bigz(1L), boundary + 1L, boundary, total)
        expected <- unname(rbind(last, seq_len(n), right, left, last))
        expect_identical(unname(it[[ranks]]), expected)
        expect_error(it[[total + 1L]], "maximum number of possible results")
        expect_identical(it@summary(), before)
        expect_identical(unname(it@currIter()), last)

        rows <- comboGroups(n, grpSizes = sizes, lower = boundary,
                            upper = boundary + 1L)
        expect_identical(unname(rows), unname(rbind(left, right)))
        samp <- comboGroupsSample(n, grpSizes = sizes, sampleVec = ranks,
                                  namedSample = TRUE, nThreads = 2L)
        expect_identical(rownames(samp), as.character(ranks))
        expect_identical(unname(samp), expected)
    }
})

test_that("distinct groups preserve order at the 64-bit product limit", {
    # The count times the first size fits uint64_t at n = 62, overflows
    # at n = 63, and the count itself exceeds uint64_t at n = 68.
    for (n in c(62L, 63L, 68L)) {
        g <- (n - 1L) %/% 2L
        it <- comboGroupsIter(n, grpSizes = c(g, n - g))
        boundary <- gmp::chooseZ(n - 1L, g - 1L)
        total <- gmp::chooseZ(n, g)
        ranks <- c(boundary, boundary + 1L, total)
        expected <- rbind(c(1L, (n - g + 2L):n, 2L:(n - g + 1L)),
                          c(2L:(g + 1L), 1L, (g + 2L):n),
                          c((n - g + 1L):n, seq_len(n - g)))
        expect_identical(unname(it[[ranks]]), expected)
    }
})

test_that("a group index can need more bits than the first inclusion count", {
    # For the final two groups, choose(34, 16) fits a 32-bit unsigned long
    # but the last zero-based index, choose(35, 17) - 1, does not.
    it <- comboGroupsIter(41L, grpSizes = c(1L, 2L, 3L, 17L, 18L))
    pos <- gmp::chooseZ(35L, 17L)
    expect_identical(unname(it[[pos]]), c(1:6, 25:41, 7:24))
})

test_that("a pair of equal groups preserves the minimum and suffix order", {
    # Count rows whose first group includes 1. The next row starts with 2.
    # choose(n, 7) first exceeds INT_MAX at n = 76.
    for (n in c(54L, 75L, 76L)) {
        it <- comboGroupsIter(n, grpSizes = c(7L, 7L, n - 14L))
        block <- gmp::chooseZ(n - 7L, 7L)
        boundary <- gmp::chooseZ(n - 1L, 6L) * block
        left <- c(1L, (n - 5L):n, (n - 12L):(n - 6L), 2L:(n - 13L))
        right <- c(2:15, 1L, 16:n)
        ranks <- c(block, block + 1L, boundary, boundary + 1L)
        expected <- rbind(c(1:7, (n - 6L):n, 8L:(n - 7L)),
                          c(1:6, 8L, 7L, 9:n), left, right)
        expect_identical(unname(it[[ranks]]), unname(expected))
    }

    # At 2^53 the next zero-based rank crosses the native conversion limit.
    sizes <- c(7L, 7L, 42L)
    it <- comboGroupsIter(56L, grpSizes = sizes)
    rank <- gmp::as.bigz(2)^53L
    rows <- comboGroups(56L, grpSizes = sizes, lower = rank, upper = rank + 2L)
    expect_identical(it[[rank + 0:2]], rows)
})

test_that("random group draws above R's sampling limit have exact names", {
    sizes <- c(26L, 30L)
    rows <- comboGroupsSample(56L, grpSizes = sizes, n = 3L,
                              seed = 42L, namedSample = TRUE)
    it <- comboGroupsIter(56L, grpSizes = sizes)
    expect_length(rownames(rows), 3L)
    expect_identical(unname(it[[rownames(rows)]]), unname(rows))
})

test_that("uniform and repeated group sizes preserve large local ranks", {
    # The 29!! pairings have at most 29 choices at any one step.
    pairs <- comboGroupsIter(30L, 15L, retType = "3Darray")
    total <- prod(seq(1, 29, 2))
    expect_identical(pairs@summary()$totalResults, total)
    rows <- pairs[[c(total, 1)]]
    expect_identical(unname(rows[1, , ]), rbind(1:15, 30:16))
    expect_identical(unname(rows[2, , ]), matrix(1:30, 2L))

    # Two equal groups fix the first element, leaving choose(55, 27) choices.
    halves <- comboGroupsIter(56L, 2L)
    expect_identical(unname(halves[[gmp::chooseZ(55L, 27L)]]),
                     c(1L, 30:56, 2:29))

    sizes <- c(6L, 6L, 58L)
    total <- (gmp::chooseZ(70L, 6L) * gmp::chooseZ(64L, 6L)) %/% 2L
    it <- comboGroupsIter(70L, grpSizes = sizes)
    expect_identical(it@summary()$totalResults, as.numeric(total))
    expect_identical(unname(it[[total]]), c(59L, 66:70, 60:65, 1:58))
})

test_that("a small group count can have more than 170 singletons", {
    it <- comboGroupsIter(202L, grpSizes = c(rep(1L, 200L), 2L))
    total <- as.integer(choose(202, 2))
    expect_identical(it@summary()$totalResults, total)
    expect_identical(unname(it[[total]]), c(3:202, 1:2))
})

test_that("group batches preserve positions when values repeat", {
    for (v in list(c(1L, 2L, 3L, 1L), c("a", "b", "c", "a"))) {
        # The two equal values occupy different positions in the first row.
        rows <- rbind(v[1:4], v[c(1, 3, 2, 4)], v[c(1, 4, 2, 3)])
        it <- comboGroupsIter(v, 2L)
        expect_identical(unname(it@nextNIter(1L)), rows[1L, , drop = FALSE])
        expect_identical(unname(it[[c(3L, 2L)]]), rows[c(3L, 2L), ])
        expect_identical(it@summary()$currentIndex, 1L)
        expect_identical(unname(it@currIter()), rows[1L, ])
        expect_identical(unname(it@nextIter()), rows[2L, ])
        expect_identical(unname(it@nextRemaining()), rows[3L, , drop = FALSE])

        it <- comboGroupsIter(v, 2L, retType = "3Darray")
        dim(rows) <- c(3L, 2L, 2L)
        expect_identical(unname(it@nextNIter(2L)), rows[1:2, , ])
        expect_identical(unname(it@currIter()), rows[2L, , ])
        expect_identical(unname(it@nextIter()), rows[3L, , ])
    }
})

test_that("uneven group batches retain the final worker's position", {
    for (n in c(20L, 60L)) {
        v <- c(seq_len(n - 1L), 1L)
        g <- n %/% 2L - 1L
        it <- comboGroupsIter(v, grpSizes = c(g, n - g), nThreads = 2L)

        # End the batch at the last first group containing position 1.
        boundary <- gmp::chooseZ(n - 1L, g - 1L)
        last <- v[c(1L, (n - g + 2L):n, 2L:(n - g + 1L))]
        nextRow <- v[c(2L:(g + 1L), 1L, (g + 2L):n)]
        it[[boundary - 20003L]]
        batch <- it@nextNIter(20003L)
        expect_identical(unname(batch[20003L, ]), last)
        expect_identical(unname(it@currIter()), last)
        expect_identical(unname(it@nextIter()), nextRow)
    }
})

test_that("comboGroupsIter produces correct results", {

    comboGroupsClassTest <- function(
        v_pass, n_grps = NULL, grp_sizes = NULL,
        ret = "matrix", testRand = TRUE
    ) {

        myResults <- vector(mode = "logical")

        myRows <- comboGroupsCount(v_pass, n_grps, grp_sizes)
        a <- comboGroupsIter(v_pass, n_grps, grp_sizes, ret)
        b <- comboGroups(v_pass, n_grps, grp_sizes, ret)

        myResults <- c(myResults, isTRUE(all.equal(
            a@summary()$totalResults, myRows)
        ))

        if (length(v_pass) == 1 && v_pass == 0) {
            myResults <- c(myResults, v_pass == a@sourceVector())
        } else if (length(v_pass) == 1) {
            myResults <- c(myResults, isTRUE(
                all.equal(abs(v_pass), length(a@sourceVector()))
            ))
        } else if (is.integer(v_pass) || is.numeric(v_pass)) {
            myResults <- c(myResults, isTRUE(
                all.equal(sort(v_pass), sort(a@sourceVector()))
            ))
        } else {
            myResults <- c(myResults, isTRUE(
                all.equal(v_pass, a@sourceVector())
            ))
        }

        if (testRand && ret == "matrix") {
            myResults <- c(myResults, isTRUE(
                all.equal(a@front(), b[1, ])
            ))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(),
                                                       b[1, ])))
            myResults <- c(myResults, isTRUE(all.equal(a@back(),
                                                       b[myRows, ])))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(),
                                                       b[myRows, ])))
        } else if (testRand) {
            myResults <- c(myResults, isTRUE(
                all.equal(a@front(), b[1, , ])
            ))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(),
                                                       b[1, , ])))
            myResults <- c(myResults, isTRUE(all.equal(a@back(),
                                                       b[myRows, , ])))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(),
                                                       b[myRows, , ])))
        }

        a@startOver()
        msg <- capture.output(noMore <- a@currIter())
        myResults <- c(myResults, is.null(noMore))
        myResults <- c(
            myResults,
            grepl("Iterator Initialized. To see the first", msg[1])
        )
        a1 <- b

        if (myRows) {
            if (ret == "matrix") {
                for (i in 1:myRows) {
                    a1[i, ] <- a@nextIter()
                }
            } else {
                for (i in 1:myRows) {
                    a1[i, , ] <- a@nextIter()
                }
            }

            myResults <- c(myResults, isTRUE(all.equal(a1, b)))
            a@startOver()
            num_iters <- if (myRows > 10) 3L else 1L
            numTest   <- as.integer(myRows / num_iters);

            s <- 1L
            e <- numTest

            if (num_iters == 1) {
                myResults <- c(
                    myResults, isTRUE(
                        all.equal(a@nextNIter(numTest), b)
                    )
                )

                a@startOver()
                exhaust   <- a@nextNIter(n = 3 * numTest)
                myResults <- c(myResults, identical(exhaust, b))
                msg       <- capture.output(noMore <- a@currIter())
                myResults <- c(myResults, is.null(noMore))
                myResults <- c(myResults, grepl("No more results", msg[1]))
                rm(exhaust)
            } else if (ret == "matrix") {
                for (i in 1:(num_iters - 1L)) {
                    myResults <- c(
                        myResults, isTRUE(
                            all.equal(a@nextNIter(numTest),
                                      b[s:e, , drop = FALSE])
                            )
                    )
                    s <- e + 1L
                    e <- e + numTest
                }

                myResults <- c(
                    myResults, isTRUE(
                        all.equal(a@nextRemaining(),
                                  b[s:myRows, , drop = FALSE])
                    )
                )

                a@startOver()
                stage_one <- a@nextNIter(n = 2 * numTest)
                exhaust   <- a@nextNIter(n = 3 * numTest)
                myResults <- c(myResults, identical(exhaust, b[s:myRows, , drop = FALSE]))
                msg       <- capture.output(noMore <- a@currIter())
                myResults <- c(myResults, is.null(noMore))
                myResults <- c(myResults, grepl("No more results", msg[1]))
                rm(stage_one, exhaust)
            } else {
                for (i in 1:(num_iters - 1L)) {
                    myResults <- c(
                        myResults, isTRUE(
                            all.equal(a@nextNIter(numTest),
                                      b[s:e, , ])
                        )
                    )
                    s <- e + 1L
                    e <- e + numTest
                }

                myResults <- c(
                    myResults, isTRUE(
                        all.equal(a@nextRemaining(),
                                  b[s:myRows, , ])
                    )
                )

                a@startOver()
                stage_one <- a@nextNIter(n = 2 * numTest)
                exhaust   <- a@nextNIter(n = 3 * numTest)
                myResults <- c(myResults, identical(exhaust, b[s:myRows, , ]))
                msg       <- capture.output(noMore <- a@currIter())
                myResults <- c(myResults, is.null(noMore))
                myResults <- c(myResults, grepl("No more results", msg[1]))
                rm(stage_one, exhaust)
            }

            a@startOver()
            myResults <- c(myResults, isTRUE(all.equal(a@nextRemaining(), b)))
            msg <- capture.output(noMore <- a@nextIter())
            myResults <- c(myResults, is.null(noMore))

            if (testRand) {
                a@back()
                msg <- capture.output(noMore <- a@nextNIter(1))
                myResults <- c(myResults, is.null(noMore))
                myResults <- c(myResults, "No more results." == msg[1])
                msg <- capture.output(noMore <- a@currIter())
                myResults <- c(myResults, "No more results." == msg[1])

                a@startOver()
                a@back()
                msg <- capture.output(noMore <- a@nextRemaining())
                myResults <- c(myResults, is.null(noMore))
                myResults <- c(myResults, "No more results." == msg[1])

                a@startOver()
                a@back()
                msg <- capture.output(noMore <- a@nextIter())
                myResults <- c(myResults, is.null(noMore))
                myResults <- c(myResults, "No more results." == msg[1])

                samp <- sample(myRows, numTest)
                one_samp <- sample(myRows, 1)

                if (ret == "matrix") {
                    myResults <- c(
                        myResults, isTRUE(all.equal(a[[samp]], b[samp, ]))
                    )

                    myResults <- c(
                        myResults, isTRUE(all.equal(a[[one_samp]],
                                                    b[one_samp, ]))
                    )
                } else {
                    myResults <- c(
                        myResults, isTRUE(all.equal(a[[samp]], b[samp, , ]))
                    )

                    myResults <- c(
                        myResults, isTRUE(all.equal(a[[one_samp]],
                                                    b[one_samp, , ]))
                    )
                }
            }
        } else {
            a@startOver()
            msg <- capture.output(noMore <- a@nextNIter(1))
            myResults <- c(myResults, is.null(noMore))
            myResults <- c(myResults, "No more results." == msg[1])
            msg <- capture.output(noMore <- a@currIter())
            myResults <- c(myResults, "No more results." == msg[1])

            a@startOver()
            msg <- capture.output(noMore <- a@nextIter())
            myResults <- c(myResults, is.null(noMore))
            myResults <- c(myResults, "No more results." == msg[1])

            a@startOver()
            msg <- capture.output(noMore <- a@nextRemaining())
            myResults <- c(myResults, is.null(noMore))
            myResults <- c(myResults, "No more results." == msg[1])
        }

        rm(a, a1, b)
        gc()
        all(myResults)
    }

    expect_true(comboGroupsClassTest(12, 3))
    expect_true(comboGroupsClassTest(runif(10) + rnorm(10) * 1i, 2))
    expect_true(comboGroupsClassTest(as.raw(1:10), grp_sizes = 1:4))
    expect_true(comboGroupsClassTest(sample(state.name, 10), grp_sizes = 4:1))
    expect_true(comboGroupsClassTest(12, 3, ret = "3Darray"))
    expect_true(comboGroupsClassTest(LETTERS[1:8], 2, ret = "3Darray"))
    expect_true(comboGroupsClassTest(as.factor(LETTERS[1:8]),
                                     4, ret = "3Darray"))
    expect_true(comboGroupsClassTest(8, 1))
    expect_true(comboGroupsClassTest(8, 8))

    ## Not tested right now. Sent email to r-devel
    # expect_true(comboGroupsClassTest(8, 1, ret = "3Darray"))
    # expect_true(comboGroupsClassTest(8, 8, ret = "3Darray"))

    expect_true(comboGroupsClassTest(12, grp_sizes = c(3, 3, 6)))
    expect_true(comboGroupsClassTest(12, grp_sizes = c(3, 4, 5)))
    expect_true(comboGroupsClassTest(11, grp_sizes = c(1, 2, 2, 3, 3)))
    expect_true(comboGroupsClassTest(1:4 + 0.1, grp_sizes = c(1, 1, 1, 1)))
    expect_true(comboGroupsClassTest(LETTERS[1:4], grp_sizes = c(1, 1, 2)))
    expect_true(comboGroupsClassTest(as.factor(state.abb[1:3]),
                                     grp_sizes = c(1, 2)))
    expect_true(comboGroupsClassTest(3, 1))
    expect_true(comboGroupsClassTest(1, 1))


    ###****************************** BIG TESTS *****************************###
    comboGroupsClassBigZTest <- function(
        v_pass, n_grps = NULL, grp_sizes = NULL,
        ret = "matrix", lenCheck = 1000, testRand = TRUE
    ) {

        myResults <- vector(mode = "logical")

        myRows <- comboGroupsCount(v_pass, n_grps, grp_sizes)
        a  <- comboGroupsIter(v_pass, n_grps, grp_sizes, ret)
        b1 <- comboGroups(v_pass, n_grps, grp_sizes, ret, upper = lenCheck)
        b2 <- comboGroups(v_pass, n_grps, grp_sizes, ret,
                          lower = gmp::sub.bigz(myRows, lenCheck - 1))

        myResults <- c(myResults, isTRUE(all.equal(
            a@summary()$totalResults, myRows)
        ))

        if (length(v_pass) == 1) {
            myResults <- c(myResults, isTRUE(
                all.equal(v_pass, length(a@sourceVector()))
            ))
        } else if (is.integer(v_pass) || is.numeric(v_pass)) {
            myResults <- c(myResults, isTRUE(
                all.equal(sort(v_pass), sort(a@sourceVector()))
            ))
        } else {
            myResults <- c(myResults, isTRUE(
                all.equal(v_pass, a@sourceVector())
            ))
        }

        if (ret == "matrix") {
            myResults <- c(myResults, isTRUE(
                all.equal(a@front(), b1[1 ,])
            ))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(),
                                                       b1[1 ,])))
            myResults <- c(myResults, isTRUE(all.equal(a@back(),
                                                       b2[lenCheck, ])))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(),
                                                       b2[lenCheck, ])))
        } else {
            myResults <- c(myResults, isTRUE(
                all.equal(a@front(), b1[1, ,])
            ))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(),
                                                       b1[1, ,])))
            myResults <- c(myResults, isTRUE(all.equal(a@back(),
                                                       b2[lenCheck, ,])))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(),
                                                       b2[lenCheck, ,])))
        }

        a@startOver()
        a1 <- b1

        if (ret == "matrix") {
            for (i in 1:lenCheck) {
                a1[i, ] <- a@nextIter()
            }
        } else {
            for (i in 1:lenCheck) {
                a1[i, ,] <- a@nextIter()
            }
        }

        myResults <- c(myResults, isTRUE(all.equal(a1, b1)))
        a@startOver()
        numTest <- as.integer(lenCheck / 3);
        s <- 1L
        e <- numTest

        if (ret == "matrix") {
            for (i in 1:3) {
                myResults <- c(myResults, isTRUE(all.equal(a@nextNIter(numTest),
                                                           b1[s:e, ])))
                s <- e + 1L
                e <- e + numTest
            }
        } else {
            for (i in 1:3) {
                myResults <- c(myResults, isTRUE(all.equal(a@nextNIter(numTest),
                                                           b1[s:e, ,])))
                s <- e + 1L
                e <- e + numTest
            }
        }

        a@startOver()
        a[[gmp::sub.bigz(myRows, lenCheck + numTest)]]
        a@nextNIter(numTest)
        myResults <- c(myResults, isTRUE(all.equal(a@nextRemaining(), b2)))

        t <- capture.output(a@nextIter())
        myResults <- c(myResults, is.null(a@nextIter()))
        myResults <- c(myResults, is.null(a@nextNIter(1)))
        myResults <- c(myResults, is.null(a@nextRemaining()))

        samp1 <- sample(lenCheck, 5)
        samp2 <- gmp::sub.bigz(myRows, lenCheck) + gmp::as.bigz(samp1)

        if (ret == "matrix") {
            myResults <- c(myResults, isTRUE(all.equal(a[[samp1]], b1[samp1, ])))
            myResults <- c(myResults, isTRUE(all.equal(a[[samp2]], b2[samp1, ])))
        } else {
            myResults <- c(myResults, isTRUE(all.equal(a[[samp1]], b1[samp1, ,])))
            myResults <- c(myResults, isTRUE(all.equal(a[[samp2]], b2[samp1, ,])))
        }

        rm(a, a1, b1, b2)
        gc()
        all(myResults)
    }

    expect_true(comboGroupsClassBigZTest(50, 10))
    expect_true(comboGroupsClassBigZTest(
        runif(50) + rnorm(50) * 1i, 5)
    )
    expect_true(comboGroupsClassBigZTest(
        as.raw(1:45), grp_sizes = 1:9)
    )
    expect_true(comboGroupsClassBigZTest(
        sample(state.name, 45), grp_sizes = 9:1)
    )
    expect_true(
        comboGroupsClassBigZTest(50, 10, ret = "3Darray")
    )
    expect_true(comboGroupsClassBigZTest(state.abb, 10, ret = "3Darray"))
    expect_true(comboGroupsClassBigZTest(
        as.factor(state.abb), 5, ret = "3Darray"
    ))
    expect_true(
        comboGroupsClassBigZTest(40, grp_sizes = c(9, 9, 22))
    )
    expect_true(
        comboGroupsClassBigZTest(42, grp_sizes = c(10, 10, 22))
    )
    expect_true(
        comboGroupsClassBigZTest(48, grp_sizes = 15:17)
    )
    expect_true(
        comboGroupsClassBigZTest(55, grp_sizes = rep(1:5, time = 1:5))
    )
    expect_true(
        comboGroupsClassBigZTest(state.name[1:40], grp_sizes = rep(1:4, 4))
    )
    expect_true(
        comboGroupsClassBigZTest(
            as.factor(state.abb), grp_sizes =
                rep(1:7, times = c(1, 4, 1, 2, 1, 3, 1))
            )
    )
})
