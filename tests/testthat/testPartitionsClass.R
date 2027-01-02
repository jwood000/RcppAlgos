DEBUG_TIMING <- identical(Sys.getenv("RCPPALGOS_DEBUG_TIMING"), "1")

time_raw  <- Sys.getenv("RCPPALGOS_TIME_LIMIT", unset = "")
time_init <- suppressWarnings(as.numeric(time_raw))

TIME_LIMIT <- if (!nzchar(time_raw) || is.na(time_init)) {
    .Machine$double.xmax
} else {
    time_init
}

test_that(paste("partitionsGeneral and partitionsIter produces empty",
                "matrix when there are no partitions"), {

    ### *************************** Partitions **************************** ###
    ## Distinct case
    expect_identical(partitionsGeneral(10, 5),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- partitionsIter(10, 5)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Mapped version
    expect_identical(partitionsGeneral((1:10) * 3L + 13L, 5, target = 95L),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- partitionsIter((1:10) * 3L + 13L, 5, target = 95L)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Distinct case with comboGeneral
    expect_identical(comboGeneral(10, 5, constraintFun = "prod",
                                  comparisonFun = "==",
                                  limitConstraints = 7),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- comboIter(10, 5, constraintFun = "prod",
                      comparisonFun = "==", limitConstraints = 7)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Mapped version
    expect_identical(comboGeneral((1:10) * 3L + 13L, 5, constraintFun = "prod",
                                  comparisonFun = "==",
                                  limitConstraints = 7),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- comboIter((1:10) * 3L + 13L, 5, constraintFun = "prod",
                      comparisonFun = "==", limitConstraints = 7)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Repetition case
    expect_identical(partitionsGeneral(10, 11, TRUE),
                     matrix(integer(0), nrow = 0, ncol = 11))
    iter <- partitionsIter(10, 11, TRUE)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Mapped version
    expect_identical(partitionsGeneral((1:10) * 3L + 13L, 11, TRUE),
                     matrix(integer(0), nrow = 0, ncol = 11))
    iter <- partitionsIter((1:10) * 3L + 13L, 11, TRUE)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Repetition case with comboGeneral
    expect_identical(comboGeneral(10, 5, TRUE,
                                  constraintFun = "prod",
                                  comparisonFun = "==",
                                  limitConstraints = 17),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- comboIter(10, 5, TRUE, constraintFun = "prod",
                      comparisonFun = "==", limitConstraints = 17)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Mapped version
    expect_identical(comboGeneral((1:10) * 3L + 13L, 5, TRUE,
                                  constraintFun = "prod",
                                  comparisonFun = "==",
                                  limitConstraints = 17),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- comboIter((1:10) * 3L + 13L, 5, TRUE, constraintFun = "prod",
                      comparisonFun = "==", limitConstraints = 17)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Multiset case
    expect_identical(partitionsGeneral(10, 5, freqs = rep(1:2, 5)),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- partitionsIter(10, 5, freqs = rep(1:2, 5))
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Mapped version
    expect_identical(partitionsGeneral((1:10) * 3L + 13L, 5,
                                       freqs = rep(1:2, 5)),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- partitionsIter((1:10) * 3L + 13L, 5, freqs = rep(1:2, 5))
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Multiset case with comboGeneral
    expect_identical(comboGeneral(10, 5, freqs = rep(1:2, 5),
                                  constraintFun = "prod",
                                  comparisonFun = "==",
                                  limitConstraints = 7),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- comboIter(10, 5, freqs = rep(1:2, 5), constraintFun = "prod",
                      comparisonFun = "==", limitConstraints = 7)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Mapped version
    expect_identical(comboGeneral((1:10) * 3L + 13L, 5, freqs = rep(1:2, 5),
                                  constraintFun = "prod",
                                  comparisonFun = "==",
                                  limitConstraints = 7),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- comboIter((1:10) * 3L + 13L, 5, freqs = rep(1:2, 5),
                      constraintFun = "prod",
                      comparisonFun = "==", limitConstraints = 7)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ### ************************** Compositions *************************** ###
    ## Distinct case
    expect_identical(compositionsGeneral(10, 5),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- compositionsIter(10, 5)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Mapped version
    expect_identical(compositionsGeneral((1:10) * 3L + 13L, 5, target = 95L),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- compositionsIter((1:10) * 3L + 13L, 5, target = 95L)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Distinct case with permuteGeneral
    expect_identical(permuteGeneral(10, 5, constraintFun = "prod",
                                  comparisonFun = "==",
                                  limitConstraints = 7),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- permuteIter(10, 5, constraintFun = "prod",
                      comparisonFun = "==", limitConstraints = 7)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Mapped version
    expect_identical(permuteGeneral((1:10) * 3L + 13L, 5, constraintFun = "prod",
                                  comparisonFun = "==",
                                  limitConstraints = 7),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- permuteIter((1:10) * 3L + 13L, 5, constraintFun = "prod",
                      comparisonFun = "==", limitConstraints = 7)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Repetition case
    expect_identical(compositionsGeneral(10, 11, TRUE),
                     matrix(integer(0), nrow = 0, ncol = 11))
    iter <- compositionsIter(10, 11, TRUE)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Mapped version
    expect_identical(compositionsGeneral((1:10) * 3L + 13L, 11, TRUE),
                     matrix(integer(0), nrow = 0, ncol = 11))
    iter <- compositionsIter((1:10) * 3L + 13L, 11, TRUE)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Repetition case with permuteGeneral
    expect_identical(permuteGeneral(10, 5, TRUE,
                                  constraintFun = "prod",
                                  comparisonFun = "==",
                                  limitConstraints = 17),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- permuteIter(10, 5, TRUE, constraintFun = "prod",
                      comparisonFun = "==", limitConstraints = 17)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Mapped version
    expect_identical(permuteGeneral((1:10) * 3L + 13L, 5, TRUE,
                                  constraintFun = "prod",
                                  comparisonFun = "==",
                                  limitConstraints = 17),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- permuteIter((1:10) * 3L + 13L, 5, TRUE, constraintFun = "prod",
                      comparisonFun = "==", limitConstraints = 17)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Multiset case with permuteGeneral
    expect_identical(permuteGeneral(10, 5, freqs = rep(1:2, 5),
                                  constraintFun = "prod",
                                  comparisonFun = "==",
                                  limitConstraints = 7),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- permuteIter(10, 5, freqs = rep(1:2, 5), constraintFun = "prod",
                      comparisonFun = "==", limitConstraints = 7)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## Mapped version
    expect_identical(permuteGeneral((1:10) * 3L + 13L, 5, freqs = rep(1:2, 5),
                                  constraintFun = "prod",
                                  comparisonFun = "==",
                                  limitConstraints = 7),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- permuteIter((1:10) * 3L + 13L, 5, freqs = rep(1:2, 5),
                      constraintFun = "prod",
                      comparisonFun = "==", limitConstraints = 7)
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    ## ********** Multiset case doesn't exist yet for compositions **********
    skip(paste("Multiset compositions not implemented yet;",
               "kept as a spec for future work."))
    expect_identical(compositionsGeneral(10, 5, freqs = rep(1:2, 5)),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- compositionsIter(10, 5, freqs = rep(1:2, 5))
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)

    expect_identical(compositionsGeneral((1:10) * 3L + 13L, 5, freqs = rep(1:2, 5)),
                     matrix(integer(0), nrow = 0, ncol = 5))
    iter <- compositionsIter((1:10) * 3L + 13L, 5, freqs = rep(1:2, 5))
    msg <- capture.output(noMore <- iter@nextIter())
    expect_null(noMore)
})

test_that("standard double rows keep their values across batches and jumps", {
    v <- as.double(1:6)
    rows <- rbind(c(1, 5), c(2, 4), c(4, 2), c(5, 1))
    expect_identical(compositionsGeneral(v, 2L, target = 6L), rows)
    expect_identical(partitionsGeneral(v, 2L, target = 6L), rows[1:2, ])

    it <- compositionsIter(v, 2L, target = 6L)
    expect_identical(it@nextIter(), rows[1L, ])
    expect_identical(it@nextNIter(2L), rows[2:3, ])
    expect_identical(it@currIter(), rows[3L, ])
    expect_identical(it@nextIter(), rows[4L, ])
    expect_identical(it[[2L]], rows[2L, ])
    expect_identical(it@nextRemaining(), rows[3:4, ])
    expect_identical(it@front(), rows[1L, ])
    expect_identical(it@back(), rows[4L, ])

    it <- comboIter(v, 2L, constraintFun = "sum", comparisonFun = "==",
                    limitConstraints = 6L, keepResults = TRUE)
    expect_identical(it@nextIter(), c(1, 5, 6))
    expect_identical(it@nextRemaining(), matrix(c(2, 4, 6), 1L))
})

test_that("multiset partition batches keep the requested sum column", {
    ## Both sources map to the same two partitions. The second target is
    ## 4 billion, so the result column must use the original sum.
    for (v in list(1:3, (1:3) * 1e9)) {
        target <- 2L * v[2L]
        rows <- rbind(v[c(1L, 3L)], v[c(2L, 2L)])

        for (keep in c(FALSE, TRUE)) {
            expected <- if (keep) unname(cbind(rows, target)) else rows
            it <- comboIter(v, 2L, freqs = c(1L, 2L, 1L),
                            constraintFun = "sum", comparisonFun = "==",
                            limitConstraints = target, keepResults = keep)

            expect_identical(it@nextNIter(2L), expected)
            expect_identical(it@currIter(), expected[2L, ])
            it@startOver()
            expect_identical(it@nextNIter(1L), expected[1L, , drop = FALSE])
            expect_identical(it@currIter(), expected[1L, ])
            expect_identical(it@nextRemaining(), expected[2L, , drop = FALSE])
            expect_null(it@nextIter())
            it@startOver()
            expect_identical(it@nextRemaining(), expected)
        }
    }
})

test_that("multiset partition jumps restore the available copies", {
    it <- partitionsIter(1:5, 3L, freqs = c(1L, 2L, 1L, 2L, 1L), target = 9L)
    rows <- rbind(c(1L, 3L, 5L), c(1L, 4L, 4L),
                  c(2L, 2L, 5L), c(2L, 3L, 4L))

    ## Jumping to row two frees the 5 used by row one.
    expect_identical(it[[2L]], rows[2L, ])
    expect_identical(it@nextIter(), rows[3L, ])
    expect_identical(it[[2L]], rows[2L, ])
    expect_identical(it@nextNIter(2L), rows[3:4, ])
    expect_identical(it@currIter(), rows[4L, ])

    ## Returning to the front makes both copies of 4 available again.
    expect_identical(it@back(), rows[4L, ])
    expect_identical(it@front(), rows[1L, ])
    expect_identical(it@nextRemaining(), rows[2:4, ])
    it@startOver()
    expect_identical(it@nextNIter(4L), rows)
})

test_that("multiset jumps restore frequencies with GMP counts", {
    it <- partitionsIter(1:100, 20L, freqs = rep(2:4, length.out = 100L),
                         target = 500L)
    expect_s3_class(it@summary()$totalResults, "bigz")
    prefix <- c(rep(1:5, c(2L, 3L, 4L, 2L, 3L)), 6L)
    expect_identical(it[[2L]], c(prefix, 54L, 98L, 99L, 100L, 100L))
    expect_identical(it@nextIter(), c(prefix, 54L, 99L, 99L, 99L, 100L))
})

test_that("partition iterator ranks follow the constrained count", {
    # Coefficients of x^(n - 30) in the product of 1/(1 - x^j), j = 1:30.
    # These totals lie below SampleLimit, between the limits, and above 2^53.
    totals <- gmp::as.bigz(c("4439342739207616", "4699146685887392",
                             "9212984735745681"))
    for (i in 1:3) {
        n <- c(349L, 350L, 362L)[i]
        it <- partitionsIter(n, 30L, repetition = TRUE, nThreads = 2L)
        first <- c(rep(1L, 29L), n - 29L)
        second <- c(rep(1L, 28L), 2L, n - 30L)
        last <- rep(n %/% 30L, 30L) + as.integer(seq_len(30L) > 30L - n %% 30L)

        expect_identical(inherits(it@summary()$totalResults, "bigz"), i == 3L)
        expect_identical(gmp::as.bigz(it@summary()$totalResults), totals[i])
        expect_identical(it[[1L]], first)
        before <- it@summary()
        ranks <- c(totals[i], gmp::as.bigz(1L), totals[i])
        expect_identical(it[[ranks]], unname(rbind(last, first, last)))
        expect_error(it[[totals[i] + 1L]], "maximum number of possible results")
        expect_identical(it@summary(), before)
        expect_identical(it@nextIter(), second)
        expect_identical(it[[as.character(totals[i])]], last)
    }
})

test_that("composition random access crosses a large first-part boundary", {
    # The first choose(55, 25) compositions of 57 into 27 parts start with 1.
    it <- compositionsIter(57L, 27L, repetition = TRUE)
    boundary <- as.numeric(gmp::chooseZ(55L, 25L))
    left <- c(1L, 31L, rep(1L, 25L))
    right <- c(2L, rep(1L, 25L), 30L)
    expect_identical(it[[boundary]], left)
    expect_identical(it[[c(boundary + 1, boundary)]], unname(rbind(right, left)))
    expect_identical(it@summary()$currentIndex, boundary)
    expect_identical(it@currIter(), left)
    expect_identical(it@nextIter(), right)
})

test_that("partitionsIter produces correct results", {

    partitionClassTest <- function(
        v_pass, m_pass = NULL, rep = FALSE, fr = NULL, tar = NULL,
        testRand = TRUE, IsComposition = FALSE, IsWeak = FALSE,
        sanity = TRUE, requiresWidthRebuild = FALSE, maxSample = 24L
    ) {

        start_time <- Sys.time()
        myResults <- vector(mode = "logical")

        if (IsComposition) {
            if (class(v_pass) != "table") {
                myRows <- compositionsCount(
                    v_pass, m_pass, rep, fr, tar, IsWeak
                )
                a <- compositionsIter(v_pass, m_pass, rep, fr, tar, IsWeak)
                a2 <- compositionsIter(v_pass, m_pass, rep, fr, tar, IsWeak)
                b <- compositionsGeneral(v_pass, m_pass, rep, fr, tar, IsWeak)
            } else {
                a <- compositionsIter(v_pass, m_pass, tar, weak = IsWeak)
                a2 <- compositionsIter(v_pass, m_pass, tar, weak = IsWeak)
                b <- compositionsGeneral(v_pass, m_pass, tar, weak = IsWeak)
                myRows <- compositionsCount(v_pass, m_pass, tar, weak = IsWeak)
            }

            if (sanity) {
                perm_tar <- sum(b[1, ])

                b1 <- if (!requiresWidthRebuild) {
                    if (class(v_pass) != "table") {
                        permuteGeneral(
                            v = v_pass, m = ncol(b), repetition = rep, freqs = fr,
                            constraintFun = "sum", comparisonFun = "==",
                            limitConstraints = perm_tar
                        )
                    } else {
                        permuteGeneral(
                            v = v_pass, m = ncol(b),
                            constraintFun = "sum", comparisonFun = "==",
                            limitConstraints = perm_tar
                        )
                    }
                } else {
                    min_m <- max(1, ncol(b) - sum(0 == b[1, ]))
                    max_m <- ncol(b)
                    new_v <- if (class(v_pass) == "table") {
                        temp <- as.integer(names(v_pass))
                        temp[-which(temp == 0)]
                    } else if (is.null(fr)) {
                        v_pass[-which(v_pass == 0)]
                    } else {
                        v_pass[-which(fr == max(fr))]
                    }

                    do.call(
                        rbind,
                        lapply(min_m:max_m, function(width) {
                            perms <- permuteGeneral(
                                v = new_v, m = width, repetition = rep,
                                constraintFun = "sum", comparisonFun = "==",
                                limitConstraints = perm_tar
                            )

                            if (width < max_m) {
                                if (class(perms[1, ]) == "integer") {
                                    myMat <- cbind(0L, perms)
                                    count <- 1L

                                    while (ncol(myMat) < max_m) {
                                        myMat <- cbind(0L, myMat)

                                    }

                                    return(myMat)
                                } else {
                                    myMat <- cbind(0, perms)

                                    while (ncol(myMat) < max_m) {
                                        myMat <- cbind(0, myMat)
                                    }

                                    return(myMat)
                                }
                            } else {
                                return(perms)
                            }
                        })
                    )
                }

                b1 <- b1[do.call(order, as.data.frame(b1)), , drop = FALSE]
                myResults <- c(myResults, identical(b1, b))
            }
        } else {
            if (class(v_pass) != "table") {
                a <- partitionsIter(v_pass, m_pass, rep, fr, tar)
                a2 <- partitionsIter(v_pass, m_pass, rep, fr, tar)
                b <- partitionsGeneral(v_pass, m_pass, rep, fr, tar)
                myRows <- partitionsCount(v_pass, m_pass, rep, fr, tar)
            } else {
                a <- partitionsIter(v_pass, m_pass, tar)
                a2 <- partitionsIter(v_pass, m_pass, tar)
                b <- partitionsGeneral(v_pass, m_pass, tar)
                myRows <- partitionsCount(v_pass, m_pass, tar)
            }
        }

        myResults <- c(myResults, isTRUE(all.equal(
            a@summary()$totalResults, myRows)
        ))

        if (length(v_pass) == 1 && v_pass == 0) {
            myResults <- c(myResults, v_pass == a@sourceVector())
        } else if (length(v_pass) == 1) {
            myResults <- c(myResults, isTRUE(
                all.equal(abs(v_pass), length(a@sourceVector()))
            ))
        } else if (class(v_pass) != "table") {
            myResults <- c(myResults, isTRUE(
                all.equal(sort(v_pass), a@sourceVector())
            ))
        }

        if (testRand) {
            myResults <- c(myResults, isTRUE(
                all.equal(a@front(), b[1 ,])
            ))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(),
                                                       b[1 ,])))
            myResults <- c(myResults, isTRUE(all.equal(a@back(),
                                                       b[myRows, ])))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(),
                                                       b[myRows, ])))
        }

        a@startOver()
        msg <- capture.output(noMore <- a@currIter())
        myResults <- c(myResults, is.null(noMore))
        myResults <- c(myResults, grepl("Iterator Initialized. To see the first", msg[1]))
        a1 <- b

        if (myRows) {
            for (i in 1:myRows) {
                a1[i, ] <- a@nextIter()
            }

            myResults <- c(myResults, isTRUE(all.equal(a1, b)))
            a@startOver()
            num_iters <- if (myRows > 10) 3L else 1L
            numTest   <- as.integer(myRows / num_iters);

            if (num_iters == 1) {
                myResults <- c(
                    myResults, isTRUE(all.equal(a@nextNIter(numTest), b))
                )

                a@startOver()
                exhaust   <- a@nextNIter(n = 3 * numTest)
                myResults <- c(myResults, identical(exhaust, b))
                msg       <- capture.output(noMore <- a@currIter())
                myResults <- c(myResults, is.null(noMore))
                myResults <- c(myResults, grepl("No more results", msg[1]))
                rm(exhaust)
            } else {
                s <- 1L
                e <- numTest

                for (i in 1:(num_iters - 1L)) {
                    myResults <- c(
                        myResults, isTRUE(all.equal(a@nextNIter(numTest),
                                                    b[s:e, , drop = FALSE]))
                    )
                    s <- e + 1L
                    e <- e + numTest
                }

                myResults <- c(
                    myResults, isTRUE(all.equal(a@nextRemaining(),
                                                b[s:myRows, , drop = FALSE]))
                )

                a@startOver()
                stage_one <- a@nextNIter(n = 2 * numTest)
                exhaust   <- a@nextNIter(n = 3 * numTest)
                myResults <- c(myResults, identical(exhaust, b[s:myRows, , drop = FALSE]))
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

                # Keep endpoint and interior random access, including an
                # out-of-order request, without unranking a third of the
                # entire result set for every iterator fixture.
                samp <- unique(c(myRows, 1L, as.integer(seq(
                    1L, myRows, length.out = min(myRows, maxSample)
                ))))
                myResults <- c(myResults, isTRUE(all.equal(a[[samp]], b[samp, ])))

                ## Now we check Multi-index Partitions sampling followed by
                ## currIter() and nextIter(), checking that both position and
                ## traversal state remain unchanged.
                a@startOver()
                a2@startOver()

                if (numTest < myRows) {
                    a@nextNIter(numTest)
                    a2@nextNIter(numTest)
                } else {
                    a@nextNIter(numTest - 1L)
                    a2@nextNIter(numTest - 1L)
                }

                a[[samp]]

                myResults <- c(
                    myResults,
                    isTRUE(
                        all.equal(a@summary()$currentIndex,
                                  a2@summary()$currentIndex)
                    )
                )
                myResults <- c(
                    myResults, isTRUE(all.equal(a@currIter(), a2@currIter()))
                )
                myResults <- c(
                    myResults, isTRUE(all.equal(a@nextIter(), a2@nextIter()))
                )

                one_samp <- max(1L, as.integer(myRows %/% 2L))
                myResults <- c(myResults, isTRUE(all.equal(a[[one_samp]], b[one_samp, ])))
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

        end_time <- Sys.time()
        total_time <- as.double(difftime(end_time, start_time), units = "secs")

        if (DEBUG_TIMING && total_time > TIME_LIMIT) {
            warning(
                sprintf(
                    "SLOW TEST: %.2fs (limit %.2fs)", total_time, TIME_LIMIT
                ),
                call. = FALSE
            )
        }

        rm(a, a1, a2, b)
        all(myResults)
    }

    #### Trivial Cases
    expect_true(partitionClassTest(0, testRand = FALSE))
    expect_true(partitionClassTest(1, testRand = FALSE))
    expect_true(partitionClassTest(2, testRand = FALSE))
    expect_true(partitionClassTest(0, IsComposition = TRUE, testRand = FALSE))
    expect_true(partitionClassTest(1, IsComposition = TRUE, testRand = FALSE))
    expect_true(partitionClassTest(2, IsComposition = TRUE, testRand = FALSE))
    expect_true(partitionClassTest(0, rep = TRUE, testRand = FALSE))
    expect_true(partitionClassTest(1, rep = TRUE, testRand = FALSE))
    expect_true(partitionClassTest(2, rep = TRUE, testRand = FALSE))
    expect_true(partitionClassTest(2, rep = TRUE, testRand = FALSE,
                                   IsComposition = TRUE))
    expect_true(partitionClassTest(0:1, rep = TRUE, testRand = FALSE))
    expect_true(partitionClassTest(0:1, rep = TRUE, testRand = FALSE,
                                   IsComposition = TRUE))
    expect_true(partitionClassTest(0:1, rep = TRUE, testRand = FALSE,
                                   IsComposition = TRUE, IsWeak = TRUE))
    expect_true(partitionClassTest(0:2, rep = TRUE, testRand = FALSE))
    expect_true(partitionClassTest(
        0:2, rep = TRUE, testRand = FALSE, IsComposition = TRUE,
        requiresWidthRebuild = TRUE
    ))
    expect_true(partitionClassTest(0:2, rep = TRUE, testRand = FALSE,
                                   IsComposition = TRUE, IsWeak = TRUE))
    expect_true(partitionClassTest(-1, testRand = FALSE))
    expect_true(partitionClassTest(-2, testRand = FALSE))
    expect_true(partitionClassTest(-1, IsComposition = TRUE, testRand = FALSE))
    expect_true(partitionClassTest(-2, IsComposition = TRUE, testRand = FALSE))
    expect_true(partitionClassTest(-1, rep = TRUE, testRand = FALSE))
    expect_true(partitionClassTest(-2, rep = TRUE, testRand = FALSE))
    expect_true(partitionClassTest(-1:0, rep = TRUE, testRand = FALSE))
    expect_true(partitionClassTest(-2:0, rep = TRUE, testRand = FALSE))
    expect_true(partitionClassTest(-1:0, rep = TRUE, tar = -1,
                                   testRand = FALSE))
    expect_true(partitionClassTest(-2:0, rep = TRUE, tar = -2,
                                   testRand = FALSE))
    expect_true(partitionClassTest(-2:0, 2, rep = TRUE,
                                   tar = -2, testRand = FALSE,
                                   IsComposition = TRUE))
    expect_true(partitionClassTest(-2:0, 2, rep = TRUE,
                                   tar = -2, testRand = FALSE,
                                   IsComposition = TRUE, IsWeak = TRUE))
    expect_true(partitionClassTest(0:3, fr = c(2, rep(1, 3)),
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))

    #### Distinct; Length determined internally; No zero;
    expect_true(partitionClassTest(189))
    expect_true(partitionClassTest(35, IsComposition = TRUE))
    expect_true(partitionClassTest(0:10, fr = c(2, rep(1, 10)),
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest(0:16, fr = c(4, rep(1, 16)),
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))

    ## Using class table
    expect_true(partitionClassTest(table(c(0L, 0L, 1:10)),
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest(table(c(0L, 0L, 0L, 1:10)),
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))

    #### Distinct; Length determined internally; One zero;
    expect_true(partitionClassTest(0:50))
    expect_true(partitionClassTest(0:30, IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest(0:25, IsComposition = TRUE, IsWeak = TRUE))

    #### Distinct; Specific Length; No zero
    expect_true(partitionClassTest(50, 5))
    expect_true(partitionClassTest(40, 5, IsComposition = TRUE))

    #### Mapped version
    ## 50 * 3 + 6 * 5 = 180
    expect_true(partitionClassTest(6 + (1:50) * 3, 5, tar = 180))

    #### Compositions Mapped version
    ## 40 * 3 + 6 * 5 = 150
    expect_true(partitionClassTest(6 + (1:40) * 3, 5, tar = 150,
                                   IsComposition = TRUE))

    #### Distinct; Specific Length; One zero
    expect_true(partitionClassTest(0:50, 5))
    expect_true(partitionClassTest(0:40, 5, IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest(0:40, 5, IsComposition = TRUE,
                                   IsWeak = TRUE))
    expect_true(partitionClassTest(0:15, 5, tar = 30,
                                   IsComposition = TRUE, IsWeak = TRUE))

    #### Mapped version
    expect_true(partitionClassTest(6 + (0:50) * 3, 5, tar = 180))
    expect_true(partitionClassTest(6 + (0:40) * 3, 5, tar = 150,
                                   IsComposition = TRUE))
    expect_true(partitionClassTest(6 + (0:40) * 3, 5, tar = 150,
                                   IsComposition = TRUE, IsWeak = TRUE))

    #### Distinct; Specific Length; Multiple Zeros; Not enough to maximize
    expect_true(partitionClassTest(0:50, 9, fr = c(4, rep(1, 50))))
    expect_true(partitionClassTest(0:30, 7, fr = c(4, rep(1, 30)),
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest(0:25, 6, fr = c(4, rep(1, 25)),
                                   IsComposition = TRUE, IsWeak = TRUE))

    #### Mapped version
    ## 50 * 13 + 7 * 9 = 713
    expect_true(partitionClassTest(7 + (0:50) * 13, 9,
                                   fr = c(4, rep(1, 50)), tar = 713))

    ## The mapped case would lead to 456330 results which would take too
    ## long to test:
    ##
    ##        compositionsCount(
    ##            7 + (0:30) * 13, 7,
    ##            freqs = c(4, rep(1, 30)),
    ##            target = 439
    ##        )
    ##        [1] 456330
    ##
    ## Prior to version 2.10.2, we did not have a solution for this case. Now,
    ## we found a clever way to map this to multi-zero weak case as the shifted
    ## first value is treated as a normal part and not merely padding.
    ##
    ## For completeness, we reduced the size of the output while honoring the
    ## original problem (a mapped case where the first value has a
    ## multiplicity greater than 1).
    expect_true(partitionClassTest(7 + (0:20) * 13, 7, fr = c(4, rep(1, 20)),
                                   tar = 309, IsComposition = TRUE))

    ## If we don't shift the results, we should be able to yield results.
    ## - target will be determined internally to 13 * 30 = 390
    expect_true(partitionClassTest((0:30) * 13, 7, fr = c(4, rep(1, 30)),
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest((0:25) * 13, 6, fr = c(4, rep(1, 25)),
                                   IsComposition = TRUE, IsWeak = TRUE))

    #### Distinct; Specific Length; Multiple Zeros; Enough to maximize;
    #### Length is restrictive
    expect_true(partitionClassTest(0:50, 5, fr = c(8, rep(1, 50))))
    expect_true(partitionClassTest(0:30, 5, fr = c(7, rep(1, 30)),
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest(0:30, 5, fr = c(7, rep(1, 30)),
                                   IsComposition = TRUE, IsWeak = TRUE))

    ## Using class table
    expect_true(partitionClassTest(table(c(rep(0L, 7), 1:30)), 5,
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest(table(c(rep(0L, 7), 1:30)), 5,
                                   IsComposition = TRUE, IsWeak = TRUE))

    #### Mapped version
    ## 50 * 13 + 7 * 5 = 713
    ##
    ## 30 * 13 + 7 * 5 = 425
    expect_true(partitionClassTest(7 + (0:50) * 13, 5,
                                   fr = c(8, rep(1, 50)), tar = 685))
    expect_true(partitionClassTest(7 + (0:30) * 13, 5,
                                   fr = c(7, rep(1, 30)), tar = 425,
                                   IsComposition = TRUE))

    ## Again not shifting the source vector yields results.
    ## 30 * 13 = 390
    expect_true(partitionClassTest((0:30) * 13, 5, fr = c(7, rep(1, 30)),
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest((0:30) * 13, 5, fr = c(7, rep(1, 30)),
                                   IsComposition = TRUE, IsWeak = TRUE))

    ## Using class table
    expect_true(partitionClassTest(table(c(rep(0L, 7), (1:30) * 13)), 5,
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest(table(c(rep(0L, 7), (1:30) * 13)), 5,
                                   IsComposition = TRUE, IsWeak = TRUE))

    #### Distinct; Length determined internally; Multiple Zeros;
    #### Enough to maximize;
    expect_true(partitionClassTest(0:50, fr = c(50, rep(1, 50))))
    expect_true(partitionClassTest(0:30, fr = c(30, rep(1, 30)),
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest(0:25, fr = c(25, rep(1, 25)),
                                   IsComposition = TRUE, IsWeak = TRUE))

    #### Mapped Versions
    ## N.B. We don't shift
    ## We have to explicitly set the width as the internal code will try
    ## maximize given the inputs. When we have 25, the max width is 6
    ## (i.e. sum(1:7) = 28 > 25 > sum(1:76) = 21). When we multiply by 17,
    ## we will get a huge width (40 to be exact). This causes major issues
    ## when we are dealing with the weak case.
    expect_true(partitionClassTest((0:50) * 17, 9, fr = c(50, rep(1, 50))))
    expect_true(partitionClassTest((0:30) * 17, 7, fr = c(30, rep(1, 30)),
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest((0:25) * 17, 6, fr = c(25, rep(1, 25)),
                                   IsComposition = TRUE, IsWeak = TRUE))

    #### Distinct; Specific Length; No Zeros; Specific Target;
    expect_true(partitionClassTest(30, 8, tar = 75))
    expect_true(
        partitionClassTest(
            20, 5, tar = 55, IsComposition = TRUE, testRand = FALSE
        )
    )

    #### Mapped Versions
    ## 8 * 97 + 75 * 3 = 1001
    ##
    ## 5 * 97 + 55 * 3 = 650
    expect_true(partitionClassTest(97L + (1:30) * 3L, 8, tar = 1001L))
    expect_true(
        partitionClassTest(
            97L + (1:20) * 3L, 5, tar = 650L,
            IsComposition = TRUE, testRand = FALSE
        )
    )

    #### Distinct; Specific Length; Multi-Zeros; Specific Target;
    expect_true(partitionClassTest(0:30, 6, tar = 75, fr = c(3, rep(1, 30)),
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest(0:10, 6, tar = 33, fr = c(3, rep(1, 10)),
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest(0:10, 6, tar = 33, fr = c(3, rep(1, 10)),
                                   IsComposition = TRUE, IsWeak = TRUE))
    expect_true(partitionClassTest(0:15, 7, fr = c(4, rep(1, 15)), tar = 32,
                                   IsComposition = TRUE, testRand = FALSE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest(0:15, 6, fr = c(4, rep(1, 15)), tar = 32,
                                   IsComposition = TRUE, IsWeak = TRUE))

    #### Mapped Versions
    ## 13 * 75 = 975
    ##
    ## 13 * 33 = 429
    expect_true(
        partitionClassTest((0:30) * 13L, 6, tar = 975L, fr = c(3, rep(1, 30)),
                           requiresWidthRebuild = TRUE)
    )
    expect_true(
        partitionClassTest((0:10) * 13L, 6, tar = 429L, fr = c(3, rep(1, 10)),
                           IsComposition = TRUE, requiresWidthRebuild = TRUE)
    )
    expect_true(
        partitionClassTest((0:10) * 13L, 6, tar = 429L, fr = c(3, rep(1, 10)),
                           IsComposition = TRUE, IsWeak = TRUE)
    )

    #### Repetition; Length determined internally; Multiple Zero;
    expect_true(partitionClassTest(0:30, rep = TRUE))
    #### Mapped version
    ## 19 * 30 + 30 * 3e9 = 90000000570
    expect_true(partitionClassTest(19 + (0:30) * 3e9, 30,
                                   rep = TRUE, tar = 90000000570))

    expect_true(partitionClassTest(0:15, rep = TRUE,
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest(0:7, rep = TRUE, IsWeak = TRUE,
                                   IsComposition = TRUE))
    #### Mapped version
    ## 15 * 3e9 = 45000000000
    comp <- compositionsGeneral((0:15) * 3e9, 15, repetition = TRUE,
                                target = 45000000000)
    expect_equal(nrow(comp), compositionsCount(0:15, repetition = TRUE))
    expect_equal(comp[nrow(comp), ], rep(3e9, 15))
    expect_equal(comp[1, ], c(rep(0, 14), 45000000000))
    expect_true(partitionClassTest((0:15) * 3e9, 15,
                                   rep = TRUE, tar = 45000000000,
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))

    #### Mapped version
    ## 7 * 3e9 = 21000000000
    comp <- compositionsGeneral((0:7) * 3e9, 7, repetition = TRUE,
                                weak = TRUE, target = 21000000000)
    expect_equal(nrow(comp), compositionsCount(0:7, repetition = TRUE,
                                               weak = TRUE))
    expect_equal(comp[nrow(comp), ], c(21000000000, rep(0, 6)))
    expect_equal(comp[1, ], c(rep(0, 6), 21000000000))
    expect_true(partitionClassTest((0:7) * 3e9, 7, rep = TRUE,
                                   IsWeak = TRUE, tar = 21000000000,
                                   IsComposition = TRUE))

    #### Repetition; Specific Length; No zero
    expect_true(partitionClassTest(50, 5, TRUE))
    #### Mapped version
    ## 19 * 5 + 50 * 3 = 245
    expect_true(partitionClassTest(19 + (1:50) * 3, 5, TRUE, tar = 245))

    expect_true(partitionClassTest(20, 5, TRUE, IsComposition = TRUE))
    #### Mapped version
    ## 20 * 3 = 60
    expect_true(partitionClassTest((1:20) * 3, 5, TRUE, tar = 60,
                                   IsComposition = TRUE))

    #### Repetition; Specific Length; Zero included
    expect_true(partitionClassTest(0:30, 10, rep = TRUE))
    #### Mapped version
    ## 19 * 10 + 30 * 3 = 280
    expect_true(partitionClassTest(19 + (0:30) * 3, 10,
                                   rep = TRUE, tar = 280))

    expect_true(partitionClassTest(0:20, 5, rep = TRUE,
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest(0:20, 5, rep = TRUE,
                                   IsComposition = TRUE,
                                   IsWeak = TRUE))

    #### Mapped version
    ## 20 * 3 = 60
    expect_true(partitionClassTest((0:20) * 3, 5,
                                   rep = TRUE, tar = 60,
                                   IsComposition = TRUE,
                                   requiresWidthRebuild = TRUE))
    expect_true(partitionClassTest((0:20) * 3, 5, IsWeak = TRUE,
                                   rep = TRUE, tar = 60,
                                   IsComposition = TRUE))

    #### Repetition; Specific Length; No Zeros; Specific Target;
    expect_true(partitionClassTest(20, 10, rep = TRUE, tar = 45))

    #### Repetition; Compositions; No Zeros; Capped (i.e. Specific Target)
    ## "CompRepCapped"
    expect_true(
        partitionClassTest(10, 6, rep = TRUE, tar = 25, IsComposition = TRUE)
    )

    #### Mapped version
    ## 25 * 1234 + 6 * 17 = 30952
    expect_true(
        partitionClassTest(
            17 + (1:10) * 1234, 6, rep = TRUE, tar = 30952, IsComposition = TRUE
        )
    )

    #### Repetition; Compositions; No Zeros; Capped (i.e. Specific Target)
    ## "CompRepCapped"
    expect_true(
        partitionClassTest(5, 8, rep = TRUE, tar = 25, IsComposition = TRUE)
    )

    #### Mapped version
    ## 25 * 1234 + 8 * 17 = 30952
    expect_true(
        partitionClassTest(
            17 + (1:5) * 1234, 8, rep = TRUE, tar = 30986, IsComposition = TRUE
        )
    )

    #### Repetition; Compositions; Zero inc.; Capped (i.e. Specific Target)
    ## "CompRepCapZero"
    expect_true(
        partitionClassTest(0:10, 6, rep = TRUE, tar = 25, IsComposition = TRUE,
                           requiresWidthRebuild = TRUE)
    )

    #### Mapped version
    ## 25 * 1234 = 30850
    expect_true(
        partitionClassTest(
            (0:10) * 1234, 6, rep = TRUE, tar = 30850, IsComposition = TRUE,
            requiresWidthRebuild = TRUE
        )
    )

    #### Repetition; Compositions; Zero inc.; Capped (i.e. Specific Target)
    ## "CompRepCapZero"
    expect_true(
        partitionClassTest(0:5, 8, rep = TRUE, tar = 20, IsComposition = TRUE,
                           requiresWidthRebuild = TRUE)
    )

    #### Repetition; Weak Compositions; Zero inc.; Capped (i.e. Specific Target)
    ## "CompRepWeakCap"
    expect_true(
        partitionClassTest(0:5, 7, rep = TRUE, tar = 20,
                           IsComposition = TRUE, IsWeak = TRUE)
    )

    #### Repetition; Weak Compositions; Zero inc.; Capped (i.e. Specific Target)
    ## "CompRepWeakCap"
    expect_true(
        partitionClassTest(0:10, 6, rep = TRUE, tar = 20,
                           IsComposition = TRUE, IsWeak = TRUE)
    )

    #### Multiset; class table;
    expect_true(partitionClassTest(table(sample(10, 100, TRUE)),
                                   15, tar = 55))

    #### Multiset: Specific Length;
    expect_true(partitionClassTest(50, 6, fr = rep(4, 50)))

    #### Multiset; Mapped;
    # $num_partitions
    # [1] 15080
    #
    # $mapped_vector
    # [1]  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26
    # [27] 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44 45 46 47 48 49 50 51 52
    # [53] 53 54 55 56 57 58 59 60 61 62 63 64 65 66 67 68 69 70
    #
    # $mapped_target
    # [1] 853
    #
    # $first_index_vector
    # [1] 41 66 66 67 67 67 67 68 68 68 69 69 70
    #
    # $eqn_check
    # [1] TRUE
    #
    # $partition_type
    # [1] "Multiset"
    expect_true(partitionClassTest(79L + -2L * (1:70), 13, fr = rep(1:10, 7),
                                   tar = 887L))

    ## N.B. In the above we see the mapped target is 853. We must remember to
    ## also reverse freqs as the mapped vector is 1:70
    # RcppAlgos:::partitionsDesign(70, 13, freqs = rep(10:1, 7), target = 853L)
    # $num_partitions
    # [1] 15080
    #
    # $mapped_vector
    # [1]  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27
    # [28] 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44 45 46 47 48 49 50 51 52 53 54
    # [55] 55 56 57 58 59 60 61 62 63 64 65 66 67 68 69 70
    #
    # $mapped_target
    # [1] 853
    #
    # $first_index_vector
    # [1] 41 66 66 67 67 67 67 68 68 68 69 69 70
    #
    # $eqn_check
    # [1] TRUE
    #
    # $partition_type
    # [1] "Multiset"
    expect_true(partitionClassTest(70, 13, fr = rep(10:1, 7),
                                   tar = 853L))

    #### Multiset; Mapped; Double Precision
    expect_true(partitionClassTest((1:50) * 1e10, 13, fr = rep(1:10, 5),
                                   tar = 6.17e12))

    #### Multiset; zero included; random freqs; non-standard target
    set.seed(123)
    expect_true(partitionClassTest(0:50, 6, fr = sample(1:8, 51, TRUE),
                                  tar = 60,
                                  requiresWidthRebuild = TRUE))

    ##******** BIG TESTS *********##
    # Exercise traversal and exhaustion near both ends of GMP-sized domains.
    partitionClassBigZTest <- function(v_pass, m_pass = NULL, rep = FALSE,
                                       fr = NULL, tar = NULL, lenCheck = 5000,
                                       IsComposition = FALSE, IsWeak = FALSE) {

        start_time <- Sys.time()
        myResults <- vector(mode = "logical")

        if (IsComposition) {
            myRows <- compositionsCount(v_pass, m_pass, rep, fr, tar, IsWeak)
            a  <- compositionsIter(
                v_pass, m_pass, rep, fr, tar, IsWeak, nThreads = 2
            )
            a3 <- compositionsIter(
                v_pass, m_pass, rep, fr, tar, IsWeak, nThreads = 2
            )
            b1 <- compositionsGeneral(v_pass, m_pass, rep, fr, tar, IsWeak,
                                      upper = lenCheck)
            b2 <- compositionsGeneral(
                v_pass, m_pass, rep, fr, tar, IsWeak,
                lower = gmp::sub.bigz(myRows, lenCheck - 1)
            )
        } else {
            myRows <- partitionsCount(v_pass, m_pass, rep, fr, tar)
            a  <- partitionsIter(v_pass, m_pass, rep, fr, tar, nThreads = 2)
            a3 <- partitionsIter(v_pass, m_pass, rep, fr, tar, nThreads = 2)
            b1 <- partitionsGeneral(v_pass, m_pass, rep, fr, tar, upper = lenCheck)
            b2 <- partitionsGeneral(v_pass, m_pass, rep, fr, tar,
                                    lower = gmp::sub.bigz(myRows, lenCheck - 1))
        }

        myResults <- c(myResults, isTRUE(all.equal(
            a@summary()$totalResults, myRows)
        ))

        myResults <- c(myResults, class(myRows) == "bigz")

        if (!is.null(tar)) {
            myResults <- c(myResults, all(rowSums(b1) == tar))
            myResults <- c(myResults, all(rowSums(b2) == tar))
        } else {
            myResults <- c(myResults, all(rowSums(b1) == sum(b1[1, ])))
            myResults <- c(myResults, all(rowSums(b2) == sum(b1[1, ])))
        }

        if (length(v_pass) == 1) {
            myResults <- c(myResults, isTRUE(
                all.equal(v_pass, length(a@sourceVector()))
            ))
        } else {
            myResults <- c(myResults, isTRUE(
                all.equal(sort(v_pass), a@sourceVector())
            ))
        }

        myResults <- c(myResults, isTRUE(
            all.equal(a@front(), b1[1 ,])
        ))
        myResults <- c(myResults, isTRUE(all.equal(a@currIter(),
                                                   b1[1 ,])))
        myResults <- c(myResults, isTRUE(all.equal(a@back(),
                                                   b2[lenCheck, ])))
        myResults <- c(myResults, isTRUE(all.equal(a@currIter(),
                                                   b2[lenCheck, ])))

        a@startOver()
        a1 <- b1

        for (i in 1:lenCheck) {
            a1[i, ] <- a@nextIter()
        }

        myResults <- c(myResults, isTRUE(all.equal(a1, b1)))
        a@startOver()
        numTest <- as.integer(lenCheck / 3);
        s <- 1L
        e <- numTest

        for (i in 1:3) {
            myResults <- c(myResults, isTRUE(all.equal(a@nextNIter(numTest),
                                                       b1[s:e, ])))
            s <- e + 1L
            e <- e + numTest
        }

        a@startOver()
        a[[gmp::sub.bigz(myRows, lenCheck)]]
        a2 <- b2

        for (i in 1:lenCheck) {
            a2[i, ] <- a@nextIter()
        }

        myResults <- c(myResults, isTRUE(all.equal(a2, b2)))
        a@startOver()
        a[[gmp::sub.bigz(myRows, lenCheck)]]
        s <- 1L
        e <- numTest

        for (i in 1:2) {
            myResults <- c(myResults, isTRUE(all.equal(a@nextNIter(numTest),
                                                       b2[s:e, ])))
            s <- e + 1L
            e <- e + numTest
        }

        myResults <- c(myResults, isTRUE(all.equal(a@nextRemaining(),
                                                   b2[s:nrow(b2), ])))

        a@startOver()
        a[[gmp::sub.bigz(myRows, lenCheck)]]
        myResults <- c(myResults, isTRUE(all.equal(a@nextRemaining(), b2)))

        t <- capture.output(a@nextIter())
        myResults <- c(myResults, is.null(a@nextIter()))
        myResults <- c(myResults, is.null(a@nextNIter(1)))
        myResults <- c(myResults, is.null(a@nextRemaining()))

        samp1 <- c(lenCheck, 1L)
        samp2 <- gmp::sub.bigz(myRows, lenCheck) + gmp::as.bigz(samp1)
        myResults <- c(myResults, isTRUE(all.equal(a[[samp1]], b1[samp1, ])))
        myResults <- c(myResults, isTRUE(all.equal(a[[samp2]], b2[samp1, ])))

        ## Now we check Multi-index Partitions sampling followed by
        ## currIter() and nextIter(), checking that both position and
        ## traversal state remain unchanged.
        a@startOver()
        a3@startOver()

        a@nextNIter(numTest)
        a3@nextNIter(numTest)
        a[[samp1]]

        myResults <- c(
            myResults,
            isTRUE(
                all.equal(a@summary()$currentIndex,
                          a3@summary()$currentIndex)
            )
        )
        myResults <- c(
            myResults, isTRUE(all.equal(a@currIter(), a3@currIter()))
        )
        myResults <- c(
            myResults, isTRUE(all.equal(a@nextIter(), a3@nextIter()))
        )

        end_time <- Sys.time()
        total_time <- as.double(difftime(end_time, start_time), units = "secs")

        if (DEBUG_TIMING && total_time > TIME_LIMIT) {
            warning(
                sprintf(
                    "SLOW TEST: %.2fs (limit %.2fs)", total_time, TIME_LIMIT
                ),
                call. = FALSE
            )
        }

        rm(a, a1, a2, a3, b1, b2)
        all(myResults)
    }

    # Multiset GMP random access and traversal near both ends.
    expect_true(partitionClassBigZTest(
        100, 20, fr = rep(2:4, length.out = 100), tar = 500, lenCheck = 12
    ))

    expect_true(partitionClassBigZTest(2000, 10, TRUE))
    #### Mapped version
    ## 17 * 10 + 2000 * 123456789 = 246913578170
    expect_true(partitionClassBigZTest(17 + (1:2000) * 123456789,
                                       10, TRUE, tar = 246913578170))

    expect_true(partitionClassBigZTest(2000, 10, TRUE, IsComposition = TRUE))
    #### Mapped version
    ## 2000 * 123456789 = 246913578000
    expect_true(partitionClassBigZTest((1:2000) * 123456789, 10, TRUE,
                                       IsComposition = TRUE,
                                       tar = 246913578000))

    ## "CompRepCapped"
    expect_true(partitionClassBigZTest(200, 10, TRUE, tar = 1000,
                                       IsComposition = TRUE))
    #### Mapped version
    ## 1000 * 123456789 = 246913578000
    expect_true(partitionClassBigZTest((1:200) * 123456789, 10, TRUE,
                                       IsComposition = TRUE,
                                       tar = 123456789000))

    ## "CompRepCapped"
    expect_true(partitionClassBigZTest(20, 40, TRUE, tar = 200,
                                       IsComposition = TRUE))

    ## "CompRepCapZero"
    expect_true(partitionClassBigZTest(0:200, 10, TRUE, tar = 1000,
                                       IsComposition = TRUE))

    ## "CompRepWeakCap"
    expect_true(partitionClassBigZTest(0:200, 10, TRUE, tar = 1000,
                                       IsComposition = TRUE, IsWeak = TRUE))
    #### Mapped version
    ## 200 * 123456789 = 246913578000
    expect_true(partitionClassBigZTest((1:20) * 123456789, 40, TRUE,
                                       IsComposition = TRUE,
                                       tar = 24691357800))

    expect_true(partitionClassBigZTest(0:150, rep = TRUE, IsComposition = TRUE))
    #### Mapped version
    ## 150 * 123456789 = 18518518350
    expect_true(partitionClassBigZTest((0:150) * 123456789, rep = TRUE,
                                       IsComposition = TRUE,
                                       tar = 18518518350))
    expect_true(partitionClassBigZTest(2000, 10))
    expect_true(partitionClassBigZTest(300, 10, IsComposition = TRUE))
    expect_true(partitionClassBigZTest(0:300, 10, IsComposition = TRUE))
    expect_true(partitionClassBigZTest(0:300, 10, fr = c(7, rep(1, 300)),
                                       IsComposition = TRUE))
    expect_true(partitionClassBigZTest(0:200, IsComposition = TRUE))

    # Lots of results: weak compositions with repetition
    expect_true(partitionClassBigZTest(
        0:250, 20, rep = TRUE, IsWeak = TRUE,
        IsComposition = TRUE, lenCheck = 5000)
    )

    # Same, mapped (slope big); target = 40 * 98765431
    expect_true(partitionClassBigZTest((0:250) * 98765431, 20, rep = TRUE,
                                       IsComposition = TRUE, IsWeak = TRUE,
                                       lenCheck = 5000))

    # Distinct weak comps with 0 included (lots of results)
    expect_true(partitionClassBigZTest(0:200, 13, rep = FALSE, IsWeak = TRUE,
                                       IsComposition = TRUE, lenCheck = 5000))

    # Mapped distinct weak comps (0 included)
    # slope=13, shift=7; choose tar divisible-ish
    expect_true(partitionClassBigZTest((0:200) * 1319, 13, IsWeak = TRUE,
                                       IsComposition = TRUE,
                                       lenCheck = 5000))

    # Distinct partitions, no zero, fixed width, nontrivial target
    expect_true(partitionClassBigZTest(400, 13, tar = 1000, lenCheck = 5000))

    # Mapped distinct partitions, no zero
    expect_true(partitionClassBigZTest(19 + (1:400) * 3, 13,
                                       tar = 19 * 13 + 3 * 1000,
                                       lenCheck = 5000))

    expect_true(partitionClassBigZTest(
        220, 25, rep = TRUE, tar = 440, lenCheck = 5000
    ))
    expect_true(partitionClassBigZTest(
        300, 26, rep = TRUE, tar = 600, lenCheck = 5000
    ))

    expect_true(partitionClassBigZTest(
        0:280, 15, rep = TRUE, tar = 600, lenCheck = 5000
    ))

    # tar = shift*m + slope*baseTar
    # baseTar = 240, m=12, slope=7, shift=5  => tar = 5*25 + 7*440 = 1740
    expect_true(partitionClassBigZTest(
        5 + (0:220) * 7, 25, rep = TRUE, tar = 3205, lenCheck = 5000
    ))

    # No-zero mapped (start at 1)
    # baseTar = 240, m=12, slope=5, shift=9 => tar = 9*26 + 5*600 = 3234
    expect_true(partitionClassBigZTest(
        9 + (1:300) * 5, 26, rep = TRUE, tar = 3234, lenCheck = 5000)
    )

    expect_true(partitionClassBigZTest(
        220, 25, rep = FALSE, tar = 840, lenCheck = 5000)
    )
    expect_true(partitionClassBigZTest(
        300, 13, rep = FALSE, tar = 999, lenCheck = 5000)
    )

    expect_true(partitionClassBigZTest(0:220, 25, tar = 840, lenCheck = 5000))
    expect_true(partitionClassBigZTest(0:300, 13, tar = 999, lenCheck = 5000))

    expect_true(
        partitionClassBigZTest(0:25, 15, IsComposition = TRUE, IsWeak = FALSE,
                               tar = 200, lenCheck = 5000)
    )

    # No zero compositions (start at 1)
    expect_true(partitionClassBigZTest(
        25, 15, IsComposition = TRUE, IsWeak = FALSE, tar = 200
    ))

    expect_true(partitionClassBigZTest(
        0:20, 17, IsComposition = TRUE, IsWeak = TRUE, tar = 180
    ))
    expect_true(partitionClassBigZTest(
        0:100, 10, IsComposition = TRUE, IsWeak = TRUE, tar = 300
    ))

    # baseTar=360, m=10, slope=7, shift=6 => tar = 6*10 + 7*360 = 2580
    expect_true(partitionClassBigZTest(6 + (0:80) * 7, 10,
                                       IsComposition = TRUE, IsWeak = FALSE,
                                       tar = 2580, lenCheck = 5000))

    # Weak mapped
    # baseTar=300, m=10, slope=5 => tar = 5*300 = 1500
    expect_true(partitionClassBigZTest((0:100) * 5, 10,
                                       IsComposition = TRUE, IsWeak = TRUE,
                                       tar = 1500, lenCheck = 5000))

    expect_true(partitionClassBigZTest(0:200, 15, fr = c(9, rep(1, 200)),
                                       tar = 700, lenCheck = 5000))

    expect_true(partitionClassBigZTest(0:800, 15, lenCheck = 5000))
    expect_true(partitionClassBigZTest(0:800, 15, fr = c(8, rep(1, 800))))
    expect_true(partitionClassBigZTest(0:600, fr = c(600, rep(1, 600))))
    expect_true(partitionClassBigZTest(0:600, 15, rep = TRUE))
    expect_true(partitionClassBigZTest(0:300, rep = TRUE))
})
