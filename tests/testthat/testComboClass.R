context("testing comboIter & permuteIter")

test_that("iterators reject non-vector FUN.VALUE at construction", {
    for (iter in list(comboIter, permuteIter)) {
        expect_error(iter(1:4, 2L, FUN = identity, FUN.VALUE = new.env()),
                     "'FUN.VALUE' must be a vector", fixed = TRUE)
    }
})

test_that("oversized FUN.VALUE batches leave the iterator in place", {
    # 2^30 rows times (2^22 + 4) elements exceeds R's long-vector limit.
    n <- 2^30
    value <- seq_len(2^22 + 4L)
    msg <- "exceeds R's vector length limit"
    expect_error(permuteGeneral(2L, 30L, TRUE, FUN = identity,
                                FUN.VALUE = value), msg)

    # Single positions return FUN's result directly. At the two middle
    # positions there are exactly n rows left in the direction being tested.
    it <- permuteIter(2L, 31L, TRUE, FUN = identity, FUN.VALUE = value)
    check <- function(index, batch, remaining) {
        row <- it[[index]]
        before <- it@summary()
        expect_error(batch(n), msg)
        expect_identical(it@summary(), before)
        expect_identical(it@currIter(), row)
        expect_error(remaining(), msg)
        expect_identical(it@summary(), before)
        expect_identical(it@currIter(), row)
    }
    check(n, it@nextNIter, it@nextRemaining)
    check(n + 1, it@prevNIter, it@prevRemaining)
})

test_that("FUN.VALUE dimensions follow the requested rows", {
    pos <- c(6L, 1L, 6L)
    for (v in list(1:4, letters[1:4])) {
        rows <- t(combn(v, 2L))
        value <- matrix(v[1:2], nrow = 1L)
        expected <- array(rows, c(6L, 1L, 2L))
        expect_identical(comboGeneral(v, 2L, FUN = identity, FUN.VALUE = value),
                         expected)
        expect_identical(comboSample(v, 2L, sampleVec = pos, FUN = identity,
                                     FUN.VALUE = value), expected[pos, , , drop = FALSE])
        it <- comboIter(v, 2L, FUN = identity, FUN.VALUE = value)
        expect_identical(it@nextNIter(4L), expected[1:4, , , drop = FALSE])
        expect_identical(it@prevNIter(2L), expected[3:2, , , drop = FALSE])
        expect_identical(it[[pos]], expected[pos, , , drop = FALSE])
        expect_identical(comboGeneral(v, 2L, FUN = function(x) integer(0),
                                      FUN.VALUE = integer(0)),
                         matrix(integer(0), 6L, 0L))
    }
})

test_that("iterator callbacks receive the same factor at each position", {
    v <- ordered(c("red", "blue", "green"),
                 levels = c("blue", "green", "red", "unused"))
    first <- v[1:2]
    second <- v[c(1L, 3L)]
    for (iter in list(comboIter, permuteIter)) {
        it <- iter(v, 2L, FUN = identity)
        expect_identical(it@nextNIter(1L), list(first))
        expect_identical(it@currIter(), first)
        expect_identical(it@nextIter(), second)
        expect_identical(it@prevNIter(1L), list(first))
        expect_identical(it[[2L]], second)
        expect_identical(it@prevIter(), first)
        expect_identical(it[[c(2L, 1L, 2L)]], list(second, first, second))
    }

    v <- factor(c("red", NA, "blue"))
    it <- comboIter(v, 2L, FUN = as.character, FUN.VALUE = character(2L))
    expect_identical(it@nextNIter(1L), matrix(c("red", NA_character_), 1L))
    expect_identical(it@currIter(), c("red", NA_character_))
})

test_that("all-one frequencies reach the last width-one permutation", {
    f <- rep(1L, 3L)
    # The second row uses index 1. It still has a successor, index 2.
    for (it in list(permuteIter(1:3, 1L, freqs = f),
                    permuteIter(1:3, 1L, freqs = f, FUN = identity))) {
        expect_identical(it@nextIter(), 1L)
        expect_identical(it@nextIter(), 2L)
        expect_identical(it@nextIter(), 3L)
        expect_identical(it@prevIter(), 2L)
        expect_identical(it@nextIter(), 3L)
    }

    it <- permuteIter(1:3, 1L, freqs = f, constraintFun = "sum")
    expect_identical(it@nextNIter(2L), cbind(1:2, 1:2))
    expect_identical(it@nextNIter(1L), matrix(3L, 1L, 2L))
    expect_identical(it@currIter(), c(3L, 3L))
})

test_that("forward batches keep the positions of equal input values", {
    # Rows 1 and 4 both read B B. Row 4 uses positions 1 and 4.
    v <- ordered(c("B", "C", "A", "B"))
    it <- comboIter(v, 2L, repetition = TRUE)
    expect_identical(it@nextNIter(4L)[4L, ], v[c(1L, 4L)])
    expect_identical(it@nextIter(), v[c(2L, 2L)])

    check <- function(iter, v, last, following, ...) {
        it <- iter(v, 2L, ...)
        it@nextNIter(last - 1L)
        expect_identical(it@nextNIter(1L)[1L, ], v[c(1L, 4L)])
        expect_identical(it@currIter(), v[c(1L, 4L)])
        expect_identical(it@nextIter(), v[following])
    }

    # The first block ends at (1, 4). Its length depends on whether
    # position 1 can be used twice.
    for (v in list(c(1L, 2L, 3L, 1L), c("b", "c", "a", "b"))) {
        f <- c(2L, 1L, 1L, 1L)
        check(comboIter, v, 3L, 2:3)
        check(comboIter, v, 4L, c(2L, 2L), repetition = TRUE)
        check(comboIter, v, 4L, 2:3, freqs = f)
        check(permuteIter, v, 3L, 2:1)
        check(permuteIter, v, 4L, 2:1, repetition = TRUE)
        check(permuteIter, v, 4L, 2:1, freqs = f)
    }

    check(comboIter, c(1, 2, 3, 1 + .Machine$double.eps), 3L, 2:3)
    check(comboIter, c(1, 2, 3, NA_real_), 3L, 2:3)
})

test_that("partial permutations retain unused positions after exhaustion", {
    v <- c("a", "b", "c", "b")
    it <- permuteIter(v, 2L, freqs = c(2L, 1L, 1L, 1L))
    # Rows 11 through 13 use positions (4, 1), (4, 2) and (4, 3).
    last <- cbind(v[c(4L, 4L, 4L)], v[1:3])
    for (batch in list(it@nextRemaining, function() it@nextNIter(100L))) {
        it@startOver()
        expect_identical(batch()[11:13, ], last)
        expect_identical(it@prevNIter(3L), last[3:1, ])
        expect_identical(it@nextIter(), last[2L, ])
    }
})

test_that("batches with a result column keep positions across equal values", {
    v <- c(1L, 2L, 3L, 1L)
    check <- function(iter, last, following, ...) {
        it <- iter(v, 2L, constraintFun = "sum", ...)
        # The first block ends with positions (1, 4), both containing 1.
        expect_identical(it@nextNIter(last)[last, ], c(1L, 1L, 2L))
        expect_identical(it@nextIter(), following)
        expect_identical(it@prevNIter(2L),
                         rbind(c(1L, 1L, 2L), c(1L, 3L, 4L)))
    }

    f <- c(2L, 1L, 1L, 1L)
    check(comboIter, 3L, c(2L, 3L, 5L))
    check(comboIter, 4L, c(2L, 2L, 4L), repetition = TRUE)
    check(comboIter, 4L, c(2L, 3L, 5L), freqs = f)
    check(permuteIter, 3L, c(2L, 1L, 3L))
    check(permuteIter, 4L, c(2L, 1L, 3L), repetition = TRUE)
    check(permuteIter, 4L, c(2L, 1L, 3L), freqs = f)

    it <- permuteIter(c(1, 2, 3, 2), 2L, freqs = f, constraintFun = "sum")
    it@nextRemaining()
    expect_identical(it@prevNIter(3L),
                     rbind(c(2, 3, 5), c(2, 2, 4), c(2, 1, 3)))
})

test_that("single-row list batches keep their matrix dimensions", {
    it <- comboIter(1:4, 2L, FUN = as.list, FUN.VALUE = vector("list", 2L))
    first <- matrix(list(1L, 2L), 1L, 2L)

    expect_identical(it@nextNIter(1L), first)
    expect_identical(it@nextIter(), list(1L, 3L))
    expect_identical(it@prevNIter(1L), first)
})

test_that("list-valued iterator batches preserve the template and row order", {
    v <- letters[1:4]
    rows <- combn(v, 2L, simplify = FALSE)
    value <- vector("list", 2L)
    expected <- t(vapply(rows, as.list, value))
    it <- comboIter(v, 2L, FUN = as.list, FUN.VALUE = value)
    expect_identical(it@nextNIter(4L), expected[1:4, ])
    expect_identical(it@prevNIter(2L), expected[3:2, ])
    expect_identical(it[[c(6L, 1L, 6L)]], expected[c(6L, 1L, 6L), ])
    expect_identical(it@nextRemaining(), expected[3:6, ])

    it <- comboIter(v, 2L, FUN = function(x) list(NULL), FUN.VALUE = list(NULL))
    expect_identical(it@nextIter(), list(NULL))
    expect_identical(it@nextNIter(2L), list(NULL, NULL))
    expect_identical(it@prevIter(), list(NULL))

    it <- comboIter(v, 2L, FUN = function(x) list(), FUN.VALUE = list())
    expect_identical(it@nextNIter(4L), matrix(list(), 4L, 0L))
    expect_identical(it@prevNIter(2L), matrix(list(), 2L, 0L))
    expect_equal(it@summary()$currentIndex, 2L)
})

test_that("character combination batches preserve column order in reverse", {
    v <- letters[1:4]
    check <- function(pool, ...) {
        expected <- unique(t(combn(pool, 2L)))
        n <- nrow(expected)
        expect_identical(comboGeneral(v, 2L, ...), expected)

        it <- comboIter(v, 2L, ...)
        expect_identical(it@back(), expected[n, ])
        expect_identical(it@prevNIter(3L), expected[(n - 1L):(n - 3L), ])
        expect_identical(it@prevNIter(1L), expected[n - 4L, , drop = FALSE])
        expect_identical(it@prevRemaining(), expected[(n - 5L):1L, , drop = FALSE])
    }

    check(v)
    check(rep(v, each = 2L), repetition = TRUE)
    f <- c(1L, 2L, 1L, 2L)
    check(rep(v, f), freqs = f)
})

test_that("comboIter & permuteIter produces correct results", {

    comboClassTest <- function(v1, m1 = NULL, rep1 = FALSE, freqs1 = NULL,
                               constr1 = NULL, compar1 = NULL, limit1 = NULL,
                               FUN1 = NULL, FUN.VALUE1 = NULL, tol1 = NULL,
                               IsComb = TRUE) {

        myResults <- vector(mode = "logical")

        myRows <- if (IsComb && class(v1) == "table") {
            comboCount(v1, m1)
        } else if (IsComb) {
            comboCount(v1, m1, rep1, freqs1)
        } else if (class(v1) == "table") {
            permuteCount(v1, m1)
        } else {
            permuteCount(v1, m1, rep1, freqs1)
        }

        a <- if (IsComb && class(v1) == "table") {
            comboIter(v1, m1, constr1, compar1, limit1, NULL,
                      FUN1, FALSE, NULL, tol1, FUN.VALUE1)
        } else if (IsComb && is.numeric(v1)) {
            comboIter(v1, m1, rep1, freqs1, constr1, compar1, limit1,
                      NULL, FUN1, FALSE, NULL, tol1, FUN.VALUE1)
        } else if (IsComb && is.list(v1)) {
            comboIter(v1, m1, rep1, freqs1)
        } else if (IsComb) {
            comboIter(v1, m1, rep1, freqs1, FUN1, FUN.VALUE1)
        } else if (class(v1) == "table") {
            permuteIter(v1, m1, constr1, compar1, limit1,
                        NULL, FUN1, FALSE, NULL, tol1, FUN.VALUE1)
        } else if (is.numeric(v1)) {
            permuteIter(v1, m1, rep1, freqs1, constr1, compar1, limit1,
                        NULL, FUN1, FALSE, NULL, tol1, FUN.VALUE1)
        } else if (is.list(v1)) {
            permuteIter(v1, m1, rep1, freqs1)
        } else {
            permuteIter(v1, m1, rep1, freqs1, FUN1, FUN.VALUE1)
        }

        b <- if (IsComb && class(v1) == "table") {
            comboGeneral(v1, m1, NULL, NULL, constr1, compar1, limit1,
                         NULL, FUN1, FALSE, NULL, tol1, FUN.VALUE1)
        } else if (IsComb && is.numeric(v1)) {
            comboGeneral(v1, m1, rep1, freqs1, NULL, NULL, constr1, compar1,
                         limit1, NULL, FUN1, FALSE, NULL, tol1, FUN.VALUE1)
        } else if (IsComb && is.list(v1)) {
            comboGeneral(v1, m1, rep1, freqs1)
        } else if (IsComb) {
            comboGeneral(v1, m1, rep1, freqs1, NULL, NULL, FUN1, FUN.VALUE1)
        } else if (class(v1) == "table") {
            permuteGeneral(v1, m1, NULL, NULL, constr1, compar1, limit1,
                           NULL, FUN1, FALSE, NULL, tol1, FUN.VALUE1)
        } else if (is.numeric(v1)) {
            permuteGeneral(v1, m1, rep1, freqs1, NULL, NULL, constr1, compar1,
                           limit1, NULL, FUN1, FALSE, NULL, tol1, FUN.VALUE1)
        } else if (is.list(v1)) {
            permuteGeneral(v1, m1, rep1, freqs1)
        } else {
            permuteGeneral(v1, m1, rep1, freqs1, NULL, NULL, FUN1, FUN.VALUE1)
        }

        # .method("summary", &Combo::summary)
        myResults <- c(myResults, isTRUE(all.equal(a@summary()$totalResults, myRows)))

        # .method("sourceVector", &Combo::sourceVector)
        if (length(v1) == 1 && is.atomic(v1) && class(v1) != "table") {
            myResults <- c(myResults, isTRUE(all.equal(v1, length(a@sourceVector()))))
        } else if (is.atomic(v1) && class(v1) != "table") {
            myResults <- c(myResults, isTRUE(all.equal(v1, a@sourceVector())))
        }

        # A single call returns FUN's list(x). For a one-element list
        # template, b[i] keeps that wrapper while b[[i]] extracts x.
        useBracket <- (is.atomic(b) && !is.matrix(b)) ||
            (is.list(FUN.VALUE1) && length(FUN.VALUE1) == 1L)

        # .method("front", &Combo::front)
        # .method("currIter", &Combo::currIter)
        # .method("back", &Combo::back)
        # .method("currIter", &Combo::currIter)
        if (useBracket) {
            myResults <- c(myResults, isTRUE(all.equal(a@front(), b[1])))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(), b[1])))
            myResults <- c(myResults, isTRUE(all.equal(a@back(), b[myRows])))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(), b[myRows])))
        } else if (is.list(b)) {
            myResults <- c(myResults, isTRUE(all.equal(a@front(), b[[1]])))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(), b[[1]])))
            myResults <- c(myResults, isTRUE(all.equal(a@back(), b[[myRows]])))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(), b[[myRows]])))
        } else {
            myResults <- c(myResults, isTRUE(all.equal(a@front(), b[1, ])))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(), b[1, ])))
            myResults <- c(myResults, isTRUE(all.equal(a@back(), b[myRows, ])))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(), b[myRows, ])))
        }

        # .method("startOver", &Combo::startOver)
        a@startOver()
        a@nextIter()
        msg <- capture.output(noMore <- a@prevIter())
        myResults <- c(myResults, is.null(noMore))
        myResults <- c(myResults, grepl("Iterator Initialized. To see the first", msg[1]))
        msg <- capture.output(noMore <- a@currIter())
        myResults <- c(myResults, grepl("Iterator Initialized. To see the first", msg[1]))
        myResults <- c(myResults, is.null(a@prevIter()))

        a@nextIter()
        msg <- capture.output(noMore <- a@prevNIter(1))
        myResults <- c(myResults, is.null(noMore))
        myResults <- c(myResults, grepl("Iterator Initialized. To see the first", msg[1]))
        myResults <- c(myResults, is.null(a@prevNIter(1)))

        a@nextIter()
        msg <- capture.output(noMore <- a@prevRemaining())
        myResults <- c(myResults, is.null(noMore))
        myResults <- c(myResults, grepl("Iterator Initialized. To see the first", msg[1]))
        myResults <- c(myResults, is.null(a@prevRemaining()))

        a@startOver()
        a@back()
        msg <- capture.output(noMore <- a@nextNIter(1))
        myResults <- c(myResults, is.null(noMore))
        myResults <- c(myResults, grepl("No more results. To see the last ", msg[1]))
        msg <- capture.output(noMore <- a@currIter())
        myResults <- c(myResults, grepl("No more results. To see the last ", msg[1]))

        a@startOver()
        a@back()
        msg <- capture.output(noMore <- a@nextRemaining())
        myResults <- c(myResults, is.null(noMore))
        myResults <- c(myResults, grepl("No more results. To see the last ", msg[1]))
        a@startOver()
        a1 <- b

        if (useBracket) {
            for (i in 1:myRows) {
                a1[i] <- a@nextIter()
            }
        } else if (is.list(b)) {
            for (i in 1:myRows) {
                a1[[i]] <- a@nextIter()
            }
        } else{
            for (i in 1:myRows) {
                a1[i, ] <- a@nextIter()
            }
        }

        # .method("nextIter", &Combo::nextIter)
        myResults <- c(myResults, isTRUE(all.equal(a1, b)))

        # .method("startOver", &Combo::startOver)
        a@startOver()
        numTest <- as.integer(myRows / 3);

        s <- 1L
        e <- numTest

        # .method("nextNIter", &Combo::nextNumIters)
        for (i in 1:2) {
            if (is.atomic(b) && !is.matrix(b)) {
                myResults <- c(
                    myResults, isTRUE(all.equal(a@nextNIter(numTest), b[s:e]))
                )
            } else if (is.list(b)) {
                myResults <- c(
                    myResults, isTRUE(all.equal(a@nextNIter(numTest), b[s:e]))
                )
            } else {
                myResults <- c(
                    myResults, isTRUE(all.equal(a@nextNIter(numTest), b[s:e, ]))
                )
            }

            s <- e + 1L
            e <- e + numTest
        }

        if (is.atomic(b) && !is.matrix(b)) {
            myResults <- c(
                myResults, isTRUE(all.equal(a@nextRemaining(), b[s:length(b)]))
            )
        } else if (is.list(b)) {
            myResults <- c(
                myResults, isTRUE(all.equal(a@nextRemaining(), b[s:length(b)]))
            )
        } else {
            myResults <- c(
                myResults, isTRUE(all.equal(a@nextRemaining(), b[s:nrow(b), ]))
            )
        }

        a[[numTest * 2]]

        ## nextNIter() requesting more than remain
        if (is.atomic(b) && !is.matrix(b)) {
            myResults <- c(
                myResults, isTRUE(
                    all.equal(a@nextNIter(numTest * 3), b[s:length(b)])
                )
            )
        } else if (is.list(b)) {
            myResults <- c(
                myResults, isTRUE(
                    all.equal(a@nextNIter(numTest * 3), b[s:length(b)])
                )
            )
        } else {
            myResults <- c(
                myResults, isTRUE(
                    all.equal(a@nextNIter(numTest * 3), b[s:nrow(b), ])
                )
            )
        }

        msg       <- capture.output(noMore <- a@currIter())
        myResults <- c(myResults, is.null(noMore))
        myResults <- c(myResults, grepl("No more results", msg[1]))

        # .method("nextRemaining", &Combo::nextGather)
        a@startOver()
        myResults <- c(myResults, isTRUE(all.equal(a@nextRemaining(), b)))

        ## Prepare a for reverse iteration
        temp <- a@back()
        t <- capture.output(a@nextIter())
        myResults <- c(myResults, is.null(a@nextIter()))
        a2 <- b

        if (useBracket) {
            for (i in myRows:1) {
                a2[i] <- a@prevIter()
            }
        } else if (is.list(b)) {
            for (i in myRows:1) {
                a2[[i]] <- a@prevIter()
            }
        } else {
            for (i in myRows:1) {
                a2[i, ] <- a@prevIter()
            }
        }

        # .method("prevIter", &Combo::prevIter)
        myResults <- c(myResults, isTRUE(all.equal(a2, b)))
        a@startOver()

        s <- myRows
        e <- myRows - numTest + 1L

        ## Prepare a for reverse iteration
        temp <- a@back()
        t <- capture.output(a@nextIter())
        myResults <- c(myResults, is.null(a@nextNIter()))

        # .method("prevNIter", &Combo::prevNumIters)
        for (i in 1:2) {
            if (is.atomic(b) && !is.matrix(b)) {
                myResults <- c(myResults, isTRUE(all.equal(a@prevNIter(numTest), b[s:e])))
            } else if (is.list(b)) {
                myResults <- c(myResults, isTRUE(all.equal(a@prevNIter(numTest), b[s:e])))
            } else {
                myResults <- c(myResults, isTRUE(all.equal(a@prevNIter(numTest), b[s:e, ])))
            }

            s <- e - 1L
            e <- e - numTest
        }

        if (is.atomic(b) && !is.matrix(b)) {
            myResults <- c(myResults, isTRUE(all.equal(a@prevRemaining(), b[s:1])))
        } else if (is.list(b)) {
            myResults <- c(myResults, isTRUE(all.equal(a@prevRemaining(), b[s:1])))
        } else {
            myResults <- c(myResults, isTRUE(all.equal(a@prevRemaining(), b[s:1, ])))
        }

        ## Prepare a for reverse iteration
        temp <- a@back()
        t <- capture.output(a@nextIter())
        myResults <- c(myResults, is.null(a@nextRemaining()))
        a3 <- a@prevRemaining()

        # .method("prevRemaining", &Combo::prevGather)
        if (is.atomic(b) && !is.matrix(b)) {
            myResults <- c(myResults, all(sapply(1:myRows, function(x) {
                isTRUE(all.equal(a3[[myRows + 1 - x]], b[x]))
            })))
        } else if (is.list(b)) {
            myResults <- c(myResults, all(sapply(1:myRows, function(x) {
                                                isTRUE(all.equal(a3[[myRows + 1 - x]], b[[x]]))
                                            })))
        } else {
            myResults <- c(myResults, all(sapply(1:myRows, function(x) {
                                                isTRUE(all.equal(a3[myRows + 1 - x, ], b[x, ]))
                                            })))
        }

        # .method("[[", &Combo::combIndex)
        samp <- sample(myRows, numTest)

        if (is.atomic(b) && !is.matrix(b)) {
            myResults <- c(myResults, isTRUE(all.equal(a[[samp]], b[samp])))
        } else if (is.list(b)) {
            myResults <- c(myResults, isTRUE(all.equal(a[[samp]], b[samp])))
        } else {
            myResults <- c(myResults, isTRUE(all.equal(a[[samp]], b[samp, ])))
        }

        rm(a, a1, a2, a3, b)
        gc()
        all(myResults)
    }

    expect_true(comboClassTest(5, 3))
    expect_true(comboClassTest(as.raw(1:5), 3))
    expect_true(comboClassTest(factor(1:5), 3))

    ## S3 table mehtod
    set.seed(32)
    s <- sample(letters[1:5], 10, TRUE)
    expect_true(comboClassTest(table(s), 3))

    ## S3 list method
    expect_true(comboClassTest(as.list(1:5), 3))

    expect_true(comboClassTest(as.complex(1:5), 3, TRUE))
    expect_true(comboClassTest(c(TRUE, FALSE), 20, TRUE))
    expect_true(comboClassTest(letters[1:5], 6, freqs1 = 1:5))

    set.seed(103)
    myNums = rnorm(5)
    expect_true(comboClassTest(myNums, 4, freqs1 = c(1, 2, 3, 2, 1)))

    ## Permutations
    expect_true(comboClassTest(5, 3, IsComb = FALSE))
    expect_true(comboClassTest(as.raw(1:5), 3, IsComb = FALSE))
    expect_true(comboClassTest(factor(1:5), 3, IsComb = FALSE))

    # Cross the distinct-value count and reach the full multiset width.
    for (width in 3:6) {
        expect_true(comboClassTest(0:3, width, freqs1 = c(3, 1, 1, 1),
                                   IsComb = FALSE))
        expect_true(comboClassTest(table(c(0L, 0L, 0L, 1:3)), width,
                                   IsComb = FALSE))
    }

    ## S3 table mehtod
    expect_true(comboClassTest(table(s), 3, IsComb = FALSE))

    ## S3 list method
    expect_true(comboClassTest(as.list(1:5), 3, IsComb = FALSE))

    expect_true(comboClassTest(as.complex(1:5), 3, TRUE, IsComb = FALSE))
    expect_true(comboClassTest(c(TRUE, FALSE), 3, TRUE, IsComb = FALSE))
    expect_true(comboClassTest(letters[1:4], 5, freqs1 = 1:4, IsComb = FALSE))

    set.seed(103)
    myNums = rnorm(5)
    expect_true(comboClassTest(myNums, 4, freqs1 = c(1, 2, 3, 2, 1), IsComb = FALSE))

    ## With FUN
    expect_true(comboClassTest(5, 3, FUN1 = sum))
    expect_true(comboClassTest(as.complex(1:5), 3, TRUE, FUN1 = mean))
    expect_true(comboClassTest(as.raw(1:5), 3, FUN1 = rawToChar))

    set.seed(103)
    myNums = rnorm(5)
    expect_true(comboClassTest(myNums, 4, freqs1 = c(1, 2, 3, 2, 1),
                               FUN1 = cumprod))
    expect_true(comboClassTest(5, 3, IsComb = FALSE, FUN1 = sd))
    expect_true(comboClassTest(as.complex(1:5), 3, TRUE,
                               IsComb = FALSE, FUN1 = var))
    expect_true(comboClassTest(letters[1:4], 5, freqs1 = 1:4, IsComb = FALSE,
                               FUN1 = function(x) {paste0(x, collapse = "")}))
    expect_true(comboClassTest(letters[1:4], 5, freqs1 = 1:4, IsComb = TRUE,
                               FUN1 = function(x) {paste0(x, collapse = "")}))
    expect_true(comboClassTest(letters[1:3], 5, TRUE, IsComb = FALSE,
                               FUN1 = function(x) {charToRaw(paste0(x, collapse = ""))},
                               FUN.VALUE1 = charToRaw("aaaaa")))
    expect_true(comboClassTest(as.character(1:3), 5, TRUE,
                               FUN1 = function(x) {sum(as.integer(x))},
                               FUN.VALUE1 = 2L))
    expect_true(comboClassTest(letters[1:5], 5, IsComb = FALSE,
                               FUN1 = function(x) {which(x == "b")}))

    ## With FUN and FUN.VALUE
    expect_true(comboClassTest(5, 3, FUN1 = sum, FUN.VALUE1 = 1L))
    expect_true(comboClassTest(as.complex(1:5), 3, TRUE, FUN1 = mean,
                               FUN.VALUE1 = as.complex(1.1)))
    expect_true(comboClassTest(as.complex(1:3 + 1i), 5, TRUE,
                               FUN1 = function(x) {sum(x / (as.complex(1:5 + 1i)))},
                               FUN.VALUE1 = as.complex(1), IsComb = FALSE))

    set.seed(103)
    myNums = rnorm(5)
    expect_true(comboClassTest(myNums, 4, freqs1 = c(1, 2, 3, 2, 1),
                               FUN1 = cumprod, FUN.VALUE1 = rnorm(4)))

    expect_true(comboClassTest(5, 3, IsComb = FALSE, FUN1 = sd,
                               FUN.VALUE1 = 1.1))
    expect_true(comboClassTest(as.complex(1:5), 3, TRUE, IsComb = FALSE,
                               FUN1 = var, FUN.VALUE1 = 1.1))
    expect_true(comboClassTest(letters[1:3], freqs1 = 3:1, IsComb = FALSE,
                               FUN1 = function(x) {paste0(x, collapse = "")},
                               FUN.VALUE1 = "a"))
    expect_true(comboClassTest(letters[1:4], 5, freqs1 = 1:4, IsComb = FALSE,
                               FUN1 = function(x) {paste0(x, collapse = "")},
                               FUN.VALUE1 = "a"))
    expect_true(comboClassTest(letters[1:3], 5, TRUE, IsComb = FALSE,
                               FUN1 = function(x) {charToRaw(paste0(x, collapse = ""))},
                               FUN.VALUE1 = charToRaw("aaaaa")))
    expect_true(comboClassTest(as.character(1:3), 5, TRUE,
                               FUN1 = function(x) {sum(as.integer(x))},
                               FUN.VALUE1 = 2L))
    expect_true(comboClassTest(as.character(1:3), 5, TRUE,
                               FUN1 = function(x) {mean(as.numeric(x) + 0.1234)},
                               FUN.VALUE1 = 2.0))
    expect_true(comboClassTest(as.character(1:5), 5, freqs1 = c(2:4, 2:3),
                               FUN1 = function(x) {sum(as.numeric(x) + 1i)},
                               FUN.VALUE1 = as.complex(2.0)))
    expect_true(comboClassTest(letters[1:5], 5, IsComb = FALSE,
                               FUN1 = function(x) {list(x)},
                               FUN.VALUE1 = list(letters[1:5])))
    expect_true(comboClassTest(letters[1:5], 3, IsComb = TRUE,
                               FUN1 = function(x) {x == "a"},
                               FUN.VALUE1 = rep(TRUE, 3)))

    expect_true(comboClassTest(4, 5, freqs1 = 1:4, IsComb = FALSE,
                               FUN1 = function(x) {paste0(letters[x], collapse = "")},
                               FUN.VALUE1 = "a"))
    expect_true(comboClassTest(3, 5, TRUE, IsComb = FALSE,
                               FUN1 = function(x) {
                                   charToRaw(paste0(letters[x], collapse = ""))
                               }, FUN.VALUE1 = charToRaw("aaaaa")))
    expect_true(comboClassTest(5, 3, IsComb = TRUE,
                               FUN1 = function(x) {letters[x] == "a"},
                               FUN.VALUE1 = rep(TRUE, 3)))
    expect_true(comboClassTest(5, 5, IsComb = FALSE,
                               FUN1 = function(x) {list(letters[x])},
                               FUN.VALUE1 = list(letters[1:5])))

    ## With constraintFun
    expect_true(comboClassTest(myNums, 4, freqs1 = c(1, 2, 3, 2, 1),
                               constr1 = "mean"))
    expect_true(comboClassTest(myNums, 4, freqs1 = c(1, 2, 3, 2, 1),
                               constr1 = "mean", IsComb = FALSE))
    expect_true(comboClassTest(6, 4, rep1 = TRUE,
                               constr1 = "sum"))
    expect_true(comboClassTest(6, 4, rep1 = TRUE,
                               constr1 = "sum", IsComb = FALSE))
    expect_true(comboClassTest(10, 4, constr1 = "prod"))
    expect_true(comboClassTest(10, 4, constr1 = "prod", IsComb = FALSE))
    expect_true(comboClassTest(myNums, 3, constr1 = "max"))
    expect_true(comboClassTest(myNums, constr1 = "max", IsComb = FALSE))
    expect_true(comboClassTest(sample(5), 3, constr1 = "min"))
    expect_true(comboClassTest(sample(5), constr1 = "min", IsComb = FALSE))

    ##******** BIG TESTS *********##
    comboClassBigZTest <- function(
        v1, m1 = NULL, rep1 = FALSE, freqs1 = NULL, constr1 = NULL,
        compar1 = NULL, limit1 = NULL, FUN1 = NULL, tol1 = NULL,
        IsComb = TRUE, lenCheck = 500
    ) {

        myResults <- vector(mode = "logical")

        myRows <- if (IsComb && class(v1) == "table") {
            comboCount(v1, m1)
        } else if (IsComb) {
            comboCount(v1, m1, rep1, freqs1)
        } else if (class(v1) == "table") {
            permuteCount(v1, m1)
        } else {
            permuteCount(v1, m1, rep1, freqs1)
        }

        a <- if (IsComb && class(v1) == "table") {
            comboIter(v1, m1, constr1, compar1, limit1, NULL,
                      FUN1, FALSE, NULL, tol1, NULL)
        } else if (IsComb && is.numeric(v1)) {
            comboIter(v1, m1, rep1, freqs1, constr1, compar1, limit1,
                      NULL, FUN1, FALSE, NULL, tol1, NULL)
        } else if (IsComb && is.list(v1)) {
            comboIter(v1, m1, rep1, freqs1)
        } else if (IsComb) {
            comboIter(v1, m1, rep1, freqs1, FUN1, NULL)
        } else if (class(v1) == "table") {
            permuteIter(v1, m1, constr1, compar1, limit1, NULL,
                        FUN1, FALSE, NULL, tol1, NULL)
        } else if (is.numeric(v1)) {
            permuteIter(v1, m1, rep1, freqs1, constr1, compar1, limit1,
                        NULL, FUN1, FALSE, NULL, tol1, NULL)
        } else if (is.list(v1)) {
            permuteIter(v1, m1, rep1, freqs1)
        } else {
            permuteIter(v1, m1, rep1, freqs1, FUN1, NULL)
        }

        b1 <- if (IsComb && class(v1) == "table") {
            comboGeneral(v1, m1, NULL, lenCheck, constr1, compar1, limit1,
                         NULL, FUN1, FALSE, NULL, tol1, NULL)
        } else if (IsComb && is.numeric(v1)) {
            comboGeneral(v1, m1, rep1, freqs1, NULL, lenCheck, constr1, compar1,
                         limit1, NULL, FUN1, FALSE, NULL, tol1, NULL)
        } else if (IsComb && is.list(v1)) {
            comboGeneral(v1, m1, rep1, freqs1, NULL, lenCheck)
        } else if (IsComb) {
            comboGeneral(v1, m1, rep1, freqs1, NULL, lenCheck, FUN1, NULL)
        } else if (class(v1) == "table") {
            permuteGeneral(v1, m1, NULL, lenCheck, constr1, compar1,
                           limit1, NULL, FUN1, FALSE, NULL, tol1, NULL)
        } else if (is.numeric(v1)) {
            permuteGeneral(v1, m1, rep1, freqs1, NULL, lenCheck,
                           constr1, compar1, limit1, NULL, FUN1,
                           FALSE, NULL, tol1, NULL)
        } else if (is.list(v1)) {
            permuteGeneral(v1, m1, rep1, freqs1, NULL, lenCheck)
        } else {
            permuteGeneral(v1, m1, rep1, freqs1, NULL,
                           lenCheck, FUN1, NULL)
        }

        b2 <- if (IsComb && class(v1) == "table") {
            comboGeneral(v1, m1, gmp::sub.bigz(myRows, lenCheck - 1), NULL,
                         constr1, compar1, limit1, NULL, FUN1, FALSE, NULL,
                         tol1, NULL)
        } else if (IsComb && is.numeric(v1)) {
            comboGeneral(v1, m1, rep1, freqs1,
                         gmp::sub.bigz(myRows, lenCheck - 1), NULL, constr1,
                         compar1, limit1, NULL, FUN1, FALSE, NULL,
                         tol1, NULL)
        } else if (IsComb && is.list(v1)) {
            comboGeneral(v1, m1, rep1, freqs1,
                         gmp::sub.bigz(myRows, lenCheck - 1), NULL)
        } else if (IsComb) {
            comboGeneral(v1, m1, rep1, freqs1,
                         gmp::sub.bigz(myRows, lenCheck - 1),
                         NULL, FUN1, NULL)
        } else if (class(v1) == "table") {
            permuteGeneral(v1, m1,
                           gmp::sub.bigz(myRows, lenCheck - 1), NULL, constr1,
                           compar1, limit1, NULL, FUN1, FALSE, NULL,
                           tol1, NULL)
        } else if (is.numeric(v1)) {
            permuteGeneral(v1, m1, rep1, freqs1,
                           gmp::sub.bigz(myRows, lenCheck - 1), NULL, constr1,
                           compar1, limit1, NULL, FUN1, FALSE, NULL,
                           tol1, NULL)
        } else if (is.list(v1)) {
            permuteGeneral(v1, m1, rep1, freqs1,
                           gmp::sub.bigz(myRows, lenCheck - 1), NULL)
        } else {
            permuteGeneral(v1, m1, rep1, freqs1,
                           gmp::sub.bigz(myRows, lenCheck - 1),
                           NULL, FUN1, NULL)
        }

        # .method("summary", &Combo::summary)
        myResults <- c(myResults, isTRUE(all.equal(a@summary()$totalResults, myRows)))

        # .method("sourceVector", &Combo::sourceVector)
        if (length(v1) == 1) {
            myResults <- c(myResults, isTRUE(all.equal(v1, length(a@sourceVector()))))
        } else {
            myResults <- c(myResults, isTRUE(all.equal(v1, a@sourceVector())))
        }

        # .method("front", &Combo::front)
        # .method("currIter", &Combo::currIter)
        # .method("back", &Combo::back)
        # .method("currIter", &Combo::currIter)
        if (is.list(b1)) {
            myResults <- c(myResults, isTRUE(all.equal(a@front(), b1[[1]])))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(), b1[[1]])))
            myResults <- c(myResults, isTRUE(all.equal(a@back(), b2[[lenCheck]])))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(), b2[[lenCheck]])))
        } else {
            myResults <- c(myResults, isTRUE(all.equal(a@front(), b1[1, ])))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(), b1[1, ])))
            myResults <- c(myResults, isTRUE(all.equal(a@back(), b2[lenCheck, ])))
            myResults <- c(myResults, isTRUE(all.equal(a@currIter(), b2[lenCheck, ])))
        }

        # .method("startOver", &Combo::startOver)
        a@startOver()
        a1 <- b1

        if (is.list(b1)) {
            for (i in 1:length(b1)) {
                a1[[i]] <- a@nextIter()
            }
        } else{
            for (i in 1:lenCheck) {
                a1[i, ] <- a@nextIter()
            }
        }

        # .method("nextIter", &Combo::nextIter)
        myResults <- c(myResults, isTRUE(all.equal(a1, b1)))

        # .method("startOver", &Combo::startOver)
        a@startOver()
        numTest <- as.integer(lenCheck / 3);

        s <- 1L
        e <- numTest

        # .method("nextNIter", &Combo::nextNumIters)
        for (i in 1:3) {
            if (is.list(b1)) {
                myResults <- c(myResults, isTRUE(all.equal(a@nextNIter(numTest), b1[s:e])))
            } else {
                myResults <- c(myResults, isTRUE(all.equal(a@nextNIter(numTest), b1[s:e, ])))
            }

            s <- e + 1L
            e <- e + numTest
        }

        # .method("nextRemaining", &Combo::nextGather)
        a@startOver()
        a[[gmp::sub.bigz(myRows, lenCheck)]]

        myResults <- c(myResults, isTRUE(
            all.equal(a@nextNIter(numTest), head(b2, numTest)))
        )

        a@nextIter()

        if (is.list(b2)) {
            myResults <- c(myResults, isTRUE(
                all.equal(a@prevNIter(numTest), head(b2, numTest)[numTest:1]))
            )
        } else {
            myResults <- c(myResults, isTRUE(
                all.equal(a@prevNIter(numTest), head(b2, numTest)[numTest:1, ]))
            )
        }

        a@prevIter()
        myResults <- c(myResults, isTRUE(all.equal(a@nextRemaining(), b2)))

        ## Prepare a for reverse iteration
        temp <- a@back()
        t <- capture.output(a@nextIter())

        a2 <- b2

        if (is.list(b1)) {
            for (i in lenCheck:1) {
                a2[[i]] <- a@prevIter()
            }
        } else {
            for (i in lenCheck:1) {
                a2[i, ] <- a@prevIter()
            }
        }

        # .method("prevIter", &Combo::prevIter)
        myResults <- c(myResults, isTRUE(all.equal(a2, b2)))
        a@startOver()

        s <- lenCheck
        e <- lenCheck - numTest + 1L

        ## Prepare a for reverse iteration
        temp <- a@back()
        t <- capture.output(a@nextIter())

        # .method("prevNIter", &Combo::prevNumIters)
        for (i in 1:3) {
            if (is.list(b1)) {
                myResults <- c(myResults, isTRUE(all.equal(a@prevNIter(numTest), b2[s:e])))
            } else {
                myResults <- c(myResults, isTRUE(all.equal(a@prevNIter(numTest), b2[s:e, ])))
            }

            s <- e - 1L
            e <- e - numTest
        }

        ## Prepare a for reverse iteration
        temp <- a[[lenCheck]]
        t <- capture.output(a@nextIter())
        a3 <- a@prevRemaining()

        # .method("prevRemaining", &Combo::prevGather)
        if (is.list(b1)) {
            myResults <- c(myResults, all(sapply(1:lenCheck, function(x) {
                isTRUE(all.equal(a3[[lenCheck + 1 - x]], b1[[x]]))
            })))
        } else {
            myResults <- c(myResults, all(sapply(1:lenCheck, function(x) {
                isTRUE(all.equal(a3[lenCheck + 1 - x, ], b1[x, ]))
            })))
        }

        # .method("[[", &Combo::combIndex)
        samp1 <- sample(lenCheck, 5)
        samp2 <- gmp::sub.bigz(myRows, lenCheck) + gmp::as.bigz(samp1)

        if (is.list(b1)) {
            myResults <- c(myResults, isTRUE(all.equal(a[[samp1]], b1[samp1])))
            myResults <- c(myResults, isTRUE(all.equal(a[[samp2]], b2[samp1])))
        } else {
            myResults <- c(myResults, isTRUE(all.equal(a[[samp1]], b1[samp1, ])))
            myResults <- c(myResults, isTRUE(all.equal(a[[samp2]], b2[samp1, ])))
        }

        rm(a, a1, a2, a3, b1, b2)
        gc()

        all(myResults)
    }

    expect_true(comboClassBigZTest(100, 20, lenCheck = 100))
    expect_true(comboClassBigZTest(as.raw(1:100), 10, TRUE, lenCheck = 100))
    expect_true(comboClassBigZTest(factor(1:50), 20, freqs1 = rep(1:10, 5),
                                   lenCheck = 100))

    expect_true(comboClassBigZTest(as.complex(1:50), 10, IsComb = FALSE,
                                   lenCheck = 100))
    expect_true(comboClassBigZTest(state.abb[1:30], 15, freqs1 = rep(1:10, 3),
                                   IsComb = FALSE, lenCheck = 100))
    set.seed(103)
    myNums = rnorm(20)
    expect_true(comboClassBigZTest(myNums, 20, T, IsComb = FALSE,
                                   lenCheck = 100))

    ## With FUN
    expect_true(comboClassBigZTest(100, 20, lenCheck = 100, FUN1 = sum))
    expect_true(comboClassBigZTest((1:100) / 3, 10, TRUE, lenCheck = 100, FUN1 = mean))
    expect_true(comboClassBigZTest(50, 20, freqs1 = rep(1:10, 5),
                                   lenCheck = 100, FUN1 = cumprod))

    expect_true(comboClassBigZTest(as.complex(1:50), 10, IsComb = FALSE,
                                   lenCheck = 100, FUN1 = sd))
    expect_true(comboClassBigZTest(state.abb[1:30], 15,
                                   freqs1 = rep(1:10, 3),
                                   IsComb = FALSE, lenCheck = 100,
                                   FUN1 = function(x) {paste0(x, collapse = "")}))
    set.seed(103)
    myNums = rnorm(20)
    expect_true(comboClassBigZTest(myNums, 20, T, IsComb = FALSE,
                                   lenCheck = 100, FUN1 = cumsum))

    ## With constraintFun
    expect_true(comboClassBigZTest(myNums, 20, T, IsComb = FALSE,
                                   lenCheck = 100, constr1 = "mean"))
    expect_true(comboClassBigZTest(myNums, 20, T, lenCheck = 100,
                                   constr1 = "mean"))
    expect_true(comboClassBigZTest(50, 20, freqs1 = rep(1:10, 5), lenCheck = 100,
                                   constr1 = "sum"))
    expect_true(comboClassBigZTest(50, freqs1 = rep(1:10, 5), IsComb = FALSE,
                                   lenCheck = 100, constr1 = "sum"))

    set.seed(42)
    myNums = rnorm(100)
    expect_true(comboClassBigZTest(myNums, 20, lenCheck = 100, constr1 = "prod"))
    expect_true(comboClassBigZTest(myNums, 20, lenCheck = 100,
                                   constr1 = "prod", IsComb = FALSE))
    expect_true(comboClassBigZTest(sample(100), 30, lenCheck = 100,
                                   constr1 = "max"))
    expect_true(comboClassBigZTest(sample(100), 30, lenCheck = 100,
                                   constr1 = "max", IsComb = FALSE))
    expect_true(comboClassBigZTest(myNums, 30, TRUE,
                                   lenCheck = 100, constr1 = "min"))
    expect_true(comboClassBigZTest(myNums, 30, TRUE,
                                   lenCheck = 100, constr1 = "min", IsComb = FALSE))
})

test_that("startOver restores iterator usability after generation error", {

    shouldThrow <- TRUE

    error_fun <- function(x) {
        if (shouldThrow && x[2] == 3) {
            shouldThrow <<- FALSE
            stop("Nailed it")
        }

        x
    }

    a <- comboIter(5, 3, FUN = error_fun)
    b <- comboIter(5, 3, FUN = \(x) x)

    expect_error(
        a@nextRemaining(),
        "Nailed it"
    )

    a@startOver()
    b@startOver()
    expect_identical(a@nextRemaining(), b@nextRemaining())

    ## test with nextNIter
    shouldThrow <- TRUE
    a@startOver()

    expect_error(
        a@nextNIter(5),
        "Nailed it"
    )

    a@startOver()
    b@startOver()
    expect_identical(a@nextNIter(5), b@nextNIter(5))

    ## test with nextIter
    shouldThrow <- TRUE
    a@startOver()

    a@nextIter()
    a@nextIter()
    a@nextIter()

    expect_error(
        a@nextIter(),
        "Nailed it"
    )

    a@startOver()
    b@startOver()

    total = comboCount(5, 3)

    for (i in 1:total) {
        expect_identical(a@nextIter(), b@nextIter())
    }
})

test_that("constraintFun only with Parallel", {

    a <- comboIter(23, 10, constraintFun = "sum", nThreads = 2)
    b <- comboGeneral(23, 10, constraintFun = "sum")

    gap <- 1e5
    big_enough_for_parallel <- 3e5

    ## Move away from the beginning
    a@nextNIter(gap)

    ## Now exercise MatrixReturn from a nonzero iterator index
    res <- a@nextNIter(big_enough_for_parallel)

    expect_identical(
        res,
        b[(gap + 1):(gap + big_enough_for_parallel), ]
    )
})
