context("testing comboGeneral and permuteGeneral results")

test_that("one full permutation with a result column stays on the requested row", {
    check <- function(v, freqs, first, last, total) {
        expect_identical(permuteGeneral(v, 3L, freqs = freqs, upper = 1L,
                                        constraintFun = "sum"), first)
        it <- permuteIter(v, 3L, freqs = freqs, constraintFun = "sum")
        expect_identical(it@nextNIter(1L), first)
        it[[total - 1L]]
        expect_identical(it@nextNIter(1L), last)
        expect_identical(it@currIter(), last[1L, ])
    }

    check(1:3, NULL, rbind(c(1L, 2L, 3L, 6L)), rbind(c(3L, 2L, 1L, 6L)), 6L)
    check(1:2, c(2L, 1L), rbind(c(1L, 1L, 2L, 4L)), rbind(c(2L, 1L, 1L, 4L)), 3L)
})

test_that("integer products stay zero even when the prefix would overflow", {
    v <- c(50000L, 50001L, 0L)
    expect_identical(comboGeneral(v, 3L, constraintFun = "prod"),
                     matrix(c(v, 0L), nrow = 1L))

    for (x in list(v, c(v, 0L), c(-50000L, 50001L, 0L))) {
        expected <- cbind(permuteGeneral(x, 3L), 0L)
        expect_identical(permuteGeneral(x, 3L, constraintFun = "prod"), expected)

        it <- permuteIter(x, 3L, constraintFun = "prod")
        expect_identical(it@nextIter(), expected[1L, ])
        expect_identical(it@nextNIter(3L), expected[2:4, ])
        expect_identical(it@currIter(), expected[4L, ])
        expect_identical(it@prevNIter(2L), expected[3:2, ])
        expect_identical(it[[c(1L, 5L)]], expected[c(1L, 5L), ])
    }

    ## Even a double accumulator would reach infinity before the final zero.
    wide <- c(rep(.Machine$integer.max, 35L), 0L)
    expect_identical(comboGeneral(wide, length(wide), constraintFun = "prod"),
                     matrix(c(wide, 0L), nrow = 1L))
})

test_that("internal aggregate choices preserve the public function names", {
    it <- permuteIter(0:2, 3L, constraintFun = "prod")
    expect_match(it@summary()$description, "with prod applied")
    it <- comboIter(c(-2L, 0L), 2L, constraintFun = "prod",
                    comparisonFun = "==", limitConstraints = 0L)
    expect_match(it@summary()$description, "where the prod is")

    expect_error(permuteGeneral(1:3, 2L, constraintFun = "zeroProduct"),
                 "must be one of")
    expect_error(comboIter(1:3, 2L, constraintFun = "zeroProduct"),
                 "must be one of")

    it <- permuteIter(1:3, 3L, constraintFun = "mean")
    expect_match(it@summary()$description, "with mean applied")
    expect_identical(it@nextIter(), c(1, 2, 3, 2))
    expect_identical(it@nextNIter(2L)[, 4L], c(2, 2))
})

test_that("an optional zero leaves the ordinary product bounds in place", {
    for (a in 46340:46341) {
        v <- c(0L, a, 46341L)
        rows <- comboGeneral(v, 2L, constraintFun = "prod")
        expect_type(rows, if (a == 46340L) "integer" else "double")
        expect_identical(as.double(rows[, 3L]), c(0, 0, a * 46341))
    }

    expect_identical(comboGeneral(c(0L, 3L), 2L, repetition = TRUE,
                                  constraintFun = "prod")[, 3L], c(0L, 0L, 9L))
    expect_identical(comboGeneral(c(0L, 3L), 2L, freqs = c(1L, 2L),
                                  constraintFun = "prod")[, 3L], c(0L, 9L))
})

test_that("full permutations accumulate doubles in the order of each row", {
    check <- function(v, fun, freqs) {
        m <- if (is.null(freqs)) length(v) else sum(freqs)
        rows <- permuteGeneral(v, m, freqs = freqs)
        n <- nrow(rows)

        ## Add or multiply one column at a time to round after each step.
        result <- if (fun == "prod") rep(1, n) else numeric(n)
        for (j in seq_len(m)) {
            if (fun == "prod") result <- result * rows[, j]
            else result <- result + rows[, j]
        }
        if (fun == "mean") result <- result / m
        expected <- unname(cbind(rows, result))

        expect_identical(permuteGeneral(v, m, freqs = freqs, constraintFun = fun),
                         expected)
        it <- permuteIter(v, m, freqs = freqs, constraintFun = fun)
        expect_identical(it@nextNIter(3L), expected[1:3, ])
        expect_identical(it@currIter(), expected[3L, ])
        expect_identical(it@nextIter(), expected[4L, ])
        expect_identical(it@nextRemaining(), expected[5:n, ])
    }

    for (freqs in list(NULL, c(1L, 1L, 2L))) {
        check(c(2^80, -2^80, 1), "sum", freqs)
        check(c(2^80, -2^80, 1), "mean", freqs)
        check(2^c(600, 500, -500), "prod", freqs)
        check(2^c(-600, -500, 500), "prod", freqs)
    }
})

test_that("full permutation extrema keep the first signed zero on ties", {
    for (fun in c("min", "max")) {
        v <- 1 / c(Inf, -Inf, if (fun == "min") 1 else -1)
        rows <- permuteGeneral(v, 3L, constraintFun = fun)
        expect_identical(1 / rows[, 4L], c(Inf, Inf, -Inf, -Inf, Inf, -Inf))
    }
})

test_that("full permutation sums are independent of worker boundaries", {
    for (freqs in list(NULL, c(rep(1L, 6L), 2L))) {
        v <- c(2^80, -2^80, seq_len(if (is.null(freqs)) 6L else 5L))
        rows <- permuteGeneral(v, 8L, freqs = freqs, upper = 20003L,
                               constraintFun = "sum", nThreads = 1L)
        result <- numeric(nrow(rows))
        for (j in 1:8) result <- result + rows[, j]
        expect_identical(rows[, 9L], result)
        expect_identical(permuteGeneral(v, 8L, freqs = freqs, upper = 20003L,
                                        constraintFun = "sum", nThreads = 2L),
                         rows)
        it <- permuteIter(v, 8L, freqs = freqs, constraintFun = "sum", nThreads = 2L)
        expect_identical(it@nextNIter(20003L), rows)
        expect_identical(it@currIter(), rows[20003L, ])
    }
})

test_that("comboGeneral produces correct results with constraintFun only", {

    set.seed(13)
    ## N.B. No longer need keepResult = TRUE if user only declares constraintFun

    ######********************** All Results *******************#########
    #### NO Repetition
    ## comboCount(15, 8)
    ## [1] 6435
    expect_equal(rowSums(comboGeneral(15, 8)),
                 comboGeneral(15, 8, constraintFun = "sum")[, 9])

    #### With Repetition
    ## comboCount(10, 5, T)
    ## [1] 2002
    numVec <- rnorm(10)
    expect_equal(apply(comboGeneral(numVec, 5, TRUE), 1, prod),
                 comboGeneral(numVec, 5, TRUE, constraintFun = "prod")[, 6])

    #### Multisets
    ## comboCount(10, 7, freqs = rep(1:5, 2))
    ## [1] 5932
    numVec <- runif(10)
    expect_equal(rowMeans(comboGeneral(numVec, 7, freqs = rep(1:5, 2))),
                 comboGeneral(numVec, 7, freqs = rep(1:5, 2), constraintFun = "mean")[,8])


    ######********************** Upper Only *******************#########
    #### NO Repetition
    expect_equal(apply(comboGeneral(50, 10, upper = 3000), 1, max),
                 comboGeneral(50, 10, upper = 3000, constraintFun = "max")[,11])

    #### With Repetition
    numVec <- rnorm(25)
    expect_equal(apply(comboGeneral(numVec, 8, TRUE, upper = 3000), 1, min),
                 comboGeneral(numVec, 8, TRUE, upper = 3000, constraintFun = "min")[,9])

    #### Multisets
    numVec <- rnorm(50)
    expect_equal(rowSums(comboGeneral(numVec, 7, freqs = rep(1:5, 10), upper = 3000)),
                 comboGeneral(numVec, 7, freqs = rep(1:5, 10), upper = 3000, constraintFun = "sum")[,8])


    ######********************** Lower Only *******************#########
    #### NO Repetition
    total = comboCount(50, 10)
    expect_equal(apply(comboGeneral(50, 10, lower = total - 3000), 1, prod),
                 comboGeneral(50, 10, lower = total - 3000, constraintFun = "prod")[,11])

    #### With Repetition
    numVec <- rnorm(25)
    total = comboCount(25, 8, TRUE)
    expect_equal(rowMeans(comboGeneral(numVec, 8, TRUE, lower = total - 3000)),
                 comboGeneral(numVec, 8, TRUE, lower = total - 3000, constraintFun = "mean")[,9])

    #### Multisets
    total = comboCount(50, 7, freqs = rep(1:5, 10))
    expect_equal(apply(comboGeneral(50, 7, freqs = rep(1:5, 10),
                              lower = total - 3000), 1, max),
                 comboGeneral(50, 7, freqs = rep(1:5, 10), lower = total - 3000,
                              constraintFun = "max")[,8])

    ######********************** Upper & Lower *******************#########
    #### NO Repetition
    expect_equal(rowMeans(comboGeneral(50, 10, lower = 100000, upper = 103000)),
                 comboGeneral(50, 10, lower = 100000, upper = 103000, constraintFun = "mean")[,11])

    #### With Repetition
    numVec <- rnorm(25)
    expect_equal(apply(comboGeneral(numVec, 8, TRUE,
                              lower = 100000, upper = 103000), 1, prod),
                 comboGeneral(numVec, 8, TRUE,
                              lower = 100000, upper = 103000, constraintFun = "prod")[,9])

    #### Multisets
    expect_equal(rowMeans(comboGeneral(50, 7, freqs = rep(1:5, 10),
                              lower = 100000, upper = 103000)),
                 comboGeneral(50, 7, freqs = rep(1:5, 10), lower = 100000,
                              upper = 103000, constraintFun = "mean")[,8])

    set.seed(12345)
    myNums = rnorm(15)
    expect_equal(comboGeneral(myNums, 8, constraintFun = "sum", keepResults = TRUE)[, 9],
                 rowSums(comboGeneral(myNums, 8)))

    expect_equal(comboGeneral(myNums, 5, TRUE, constraintFun = "sum", keepResults = TRUE)[, 6],
                 rowSums(comboGeneral(myNums, 5, TRUE)))

    expect_equal(comboGeneral(myNums, 5, freqs = rep(2, 15),
                              constraintFun = "sum", keepResults = TRUE)[, 6],
                 rowSums(comboGeneral(myNums, 5, freqs = rep(2, 15))))

    ## test product
    expect_equal(comboGeneral(myNums, 8, constraintFun = "prod", keepResults = TRUE)[, 9],
                 apply(comboGeneral(myNums, 8), 1, prod))

    ## test mean
    expect_equal(comboGeneral(myNums, 5, freqs = rep(2, 15),
                              constraintFun = "mean", keepResults = TRUE)[, 6],
                 rowMeans(comboGeneral(myNums, 5, freqs = rep(2, 15))))

    ## test max
    expect_equal(comboGeneral(myNums, 8, constraintFun = "max", keepResults = TRUE)[, 9],
                 apply(comboGeneral(myNums, 8), 1, max))

    ## test min
    expect_equal(comboGeneral(myNums, 5, TRUE, constraintFun = "min", keepResults = TRUE)[, 6],
                 apply(comboGeneral(myNums, 5, TRUE), 1, min))
})

test_that("comboGeneral produces correct results with GMP and constrainFun enabled", {

    set.seed(17)
    ######********************** lower Only *******************#########
    #### NO Repetition
    ## comboCount(100, 50) - 30000
    ## Big Integer ('bigz') :
    ## [1] 100891344545564193334812467256
    expect_equal(rowSums(comboGeneral(100, 50,
                              lower = "100891344545564193334812467256")),
                 comboGeneral(100, 50, lower = "100891344545564193334812467256",
                              constraintFun = "sum")[,51])

    #### With Repetition
    ## comboCount(100, 20, T) - 30000
    ## Big Integer ('bigz') :
    ## [1] 24551856075980529735105
    numVec <- rnorm(100)
    expect_equal(apply(comboGeneral(numVec, 20, TRUE,
                              lower = "24551856075980529735105"), 1, prod),
                 comboGeneral(numVec, 20, TRUE,
                              lower = "24551856075980529735105",
                              constraintFun = "prod")[,21])

    #### Multisets
    ## comboCount(100, 20, freqs = rep(1:5, 20)) - 100000
    ## Big Integer ('bigz') :
    ## [1] 12298205197060077177152
    expect_equal(rowMeans(comboGeneral(numVec, 20, freqs = rep(1:5, 20),
                              lower = "12298205197060077177152")),
                 comboGeneral(numVec, 20, freqs = rep(1:5, 20),
                              lower = "12298205197060077177152",
                              constraintFun = "mean")[,21])

    ######********************** Upper & Lower *******************#########
    #### NO Repetition
    expect_equal(apply(comboGeneral(100, 50,
                              lower = "100891344545564193334812000000",
                              upper = "100891344545564193334812003000"), 1, max),
                 comboGeneral(100, 50,
                              lower = "100891344545564193334812000000",
                              upper = "100891344545564193334812003000",
                              constraintFun = "max")[,51])

    #### With Repetition
    numVec <- rnorm(100)
    expect_equal(apply(comboGeneral(numVec, 20, TRUE,
                              lower = "24551856075980529000000",
                              upper = "24551856075980529003000"), 1, min),
                 comboGeneral(numVec, 20, TRUE,
                              lower = "24551856075980529000000",
                              upper = "24551856075980529003000",
                              constraintFun = "min")[,21])

    #### Multisets
    expect_equal(rowSums(comboGeneral(numVec, 20, freqs = rep(1:5, 20),
                              lower = "12298205197060077000000",
                              upper = "12298205197060077003000")),
                 comboGeneral(numVec, 20, freqs = rep(1:5, 20),
                              lower = "12298205197060077000000",
                              upper = "12298205197060077003000",
                              constraintFun = "sum")[,21])
})

test_that("permuteGeneral produces correct results with constrainFun only", {

    set.seed(15)
    ## N.B. No longer need keepResult = TRUE if user only declares constraintFun

    ######********************** All Results *******************#########
    #### NO Repetition
    expect_equal(rowSums(permuteGeneral(11, 5)),
                 permuteGeneral(11, 5, constraintFun = "sum")[,6])

    #### NO Repetition
    ## permuteCount(8)
    ## [1] 40320
    expect_equal(permuteGeneral(8, constraintFun = "sum", nThreads = 2),
                 permuteGeneral(8, constraintFun = "sum"))

    #### With Repetition
    numVec <- rnorm(9)
    expect_equal(apply(permuteGeneral(numVec, 5, TRUE), 1, prod),
                 permuteGeneral(numVec, 5, TRUE, constraintFun = "prod")[,6])

    #### Multisets
    numVec <- runif(9)
    expect_equal(rowMeans(permuteGeneral(numVec, 5, freqs = rep(1:3, 3))),
                 permuteGeneral(numVec, 5, freqs = rep(1:3, 3), constraintFun = "mean")[,6])

    #### Multisets
    ## permuteCount(4, freqs = c(1:3, 6))
    ## [1] 55440
    expect_equal(permuteGeneral(4, constraintFun = "sum", freqs = c(1:3, 6),
                                nThreads = 2),
                 permuteGeneral(4, constraintFun = "sum", freqs = c(1:3, 6)))


    ######********************** Upper Only *******************#########
    #### NO Repetition
    expect_equal(apply(permuteGeneral(30, 10, upper = 3000), 1, max),
                 permuteGeneral(30, 10, upper = 3000, constraintFun = "max")[,11])

    #### With Repetition
    numVec <- rnorm(10)
    expect_equal(apply(permuteGeneral(numVec, 8, TRUE, upper = 3000), 1, min),
                 permuteGeneral(numVec, 8, TRUE, upper = 3000, constraintFun = "min")[,9])

    #### Multisets
    numVec <- rnorm(10)
    expect_equal(rowSums(permuteGeneral(numVec, 7, freqs = rep(1:5, 2), upper = 3000)),
                 permuteGeneral(numVec, 7, freqs = rep(1:5, 2), upper = 3000, constraintFun = "sum")[,8])


    ######********************** Lower Only *******************#########
    #### NO Repetition
    total = permuteCount(30, 10)
    expect_equal(apply(permuteGeneral(30, 10, lower = total - 3000), 1, prod),
                 permuteGeneral(30, 10, lower = total - 3000, constraintFun = "prod")[,11])

    #### With Repetition
    numVec <- rnorm(12)
    total = permuteCount(12, 8, TRUE)
    expect_equal(rowMeans(permuteGeneral(numVec, 8, TRUE, lower = total - 3000)),
                 permuteGeneral(numVec, 8, TRUE, lower = total - 3000, constraintFun = "mean")[,9])

    #### Multisets
    total = permuteCount(10, 7, freqs = rep(1:5, 2))
    expect_equal(apply(permuteGeneral(10, 7, freqs = rep(1:5, 2),
                              lower = total - 3000), 1, max),
                 permuteGeneral(10, 7, freqs = rep(1:5, 2), lower = total - 3000,
                              constraintFun = "max")[,8])

    ######********************** Upper & Lower *******************#########
    #### NO Repetition
    expect_equal(rowMeans(permuteGeneral(30, 10, lower = 100000, upper = 103000)),
                 permuteGeneral(30, 10, lower = 100000, upper = 103000, constraintFun = "mean")[,11])

    #### With Repetition
    numVec <- rnorm(12)
    expect_equal(apply(permuteGeneral(numVec, 8, TRUE, lower = 100000,
                                upper = 103000), 1, prod),
                 permuteGeneral(numVec, 8, TRUE, lower = 100000, upper = 103000,
                                constraintFun = "prod")[,9])

    #### Multisets
    expect_equal(rowMeans(permuteGeneral(10, 7, freqs = rep(1:5, 2),
                              lower = 100000, upper = 103000)),
                 permuteGeneral(10, 7, freqs = rep(1:5, 2), lower = 100000,
                              upper = 103000, constraintFun = "mean")[,8])
})

test_that("permuteGeneral produces correct results with GMP and constrainFun", {

    set.seed(19)
    ######********************** Lower Only *******************#########
    #### NO Repetition
    # permuteCount(30, 15) - 30000
    # Big Integer ('bigz') :
    # [1] 202843204931727330000
    expect_equal(rowSums(permuteGeneral(30, 15,
                                lower = "202843204931727330000")),
                 permuteGeneral(30, 15, lower = "202843204931727330000",
                                constraintFun = "sum")[,16])

    #### With Repetition
    # permuteCount(15, 15, TRUE) - 30000
    # Big Integer ('bigz') :
    # [1] 437893890380829375
    numVec <- rnorm(15)
    expect_equal(apply(permuteGeneral(numVec, 15, TRUE,
                                lower = "437893890380829375"), 1, prod),
                 permuteGeneral(numVec, 15, TRUE,
                                lower = "437893890380829375",
                                constraintFun = "prod")[,16])

    #### Multisets
    # permuteCount(30, 15, freqs = rep(1:5, 6)) - 30000
    # Big Integer ('bigz') :
    # [1] 7260161756223012226620
    numVec <- runif(30)
    expect_equal(rowMeans(permuteGeneral(numVec, 15, freqs = rep(1:5, 6),
                                lower = "7260161756223012226620")),
                 permuteGeneral(numVec, 15, freqs = rep(1:5, 6),
                                lower = "7260161756223012226620",
                                constraintFun = "mean")[,16])

    ######********************** Upper & Lower *******************#########
    #### NO Repetition
    expect_equal(apply(permuteGeneral(30, 15,
                                lower = "202843204931727100000",
                                upper = "202843204931727103000"), 1, max),
                 permuteGeneral(30, 15,
                                lower = "202843204931727100000",
                                upper = "202843204931727103000",
                                constraintFun = "max")[,16])

    #### With Repetition
    numVec <- rnorm(15)
    expect_equal(apply(permuteGeneral(numVec, 15, TRUE,
                                lower = "437893890380000000",
                                upper = "437893890380003000"), 1, min),
                 permuteGeneral(numVec, 15, TRUE,
                                lower = "437893890380000000",
                                upper = "437893890380003000",
                                constraintFun = "min")[,16])

    #### Multisets
    numVec <- runif(30)
    expect_equal(rowSums(permuteGeneral(numVec, 15, freqs = rep(1:5, 6),
                                lower = "7260161756223012000000",
                                upper = "7260161756223012003000")),
                 permuteGeneral(numVec, 15, freqs = rep(1:5, 6),
                                lower = "7260161756223012000000",
                                upper = "7260161756223012003000",
                                constraintFun = "sum")[,16])
})
