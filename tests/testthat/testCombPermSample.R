context("testing comboSample and permuteSample")

test_that("distinct combinations cross exact inclusion and exclusion boundaries", {
    # The first choose(54, 21) rows start with 1, 2. Computing the block
    # as choose(55, 22) * 22 / 55 in double overstates its size by 1/16.
    boundary <- as.numeric(gmp::chooseZ(54L, 21L))
    left <- c(1L, 2L, 36:56)
    right <- c(1L, 3:24)
    it <- comboIter(56L, 23L)
    expect_identical(it[[boundary]], left)
    expect_identical(it@nextIter(), right)
    expect_identical(it[[boundary + 1]], right)
    expect_identical(comboGeneral(56L, 23L, lower = boundary + 1,
                                  upper = boundary + 1)[1, ], right)
    ranks <- c(boundary + 1, boundary, boundary + 1)
    expect_identical(comboSample(56L, 23L, sampleVec = ranks, nThreads = 2L),
                     unname(rbind(right, left, right)))

    # Place the first row without 2 at the second worker's starting rank.
    rows <- comboGeneral(56L, 23L, lower = boundary - 9999,
                         upper = boundary + 10001, nThreads = 2L)
    expect_identical(rows[10000:10001, ], unname(rbind(left, right)))

    # With 22 elements, skip all rows whose first element is 1 or 2.
    boundary <- as.numeric(gmp::chooseZ(56L, 22L) - gmp::chooseZ(54L, 22L))
    expect_identical(comboSample(56L, 22L, sampleVec = boundary + 0:1),
                     rbind(c(2L, 36:56), 3:24))
})

test_that("distinct combination lookup respects product and rank limits", {
    # choose(n - 1, m - 1) * (n - m) fits in 64 bits at (63, 31) and
    # overflows at (64, 32). At (68, 33) even the total exceeds 2^64.
    for (shape in list(c(62L, 30L), c(63L, 31L), c(64L, 32L),
                       c(68L, 33L), c(3700L, 3695L))) {
        n <- shape[1L]
        m <- shape[2L]
        boundary <- gmp::chooseZ(n - 1L, m - 1L)
        total <- gmp::chooseZ(n, m)
        ranks <- c(boundary, boundary + 1L, total)
        expected <- rbind(c(1L, (n - m + 2L):n), 2L:(m + 1L), (n - m + 1L):n)
        it <- comboIter(n, m, nThreads = 2L)
        # Keep the first m - 1 elements and vary only the last one.
        expect_identical(it[[gmp::as.bigz(c(1L, n - m + 1L))]],
                         rbind(seq_len(m), c(seq_len(m - 1L), n)))
        expect_identical(it[[ranks]], expected)
        expect_identical(comboGeneral(n, m, lower = boundary, upper = boundary + 1L),
                         expected[1:2, ])
    }
})

test_that("dense inclusion counts avoid an overflowing intermediate product", {
    # The count fits below the sampling limit, but choose(14999, 4) * 14995
    # exceeds 2^64. Cross the end of the block starting with 1, 2.
    m <- 14996L
    boundary <- as.numeric(gmp::chooseZ(14998L, 4L))
    ranks <- boundary + 0:1
    expected <- rbind(c(1L, 2L, 7:15000), c(1L, 3:14997))
    expect_identical(comboSample(15000L, m, sampleVec = ranks), expected)

    # The same transformed positions correspond to an initial 1, 1.
    expected <- rbind(c(1L, 1L, rep(5L, m - 2L)), c(1L, rep(2L, m - 1L)))
    expect_identical(comboSample(5L, m, repetition = TRUE, sampleVec = ranks),
                     expected)
})

test_that("repeated combinations cross exact inclusion and exclusion boundaries", {
    # Exactly choose(54, 21) rows start with two 1s.
    boundary <- as.numeric(gmp::chooseZ(54L, 21L))
    left <- c(1L, 1L, rep(34L, 21L))
    right <- c(1L, rep(2L, 22L))
    it <- comboIter(34L, 23L, repetition = TRUE)
    expect_identical(it[[boundary + 1]], right)
    expect_identical(it[[boundary]], left)
    expect_identical(it@nextIter(), right)

    ranks <- c(boundary + 1, boundary, boundary + 1)
    rows <- comboSample(34L, 23L, repetition = TRUE, sampleVec = ranks,
                        nThreads = 2L)
    expect_identical(rows, unname(rbind(right, left, right)))

    # Start the second worker at the first row without two initial 1s.
    rows <- comboGeneral(34L, 23L, repetition = TRUE, lower = boundary - 9999,
                         upper = boundary + 10001, nThreads = 2L)
    expect_identical(rows[10000:10001, ], unname(rbind(left, right)))

    # The next block skips both 1 and 2.
    boundary <- as.numeric(gmp::chooseZ(56L, 22L) - gmp::chooseZ(54L, 22L))
    rows <- comboSample(35L, 22L, repetition = TRUE, sampleVec = boundary + 0:1)
    expect_identical(rows, rbind(c(2L, rep(35L, 21L)), rep(3L, 22L)))
})

test_that("repeated combinations preserve ranks across integer limits", {
    # Effective sizes 63 and 64 straddle the same product limit as above.
    # The dense case has only five possible skips.
    for (shape in list(c(33L, 30L), c(33L, 31L), c(33L, 32L),
                       c(36L, 33L), c(6L, 3695L))) {
        n <- shape[1L]
        m <- shape[2L]
        boundary <- gmp::chooseZ(n + m - 2L, m - 1L)
        total <- gmp::chooseZ(n + m - 1L, m)
        ranks <- c(boundary, boundary + 1L, total)
        expected <- rbind(c(1L, rep(n, m - 1L)), rep(2L, m), rep(n, m))
        it <- comboIter(n, m, repetition = TRUE, nThreads = 2L)
        expect_identical(it[[gmp::as.bigz(c(1L, n))]],
                         rbind(rep(1L, m), c(rep(1L, m - 1L), n)))
        expect_identical(it[[ranks]], expected)
        expect_identical(it@back(), rep(n, m))
    }
})

test_that("repeated counts can use a transformed size beyond INT_MAX", {
    # Just count. Each binomial has at most two factors.
    m <- .Machine$integer.max
    expect_identical(comboCount(1L, m, repetition = TRUE), 1L)
    expect_identical(comboCount(2L, m, repetition = TRUE), m + 1)
    expected <- gmp::chooseZ(gmp::as.bigz(m) + 2L, 2L)
    expect_identical(comboCount(3L, m, repetition = TRUE), expected)
})

test_that("dense multiset lookups omit the right value", {
    # The 37 rows omit exactly one copy of 37, 36, ..., 1 in that order.
    # The old counter assigned just 33 of the first 36 rows to the 1 prefix.
    f <- c(1L, rep(2L, 36L))
    row <- function(omit) rep(1:37, f - (1:37 == omit))
    it <- comboIter(37L, 72L, freqs = f)
    expect_identical(it[[34L]], row(4L))
    expect_identical(it@nextIter(), row(3L))
    expect_identical(comboGeneral(37L, 72L, freqs = f, lower = 34L,
                                  upper = 34L)[1L, ], row(4L))
    expected <- t(vapply(37:1, row, integer(72L)))
    expect_identical(comboSample(37L, 72L, freqs = f, sampleVec = 1:37),
                     expected)

    # A pair at the other end made the old counter overstate the first block.
    f <- c(rep(1L, 56L), 2L)
    expect_identical(comboIter(57L, 57L, freqs = f)@back(), c(2:57, 57L))
})

test_that("multiset block boundaries agree across native and GMP ranks", {
    # Two, one or zero copies of 1, then distinct values chosen from 2:n.
    for (shape in list(c(54L, 27L), c(55L, 29L), c(68L, 34L), c(68L, 35L))) {
        n <- shape[1L]
        m <- shape[2L]
        f <- c(2L, rep(1L, n - 1L))
        two <- gmp::chooseZ(n - 1L, m - 2L)
        one <- two + gmp::chooseZ(n - 1L, m - 1L)
        total <- one + gmp::chooseZ(n - 1L, m)
        ranks <- c(two, two + 1L, one, one + 1L, total)
        expected <- rbind(c(1L, 1L, (n - m + 3L):n), 1:m,
                          c(1L, (n - m + 2L):n), 2:(m + 1L), (n - m + 1L):n)
        rows <- comboSample(n, m, freqs = f, sampleVec = ranks, nThreads = 2L)
        expect_identical(rows, expected)
        got <- comboRank(expected, v = n, freqs = f, nThreads = 2L)
        expect_identical(got, if (n == 68L) ranks else as.numeric(ranks))

        if (n == 55L) {
            # Generation uses native ranks here. Start the second worker
            # on the first row containing just one copy of 1.
            rows <- comboGeneral(n, m, freqs = f, lower = as.numeric(two) - 9999,
                                 upper = as.numeric(two) + 10001, nThreads = 2L)
            expect_identical(rows[10000:10001, ], expected[1:2, ])
        }
    }
})

test_that("character samples preserve row order for native and GMP ranks", {
    for (n in c(10L, 60L)) {
        v <- paste0("v", seq_len(n))
        m <- n %/% 2L
        first <- v[seq_len(m)]
        last <- v[(m + 1L):n]

        total <- comboCount(v, m)
        ranks <- c(total, 1L, total)
        expected <- unname(rbind(last, first, last))
        expect_identical(comboSample(v, m, sampleVec = ranks), expected)
        expect_identical(comboIter(v, m)[[ranks]], expected)

        total <- permuteCount(v, m)
        ranks <- c(total, 1L, total)
        expected <- unname(rbind(rev(last), first, rev(last)))
        expect_identical(permuteSample(v, m, sampleVec = ranks), expected)
        expect_identical(permuteIter(v, m)[[ranks]], expected)
    }
})

test_that("sample names preserve full GMP ranks and their order", {
    ## Alternate long and short labels, including a rank above 2^64.
    labels <- c("18446744073709551617", "1", "9007199254740993",
                "18446744073709551617")
    result <- comboSample(100, 20, sampleVec = gmp::as.bigz(labels),
                          namedSample = TRUE, nThreads = 2L)
    expect_identical(rownames(result), labels)
})

test_that("sampled FUN results retain duplicate rank names", {
    ranks <- c(6L, 1L, 6L)
    sums <- setNames(c(7L, 3L, 7L), c("6", "1", "6"))
    expect_identical(
        comboSample(1:4, 2, sampleVec = ranks, FUN = sum, namedSample = TRUE),
        as.list(sums)
    )
    expect_identical(
        comboSample(1:4, 2, sampleVec = ranks, FUN = sum,
                    FUN.VALUE = integer(1), namedSample = TRUE),
        sums
    )
})

test_that("sampling passes factors with all their levels to FUN", {
    v <- ordered(c("red", "blue", "green"),
                 levels = c("blue", "green", "red", "unused"))
    pos <- c(3L, 1L, 3L)
    check <- function(sampleFun, third) {
        rows <- list(third, v[1:2], third)
        expect_identical(sampleFun(v, 2L, sampleVec = pos, FUN = identity), rows)

        labels <- t(vapply(rows, as.character, character(2L)))
        rownames(labels) <- as.character(pos)
        expect_identical(
            sampleFun(v, 2L, sampleVec = pos, FUN = as.character,
                      FUN.VALUE = character(2L), namedSample = TRUE),
            labels
        )
    }
    check(comboSample, v[2:3])
    check(permuteSample, v[2:1])
})

test_that("named FUN samples label rows of list and atomic results", {
    pos <- c(6L, 1L, 6L)
    labels <- as.character(pos)
    for (v in list(1:4, letters[1:4])) {
        rows <- combn(v, 2L, simplify = FALSE)[pos]
        sampleRows <- function(fun, value) {
            comboSample(v, 2L, sampleVec = pos, FUN = fun,
                        FUN.VALUE = value, namedSample = TRUE)
        }
        expect_identical(sampleRows(list, list(NULL)), setNames(rows, labels))
        for (fun in list(as.list, identity, function(x) list(), function(x) integer())) {
            value <- fun(v[1:2])
            expected <- t(vapply(rows, fun, value))
            rownames(expected) <- labels
            expect_identical(sampleRows(fun, value), expected)
        }

        value <- matrix(vector("list", 2L), 1L, 2L)
        expected <- aperm(vapply(rows, as.list, value), c(3L, 1L, 2L))
        dimnames(expected) <- list(labels, NULL, NULL)
        expect_identical(sampleRows(as.list, value), expected)
    }
})

test_that("comboSample produces correct results", {

    expect_equal(comboSample(5, 3, sampleVec = 1:10), comboGeneral(5, 3))
    expect_equal(nrow(comboSample(5, 3, n = 5, seed = 2)), 5)
    expect_equal(as.vector(comboSample(1, 1, n = 1)), 1)
    expect_equal(class(comboSample(c(1:5, NA), 5, n = 3)[1, ]), "integer")

    totalCombs = comboCount(5, 8, freqs = rep(3, 5))
    expect_equal(comboSample(5, 8, freqs = rep(3, 5), sampleVec = 1:totalCombs),
                 comboGeneral(5, 8, freqs = rep(3, 5)))

    totalCombs = comboCount(5, 8, TRUE)
    expect_equal(comboSample(5, 8, TRUE, sampleVec = 1:totalCombs),
                 comboGeneral(5, 8, TRUE))

    expect_equal(comboCount(100, 25), gmp::chooseZ(100, 25))
    expect_equal(comboCount(50, 25, TRUE), gmp::chooseZ(50 + 25 - 1, 25))
    expect_equal(comboCount(100, 20), comboCount(100, 20, freqs = rep(1, 100)))

    expect_equal(comboSample(5, 3, TRUE, sampleVec = 1:35), comboGeneral(5, 3, TRUE))

    myNums = rnorm(5)
    expect_equal(comboSample(myNums, 3, sampleVec = 1:10), comboGeneral(myNums, 3))
    expect_equal(nrow(comboSample(myNums, 3, n = 5)), 5)

    totalCombs = comboCount(5, 8, freqs = rep(3, 5))
    expect_equal(comboSample(myNums, 8, freqs = rep(3, 5), sampleVec = 1:totalCombs),
                 comboGeneral(myNums, 8, freqs = rep(3, 5)))

    totalCombs = comboCount(5, 8, TRUE)
    expect_equal(comboSample(myNums, 8, TRUE, sampleVec = 1:totalCombs),
                 comboGeneral(myNums, 8, TRUE))

    totalCombs = comboCount(LETTERS, 4)
    samp = sample(totalCombs, 10)
    expect_equal(comboSample(LETTERS, 4, sampleVec = samp),
             comboGeneral(LETTERS, 4)[samp, ])

    expect_equal(comboSample(myNums, 3, TRUE, sampleVec = 1:35), comboGeneral(myNums, 3, TRUE))

    mySamp = seq.int(1, comboCount(5, 5, freqs = c(2,1,2,1,2)), 3)
    expect_equal(comboSample(5, 5, freqs = c(2,1,2,1,2), sampleVec = mySamp),
                 comboGeneral(5, 5, freqs = c(2,1,2,1,2))[mySamp, ])

    expect_equal(sum(comboGeneral(c(T,F), 10, TRUE)), sum(1:10))

    expect_equal(comboSample(500, 200, n = 10, seed = 42),
                 comboSample(500, 200, n = 10, seed = 42, nThreads = 2))

    expect_equal(comboSample(500, 200, TRUE, n = 10, seed = 42),
                 comboSample(500, 200, TRUE, n = 10, seed = 42, nThreads = 2))

    ## Duplicate GMP ranks straddle the two-worker split; retain order and names.
    lower <- gmp::as.bigz("9007199254741009")
    positions <- c(5L, 2L, 2L, 1L, 4L)
    ranks <- lower + positions - 1L
    expected <- comboGeneral(100, 15, lower = lower, upper = lower + 4L)[positions, ]
    rownames(expected) <- as.character(ranks)
    expect_identical(comboSample(100, 15, sampleVec = ranks,
                                 namedSample = TRUE, nThreads = 2), expected)

    ## **** MULTISETS ******
    lastRow = comboCount(100, 20, freqs = rep(1:4, 25))

    expect_equal(comboSample(as.character(1:100), 20, freqs = rep(1:4, 25),
                        sampleVec = c(gmp::as.bigz(1), lastRow)),
                 rbind(rep(as.character(1:8), times = c(1:4,1:4)),
                       rep(as.character(93:100), times = c(1:4,1:4))))

    expect_equal(comboSample(100, 20, freqs = rep(1:4, 25),
                             sampleVec = seq(1L, 100L, 10L)),
                 comboGeneral(100, 20, freqs = rep(1:4, 25),
                              upper = 100)[seq(1L, 100L, 10L), ])

    set.seed(123)
    v <- rnorm(100)
    expect_equal(comboSample(v, 20, freqs = rep(1:4, 25), n = 10, seed = 42),
                 comboSample(v, 20, freqs = rep(1:4, 25), n = 10, seed = 42, nThreads = 2))

    ## Keep the parallel sample explicitly limited to two threads
    expect_equal(comboSample(as.factor(LETTERS), 12, TRUE, n = 2, seed = 17),
                 comboSample(as.factor(LETTERS), 12, TRUE, n = 2,
                             seed = 17, Parallel = TRUE, nThreads = 2))
})

test_that("test combo/permuteSample S3 methods", {
    ## table method
    set.seed(123)
    s <- sample(letters[1:5], 10, TRUE)
    expect_equal(
        comboSample(table(s), 3, n = 3, seed = 2),
        comboSample(sort(unique(s)), 3, freqs = table(s), n = 3, seed = 2)
    )

    expect_equal(
        permuteSample(table(s), 3, n = 3, seed = 22),
        permuteSample(sort(unique(s)), 3, freqs = table(s),
                      n = 3, seed = 22)
    )

    ## list method
    lst <- lapply(1:5, function(x) {
        replicate(3, {
            i <- sample(15, 1)
            sample(letters[1:5], i, TRUE)
        })
    })

    idx_combo <- comboSample(length(lst), 3, TRUE, n = 5, seed = 101)
    res_combo <- lapply(seq_len(nrow(idx_combo)), function(i) {
        lst[idx_combo[i, ]]
    })

    idx_perm <- permuteSample(length(lst), 3, TRUE, n = 5, seed = 101)
    res_perm <- lapply(seq_len(nrow(idx_perm)), function(i) {
        lst[idx_perm[i, ]]
    })
    expect_equal(comboSample(lst, 3, TRUE, n = 5, seed = 101), res_combo)
    expect_equal(permuteSample(lst, 3, TRUE, n = 5, seed = 101), res_perm)
})

test_that("partial multiset lookup preserves the last row of a block", {
    f <- c(25L, 1L)
    rows <- rbind(c(1L, 2L, rep(1L, 23L)), c(2L, rep(1L, 24L)))
    expect_identical(permuteSample(2L, 25L, freqs = f, sampleVec = 25:26,
                                   nThreads = 2L), rows)
    it <- permuteIter(2L, 25L, freqs = f)
    expect_identical(it[[25L]], rows[1L, ])
    expect_identical(it@nextIter(), rows[2L, ])

    # Start the second worker at the last row beginning with 1.
    # That block allows up to five 2s in the remaining 24 positions.
    boundary <- sum(choose(24L, 0:5))
    x <- permuteGeneral(2L, 25L, freqs = c(25L, 5L), nThreads = 2L,
                        lower = boundary - 10000L, upper = boundary + 10000L)
    expect_identical(x[10001L, ], c(1L, rep(2L, 5L), rep(1L, 19L)))
    expect_identical(x[10002L, ], c(2L, rep(1L, 24L)))
})

test_that("permuteSample produces correct results", {
    expect_equal(permuteSample(5, 3, sampleVec = 1:(permuteCount(5, 3))),
                 permuteGeneral(5, 3))
    set.seed(2)
    expect_equal(nrow(permuteSample(5, 3, n = 5)), 5)
    expect_equal(as.vector(permuteSample(1, 1, n = 1)), 1)
    expect_equal(ncol(permuteSample(5, 20, freqs = 1:5, n = 3)), sum(1:5))

    expect_equal(permuteSample(5, 6, freqs = rep(2, 5),
                             sampleVec = 1:(permuteCount(5, 6, freqs = rep(2, 5)))),
                 permuteGeneral(5, 6, freqs = rep(2, 5)))

    expect_equal(permuteSample(5, 6, TRUE, freqs = rep(2, 5),
                             sampleVec = 1:(permuteCount(5, 6, freqs = rep(2, 5)))),
                 permuteGeneral(5, 6, freqs = rep(2, 5)))

    expect_equal(permuteSample(5, 3, TRUE,
                               sampleVec = 1:(permuteCount(5, 3, T))),
                 permuteGeneral(5, 3, TRUE))

    expect_equal(rownames(permuteSample(as.raw(1:4), 8, T,
                                        sampleVec = c(31788, 59688, 3780), namedSample = T)),
                 rownames(permuteSample(as.complex(c(1, -1, 1i, -1i)),
                                        8, T, sampleVec = c(31788, 59688, 3780), namedSample = T)))

    ## Count Test
    expect_equal(gmp::as.bigz(permuteCount(100, 25)),
                 gmp::as.bigz(gmp::div.bigz(gmp::factorialZ(100),
                                            gmp::factorialZ(75))))
    expect_equal(permuteCount(50, 25, TRUE), gmp::pow.bigz(50, 25))
    expect_equal(permuteCount(100, 20),
                 permuteCount(100, 20, freqs = rep(1, 100)))

    totalPerms = permuteCount(LETTERS, 3)
    samp = as.numeric(sample(totalPerms, 10))
    expect_equal(permuteSample(LETTERS, 3, sampleVec = samp),
                 permuteGeneral(LETTERS, 3)[samp, ])

    expect_equal(permuteSample(c(1,2,3,NA), 3, sampleVec = 1:24),
                 permuteGeneral(c(1,2,3,NA), 3))

    expect_equal(permuteSample(5, freqs = c(2,1,2,1,2),
                               sampleVec = 1:(permuteCount(5, freqs = c(2,1,2,1,2)))),
                 permuteGeneral(5, freqs = c(2,1,2,1,2)))

    expect_equal(matrix(as.integer(permuteSample(c(T,F),
                                                 freqs = c(50, 50),
                                                 n = 3, seed = 22)), nrow = 3),
                 permuteSample(1:0,
                               freqs = c(50, 50),
                               n = 3, seed = 22))

    expect_equal(nrow(permuteSample(c(T,F), 10, TRUE, n = 5, seed = 5)), 5)
    expect_equal(permuteSample(factor(state.name), 20, sampleVec = 1e12),
                 permuteGeneral(factor(state.name), 20, lower = 1e12, upper = 1e12))

    expect_equal(permuteSample(500, 100, n = 5, seed = 42),
                 permuteSample(500, 100, n = 5, seed = 42, nThreads = 2))

    expect_equal(permuteSample(100, 20, n = 5, seed = 42),
                 permuteSample(100, 20, n = 5, seed = 42, nThreads = 2))

    expect_equal(permuteSample(100, 20, TRUE, n = 5, seed = 42),
                 permuteSample(100, 20, TRUE, n = 5, seed = 42, nThreads = 2))

    expect_equal(permuteSample(75, 10, freqs = rep(1:3, 25), n = 5, seed = 42),
                 permuteSample(75, 10, freqs = rep(1:3, 25), n = 5, seed = 42, nThreads = 2))

    expect_equal(permuteSample(c(TRUE, FALSE), 20, freqs = c(10, 15), seed = 97, n = 5),
                 permuteSample(c(TRUE, FALSE), 20, freqs = c(10, 15), seed = 97, n = 5, nThreads = 2))
})

test_that("comboSample produces correct results when FUN is applied", {

    num <- comboCount(80, 40) - 10
    vec <- do.call(c, lapply(0:10, function(x)  gmp::add.bigz(x, num)))
    expect_equal(comboSample(80, 40, FUN = sd, sampleVec = vec),
                 comboGeneral(80, 40, lower = num, FUN = sd))

    expect_equal(apply(comboGeneral(letters[1:8], 5), 1, paste0, collapse = "")[30:40],
                 unlist(comboSample(letters[1:8], 5, sampleVec = 30:40,
                             FUN = function(x) paste0(x, collapse = ""))))

    expect_equal(comboSample(c(NA, 1, 2, 5, 10), 3, FUN = sum, sampleVec = 1:10),
                 comboGeneral(c(NA, 1, 2, 5, 10), 3, FUN = sum))

    set.seed(20)
    vec <- runif(10, -1e4, 1e4)
    num <- comboCount(10, 7, TRUE)
    samp <- sample(num, 100)
    expect_equal(comboSample(vec, 7, TRUE, sampleVec = samp, FUN = function(x) {
        mean(dcauchy(x))
    }), comboGeneral(vec, 7, TRUE, FUN = function(x) mean(dcauchy(x)))[samp])

    set.seed(19)
    vec <- runif(8, -1e4, 1e4)
    num <- comboCount(8, 8, freqs = rep(1:4, 2))
    samp <- sample(num, 100)
    expect_equal(comboSample(vec, 8, freqs = rep(1:4, 2), FUN = cospi, sampleVec = samp),
                 comboGeneral(vec, 8, freqs = rep(1:4, 2), FUN = cospi)[samp])
})

test_that("permuteSample produces correct results when FUN is applied", {

    num <- permuteCount(80, 40) - 10
    vec <- do.call(c, lapply(0:10, function(x)  gmp::add.bigz(x, num)))
    expect_equal(permuteSample(80, 40, FUN = sd, sampleVec = vec),
                 permuteGeneral(80, 40, lower = num, FUN = sd))

    rawTest <- permuteSample(as.raw(1:5), 4, freqs = 1:5,
                  sampleVec = c(100, 200), FUN = function(x) {
                      sum(as.integer(x))
                  })

    expect_equal(rawTest, permuteSample(5, 4, freqs = 1:5,
                                        sampleVec = c(100, 200), FUN = sum))

    expect_equal(permuteSample(as.complex(c(1, 1, 1i, -1i)),
                               8, T, n = 5, seed = 43, FUN = sqrt),
                 permuteSample(as.complex(c(1, 1, 1i, -1i)),
                               8, T, n = 5, seed = 43, FUN = sqrt))

    set.seed(18)
    vec <- runif(6, -1e4, 1e4)
    num <- permuteCount(6, 5, TRUE)
    samp <- sample(num, 100)
    expect_equal(permuteSample(vec, 5, TRUE, sampleVec = samp, FUN = function(x) {
        mean(dcauchy(x))
    }), permuteGeneral(vec, 5, TRUE, FUN = function(x) mean(dcauchy(x)))[samp])

    set.seed(17)
    vec <- runif(8, -1e4, 1e4)
    num <- permuteCount(8, 5, freqs = rep(1:4, 2))
    samp <- sample(num, 100)
    expect_equal(permuteSample(vec, 5, freqs = rep(1:4, 2), FUN = cospi, sampleVec = samp),
                 permuteGeneral(vec, 5, freqs = rep(1:4, 2), FUN = cospi)[samp])
})
