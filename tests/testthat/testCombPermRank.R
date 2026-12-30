context("testing comboRank and permuteRank")

test_that("combination ranks stay exact at adjacent block boundaries", {
    # Skip every row starting with 1, 2 (or 1, 1 with repetition).
    # The old double recurrence overstated this rank by 1/16.
    expected <- as.numeric(gmp::chooseZ(54L, 21L) + 1L)
    expect_identical(comboRank(c(1L, 3:24), v = 56L), expected)
    expect_identical(comboRank(c(1L, rep(2L, 22L)), v = 34L,
                               repetition = TRUE), expected)

    # These adjacent rows used to return the same whole-number rank.
    boundary <- as.numeric(gmp::chooseZ(97L, 84L))
    distinct <- rbind(c(1L, 15:98), 2:86)
    repeated <- rbind(c(1L, rep(14L, 84L)), rep(2L, 85L))
    for (threads in 1:2) {
        expect_identical(comboRank(distinct, v = 98L, nThreads = threads),
                         boundary + 0:1)
        expect_identical(comboRank(repeated, v = 14L, repetition = TRUE,
                                   nThreads = threads), boundary + 0:1)
    }
})

test_that("dense combination ranks avoid an overflowing product", {
    # choose(3615, 5) * 3610 exceeds 2^64, even though the total fits
    # exactly in a double. The row skips just the second candidate.
    expected <- as.numeric(gmp::chooseZ(3614L, 5L) + 1L)
    expect_identical(comboRank(c(1L, 3:3612), v = 3616L), expected)
    expect_identical(comboRank(c(1L, rep(2L, 3610L)), v = 6L,
                               repetition = TRUE), expected)
})

test_that("bigz ranks preserve suffixes and offsets across the product limit", {
    # The first block times the possible skips fits uint64_t at (63, 31)
    # and exceeds it at (64, 32). At (68, 33) even the total exceeds it.
    for (shape in list(c(63L, 31L), c(64L, 32L), c(68L, 33L))) {
        n <- shape[1L]
        m <- shape[2L]
        boundary <- gmp::chooseZ(n - 1L, m - 1L)
        rows <- rbind(c(1L, (n - m + 2L):n), 2L:(m + 1L),
                      (n - m + 1L):n, seq_len(m), c(seq_len(m - 1L), n))
        expected <- c(boundary, boundary + 1L, gmp::chooseZ(n, m),
                      gmp::as.bigz(c(1L, n - m + 1L)))
        repeated <- sweep(rows, 2L, seq_len(m) - 1L, "-")
        for (threads in 1:2) {
            expect_identical(comboRank(rows, v = n, nThreads = threads),
                             expected)
            expect_identical(comboRank(repeated, v = n - m + 1L,
                                       repetition = TRUE, nThreads = threads),
                             expected)
        }
    }
})

test_that("dense multiset ranking counts every completion of the first prefix", {
    # Omitting 1 gives the only row without a 1, after all 36 rows with a 1.
    f <- c(1L, rep(2L, 36L))
    expect_identical(comboRank(rep(2:37, each = 2L), v = 37L, freqs = f), 37L)
})

test_that("comboRank produces correct results", {

    expect_equal(comboRank(), integer(0))
    expect_equal(comboRank(comboGeneral(5, 3), v = 5), 1:10)
    expect_equal(comboRank(1, v = 1), 1)

    totalCombs = comboCount(5, 8, freqs = rep(3, 5))
    expect_equal(comboRank(comboGeneral(5, 8, freqs = rep(3, 5)), v = 5,
                           freqs = rep(3, 5)), 1:totalCombs)

    totalCombs = comboCount(5, 8, TRUE)
    expect_equal(comboRank(comboGeneral(5, 8, TRUE),
                           v = 5, repetition = TRUE), 1:totalCombs)

    expect_equal(comboRank(comboGeneral(letters[1:5], 3, TRUE),
                           v = letters[1:5], repetition = TRUE), 1:35)

    myNums = rnorm(5)
    expect_equal(comboRank(comboGeneral(myNums, 3), v = myNums), 1:10)

    totalCombs = comboCount(LETTERS, 4)
    samp = sample(totalCombs, 10)
    expect_equal(comboRank(comboSample(LETTERS, 4, sampleVec = samp),
                           v = LETTERS), samp)

    mySamp = seq.int(1, comboCount(5, 5, freqs = c(2,1,2,1,2)), 3)
    expect_equal(comboRank(comboSample(5, 5, freqs = c(2,1,2,1,2),
                                       sampleVec = mySamp),
                           v = 5, freqs = c(2,1,2,1,2)), mySamp)

    mySamp = comboSample(500, 200, n = 10, seed = 42, namedSample = TRUE)
    expect_equal(as.character(comboRank(mySamp, v = 500)),
                 rownames(mySamp))

    mySamp = comboSample(500, 200, TRUE, n = 10, seed = 42, namedSample = TRUE)
    expect_equal(as.character(comboRank(mySamp, v = 500, repetition = TRUE)),
                 rownames(mySamp))

    ## **** MULTISETS ******
    lastRow = comboCount(100, 20, freqs = rep(1:4, 25))
    mySamp = comboSample(as.character(1:100), 20, freqs = rep(1:4, 25),
                         sampleVec = c(gmp::as.bigz(1), lastRow))
    expect_equal(comboRank(mySamp, v = 100, freqs = rep(1:4, 25)),
                 c(gmp::as.bigz(1), lastRow))

    mySamp = comboSample(100, 20, freqs = rep(1:4, 25),
                         sampleVec = seq(1L, 100L, 10L))
    expect_equal(
        as.integer(comboRank(mySamp, v = 100, freqs = rep(1:4, 25))),
        seq(1L, 100L, 10L)
    )

    set.seed(123)
    v <- rnorm(100)
    mySamp = comboSample(v, 20, freqs = rep(1:4, 25),
                         n = 10, seed = 42, namedSample = TRUE)
    expect_equal(as.character(comboRank(mySamp, v = v, freqs = rep(1:4, 25))),
                 rownames(mySamp))

    mySamp = comboSample(as.factor(LETTERS), 12, TRUE, n = 2,
                         seed = 17, namedSample = TRUE)
    expect_equal(comboRank(mySamp, v = as.factor(LETTERS), repetition = TRUE),
                 as.integer(rownames(mySamp)))

    ## Multiple inputs
    mat1 = comboSample(100, 5, n = 5, seed = 123, namedSample = TRUE)
    mat2 = comboSample(100, 7, n = 5, seed = 987, namedSample = TRUE)
    mat3 = comboSample(100, 15, n = 5, seed = 97, namedSample = TRUE)
    myRank = comboRank(int = mat1, dbl = mat2, bigz = mat3, v = 100)
    expect_named(myRank, c("int", "dbl", "bigz"))
    expect_equal(unname(sapply(myRank, class)), c("integer", "numeric", "bigz"))
    expect_true(all(mapply(function(x, y) {
        identical(as.character(x), rownames(y))
    }, myRank, list(mat1, mat2, mat3))))

    ## Multiple Threads
    mySamp = comboSample(30, 15, TRUE, n = 1000, namedSample = TRUE)
    expect_equal(as.character(comboRank(mySamp, v = 30,
                                        repetition = TRUE, nThreads = 2)),
                 rownames(mySamp))

    ## Multiple Threads GMP
    mySamp = comboSample(1000, 10, n = 1000, namedSample = TRUE)
    expect_equal(as.character(comboRank(mySamp, v = 1000, nThreads = 2)),
                 rownames(mySamp))
})

test_that("partial multiset permutations have distinct ranks at block boundaries", {
    # The first 25 rows start with 1. Both of these used to rank 25.
    rows <- rbind(c(1L, 2L, rep(1L, 23L)), c(2L, rep(1L, 24L)))
    for (threads in 1:2) {
        expect_identical(permuteRank(rows, v = 2L, freqs = c(25L, 1L),
                                     nThreads = threads), 25:26)
    }

    # The length-28 suffix has 1 + 2 * 28 + 28 * 27 = 813 possibilities.
    rows <- rbind(c(1L, 3L, 2L, rep(1L, 26L)), c(2L, rep(1L, 28L)))
    expect_identical(permuteRank(rows, v = 3L, freqs = c(29L, 1L, 1L)),
                     813:814)

    # The largest numeric rank and the first rank requiring bigz.
    expect_identical(permuteRank(c(rep(2L, 52L), 1L), v = 2L,
                                freqs = c(53L, 52L)), 2^53 - 1)
    expect_identical(permuteRank(rep(2L, 53L), v = 2L, freqs = c(53L, 53L)),
                     gmp::as.bigz(2L)^53L)
})

test_that("permuteRank produces correct results", {
    expect_equal(permuteRank(permuteGeneral(5, 3), v = 5),
                 1:(permuteCount(5, 3)))
    set.seed(2)
    mySamp = permuteSample(5, 3, n = 5, namedSample = TRUE)
    expect_equal(permuteRank(mySamp, v = 5), as.integer(rownames(mySamp)))
    expect_equal(permuteRank(1, v = 1), 1)
    mySamp = permuteSample(5, 20, freqs = 1:5, n = 3, namedSample = TRUE)
    expect_equal(permuteRank(mySamp, v = 5, freqs = 1:5),
                 as.integer(rownames(mySamp)))

    expect_equal(permuteRank(permuteGeneral(5, 6, freqs = rep(2, 5)),
                             v = 5, freqs = rep(2, 5)),
                 1:(permuteCount(5, 6, freqs = rep(2, 5))))

    expect_equal(permuteRank(permuteGeneral(5, 6, TRUE),
                             v = 5, repetition = TRUE),
                 1:(permuteCount(5, 6, TRUE)))

    expect_equal(permuteRank(permuteGeneral(5, 3, TRUE),
                             v = 5, repetition = TRUE),
                 1:(permuteCount(5, 3, TRUE)))

    mySamp1 = permuteSample(as.raw(1:4), 8, T,
                            sampleVec = c(31788, 59688, 3780))
    mySamp2 = permuteSample(as.complex(c(1, -1, 1i, -1i)),
                            8, T, sampleVec = c(31788, 59688, 3780))
    expect_equal(permuteRank(mySamp1, v = as.raw(1:4), repetition = TRUE),
                 permuteRank(mySamp2, v = as.complex(c(1, -1, 1i, -1i)),
                             repetition = TRUE))

    totalPerms = permuteCount(LETTERS, 3)
    samp = as.numeric(sample(totalPerms, 10))
    mySamp = permuteSample(LETTERS, 3, sampleVec = samp)
    expect_equal(permuteRank(mySamp, v = LETTERS), samp)

    expect_equal(permuteRank(permuteGeneral(5, freqs = c(2,1,2,1,2)),
                             v = 5, freqs = c(2,1,2,1,2)),
                 1:(permuteCount(5, freqs = c(2,1,2,1,2))))

    mySamp1 = permuteSample(c(T,F), freqs = c(50, 50), n = 3, seed = 22)
    mySamp2 = permuteSample(1:0, freqs = c(50, 50), n = 3, seed = 22)
    expect_equal(permuteRank(mySamp1, v = c(T, F), freqs = c(50, 50)),
                 permuteRank(mySamp2, v = 1:0, freqs = c(50, 50)))

    mySamp = permuteSample(factor(state.name), 20, sampleVec = 1e12)
    expect_equal(permuteRank(mySamp, v = factor(state.name)), 1e12)

    mySamp = permuteSample(500, 100, n = 5, seed = 42, namedSample = TRUE)
    expect_equal(as.character(permuteRank(mySamp, v = 500)),
                 rownames(mySamp))

    mySamp = permuteSample(100, 20, TRUE, n = 5, seed = 42, namedSample = TRUE)
    expect_equal(as.character(permuteRank(mySamp, v = 100, repetition = TRUE)),
                 rownames(mySamp))

    mySamp = permuteSample(75, 10, freqs = rep(1:3, 25),
                           n = 5, seed = 42, namedSample = TRUE)
    expect_equal(as.character(permuteRank(mySamp, v = 75,
                                          freqs = rep(1:3, 25))),
                 rownames(mySamp))

    mySamp = permuteSample(c(TRUE, FALSE), 20, freqs = c(10, 15),
                           seed = 97, n = 5, namedSample = TRUE)
    expect_equal(as.character(permuteRank(mySamp, v = c(TRUE, FALSE),
                                          freqs = c(10, 15))),
                 rownames(mySamp))

    ## Multiple Threads
    mySamp = permuteSample(11, 14, TRUE, n = 1000, namedSample = TRUE)
    expect_equal(as.character(permuteRank(mySamp, v = 11,
                                          repetition = TRUE, nThreads = 2)),
                 rownames(mySamp))

    ## Multiple Threads GMP
    mySamp = permuteSample(1000, 10, n = 1000, namedSample = TRUE)
    expect_equal(as.character(permuteRank(mySamp, v = 1000, nThreads = 2)),
                 rownames(mySamp))
})
