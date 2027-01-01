test_that("a single factor supplies one value even when its code is three", {
    v <- ordered("c", levels = letters[1:4])
    one <- v
    dim(one) <- c(1L, 1L)
    pair <- rep(v, 2L)
    dim(pair) <- c(1L, 2L)

    check <- function(count, generate, sample, rank, iter) {
        expect_identical(count(3L, 1L), 3L)
        expect_identical(count(v, 1L), 1L)
        expect_identical(generate(v), one)
        expect_identical(generate(v, 2L, repetition = TRUE), pair)
        expect_identical(sample(v, 2L, freqs = 2L, sampleVec = 1L), pair)
        expect_identical(rank(pair, v = v, freqs = 2L), 1L)
        expect_error(sample(v, 1L, sampleVec = 2L), "exceeds the maximum")

        # Reject an impossible width before the iterator can write any rows.
        expect_error(iter(v, 2L), "m must be less than or equal")
        it <- iter(v, 2L, repetition = TRUE)
        expect_identical(it@summary()$totalResults, 1L)
        expect_identical(it@nextNIter(1L), pair)
        expect_identical(it@currIter(), rep(v, 2L))
    }

    check(comboCount, comboGeneral, comboSample, comboRank, comboIter)
    check(permuteCount, permuteGeneral, permuteSample, permuteRank, permuteIter)
})

test_that("a missing singleton factor keeps its levels with and without freqs", {
    v <- factor(NA_character_, levels = letters[1:3])
    expect_identical(comboGeneral(v, FUN = identity), list(v))
    expect_identical(permuteSample(v, freqs = 1L, sampleVec = 1L,
                                  FUN = identity), list(v))
    expect_identical(comboRank(v, v = v), 1L)
    it <- permuteIter(v, 2L, freqs = 2L, FUN = identity)
    expect_identical(it@nextIter(), rep(v, 2L))
})

test_that("grouping a single factor uses only the observed level", {
    v <- ordered("c", levels = letters[1:4])
    expected <- v
    dim(expected) <- c(1L, 1L)
    colnames(expected) <- "Grp1"
    expect_identical(comboGroups(v, 1L), expected)
    expect_identical(comboGroupsSample(v, 1L, sampleVec = 1L), expected)
    expect_identical(comboGroupsIter(v, 1L)@nextNIter(1L), expected)
    expect_error(comboGroupsCount(v, 3L), "divisible by numGroups")
})
