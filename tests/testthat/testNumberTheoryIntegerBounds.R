context("testing number theory sieve integer boundaries")

numberTheoryBoundaryReference <- function(values) {
    ## These tiny reference samples use ordinary trial division rather than
    ## another package function, so the sieves cannot share an oracle defect.
    factors <- lapply(values, function(value) {
        remaining <- as.double(value)
        result <- numeric(0)
        divisor <- 2

        while (divisor <= remaining / divisor) {
            while (remaining %% divisor == 0) {
                result <- c(result, divisor)
                remaining <- remaining / divisor
            }
            divisor <- if (divisor == 2) 3 else divisor + 2
        }

        if (remaining > 1) result <- c(result, remaining)
        result
    })

    divisors <- lapply(values, function(value) {
        candidates <- seq_len(floor(sqrt(value)))
        lower <- candidates[value %% candidates == 0]
        upper <- value / lower
        sort(c(lower, upper[upper > lower]))
    })

    phis <- vapply(seq_along(values), function(i) {
        phi <- as.double(values[i])
        for (prime in unique(factors[[i]])) {
            phi <- (phi / prime) * (prime - 1)
        }
        phi
    }, numeric(1))

    ## Result storage follows the upper input bound, except divisor counts
    ## remain integers even when the input interval requires double values.
    convert <- if (max(values) <= .Machine$integer.max) as.integer else as.double

    list(
        eulerPhiSieve = convert(phis),
        primeFactorizeSieve = lapply(factors, convert),
        numDivisorSieve = vapply(divisors, length, integer(1)),
        divisorsSieve = lapply(divisors, convert)
    )
}

test_that("number theory sieves preserve endpoints and types around INT_MAX", {
    limit <- as.double(.Machine$integer.max)
    sieves <- list(
        eulerPhiSieve = eulerPhiSieve,
        primeFactorizeSieve = primeFactorizeSieve,
        numDivisorSieve = numDivisorSieve,
        divisorsSieve = divisorsSieve
    )

    intervals <- list(
        c(limit - 1, limit - 1),
        c(limit, limit),
        c(limit + 1, limit + 1),
        c(limit - 6, limit - 2),
        c(limit - 4, limit),
        c(limit - 2, limit + 2),
        c(limit + 1, limit + 5)
    )

    for (bounds in intervals) {
        values <- seq.int(bounds[1], bounds[2])
        expected <- numberTheoryBoundaryReference(values)
        labels <- sprintf("%.0f", values)

        for (sieveName in names(sieves)) {
            sieve <- sieves[[sieveName]]
            info <- paste(sieveName, paste(bounds, collapse = ", "))

            expect_identical(
                sieve(bounds[1], bounds[2], nThreads = 1L),
                expected[[sieveName]], info = info
            )
            expect_identical(
                sieve(bounds[1], bounds[2], TRUE, nThreads = 1L),
                setNames(expected[[sieveName]], labels), info = info
            )

            if (bounds[1] != bounds[2]) {
                expect_identical(
                    sieve(bounds[2], bounds[1], TRUE, nThreads = 1L),
                    setNames(expected[[sieveName]], labels), info = info
                )
            }
        }
    }
})

test_that("number theory sieve worker offsets remain valid at INT_MAX", {
    limit <- as.double(.Machine$integer.max)
    lower <- limit - 19999
    sieves <- list(
        eulerPhiSieve = eulerPhiSieve,
        primeFactorizeSieve = primeFactorizeSieve,
        numDivisorSieve = numDivisorSieve,
        divisorsSieve = divisorsSieve
    )

    ## Exactly 20,000 entries reach the two-worker threshold. Check the
    ## endpoints and both sides of the worker boundary independently as well
    ## as comparing the complete ordered outputs. Hardware may cap workers.
    indices <- c(1L, 10000L, 10001L, 20000L)
    expected <- numberTheoryBoundaryReference(lower + indices - 1)

    for (sieveName in names(sieves)) {
        sieve <- sieves[[sieveName]]
        serial <- sieve(lower, limit, nThreads = 1L)
        parallel <- sieve(lower, limit, nThreads = 2L)

        expect_length(serial, 20000L)
        expect_identical(parallel, serial, info = sieveName)
        expect_identical(serial[indices], expected[[sieveName]], info = sieveName)
    }
})

test_that("divisor counts allow wide intermediate positions at INT_MAX", {
    limit <- as.double(.Machine$integer.max)
    lower <- limit - 199999

    ## In the second 100,000-entry chunk, offset + i * sqrt(upper) can exceed
    ## INT_MAX before the lower bound is subtracted. The final index fits.
    ## Keep this wider-offset regression count-only to bound output memory.
    squareIndex <- as.integer(46340^2 - lower + 1)
    indices <- c(1L, 100000L, 100001L, squareIndex, 200000L)
    expected <- numberTheoryBoundaryReference(lower + indices - 1)$numDivisorSieve
    serial <- numDivisorSieve(lower, limit, nThreads = 1L)
    parallel <- numDivisorSieve(lower, limit, nThreads = 2L)

    expect_length(serial, 200000L)
    expect_identical(parallel, serial)
    expect_identical(serial[indices], expected)
})

test_that("divisor sieves count a square root once at the chunk boundary", {
    ## Use known factorizations on both sides of 65536^2, so the reference
    ## needs neither a square-root estimate nor another sieve.
    square <- 2^32
    below <- Reduce(function(d, p) c(d, d * p),
                    c(3, 5, 17, 257, 65537), init = 1)
    expected <- list(sort(below), 2^(0:32), c(1, 641, 6700417, square + 1))
    counts <- lengths(expected)

    for (i in 1:3) {
        upper <- square - 2 + i
        expect_identical(numDivisorSieve(square - 1, upper), counts[1:i])
        expect_identical(divisorsSieve(square - 1, upper), expected[1:i])
    }

    ## With two workers the first chunk ends just before the square.
    lower <- square - 10000
    upper <- square + 9999
    indices <- 10000:10002
    expect_identical(numDivisorSieve(lower, upper, nThreads = 2L)[indices], counts)
    expect_identical(divisorsSieve(lower, upper, nThreads = 2L)[indices], expected)
})
