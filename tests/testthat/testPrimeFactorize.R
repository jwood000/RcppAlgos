context("testing primeFactorize")

test_that("primeFactorize preserves empty result types and names", {
    for (v in list(integer(0), numeric(0), logical(0))) {
        expect_identical(primeFactorize(v), list())
        expect_identical(primeFactorize(v, namedList = TRUE),
                         structure(list(), names = character(0)))
    }

    expect_identical(primeFactorize(numeric(0), nThreads = 2L), list())
})

test_that("primeFactorize generates correct numbers", {
    options(scipen = 50)
    expect_equal(primeFactorize(100), c(2, 2, 5, 5))
    expect_equal(length(primeFactorize(1:100)), 100)
    expect_equal(primeFactorize(2), 2)
    expect_equal(primeFactorize(1), numeric(0))
    expect_equal(primeFactorize(1000), c(2,2,2,5,5,5))
    expect_equal(primeFactorize(1000, TRUE), c(2,2,2,5,5,5))

    expect_equal(primeFactorize(0), integer(0))

    a <- primeFactorize(-10:10)
    b <- primeFactorizeSieve(10)
    b1 <- lapply(rev(b), function(x) c(-1L, x))
    expect_equal(a, c(b1, list(integer(0)), b))

    expect_equal(rle(primeFactorize(-1e10))$lengths, c(1, 10, 10))
    expect_equal(rle(primeFactorize(1e15))$lengths, c(15, 15))

    expect_equal(primeFactorize((1e6):(1e6 + 1e4)), primeFactorizeSieve(1e6, 1e6 + 1e4))
    expect_equal(primeFactorize((1e12):(1e12 + 1e2)), primeFactorizeSieve(1e12, 1e12 + 1e2))

    ## Test Names
    expect_equal(as.integer(names(primeFactorize(100, namedList = TRUE))), integer(0))
    expect_equal(as.numeric(names(primeFactorize((10^12):(10^12 + 100),
                                                      namedList = TRUE))), (10^12):(10^12 + 100))
    ## Test Parallel
    set.seed(567)
    samp <- sample(1e12, 100)
    expect_equal(primeFactorize(samp), primeFactorize(samp, nThreads = 2))
})

test_that("factorization agrees across the native and GMP dispatch boundary", {
    limit <- as.double(.Machine$integer.max)
    ## These prime squares reach Pollard rho on opposite sides of INT_MAX.
    values <- c(46337^2, limit - 1, limit, limit + 1, 46349^2)
    expected <- list(
        c(46337, 46337),
        c(2, 3, 3, 7, 11, 31, 151, 331),
        limit,
        rep(2, 31),
        c(46349, 46349)
    )

    expect_equal(primeFactorize(values, nThreads = 1), expected)
    expect_equal(primeFactorize(values, nThreads = 2), expected)
})

test_that("factorization removes every occurrence of the final trial prime", {
    ## 3989 ends the trial table; 4001 is the first omitted prime. Explicit
    ## factors catch composite residuals even when their product is correct.
    p <- 3989
    q <- 4001
    p2 <- p * p
    p3 <- p2 * p
    p4 <- p3 * p
    q2 <- q * q
    q3 <- q2 * q

    cases <- list(
        list(
            values = as.integer(c(p, p2, q, q2, p * q, 2 * p2, -p2)),
            expected = lapply(list(
                p, c(p, p), q, c(q, q), c(p, q),
                c(2, p, p), c(-1, p, p)
            ), as.integer)
        ),
        list(
            values = c(p3, p4, q3, p2 * q, p * q2, 6 * p3, -p3, -2 * q3),
            expected = list(
                c(p, p, p), c(p, p, p, p), c(q, q, q),
                c(p, p, q), c(p, q, q), c(2, 3, p, p, p),
                c(-1, p, p, p), c(-1, 2, q, q, q)
            )
        )
    )

    for (case in cases) {
        ## Separate batches preserve integer and double output coverage.
        for (i in seq_along(case$values)) {
            expect_identical(
                primeFactorize(case$values[i], nThreads = 1L),
                case$expected[[i]], info = as.character(case$values[i])
            )
        }

        for (threads in c(1L, 2L)) {
            expect_identical(
                primeFactorize(case$values, nThreads = threads),
                case$expected
            )
        }
    }
})
