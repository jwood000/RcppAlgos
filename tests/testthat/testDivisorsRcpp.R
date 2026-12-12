context("testing divisorsRcpp")

test_that("divisorsRcpp preserves empty result types and names", {
    for (v in list(integer(0), numeric(0), logical(0))) {
        expect_identical(divisorsRcpp(v), list())
        expect_identical(divisorsRcpp(v, namedList = TRUE),
                         structure(list(), names = character(0)))
    }

    expect_identical(divisorsRcpp(numeric(0), nThreads = 2L), list())
})

test_that("divisorsRcpp generates correct numbers", {
    options(scipen = 50)
    expect_equal(divisorsRcpp(0), numeric(0))
    expect_equal(length(divisorsRcpp(1:100)), 100)
    expect_equal(divisorsRcpp(2), c(1, 2))
    expect_equal(divisorsRcpp(1), 1)
    expect_equal(divisorsRcpp(-1), c(-1, 1))
    expect_equal(divisorsRcpp(-10), c(-10, -5, -2, -1, 1, 2, 5, 10))

    expect_equal(divisorsRcpp(-10:10),
                 lapply(-10:10, function(x) {
                        if (x == 0) {
                            div <- vector("integer")
                        } else {
                            y <- abs(x)
                            div <- (1:y)[y %% (1:y) == 0]
                            if (x < 0)
                                div <- c(-1L * rev(div), div)
                        }
                        div
                     }))

    expect_equal(divisorsRcpp((1e6):(1e6 + 1e3)), divisorsSieve(1e6, 1e6 + 1e3))

    expect_equal(divisorsRcpp(-1*1e10), c(-1* rev(divisorsRcpp(1e10)), divisorsRcpp(1e10)))

    expect_equal(divisorsRcpp(1000), c(1,2,4,5,8,10,20,
                                       25,40,50,100,125,
                                       200,250,500,1000))
    expect_equal(divisorsRcpp(1000, TRUE), c(1,2,4,5,8,10,20,
                                             25,40,50,100,125,
                                             200,250,500,1000))

    ## Test Names
    expect_equal(as.integer(names(divisorsRcpp(100, namedList = TRUE))), integer(0))
    expect_equal(as.numeric(names(divisorsRcpp((10^12):(10^12 + 100),
                                                 namedList = TRUE))), (10^12):(10^12 + 100))

    ## Test Parallel
    mySample = sample(10^9, 20)
    expect_equal(divisorsRcpp(mySample), divisorsRcpp(mySample, nThreads = 2))
    options(scipen = 0)
})

test_that("divisors include every combination of prime powers", {
    small <- sort(as.integer(outer(2^(0:12), 3^(0:7), "*")))
    expect_identical(divisorsRcpp(2^12 * 3^7), small)

    ## Include odd and even divisors in a product above 2^52.
    wide <- outer(2^(0:20), 3^(0:16), "*")
    wide <- sort(as.vector(outer(wide, 5^(0:3), "*")))
    n <- 2^20 * 3^16 * 5^3
    expect_identical(divisorsRcpp(c(n, -n)), list(wide, c(-rev(wide), wide)))
})

test_that("divisors remain complete across the trial prime table boundary", {
    p <- 3989
    q <- 4001
    p2 <- p * p
    p3 <- p2 * p
    p4 <- p3 * p
    q2 <- q * q
    q3 <- q2 * q
    pCubeDivisors <- c(1, p, p2, p3)
    twiceQCubeDivisors <- c(1, 2, q, 2 * q, q2, 2 * q2, q3, 2 * q3)

    ## The p^2*q case must include q and p^2. Treating p*q as a prime
    ## residual after a single division by p would omit both divisors.
    cases <- list(
        list(
            values = as.integer(c(p2, q2, -p2, 2 * p2)),
            expected = lapply(list(
                c(1, p, p2), c(1, q, q2),
                c(-p2, -p, -1, 1, p, p2),
                c(1, 2, p, 2 * p, p2, 2 * p2)
            ), as.integer)
        ),
        list(
            values = c(p3, p4, q3, p2 * q, p * q2, 6 * p3, -p3, -2 * q3),
            expected = list(
                pCubeDivisors,
                c(1, p, p2, p3, p4),
                c(1, q, q2, q3),
                c(1, p, q, p2, p * q, p2 * q),
                c(1, p, q, p * q, q2, p * q2),
                c(1, 2, 3, 6, p, 2 * p, 3 * p, 6 * p,
                  p2, 2 * p2, 3 * p2, 6 * p2,
                  p3, 2 * p3, 3 * p3, 6 * p3),
                c(-rev(pCubeDivisors), pCubeDivisors),
                c(-rev(twiceQCubeDivisors), twiceQCubeDivisors)
            )
        )
    )

    for (case in cases) {
        for (i in seq_along(case$values)) {
            expect_identical(
                divisorsRcpp(case$values[i], nThreads = 1L),
                case$expected[[i]], info = as.character(case$values[i])
            )
        }

        for (threads in c(1L, 2L)) {
            expect_identical(
                divisorsRcpp(case$values, nThreads = threads),
                case$expected
            )
        }
    }
})
