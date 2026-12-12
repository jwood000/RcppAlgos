context("testing eulerPhiSieve")

test_that("eulerPhiSieve generates correct numbers", {
    options(scipen = 50)

    individualEulerPhi <- function(b1, b2) {
        r <- b1:b2
        p <- primeFactorizeSieve(b1, b2)
        sapply(seq_along(r), function(x) {
            uni <- unique(p[[x]])
            prod(uni - 1) * r[x] / prod(uni)
        })
    }

    expect_equal(eulerPhiSieve(1e4), c(1, individualEulerPhi(2, 1e4)))

    expect_equal(eulerPhiSieve(1e13, 1e13 + 1e4),
                 individualEulerPhi(1e13, 1e13 + 1e4))

    expect_equal(eulerPhiSieve(10)[10], 4)
    expect_equal(length(eulerPhiSieve(1000)), 1000)
    expect_equal(eulerPhiSieve(2), c(1, 1))
    expect_equal(eulerPhiSieve(2, 3), c(1, 2))
    expect_true(eulerPhiSieve(1, 1, TRUE)==1)
    expect_true(eulerPhiSieve(1L, namedVector = TRUE)==1)
    expect_equal(eulerPhiSieve(11, 20), c(10, 4, 12, 6, 8, 8, 16, 6, 18, 8))
    expect_equal(eulerPhiSieve(1e13, 1e13), 4000000000000)
    ## Test Names
    expect_equal(as.integer(names(eulerPhiSieve(100, namedVector = TRUE))), 1:100)
    expect_equal(as.numeric(names(eulerPhiSieve(10^12, 10^12 + 100,
                                                namedVector = TRUE))), (10^12):(10^12 + 100))
    ## Parallel tests
    expect_equal(eulerPhiSieve(198, 2e5, nThreads = 2), eulerPhiSieve(198, 2e5))
    expect_equal(eulerPhiSieve(2e5, nThreads = 2), eulerPhiSieve(2e5))

    expect_equal(eulerPhiSieve(1e12, 1e12 + 1e6, nThreads = 2),
                                    eulerPhiSieve(1e12, 1e12 + 1e6))

})

test_that("eulerPhiSieve removes every copy of a prime at the upper bound", {
    ## phi(p^k) = (p - 1) * p^(k - 1). A rounded logarithm could miss
    ## the last power and apply the same prime's correction twice.
    expect_identical(eulerPhiSieve(243, 243), 162L)
    expect_identical(eulerPhiSieve(59049, 59049), 39366L)
    expect_identical(eulerPhiSieve(17^3, 17^3), 4624L)
    expect_identical(eulerPhiSieve(46337^2, 46337^2), 2147071232L)
    expect_identical(eulerPhiSieve(3^20, 3^20), 2 * 3^19)

    ## 242 = 2 * 11^2, 243 = 3^5, 244 = 2^2 * 61.
    expect_identical(eulerPhiSieve(242, 243), c(110L, 162L))
    expect_identical(eulerPhiSieve(242, 244), c(110L, 162L, 120L))
})

test_that("a worker ending at a prime power gives the same totient", {
    ## With two workers, the first 10,000 entries end at 59049 = 3^10.
    serial <- eulerPhiSieve(49050, 69049, nThreads = 1L)
    parallel <- eulerPhiSieve(49050, 69049, nThreads = 2L)

    expect_identical(serial[10000L], 39366L)
    expect_identical(parallel, serial)
})
