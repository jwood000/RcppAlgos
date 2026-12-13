context("number theory integration")

test_that("all seven functions agree with direct enumeration on 1:1000", {
    values <- 1:1000
    divisors <- lapply(values, function(n) {
        candidates <- seq_len(n)
        candidates[n %% candidates == 0L]
    })
    counts <- lengths(divisors)
    factors <- vector("list", length(values))
    factors[[1L]] <- integer(0)
    phi <- integer(length(values))

    for (n in values) {
        d <- divisors[[n]]
        ## The totients of all divisors of n sum to n.
        phi[n] <- n - sum(phi[d[d < n]])
        if (n > 1L) {
            ## The smallest divisor above 1 is prime. The quotient is smaller
            ## than n, so its factorization is already available.
            p <- d[2L]
            factors[[n]] <- c(p, factors[[n %/% p]])
        }
    }

    expect_identical(eulerPhiSieve(1000), phi)
    expect_identical(primeFactorizeSieve(1000), factors)
    expect_identical(numDivisorSieve(1000), counts)
    expect_identical(divisorsSieve(1000), divisors)
    expect_identical(primeFactorize(values), factors)
    expect_identical(divisorsRcpp(values), divisors)
    expect_identical(isPrimeRcpp(values), counts == 2L)
})

test_that("named integer factor lists retain empty vectors and duplicate names", {
    v <- c(0L, 1L, 6L, 0L)
    factors <- list(integer(), integer(), c(2L, 3L), integer())
    divisors <- list(integer(), 1L, c(1L, 2L, 3L, 6L), integer())
    expect_identical(primeFactorize(v, namedList = TRUE, nThreads = 2L),
                     setNames(factors, as.character(v)))
    expect_identical(divisorsRcpp(v, namedList = TRUE, nThreads = 2L),
                     setNames(divisors, as.character(v)))
})

test_that("a prime above the integer limit survives list conversion", {
    ## The factor itself requires a double, even though the sieve stores
    ## it as a 64-bit integer until it constructs the R list.
    p <- 2147483659
    expect_identical(primeFactorizeSieve(p, p), list(p))
    expect_identical(divisorsSieve(p, p), list(c(1, p)))
    expect_identical(primeFactorize(c(2, p)), list(2, p))
    expect_identical(divisorsRcpp(c(2, p)), list(c(1, 2), c(1, p)))
})

test_that("the largest magnitude determines storage for the entire input", {
    ## -2^31 is a valid double, but cannot be represented as a nonmissing
    ## R integer. Smaller inputs, including empty results, also use doubles.
    v <- c(12, 0, -2^31, 1, 12)
    factors <- list(c(2, 2, 3), numeric(0), c(-1, rep(2, 31)),
                    numeric(0), c(2, 2, 3))
    d <- c(1, 2, 3, 4, 6, 12)
    divisors <- list(d, numeric(0), c(-2^(31:0), 2^(0:31)), 1, d)

    expect_identical(primeFactorize(v, TRUE), setNames(factors, as.character(v)))
    expect_identical(divisorsRcpp(v, TRUE), setNames(divisors, as.character(v)))
    expect_identical(primeFactorize(-2^31, TRUE), factors[[3L]])
    expect_identical(divisorsRcpp(-2^31, TRUE), divisors[[3L]])
    expect_identical(primeFactorize(2^31 - 1, TRUE), .Machine$integer.max)
    expect_identical(divisorsRcpp(2^31 - 1, TRUE), c(1L, .Machine$integer.max))
})

test_that("vector functions accept the largest supported whole number", {
    n <- 2^53 - 1
    primes <- c(6361, 69431, 20394401)
    expect_identical(primeFactorize(n), primes)
    expect_identical(divisorsRcpp(n), sort(c(1, primes, n / primes, n)))
    expect_identical(isPrimeRcpp(n), FALSE)
})

test_that("reversed bounds and uneven worker splits preserve input order", {
    ## The first of two chunks ends at 3^10; the second has one more value.
    lo <- 49050L
    hi <- 69050L
    v <- lo:hi
    checkSieve <- function(sieve) {
        serial <- sieve(lo, hi, nThreads = 1L)
        parallel <- sieve(hi, lo, nThreads = 2L)
        expect_identical(parallel, serial, info = deparse(substitute(sieve)))
        invisible(serial)
    }

    ## The vector functions split work differently from the sieves.
    checkSieve(eulerPhiSieve)
    factors <- checkSieve(primeFactorizeSieve)
    divisors <- checkSieve(divisorsSieve)
    counts <- checkSieve(numDivisorSieve)
    expect_identical(primeFactorize(v, nThreads = 2L), factors)
    expect_identical(divisorsRcpp(v, nThreads = 2L), divisors)
    expect_identical(isPrimeRcpp(v, nThreads = 2L), counts == 2L)
})

test_that("fractional inputs are rejected rather than rounded", {
    for (f in list(eulerPhiSieve, primeFactorizeSieve, numDivisorSieve,
                   divisorsSieve, primeFactorize, divisorsRcpp, isPrimeRcpp)) {
        expect_error(f(2.5), "whole number")
    }
})
