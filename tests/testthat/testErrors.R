context("testing errors in all functions")

## All error testing has been consolidated to one file for ease
## of testing r-devel-ubsan-clang on docker. Once we are ready
## to test, we simply remove this one file instead of tediously
## commenting out every error check in every test file.

test_that("combinations and permutations reject empty sources before setup", {
    msg <- "v must not be empty"

    for (fun in list(comboGeneral, permuteGeneral, comboCount, permuteCount,
                     comboIter, permuteIter)) {
        expect_error(fun(integer(0)), msg)
        expect_error(fun(logical(0), m = 1L), msg)
        expect_error(fun(numeric(0), m = 1L, repetition = TRUE), msg)
        expect_error(fun(list()), msg)
        expect_error(fun(table(integer(0))), msg)
    }

    for (fun in list(comboGeneral, permuteGeneral)) {
        expect_error(fun(integer(0), FUN = identity), msg)
        expect_error(fun(character(0), FUN = length, FUN.VALUE = 0L), msg)
        expect_identical(fun(0L), matrix(0L, 1L, 1L))
    }

    for (fun in list(comboSample, permuteSample)) {
        expect_error(fun(factor(character(0)), sampleVec = 1L), msg)
        expect_error(fun(raw(0), n = 1L), msg)
    }

    for (fun in list(comboRank, permuteRank)) {
        expect_error(fun(1L, v = complex(0)), msg)
        expect_error(fun(v = integer(0)), msg)
        expect_identical(fun(), integer(0))
        expect_identical(fun(v = 1:3), integer(0))
    }

    # A list with one empty element still supplies one value.
    for (fun in list(comboCount, permuteCount)) {
        expect_identical(fun(list(integer(0))), 1L)
    }
})

test_that("multiset frequencies are checked before expansion", {
    # Each entry fits in an int, but expanding their sum would take 8 GiB.
    f <- c(.Machine$integer.max, 1L)
    msg <- "The sum of freqs must be less than or equal to 2147483647"
    expect_error(permuteCount(2L, 2L, freqs = f), msg)
    expect_error(comboGeneral(2L, freqs = c(2^30, 2^30), upper = 1L), msg)
    expect_error(permuteRank(1:2, v = 2L, freqs = f), msg)
    expect_error(partitionsCount(1:2, 2L, freqs = f, target = 3L), msg)
})

test_that("constrained frequencies are checked before sorting or removing NA", {
    msg <- "the length of freqs must equal the length of v"
    for (fun in list(comboGeneral, permuteIter)) {
        run <- function(v, f) {
            fun(v, 2L, freqs = f, constraintFun = "sum", comparisonFun = ">=",
                limitConstraints = 1L)
        }
        expect_error(run(3:1, c(2L, 1L)), msg)
        expect_error(run(c(1L, 2L, NA_integer_), c(2L, 1L)), msg)
        expect_error(run(3:1, c(2L, 1L, 1L, 1L)), msg)
    }
})

test_that("constraints require a value after removing missing entries", {
    msg <- "v must contain at least one non-missing value"
    for (v in list(c(NA_integer_, NA_integer_), c(NA_real_, NaN))) {
        expect_error(comboGeneral(v, 2L, freqs = c(2L, 1L), constraintFun = "sum",
                                  comparisonFun = ">=", limitConstraints = 1L), msg)
        expect_error(permuteIter(v, 2L, repetition = TRUE, constraintFun = "sum",
                                 comparisonFun = ">=", limitConstraints = 1L), msg)
    }
})

test_that("empty number-theory inputs still validate thread requests", {
    for (fun in list(primeFactorize, divisorsRcpp, isPrimeRcpp)) {
        for (threads in list(0L, NA_integer_)) {
            expect_error(fun(numeric(0), nThreads = threads), "nThreads")
        }
    }
})

test_that("number-theory vectors reject missing values in each storage type", {
    ## Keep the integer and logical vectors distinct: c(2, NA_integer_)
    ## would promote the missing value to NA_real_ before the call.
    inputs <- list(NA_integer_, NA, NA_real_, NaN,
                   c(2L, NA_integer_, 3L), c(TRUE, NA))
    for (fun in list(primeFactorize, divisorsRcpp, isPrimeRcpp)) {
        for (v in inputs) {
            expect_error(fun(v), "v cannot be NA or NaN")
        }
    }
})

test_that("missing constraint limits and indices reach NA validation", {
    expect_error(comboGeneral(5, 2, constraintFun = "sum", comparisonFun = "<",
                              limitConstraints = NA_integer_),
                 "limitConstraints/target cannot be NA or NaN")

    indices <- c(1L, NA_integer_)
    expect_error(comboSample(5, 2, sampleVec = indices),
                 "sampleVec cannot be NA or NaN")
    iterator <- comboIter(5, 2)
    expect_error(iterator[[indices]], "indexVec cannot be NA or NaN")
})

test_that("sampling and indexing reject empty vectors and invalid raw headers", {
    inputs <- list(
        list(values = list(integer(0), numeric(0), logical(0), character(0),
                           gmp::as.bigz(integer(0))),
             message = " must contain at least one index"),
        list(values = c(lapply(0:3, raw),
                        list(writeBin(-1L, raw(), size = 4L))),
             message = " has an invalid bigz header")
    )
    # The first count uses native indices; the second requires GMP in both
    # helpers. A valid empty bigz has a full header encoding zero elements.
    cases <- list(
        list(v = 5L, m = 3L, current = c(1L, 2L, 5L),
             following = c(1L, 3L, 4L)),
        list(v = 100L, m = 20L, current = c(1:19, 22L),
             following = c(1:19, 23L))
    )

    for (case in cases) {
        iterator <- comboIter(case$v, case$m)
        # Start inside the result space so an unintended reset is observable.
        expect_identical(iterator[[3L]], case$current)
        before <- iterator@summary()$currentIndex

        for (group in inputs) {
            for (indices in group$values) {
                expect_error(comboSample(case$v, case$m, sampleVec = indices),
                             paste0("sampleVec", group$message))
                expect_error(iterator[[indices]],
                             paste0("indexVec", group$message))
                expect_identical(iterator@summary()$currentIndex, before)
                expect_identical(iterator@currIter(), case$current)
            }
        }

        # Rejected requests must preserve traversal as well as the position.
        expect_identical(iterator@nextIter(), case$following)
        expect_identical(iterator[[gmp::as.bigz(3L)]], case$current)
        expected <- unname(rbind(case$current, case$following))
        expect_identical(
            comboSample(case$v, case$m, sampleVec = gmp::as.bigz(3:4)),
            expected
        )
    }
})

test_that("bigz payload errors preserve sampling and iterator behavior", {
    # Retain the positive vector count while truncating every part of the
    # first and second records. Manipulate raw bytes, not bigz elements.
    bytes <- unclass(gmp::as.bigz(3:4))
    truncated <- lapply(4L:(length(bytes) - 1L),
                        function(n) bytes[seq_len(n)])
    multiword <- unclass(gmp::as.bigz("4294967296"))
    # Complete magnitudes isolate invalid signs in the first or later record.
    invalidSigns <- lapply(c(-2L, 2L), function(sign) {
        writeBin(c(1L, 1L, sign, 1L), raw(), size = 4L)
    })
    invalidLaterSigns <- lapply(c(-2L, 2L), function(sign) {
        writeBin(c(2L, 1L, 1L, 3L, 1L, sign, 4L), raw(), size = 4L)
    })
    inputs <- list(
        list(values = c(truncated, invalidSigns, invalidLaterSigns, list(
            multiword[-length(multiword)],
            writeBin(.Machine$integer.max, raw(), size = 4L),
            writeBin(c(.Machine$integer.max, 1L), raw(), size = 4L),
            writeBin(c(1L, .Machine$integer.max, 1L, 1L), raw(), size = 4L)
        )), message = "has an invalid bigz payload"),
        # An NA record has no sign or magnitude; retain the existing error.
        list(values = list(gmp::as.bigz(c(NA_integer_, 1L)),
                           gmp::as.bigz(c(1L, NA_integer_))),
             message = "cannot be NA or NaN"),
        # Valid sign codes -1 and 0 still reach the positive-index check.
        list(values = list(gmp::as.bigz(-1L), gmp::as.bigz(0L)),
             message = "must be a positive number")
    )

    for (case in list(c(5L, 3L), c(100L, 20L))) {
        expected <- comboGeneral(case[1], case[2], lower = 3L, upper = 4L)
        iterator <- comboIter(case[1], case[2])
        expect_identical(iterator[[3L]], expected[1L, ])
        before <- iterator@summary()$currentIndex

        for (group in inputs) {
            for (indices in group$values) {
                expect_error(comboSample(case[1], case[2], sampleVec = indices),
                             group$message)
                expect_error(iterator[[indices]], group$message)
                expect_identical(iterator@summary()$currentIndex, before)
                expect_identical(iterator@currIter(), expected[1L, ])
            }
        }

        expect_identical(iterator@nextIter(), expected[2L, ])
        expect_identical(iterator[[gmp::as.bigz(3L)]], expected[1L, ])
    }
})

test_that("scalar bigz bounds reject malformed encodings", {
    bytes <- unclass(gmp::as.bigz(1L))
    invalidSigns <- lapply(c(-2L, 2L), function(sign) {
        writeBin(c(1L, 1L, sign, 1L), raw(), size = 4L)
    })
    inputs <- list(
        list(values = lapply(0:3, raw),
             message = "has an invalid bigz header"),
        list(values = c(lapply(4L:(length(bytes) - 1L),
                              function(n) bytes[seq_len(n)]), invalidSigns, list(
            writeBin(c(1L, .Machine$integer.max, 1L, 1L), raw(), size = 4L)
        )), message = "has an invalid bigz payload"),
        list(values = list(gmp::as.bigz(integer()), gmp::as.bigz(1:2),
                           writeBin(-1L, raw(), size = 4L),
                           writeBin(.Machine$integer.max, raw(), size = 4L)),
             message = "must be of length 1"),
        list(values = list(gmp::as.bigz(NA_integer_)),
             message = "cannot be NA or NaN"),
        list(values = list(gmp::as.bigz(-1L), gmp::as.bigz(0L)),
             message = "must be a positive number")
    )

    # Native counts convert through StdConvert; GMP counts decode directly.
    for (case in list(c(5L, 3L), c(100L, 20L))) {
        for (group in inputs) {
            for (bound in group$values) {
                expect_error(comboGeneral(case[1], case[2], lower = bound,
                                          upper = 2L), group$message)
                expect_error(comboGeneral(case[1], case[2], upper = bound),
                             group$message)
            }
        }
    }
})

test_that("comboGeneral produces appropriate error messages", {
    expect_error(comboGeneral(9,4,TRUE,NULL,NULL,NULL,"summ","<",10),
                 "'prod', 'sum', 'mean', 'max', or 'min'")
    expect_error(comboGeneral(9,4,TRUE,NULL,NULL,NULL,"sum","=<>",10),
                 "'>', '>=', '<', '<=', or '=='")
    expect_error(comboGeneral(9,4,TRUE,NULL,NULL,NULL,"sum",60,10),
                 "must be passed as a character")
    expect_error(comboGeneral(9,4,FALSE,NULL,NULL,NULL,sum,"<",10),
                 "must be passed as a character")
    expect_error(comboGeneral(9,4,TRUE,NULL,NULL,-1,"sum","<",10),
                 "upper must be a positive whole number")
    expect_error(comboGeneral(170,7,FALSE,NULL,NULL,10^10,"sum","<",100),
                 "number of rows cannot exceed")

    expect_error(comboGeneral(50, 5, lower = -100),
                 "lower must be a positive whole number")
    expect_error(comboGeneral(50, 5, upper = -100),
                 "upper must be a positive whole number")

    expect_error(comboGeneral(5, 3, lower = Inf),
                 "The abs value of lower must be less than 2\\^53")
    expect_error(comboGeneral(50, 5, upper = -Inf),
                 "The abs value of upper must be less than 2\\^53")

    expect_error(comboGeneral(5, 3, lower = NaN),
                 "lower cannot be NA or NaN")
    expect_error(comboGeneral(50, 5, upper = NA_real_),
                 "upper cannot be NA or NaN")

    expect_error(comboGeneral(5, 50),
                 "m must be less than or equal to the length of v")
    expect_error(comboGeneral(5, 3, upper = 100),
                 "bounds cannot exceed the maximum number of possible results")
    expect_error(comboGeneral(5, 3, lower = 100),
                 "bounds cannot exceed the maximum number of possible results")

    expect_error(comboGeneral(50, 3, lower = 100, upper = 10),
                 "The number of rows must be positive")

    expect_error(comboGeneral(10,7,FALSE,NULL,NULL,NULL,"sum","<",c(20,30,40)),
                 "there cannot be more than 2 limitConstraints")
    expect_error(comboGeneral(10,7,FALSE,NULL,NULL,NULL,"sum","<",c(20,NA)),
                 "limitConstraints/target cannot be NA or NaN")

    expect_error(comboGeneral(10,7,FALSE,NULL,NULL,NULL,"sum",c("<",">","=="),c(20,30)),
                 "there cannot be more than 2 comparison operator")

    expect_error(comboGeneral(10,7,FALSE,NULL,NULL,NULL,"sum",c("<","=="),c(20,30)),
                 "If comparing against two limitConstraints, the")

    expect_error(comboGeneral(10,7,FALSE,NULL,NULL,NULL,"sum",c("<","=<"),c(20,30)),
                 "Cannot have two 'less than' comparisonFuns or two")

    expect_error(comboGeneral(10,7,FALSE,NULL,NULL,NULL,"sum",c("<=","<"),c(20,20)),
                 "The limitConstraints must be different")

    expect_error(comboGeneral(5, 3, TRUE, constraintFun = "product"),
                 "contraintFun must be one of the following:")
    expect_error(comboGeneral((1:5)+.01, 3, TRUE, constraintFun = "product", keepResults = TRUE),
                 "contraintFun must be one of the following:")

    expect_error(comboGeneral(5,3,freqs = c(1,2,3,-2,1)),
                 "in freqs must be a positive")
    expect_error(comboGeneral(5,1000,freqs = rep(5000, 5)),
                 "number of rows cannot exceed")
    expect_error(comboGeneral(5,freqs = rep(1,6)),
                 "m must be less than or equal to the length of v")

    numR = comboCount(1000, 10, TRUE)
    nextNum = gmp::add.bigz(numR, 1)
    expect_error(comboGeneral(1000, 10, TRUE, lower = nextNum),
                 "bounds cannot exceed the maximum number of possible results")
    expect_error(comboGeneral(1000, 10, TRUE, lower = numR, upper = nextNum),
                 "bounds cannot exceed the maximum number of possible results")
    expect_error(comboGeneral(1000, 10, TRUE, lower = -100),
                 "lower must be a positive number")
    expect_error(comboGeneral(1000, 10, TRUE, upper = -100),
                 "upper must be a positive number")
    expect_error(comboGeneral(1000, 10, TRUE, lower = 10, upper = 9),
                 "The number of rows must be positive")
    expect_error(comboGeneral(1000, 10, freqs = rep(1:4, 250)),
                 "number of rows cannot exceed")

    expect_error(comboGeneral(5, 3, FUN = 2),
                 "object 'FUN' of mode 'function' was not found")
    expect_error(comboGeneral(5, 3, FUN = cumsum, FUN.VALUE = 1L),
                 "values must be length 1")

    expect_error(comboGeneral(factor(letters[1:4]), 2, FUN = 42),
                 "object 'FUN' of mode 'function' was not found")

    expect_error(comboGeneral(5, 3.3), "must be a whole number")
    expect_error(comboGeneral(gmp::as.bigz(1:5), 3),
                 "Class 'bigz' is not supported for raw input v")

    expect_error(comboGeneral())
})

test_that("comboGroups related functions produces appropriate error messages", {
    expect_error(comboGroups(10, 4),
                 "The length of v \\(if v is a vector\\) or v \\(if v is a scalar\\) must be divisible by numGroups")
    expect_error(comboGroups(100, 4),
                 "The number of rows cannot exceed 2\\^31 - 1.")
    expect_error(comboGroups(10, 2, retType = "crazyObj"),
                 "retType must be '3Darray' or 'matrix'")
    expect_error(comboGroupsSample(10, 5, n = 3, namedSample = "TRUE"),
                 "Only logical values are supported for namedSample")
    expect_error(comboGroupsSample(10, 5),
                 "n and sampleVec cannot both be NULL")
})

test_that("comboGroups functions reject empty sources", {
    msg <- "v must not be empty"
    for (groups in 1:2) {
        expect_error(comboGroups(integer(0), groups), msg)
        expect_error(comboGroupsCount(integer(0), groups), msg)
        expect_error(comboGroupsSample(integer(0), groups, sampleVec = 1L), msg)
        expect_error(comboGroupsSample(integer(0), groups, n = 1L), msg)
        expect_error(comboGroupsIter(integer(0), groups), msg)
    }

    expect_identical(comboGroupsCount(0L, 1L), 1L)
    expect_identical(unname(comboGroupsSample(0L, 1L, sampleVec = 1L)),
                     matrix(0L, 1L, 1L))
})

test_that("comboGroups functions reject empty group sizes", {
    for (sizes in list(integer(0), numeric(0))) {
        expect_error(comboGroups(4, grpSizes = sizes),
                     "grpSizes must not be empty")
        expect_error(comboGroupsCount(4, grpSizes = sizes),
                     "grpSizes must not be empty")
        expect_error(comboGroupsSample(4, grpSizes = sizes, n = 1),
                     "grpSizes must not be empty")
        expect_error(comboGroupsIter(4, grpSizes = sizes),
                     "grpSizes must not be empty")
    }

    expect_error(comboGroupsCount(4, numGroups = 2, grpSizes = integer(0)),
                 "numGroups and grpSizes are incompatible")
    expect_equal(comboGroupsCount(4, grpSizes = 4L), 1)
    expect_equal(comboGroupsCount(4, numGroups = 2), 3)
})

test_that("comboGroups validates group size totals beyond the integer range", {
    maxInt <- .Machine$integer.max
    sizes <- c(maxInt, 1L)
    msg <- "The sum of all group sizes must equal the length of v"

    expect_error(comboGroups(4L, grpSizes = sizes), msg)
    expect_error(comboGroupsCount(4L, grpSizes = sizes), msg)
    expect_error(comboGroupsSample(4L, grpSizes = sizes, n = 1L), msg)
    expect_error(comboGroupsIter(4L, grpSizes = sizes), msg)

    # The low 32 bits of 2^32 + 4 match the source length.
    expect_error(comboGroupsCount(4L, grpSizes = c(maxInt, maxInt, 6L)), msg)
    expect_identical(comboGroupsCount(4L, grpSizes = c(1L, 1L, 2L)), 6L)
})

test_that("comboIter related functions produces appropriate error messages", {
    a <- comboIter(500, 10)
    expect_error(a@nextRemaining(),
                 "The number of requested rows is greater")
    a@back()
    expect_error(a@prevRemaining(),
                 "The number of requested rows is greater")
    a <- comboIter(100, 10)
    expect_error(a@nextRemaining(),
                 "The number of requested rows is greater")
    a@back()
    expect_error(a@prevRemaining(),
                 "The number of requested rows is greater")
    rm(a)
    gc()
})

test_that("partitionsIter related functions produces appropriate error messages", {
    a <- partitionsIter(400, 25, TRUE)
    expect_error(a@nextRemaining(), "The number of requested rows is greater")
    a <- partitionsIter(300, 20, TRUE)
    expect_error(a@nextRemaining(), "The number of requested rows is greater")
    rm(a)
    gc()
})

test_that(paste("partitionsCount functions",
                "produces appropriate error messages"), {
    expect_error(RcppAlgos:::partitionsCount(0:17 + rnorm(18), 10,
                                 repetition = TRUE, target = 25),
                 "The count is unknown for this case.")
})

test_that("divisorsRcpp produces appropriate error messages", {
    expect_error(divisorsRcpp(2^53),
                 "The abs value of each element in v must be less than")
    expect_error(divisorsRcpp(-2^53),
                 "The abs value of each element in v must be less than")
    expect_error(divisorsRcpp("10"),
                 "must be of type numeric or integer")
    expect_error(divisorsRcpp(c(-2^53, 1:100)),
                 "The abs value of each element in v must be less than")
    expect_error(divisorsRcpp(100, namedList = "TRUE"),
                 "Only logical values are supported for namedList")
    expect_error(divisorsRcpp(100:200, nThreads = "9"),
                 "must be of type numeric or integer")

    expect_error(divisorsRcpp(c(10, 20, NA)),
                 "v cannot be NA or NaN")
    expect_error(divisorsRcpp(c(10, 20, NaN)),
                 "v cannot be NA or NaN")
    expect_error(divisorsRcpp(c(10, 20, Inf)),
                 "The abs value of each element in v must be less than 2\\^53")
    expect_error(divisorsRcpp(c(10, 20, -Inf)),
                 "The abs value of each element in v must be less than 2\\^53")
})

test_that("divisorsSieve produces appropriate error messages", {
    expect_error(divisorsSieve(-1), "bound1 must be a positive whole number")
    expect_error(divisorsSieve(0), "bound1 must be a positive whole number")
    expect_error(divisorsSieve(2^53), "bound1 must be less than")
    expect_error(divisorsSieve(2^53, 1), "bound1 must be less than")
    expect_error(divisorsSieve(1, 2^53), "must be less than")
    expect_error(divisorsSieve("10"), "must be of type numeric or integer")
    expect_error(divisorsSieve(2, "10"),
                 "must be of type numeric or integer")
    expect_error(divisorsSieve(100, namedList = "TRUE"),
                 "Only logical values are supported for namedList")
    expect_error(divisorsSieve(100000, nThreads = "9"),
                 "must be of type numeric or integer")
})

test_that("eulerPhiSieve produces appropriate error messages", {
    expect_error(eulerPhiSieve(-1), "bound1 must be a positive whole number")
    expect_error(eulerPhiSieve(0), "bound1 must be a positive whole number")
    expect_error(eulerPhiSieve(2^53), "bound1 must be less than")
    expect_error(eulerPhiSieve(2^53, 1), "must be less than")
    expect_error(eulerPhiSieve(1, 2^53), "must be less than")
    expect_error(eulerPhiSieve("10"), "must be of type numeric or integer")
    expect_error(eulerPhiSieve(2, "10"), "must be of type numeric or integer")
    expect_error(eulerPhiSieve(100, namedVector = "TRUE"),
                 "Only logical values are supported for namedVector")
})

test_that("isPrimeRcpp produces appropriate error messages", {
    expect_error(isPrimeRcpp(0),
                 "Each element in v must be a positive number")
    expect_error(isPrimeRcpp(-1),
                 "Each element in v must be a positive number")
    expect_error(isPrimeRcpp(2^53),
                 "The abs value of each element in v must be less than")
    expect_error(isPrimeRcpp("100000"),
                 "must be of type numeric or integer")
})

test_that("numDivisorSieve produces appropriate error messages", {
    expect_error(numDivisorSieve(-1),
                 "bound1 must be a positive whole number")
    expect_error(numDivisorSieve(0),
                 "bound1 must be a positive whole number")
    expect_error(numDivisorSieve(2^53), "bound1 must be less than")
    expect_error(numDivisorSieve(2^53, 1), "must be less than")
    expect_error(numDivisorSieve(1, 2^53), "must be less than")
    expect_error(numDivisorSieve("10"),
                 "must be of type numeric or integer")
    expect_error(numDivisorSieve(2, "10"),
                 "must be of type numeric or integer")
    expect_error(numDivisorSieve(100, namedVector = "TRUE"),
                 "Only logical values are supported for namedVector")
})

test_that("partitionsSample produces correct error messages", {
    expect_error(partitionsSample(3.3, 1),
                 "Sampling not available for this case")
})

test_that("combo/permuteGeneral produces correct error messages with Parallel", {
    expect_error(permuteGeneral(10, 5, Parallel = "TRUE"),
                 "Only logical values are supported for Parallel")
})

test_that("permuteGeneral produces appropriate error messages", {
    expect_error(permuteGeneral(100, 15, upper = 2^32),
                 "The number of rows cannot exceed")
    expect_error(permuteGeneral(100, 15, lower = 100, upper = 2^32),
                 "The number of rows cannot exceed")
    expect_error(permuteGeneral(100, 15, lower = 2^32),
                 "The number of rows cannot exceed")
    expect_error(permuteGeneral(9,4,TRUE,constraintFun = "summ",
                                comparisonFun = "<",limitConstraints = 10),
                 "'prod', 'sum', 'mean', 'max', or 'min'")
    expect_error(permuteGeneral(9,4,TRUE,constraintFun = "sum",
                                comparisonFun = "=<>",limitConstraints = 10),
                 "'>', '>=', '<', '<=', or '=='")
    expect_error(permuteGeneral(9,4,TRUE,constraintFun = "sum",
                                comparisonFun = 60,limitConstraints = 10),
                 "must be passed as a character")
    expect_error(permuteGeneral(9,4,FALSE,constraintFun = sum,
                                comparisonFun = "<",limitConstraints = 10),
                 "must be passed as a character")
    expect_error(permuteGeneral(9,4,TRUE,constraintFun = "sum",
                                comparisonFun = "<",limitConstraints = 10,upper = -1),
                 "upper must be a positive whole number")
    expect_error(permuteGeneral(170,7,FALSE,constraintFun = "sum",
                                comparisonFun = "<",
                                limitConstraints = 100,
                                upper = 10^10),
                 "number of rows cannot exceed")
    expect_error(permuteGeneral(5, 1:5), "m must be of length 1")
    expect_error(permuteGeneral(5, -5), "m must be a positive whole number")
    expect_error(permuteCount(5, 5, "TRUE"),
                 "Only logical values are supported for repetition")

    expect_error(permuteGeneral(5,3,freqs = c(1,2,3,-2,1)),
                 "in freqs must be a positive")
    expect_error(permuteGeneral(5,15,freqs = c(5,5,5,5,5)),
                 "number of rows cannot exceed")
    expect_error(permuteGeneral(5,freqs = c(5,5,5,5,5)),
                 "number of rows cannot exceed")
    expect_error(permuteGeneral(5,freqs = rep(1,6)),
                 "m must be less than or equal to the length of v")

    numR <- permuteCount(1000, 10, TRUE)
    nextNum <- gmp::add.bigz(numR, 1)
    expect_error(permuteGeneral(1000, 10, TRUE, lower = nextNum),
                 "bounds cannot exceed the maximum number of possible results")
    expect_error(permuteGeneral(1000, 10, TRUE, lower = numR, upper = nextNum),
                 "bounds cannot exceed the maximum number of possible results")
    expect_error(permuteGeneral(1000, 10, TRUE, lower = -100),
                 "lower must be a positive number")
    expect_error(permuteGeneral(1000, 10, TRUE, upper = -100),
                 "upper must be a positive number")
    expect_error(permuteGeneral(1000, 10, TRUE, lower = 10, upper = 9),
                 "The number of rows must be positive")
    expect_error(permuteGeneral(1000, 10, freqs = rep(1:4, 250)),
                 "number of rows cannot exceed")
})

test_that("primeCount produces appropriate error messages", {
    expect_error(primeCount(0), "must be a positive")
    expect_error(primeCount(-1), "must be a positive")
    expect_error(primeCount(2^53), "n must be less than")
    expect_error(primeCount("100000"), "must be of type numeric or integer")
})

test_that("primeFactorize produces appropriate error messages", {
    expect_error(primeFactorize(2^53),
                 "The abs value of each element in v must be less than")
    expect_error(primeFactorize(-2^53),
                 "The abs value of each element in v must be less than")
    expect_error(primeFactorize(c(-2^53, 1:100)),
                 "The abs value of each element in v must be less than")
    expect_error(primeFactorize("10"),
                 "must be of type numeric or integer")
    expect_error(primeFactorize(100, namedList = "TRUE"),
                 "Only logical values are supported for namedList")
})

test_that("primeFactorizeSieve produces appropriate error messages", {
    expect_error(primeFactorizeSieve(-1), "must be a positive whole number")
    expect_error(primeFactorizeSieve(2^53), "must be less than")
    expect_error(primeFactorizeSieve(2^53, 1), "must be less than")
    expect_error(primeFactorizeSieve(1, 2^53), "must be less than")
    expect_error(primeFactorizeSieve("10"),
                 "must be of type numeric or integer")
    expect_error(primeFactorizeSieve(2, "10"),
                 "must be of type numeric or integer")
    expect_error(primeFactorizeSieve(100, namedList = "TRUE"),
                 "Only logical values are supported for namedList")
})

test_that("primeSieve produces appropriate error messages", {
    expect_error(primeSieve(-1), "must be a positive")
    expect_error(primeSieve(1,-1), "must be a positive whole number")
    expect_error(primeSieve(1,2^53), "must be less than")
    expect_error(primeSieve(2^53), "must be less than")
    expect_error(primeSieve(2^53, 1), "must be less than")
    expect_error(primeSieve(2^4, "1"), "must be of type numeric or integer")
    expect_error(primeSieve("500"), "must be of type numeric or integer")
})

test_that("comboSample produces appropriate error messages", {
    expect_error(comboSample(5, 3), "n and sampleVec cannot both be NULL")
    expect_error(comboSample(5,3,freqs = c(1,2,3,-2,1)),
                 "in freqs must be a positive")
    expect_error(comboSample(5,3, n = 100),
                 "n exceeds the maximum number of possible results")
    expect_error(comboSample(5,3, comboSample(5,3, sampleVec = 1:200)),
                 "exceeds the maximum number of possible results")
    expect_error(comboSample(5,freqs = rep(1,6)),
                 "m must be less than or equal to the length of v")
    expect_error(comboSample(5,3, n = 1:5), "n must be of length 1")
    expect_error(comboSample(100000, 10, sampleVec = -1L),
                 "sampleVec must be a positive number")
    expect_error(comboSample(100000, 10, sampleVec = NaN),
                 "sampleVec cannot be NA or NaN")
    expect_error(comboSample(100000, 10, sampleVec = 2^1000),
                 "Number is too large for double precision. Consider using gmp::as.bigz or as.character for sampleVec")
    expect_error(comboSample(100000, 10, sampleVec = as.complex(1)),
                 "This type is not supported! No conversion possible for sampleVec")

    expect_error(comboSample(1000, 100, sampleVec = gmp::as.bigz(c(1, -1))),
                 "Each element in sampleVec must be a positive number")
    expect_error(comboSample(1000, 100, sampleVec = NA_character_),
                 "sampleVec cannot be NA or NaN")
    expect_error(comboSample(1000, 100, sampleVec = 2^53),
                 "Number is too large for double precision. Consider using gmp::as.bigz or as.character for sampleVec")
    expect_error(comboSample(1000, 15, sampleVec = gmp::as.bigz(c(NA, 1))),
                 "Each element in sampleVec cannot be NA or NaN")
})

test_that("{combo|permute|partitions|compositions}Rank produces appropriate error messages", {
    expect_error(comboRank(1:3, list(2:4), v = 5), "Inputs must be atomic")
    expect_error(permuteRank(1:3, 2:4, v = 3), "Inputs must be a subset of v")
    expect_error(comboRank(matrix(c(1:3, 2:4), nrow = 2, byrow = TRUE), v = 3),
                 "Inputs must be a subset of v")
    expect_error(permuteRank(2:4, v = 3), "Inputs must be a subset of v")
    expect_error(comboRank(list(1:3), v = 3), "Input must be atomic")
    expect_error(permuteRank(1:3, v = list(1:3)),
                 "Only atomic types are supported for v")
    expect_error(comboRank(1:3, v = 3, freqs = 1:4),
                 "The length of freqs must equal the length of v")
    expect_error(permuteRank(c(1, 2, 2, 3, 3, 3, 3), v = 3, freqs = 1:3),
                 "The input width is too large for the given freqs")
    expect_error(comboRank(c(1, 2, 3, 3, 3, 3), v = 3, freqs = 1:3),
                 "Input frequencies do not match supplied freqs")
    expect_error(permuteRank(c(1, 3, 3), v = 3),
                 "No duplicates allowed when repetition = FALSE and freqs = NULL")
    expect_error(comboRank(c(1, 2, 3, 3), v = 3),
                 "m must be less than or equal to the length of v")

    expect_error(partitionsRank(letters, v = 100),
                 "Inputs must be of class numeric or integer")
    expect_error(partitionsRank(letters, v = 100),
                 "Inputs must be of class numeric or integer")
    expect_error(partitionsRank(c(23, 24, 25, 28), letters, v = 100),
                 "Inputs must be of class numeric or integer")
    expect_error(partitionsRank(c(23, 24, 25, 28),
                                c(23, 24, 25, 27), v = 100),
                 "Inputs must be a partition of 100")
    expect_error(partitionsRank(c(23, 24, 25, 28),
                                c(-1, 101), v = 100),
                 "Inputs must be a subset of v")
    expect_error(partitionsRank(matrix(letters), v = 100),
                 "Inputs must be of class numeric or integer")
    expect_error(partitionsRank(matrix(1:100, ncol = 10), v = 100),
                 "Inputs must be a partition of 100")
    expect_error(partitionsRank(matrix(c(-5:14, 10), nrow = 1), v = 100),
                 "Inputs must be a subset of v")
    expect_error(partitionsRank(1:10, v = 100),
                 "Inputs must be a partition of 100")
    expect_error(partitionsRank(c(-5:14, 10), v = 100),
                 "Inputs must be a subset of v")
    expect_error(partitionsRank(1:10, v = LETTERS),
                 "v must be of class numeric or integer")
    expect_error(
        partitionsRank(list(c(1:4, 10L), LETTERS), v = 10, target = 20),
        "Inputs must be of class numeric or integer"
    )

    expect_error(compositionsRank(c(0, 10, 0, 0), v = 0:10),
                 "No duplicates allowed when repetition = FALSE and freqs = NULL")
    expect_error(compositionsRank(c(0, 10, 0, 0), v = 0:10,
                                  repetition = TRUE),
                 "Malformed composition. If weak = FALSE, zero cannot come after nonzero values!")
})

test_that("permuteSample produces appropriate error messages", {
    expect_error(permuteSample(5, 6, n = 3),
                 "m must be less than or equal to the length of v")
    expect_error(permuteSample(5, 1:5), "m must be of length 1")
    expect_error(permuteSample(5, -4), "m must be a positive whole number")
    expect_error(permuteSample(5, 3), "n and sampleVec cannot both be NULL")
    expect_error(permuteSample(5,3,freqs = c(1,2,3,-2,1)),
                 "in freqs must be a positive")
    expect_error(permuteSample(5,3, n = 100),
                 "n exceeds the maximum number of possible results")
    expect_error(permuteSample(5,3, n = 1:5), "n must be of length 1")
    expect_error(permuteSample(5,3, permuteSample(5,3, sampleVec = 1:200)),
                 "exceeds the maximum number of possible results")
    expect_error(permuteSample(5,freqs = rep(1,6)),
                 "m must be less than or equal to the length of v")
    expect_error(permuteSample(5, 4, sampleVec = "adfs"),
                 "sampleVec must be a positive whole number")
    expect_error(permuteSample(5, 4, sampleVec = 1.1),
                 "Each element in sampleVec must be a whole number")
    expect_error(permuteSample(5000, 40, sampleVec = 1.1),
                 "sampleVec must be a whole number")
    expect_error(permuteSample(100, 10, n = 2^50),
                 "n must be less than or equal to 2147483647")
    expect_error(permuteSample(100, 10, n = -200),
                 "n must be a positive whole number")
    expect_error(permuteSample(100, 10, sampleVec = c("62815650955529472001")),
                 "One or more of the requested values in sampleVec")
    expect_error(permuteSample(3, 2.2, n = 1), "m must be a whole number")
    expect_error(permuteSample(3, 2, n = 1.1), "n must be a whole number")
    expect_error(permuteSample(3, 2, sampleVec = as.complex(1)),
                 "This type is not supported! No conversion possible for sampleVec")
    expect_error(permuteSample(3, 2, Parallel = "TRUE"),
                 "Only logical values are supported for Parallel")
    expect_error(permuteSample(5, 3, n = 5, nThreads = "5"),
                 "nThreads must be of type numeric or integer")
    expect_error(permuteSample(5, 3, n = 5, nThreads = 3.2),
                 "nThreads must be a whole number")
    expect_error(permuteSample(5000, 10, n = 5.5),
                 "n must be a whole number")
    expect_error(permuteSample(5000, 10, n = NA_integer_),
                 "n cannot be NA or NaN")
    expect_error(permuteSample(5000, 10, n = NA), "n cannot be NA or NaN")
    expect_error(permuteSample(5000, 10, sampleVec = -1),
                 "sampleVec must be a positive number")
    expect_error(permuteSample(5000, 10, sampleVec = c(1e9, -1)),
                 "Each element in sampleVec must be a positive number")
    expect_error(permuteSample(NA_integer_, 3, n = 5),
                 "v, if v is not a character and of length 1, cannot be NA or NaN")
    expect_error(permuteSample(1000, 20, sampleVec = c(NA, "1234567890")),
                 "Each element in sampleVec cannot be NA or NaN")
    expect_error(compositionsSample(10000, 15, sampleVec = as.integer(NA)),
                 "sampleVec cannot be NA or NaN")
})

test_that("combo/permuteGeneral produces appropriate error messages for subset sum", {
    expect_error(comboGeneral(0:130, 130, TRUE,
                              constraintFun = "sum",
                              comparisonFun = "==",
                              limitConstraints = 130),
                 "The number of rows cannot exceed")

    expect_error(permuteGeneral(35, 18, TRUE,
                                constraintFun = "sum",
                                comparisonFun = "==",
                                limitConstraints = 35),
                 "The number of rows cannot exceed")
})
