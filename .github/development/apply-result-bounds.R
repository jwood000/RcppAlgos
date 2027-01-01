## Run from the repository root. Exercise the production length calculation
## without allocating the result or evaluating an R callback.
checkApplyBounds <- function() {
    header <- normalizePath("inst/include/FunAssign.h", winslash = "/")
    cpp11::cpp_source(code = paste0('#include "', header, '"

[[cpp11::register]]
double result_size(int rows, int width) {
    return ApplyResultSize(rows, width);
}

[[cpp11::register]]
double vector_limit() {
    return R_XLEN_T_MAX;
}
'))

    limit <- vector_limit()
    maxInt <- .Machine$integer.max
    check <- function(rows, width) {
        size <- as.double(rows) * width
        if (size <= limit) {
            stopifnot(result_size(rows, width) == size)
        } else {
            testthat::expect_error(result_size(rows, width), "vector length limit")
        }
    }
    check(0L, maxInt)
    check(maxInt, 0L)
    check(maxInt, 1L)
    check(maxInt, maxInt)
    check(46340L, 46340L)
    check(46341L, 46341L)
    check(50000L, 100000L)
    check(155117520L, 15L)

    # On long-vector builds these products straddle the 2^52 limit.
    n <- as.integer(2^26)
    check(n - 1L, n + 1L)
    check(n, n)
    check(n, n + 1L)
    message("PASS FUN.VALUE allocation lengths through R's vector limit")
}
checkApplyBounds()
