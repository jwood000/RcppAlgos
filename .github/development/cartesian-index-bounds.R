## Run from the repository root. Exercise the production arithmetic without
## creating long R vectors or allocating the Cartesian index buffer.
checkCartesianBounds <- function() {
    header <- normalizePath("inst/include/Cartesian/CartesianSize.h", winslash = "/")
    cpp11::cpp_source(code = paste0('#include "', header, '"

[[cpp11::register]]
int column_count(double n) {
    return CartesianColumnCount(static_cast<R_xlen_t>(n));
}

[[cpp11::register]]
int combined_length(int total, double n) {
    return AddCartesianPoolLength(total, static_cast<R_xlen_t>(n));
}

[[cpp11::register]]
double index_size(int rows, int cols) {
    return CartesianIndexSize(rows, cols);
}

[[cpp11::register]]
double index_capacity() {
    return std::vector<int>().max_size();
}

[[cpp11::register]]
void exceed_capacity() {
    CartesianIndexSize(std::vector<int>().max_size() / 2 + 1, 2);
}
'))

    maxInt <- .Machine$integer.max
    stopifnot(column_count(maxInt) == maxInt,
              combined_length(maxInt - 1L, 1) == maxInt,
              combined_length(maxInt, 0) == maxInt,
              index_size(0L, maxInt) == 0)
    testthat::expect_error(column_count(0), "number of Cartesian input pools")
    testthat::expect_error(combined_length(maxInt, 1), "combined length")
    if (.Machine$sizeof.pointer == 8L) {
        testthat::expect_error(column_count(2^31), "number of Cartesian input pools")
        testthat::expect_error(combined_length(0L, 2^31), "combined length")
    }

    testthat::expect_error(exceed_capacity(), "data frame index")
    for (n in c(46340L, 46341L, 50000L)) {
        size <- as.double(n) * n
        if (size > index_capacity()) {
            testthat::expect_error(index_size(n, n), "data frame index")
        } else {
            stopifnot(index_size(n, n) == size)
        }
    }
    message("PASS Cartesian column, pool and data frame index bounds")
}
checkCartesianBounds()
