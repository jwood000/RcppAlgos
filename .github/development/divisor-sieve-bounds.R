## Run from the repository root. Compile only the divisor kernels, starting
## at k - 1 so the rounding regression takes two iterations at most.
checkDivisorBounds <- function() {
    source <- readLines("src/DivNumSieve.cpp")
    end <- grep("^void DivisorMain\\(", source)
    stopifnot(length(end) == 1L)
    kernels <- source[seq_len(end - 2L)]
    loop <- "for (T i = 2; i <= sqrtBound; ++i) {"
    stopifnot(sum(trimws(kernels) == loop) == 2L)
    kernels <- sub(loop, "for (T i = k - 1; i <= sqrtBound; ++i) {",
                   kernels, fixed = TRUE)

    old <- Sys.getenv("CPATH", unset = NA_character_)
    on.exit(if (is.na(old)) Sys.unsetenv("CPATH") else Sys.setenv(CPATH = old))
    paths <- c(normalizePath("inst/include"), old[!is.na(old) & nzchar(old)])
    Sys.setenv(CPATH = paste(paths, collapse = .Platform$path.sep))

    cpp11::cpp_source(code = paste(c(
        "#include <cpp11.hpp>",
        "constexpr std::int64_t k = 67108865;",
        kernels,
        '
[[cpp11::register]]
void check_divisor_tail() {
    const std::int64_t lower = k * k - 1;
    const std::int64_t offset = 1;
    for (int delta = -1; delta <= 1; ++delta) {
        const std::int64_t upper = k * k + delta;
        // Leave padding on both sides of the active chunk.
        std::vector<int> counts = {-1, 2, 2, 2, -1};
        const auto root = NumDivisorsSieve(lower, upper, offset, counts.data());
        if (root != (delta < 0 ? k - 1 : k) ||
            counts != std::vector<int>{-1, 4, delta < 0 ? 2 : 3, 2, -1}) {
            cpp11::stop("Incorrect root or count at k^2 + %d", delta);
        }

        // Only the contributions from k-1 and k, plus 1 and n.
        const double square = k * k;
        std::vector<std::vector<double>> lists(5), expected(5);
        expected[1] = {1, k - 1, k + 1, square - 1};
        if (delta >= 0) expected[2] = {1, k, square};
        if (delta == 1) expected[3] = {1, square + 1};
        DivisorsSieve(lower, static_cast<double>(upper), offset, lists);
        if (lists != expected) {
            cpp11::stop("Incorrect divisor tail at k^2 + %d", delta);
        }
    }
}'
    ), collapse = "\n"))
    check_divisor_tail()
    message("PASS divisor sieve boundaries at 67108865^2 - 1, 67108865^2, 67108865^2 + 1")
}
checkDivisorBounds()
