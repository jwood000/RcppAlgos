# Prime Factorizations over an Interval

Return the prime factors of each integer in the interval, in
nondecreasing order and with repetitions.

## Usage

``` r
primeFactorizeSieve(bound1, bound2 = NULL, namedList = FALSE, nThreads = NULL)
```

## Arguments

- bound1:

  A single positive whole number.

- bound2:

  A second positive whole number, or `NULL` to use 1. Both endpoints are
  included and may be supplied in either order.

- namedList:

  If `TRUE`, name the result by the integers in the interval. The
  default is `FALSE`.

- nThreads:

  Requested number of threads. The default is `NULL` for serial
  execution. Requests are capped by the available hardware and the
  useful work in the calculation. Small or simple cases may use fewer
  threads.

## Details

The sieve visits multiples of successive powers of each prime up to the
square root of the upper endpoint. For example, 12 is a multiple of both
2 and 4, so its factorization contains two copies of 2.

Use
[`primeFactorize`](https://jwood000.github.io/RcppAlgos/reference/primeFactorize.md)
for individual numbers or a vector of values that need not be
consecutive.

## Value

A list with one vector per integer in increasing input order, even for a
single integer. The entry for 1 is an empty vector.

Each vector has type `integer` if the upper endpoint is at most
`.Machine$integer.max`, and type `double` otherwise.

## Note

The maximum value for either of the bounds is $`2^{53} - 1`$.

## References

- [Prime Factor](https://en.wikipedia.org/wiki/Prime_factor)

- [ridiculousfish (author of libdivide)](https://ridiculousfish.com/)

- [github.com/ridiculousfish/libdivide](https://github.com/ridiculousfish/libdivide)

- [53-bit significand
  precision](https://en.wikipedia.org/wiki/Double-precision_floating-point_format)

## Author

Joseph Wood

## See also

[`primeFactorize`](https://jwood000.github.io/RcppAlgos/reference/primeFactorize.md),
[`divisorsSieve`](https://jwood000.github.io/RcppAlgos/reference/divisorsSieve.md),
[`factorize`](https://rdrr.io/pkg/gmp/man/factor.html)

## Examples

``` r
primeFactorizeSieve(5, namedList = TRUE)
#> $`1`
#> integer(0)
#> 
#> $`2`
#> [1] 2
#> 
#> $`3`
#> [1] 3
#> 
#> $`4`
#> [1] 2 2
#> 
#> $`5`
#> [1] 5
#> 
primeFactorizeSieve(12, 10, namedList = TRUE)
#> $`10`
#> [1] 2 5
#> 
#> $`11`
#> [1] 11
#> 
#> $`12`
#> [1] 2 2 3
#> 
primeFactorizeSieve(12, 12)[[1]]  ## 2, 2, 3
#> [1] 2 2 3

factors <- primeFactorizeSieve(20000, nThreads = 2)
factors[[243]]  ## five copies of 3
#> [1] 3 3 3 3 3
```
