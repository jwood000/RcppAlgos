# Positive Divisors over an Interval

List the positive divisors of each integer in the interval, including 1
and the integer itself.

## Usage

``` r
divisorsSieve(bound1, bound2 = NULL, namedList = FALSE, nThreads = NULL)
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

The sieve first counts the divisors to allocate each result vector. For
an interval starting above 1, it fills the vectors from both ends.
Divisors up to the square root of the upper endpoint go at the front in
increasing order. Larger partners go at the back in decreasing order as
they are found. The square root of a perfect square appears only once.

Use
[`numDivisorSieve`](https://jwood000.github.io/RcppAlgos/reference/numDivisorSieve.md)
if you need only the counts, or
[`divisorsRcpp`](https://jwood000.github.io/RcppAlgos/reference/divisorsRcpp.md)
for nonconsecutive inputs.

## Value

A list with one vector per integer in increasing input order, even for a
single integer. Each vector contains the divisors in increasing order.
The only divisor of 1 is 1.

Each vector has type `integer` if the upper endpoint is at most
`.Machine$integer.max`, and type `double` otherwise.

## Author

Joseph Wood

## Note

The maximum value for either of the bounds is $`2^{53} - 1`$.

## References

- [Divisor](https://en.wikipedia.org/wiki/Divisor)

- [ridiculousfish (author of libdivide)](https://ridiculousfish.com/)

- [github.com/ridiculousfish/libdivide](https://github.com/ridiculousfish/libdivide)

- [53-bit significand
  precision](https://en.wikipedia.org/wiki/Double-precision_floating-point_format)

## See also

[`divisorsRcpp`](https://jwood000.github.io/RcppAlgos/reference/divisorsRcpp.md),
[`numDivisorSieve`](https://jwood000.github.io/RcppAlgos/reference/numDivisorSieve.md),
[`primeFactorizeSieve`](https://jwood000.github.io/RcppAlgos/reference/primeFactorizeSieve.md)

## Examples

``` r
divisorsSieve(5, namedList = TRUE)
#> $`1`
#> [1] 1
#> 
#> $`2`
#> [1] 1 2
#> 
#> $`3`
#> [1] 1 3
#> 
#> $`4`
#> [1] 1 2 4
#> 
#> $`5`
#> [1] 1 5
#> 
divisorsSieve(12, 10, namedList = TRUE)
#> $`10`
#> [1]  1  2  5 10
#> 
#> $`11`
#> [1]  1 11
#> 
#> $`12`
#> [1]  1  2  3  4  6 12
#> 
divisorsSieve(16, 16)[[1]]  ## 1, 2, 4, 8, 16
#> [1]  1  2  4  8 16

divisors <- divisorsSieve(20000, nThreads = 2)
identical(lengths(divisors), numDivisorSieve(20000))
#> [1] TRUE
```
