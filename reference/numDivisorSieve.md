# Count Positive Divisors over an Interval

Count the positive divisors of each integer $`n`$ in the interval. This
count is denoted by $`\tau(n)`$ or $`\sigma_0(n)`$. For example, 12 has
six positive divisors: 1, 2, 3, 4, 6 and 12.

## Usage

``` r
numDivisorSieve(bound1, bound2 = NULL, namedVector = FALSE, nThreads = NULL)
```

## Arguments

- bound1:

  A single positive whole number.

- bound2:

  A second positive whole number, or `NULL` to use 1. Both endpoints are
  included and may be supplied in either order.

- namedVector:

  If `TRUE`, name the result by the integers in the interval. The
  default is `FALSE`.

- nThreads:

  Requested number of threads. The default is `NULL` for serial
  execution. Requests are capped by the available hardware and the
  useful work in the calculation. Small or simple cases may use fewer
  threads.

## Details

The sieve counts divisors without storing their lists. It accounts for 1
and the number itself first, counting just one divisor for 1.

Let $`S`$ be the integer part of the square root of the upper endpoint.
For each proper divisor $`d`$ from 2 through $`S`$, the sieve counts
$`d`$ and also counts its partner $`n/d`$ if that partner exceeds $`S`$.
Smaller partners are counted in their own iterations. This counts the
square root of a perfect square exactly once.

## Value

An integer vector of counts in order of increasing input, even when the
upper endpoint exceeds `.Machine$integer.max`.

## Author

Joseph Wood

## Note

The maximum allowed value is $`2^{53} - 1`$.

## References

- [Divisor function](https://en.wikipedia.org/wiki/Divisor_function)

- [53-bit significand
  precision](https://en.wikipedia.org/wiki/Double-precision_floating-point_format)

## See also

[`divisorsSieve`](https://jwood000.github.io/RcppAlgos/reference/divisorsSieve.md),
[`divisorsRcpp`](https://jwood000.github.io/RcppAlgos/reference/divisorsRcpp.md)

## Examples

``` r
numDivisorSieve(10, namedVector = TRUE)
#>  1  2  3  4  5  6  7  8  9 10 
#>  1  2  2  3  2  4  2  4  3  4 
numDivisorSieve(12, 10, namedVector = TRUE)
#> 10 11 12 
#>  4  2  6 
numDivisorSieve(16, 16)  ## 5 divisors, including 4 just once
#> [1] 5

counts <- numDivisorSieve(20000, nThreads = 2)
counts[12]  ## 6
#> [1] 6
```
