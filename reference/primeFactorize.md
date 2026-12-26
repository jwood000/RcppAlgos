# Vectorized Prime Factorization

Return the prime factors of each number in `v`, with multiplicity.

## Usage

``` r
primeFactorize(v, namedList = FALSE, nThreads = NULL)
```

## Arguments

- v:

  An integer or numeric vector of whole numbers. Negative values and
  zero are allowed. Fractional values, `NA` and `NaN` are rejected.

- namedList:

  If `TRUE`, name the list by the values of `v`. Ignored for a single
  input. The default is `FALSE`.

- nThreads:

  Requested number of threads. The default is `NULL` for serial
  execution. Requests are capped by the available hardware and the
  useful work in the calculation. Small or simple cases may use fewer
  threads.

## Details

The algorithm removes small prime factors by trial division, tests the
remaining cofactor for primality and uses Pollard's rho algorithm to
split composite cofactors. It is based on `factorize.c` from
[GMP](https://gmplib.org).

After trial division, cofactors below `.Machine$integer.max` use native
integer arithmetic. Cofactors at or above that limit use GMP, which can
accept probable primes. The choice of arithmetic for each cofactor is
independent of the R result type.

## Value

For a single input, an unnamed vector. Otherwise, a list in input order
with one vector per element of `v`. Empty input gives an empty list.

All result vectors have type `integer` if every absolute input value is
at most `.Machine$integer.max`, and type `double` otherwise.

Prime factors appear in nondecreasing order with repetitions. A negative
input has a leading `-1`. The results for 0 and 1 are empty vectors, and
the result for `-1` contains only `-1`.

## References

- [Pollard's rho
  algorithm](https://en.wikipedia.org/wiki/Pollard%27s_rho_algorithm)

- [53-bit significand
  precision](https://en.wikipedia.org/wiki/Double-precision_floating-point_format)

## Author

Joseph Wood

## Note

The maximum absolute input value is $`2^{53} - 1`$.

## See also

[`primeFactorizeSieve`](https://jwood000.github.io/RcppAlgos/reference/primeFactorizeSieve.md),
[`divisorsRcpp`](https://jwood000.github.io/RcppAlgos/reference/divisorsRcpp.md),
[`isPrimeRcpp`](https://jwood000.github.io/RcppAlgos/reference/isPrimeRcpp.md),
[`factorize`](https://rdrr.io/pkg/gmp/man/factor.html)

## Examples

``` r
primeFactorize(60)  ## 2, 2, 3, 5
#> [1] 2 2 3 5
primeFactorize(c(-12, 0, 1, 12), namedList = TRUE)
#> $`-12`
#> [1] -1  2  2  3
#> 
#> $`0`
#> integer(0)
#> 
#> $`1`
#> integer(0)
#> 
#> $`12`
#> [1] 2 2 3
#> 
primeFactorize(c(12, 2^31), nThreads = 2)  ## both vectors are doubles
#> [[1]]
#> [1] 2 2 3
#> 
#> [[2]]
#>  [1] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2
#> 
```
