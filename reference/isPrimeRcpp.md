# Vectorized Primality Test

Test each positive whole number in `v` for primality.

## Usage

``` r
isPrimeRcpp(v, namedVector = FALSE, nThreads = NULL)
```

## Arguments

- v:

  An integer or numeric vector of positive whole numbers. Fractional
  values, `NA` and `NaN` are rejected.

- namedVector:

  If `TRUE`, name the result by the values of `v`. The default is
  `FALSE`.

- nThreads:

  Requested number of threads. The default is `NULL` for serial
  execution. Requests are capped by the available hardware and the
  useful work in the calculation. Small or simple cases may use fewer
  threads.

## Note

The maximum value for each element in $`v`$ is $`2^{53} - 1`$.

## Details

The test first handles 1 and even numbers, then checks for small prime
divisors by trial division. The table ends at 3989. Since the next prime
is 4001, trial division suffices for candidates below $`4001^2`$.

For remaining candidates below $`10^9`$, Miller-Rabin tests screen for
composites. To establish primality, the native implementation uses
Lucas's criterion with the prime factors of $`n - 1`$. Modular products
are computed directly in signed 64-bit integers: both residues are less
than the modulus, so their product is less than $`2^{62}`$ for any
native modulus up to `.Machine$integer.max`.

For remaining candidates at least $`10^9`$, the function calls
`mpz_probab_prime_p` from [GMP](https://gmplib.org) with `reps = 25`.
Both prime and probable-prime results give `TRUE`.

## Value

A logical vector of the same length and in the same order as `v`. A
value of `TRUE` indicates a prime or probable prime as described above.
The result for 1 is `FALSE`; 1 is neither prime nor composite.

## References

- [Keith Conrad, The Miller-Rabin
  Test](https://www.math.uconn.edu/~kconrad/blurbs/ugradnumthy/millerrabin.pdf)

- [53-bit significand
  precision](https://en.wikipedia.org/wiki/Double-precision_floating-point_format)

## See also

[`primeFactorize`](https://jwood000.github.io/RcppAlgos/reference/primeFactorize.md),
[`isprime`](https://rdrr.io/pkg/gmp/man/isprime.html)

## Examples

``` r
isPrimeRcpp(c(1, 2, 9, 17), namedVector = TRUE)
#>     1     2     9    17 
#> FALSE  TRUE FALSE  TRUE 
isPrimeRcpp(c(3989, 3989^2, 4001^2))
#> [1]  TRUE FALSE FALSE
isPrimeRcpp(c(999999937, 10^9, 1000000007), nThreads = 2)
#> [1]  TRUE FALSE  TRUE
```
