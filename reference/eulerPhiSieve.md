# Euler's Totient Function over an Interval

For each integer $`n`$ in the interval, compute Euler's totient
$`\phi(n)`$, the number of integers from 1 to $`n`$ that are coprime to
$`n`$. In particular, $`\phi(1) = 1`$.

## Usage

``` r
eulerPhiSieve(bound1, bound2 = NULL, namedVector = FALSE, nThreads = NULL)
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

Starting with $`t = n`$, the sieve replaces $`t`$ by $`t - t/p`$ once
for each distinct prime divisor $`p`$ of $`n`$. For example, 12 has
prime divisors 2 and 3, so the updates give 6 and then 4. The second
factor of 2 requires no further update.

For an interval starting at 1, the sieve visits the multiples of each
prime up to the upper endpoint. For an interval starting above 1, it
only needs primes up to the square root of that endpoint. It removes all
copies of each such prime from a separate remainder. Any remainder
greater than 1 is prime and contributes one final update. In parallel,
each worker uses the endpoints of its own interval.

## Value

A vector of totients in order of increasing input, even for reversed
bounds. Its type is `integer` if the upper endpoint is at most
`.Machine$integer.max`, and `double` otherwise.

## Author

Joseph Wood

## Note

The maximum allowed value is $`2^{53} - 1`$.

## References

- [Euler's totient
  function](https://en.wikipedia.org/wiki/Euler%27s_totient_function)

- [ridiculousfish (author of libdivide)](https://ridiculousfish.com/)

- [github.com/ridiculousfish/libdivide](https://github.com/ridiculousfish/libdivide)

- [53-bit significand
  precision](https://en.wikipedia.org/wiki/Double-precision_floating-point_format)

## See also

[`primePhi`](https://jwood000.github.io/RcppAlgos/reference/primePhi.md)
for the different partial-sieve function $`\Phi(n, a)`$ used in prime
counting.

## Examples

``` r
eulerPhiSieve(10, namedVector = TRUE)
#>  1  2  3  4  5  6  7  8  9 10 
#>  1  1  2  2  4  2  6  4  6  4 
eulerPhiSieve(12, 10, namedVector = TRUE)  ## 10, 11, 12 in that order
#> 10 11 12 
#>  4 10  4 
eulerPhiSieve(243, 243)  ## phi(3^5) = 2 * 3^4
#> [1] 162

## The first of two equal chunks ends at 3^10
phi <- eulerPhiSieve(49050, 69049, nThreads = 2)
phi[10000]  ## 39366
#> [1] 39366
```
