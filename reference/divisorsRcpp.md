# List the Divisors of Each Number in a Vector

Return the divisors of each number in `v` in increasing order.

## Usage

``` r
divisorsRcpp(v, namedList = FALSE, nThreads = NULL)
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

The function uses the prime factorization of the absolute value (see
[`primeFactorize`](https://jwood000.github.io/RcppAlgos/reference/primeFactorize.md)).
For each prime with exponent $`a`$, a divisor can contain that prime to
any power from 0 to $`a`$. The function forms all such products and
sorts them.

## Value

For a single input, an unnamed vector. Otherwise, a list in input order
with one vector per element of `v`. Empty input gives an empty list.

All result vectors have type `integer` if every absolute input value is
at most `.Machine$integer.max`, and type `double` otherwise.

A positive input gives all its positive divisors, including 1 and the
input itself. A negative input gives both signs of every positive
divisor of its absolute value. By convention, zero gives an empty
vector.

## References

- [Divisor](https://en.wikipedia.org/wiki/Divisor)

- [53-bit significand
  precision](https://en.wikipedia.org/wiki/Double-precision_floating-point_format)

## Author

Joseph Wood

## Note

The maximum absolute input value is $`2^{53} - 1`$.

## See also

[`primeFactorize`](https://jwood000.github.io/RcppAlgos/reference/primeFactorize.md),
[`divisorsSieve`](https://jwood000.github.io/RcppAlgos/reference/divisorsSieve.md),
[`numDivisorSieve`](https://jwood000.github.io/RcppAlgos/reference/numDivisorSieve.md)

## Examples

``` r
divisorsRcpp(12)  ## 1, 2, 3, 4, 6, 12
#> [1]  1  2  3  4  6 12
divisorsRcpp(c(-6, 0, 1, 6), namedList = TRUE)
#> $`-6`
#> [1] -6 -3 -2 -1  1  2  3  6
#> 
#> $`0`
#> integer(0)
#> 
#> $`1`
#> [1] 1
#> 
#> $`6`
#> [1] 1 2 3 6
#> 
divisorsRcpp(c(12, -2^31), nThreads = 2)  ## both vectors are doubles
#> [[1]]
#> [1]  1  2  3  4  6 12
#> 
#> [[2]]
#>  [1] -2147483648 -1073741824  -536870912  -268435456  -134217728   -67108864
#>  [7]   -33554432   -16777216    -8388608    -4194304    -2097152    -1048576
#> [13]     -524288     -262144     -131072      -65536      -32768      -16384
#> [19]       -8192       -4096       -2048       -1024        -512        -256
#> [25]        -128         -64         -32         -16          -8          -4
#> [31]          -2          -1           1           2           4           8
#> [37]          16          32          64         128         256         512
#> [43]        1024        2048        4096        8192       16384       32768
#> [49]       65536      131072      262144      524288     1048576     2097152
#> [55]     4194304     8388608    16777216    33554432    67108864   134217728
#> [61]   268435456   536870912  1073741824  2147483648
#> 
```
