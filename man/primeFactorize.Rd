\name{primeFactorize}
\alias{primeFactorize}
\title{
Vectorized Prime Factorization
}
\description{
Return the prime factors of each number in \code{v}, with multiplicity.
}
\usage{
primeFactorize(v, namedList = FALSE, nThreads = NULL)
}
\arguments{
    \item{v}{An integer or numeric vector of whole numbers. Negative values
    and zero are allowed. Fractional values are rejected.}
    \item{namedList}{If \code{TRUE}, name the list by the values of
    \code{v}. Ignored for a single input. The default is \code{FALSE}.}
    \item{nThreads}{Requested number of threads. The default is
    \code{NULL} for serial execution. Requests are capped by the available
    hardware and the useful work in the calculation. Small or simple cases
    may use fewer threads.}
}
\details{
The algorithm removes small prime factors by trial division, tests the
remaining cofactor for primality and uses Pollard's rho algorithm to split
composite cofactors. It is based on \code{factorize.c} from
\href{https://gmplib.org}{GMP}.

After trial division, cofactors below \code{.Machine$integer.max} use
native integer arithmetic. Cofactors at or above that limit use GMP,
which can accept probable primes. The choice of arithmetic for each
cofactor is independent of the R result type.
}
\value{
For a single input, an unnamed vector. Otherwise, a list in input order
with one vector per element of \code{v}. Empty input gives an empty list.

All result vectors have type \code{integer} if every absolute input value
is at most \code{.Machine$integer.max}, and type \code{double} otherwise.

Prime factors appear in nondecreasing order with repetitions. A negative
input has a leading \code{-1}. The results for 0 and 1 are empty vectors,
and the result for \code{-1} contains only \code{-1}.
}
\references{
\itemize{
\item \href{https://en.wikipedia.org/wiki/Pollard\%27s_rho_algorithm}{Pollard's rho algorithm}
\item \href{https://en.wikipedia.org/wiki/Double-precision_floating-point_format}{53-bit significand precision}
}
}
\author{
Joseph Wood
}
\note{
The maximum absolute input value is \eqn{2^{53} - 1}{2^53 - 1}.
Check for missing values with \code{anyNA(v)} before calling: integer and
logical missing values can currently be interpreted as \eqn{-2^{31}}{-2^31}.
}
\seealso{
\code{\link{primeFactorizeSieve}}, \code{\link{divisorsRcpp}},
\code{\link{isPrimeRcpp}}, \code{\link[gmp]{factorize}}
}
\examples{
primeFactorize(60)  ## 2, 2, 3, 5
primeFactorize(c(-12, 0, 1, 12), namedList = TRUE)
primeFactorize(c(12, 2^31), nThreads = 2)  ## both vectors are doubles
}
\keyword{prime}
\keyword{factor}
\keyword{divisor}
\keyword{number theory}
\keyword{factorization}
