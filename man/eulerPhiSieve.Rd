\name{eulerPhiSieve}
\alias{eulerPhiSieve}
\title{
Euler's Totient Function over an Interval
}
\description{
For each integer \eqn{n} in the interval, compute Euler's totient
\eqn{\phi(n)}{phi(n)}, the number of integers from 1 to \eqn{n} that
are coprime to \eqn{n}. In particular, \eqn{\phi(1) = 1}{phi(1) = 1}.
}
\usage{
eulerPhiSieve(bound1, bound2 = NULL, namedVector = FALSE, nThreads = NULL)
}
\arguments{
    \item{bound1}{A single positive whole number.}
    \item{bound2}{A second positive whole number, or \code{NULL} to use 1.
    Both endpoints are included and may be supplied in either order.}
    \item{namedVector}{If \code{TRUE}, name the result by the integers
    in the interval. The default is \code{FALSE}.}
    \item{nThreads}{Requested number of threads. The default is
    \code{NULL} for serial execution. Requests are capped by the available
    hardware and the useful work in the calculation. Small or simple cases
    may use fewer threads.}
}
\details{
Starting with \eqn{t = n}, the sieve replaces \eqn{t} by
\eqn{t - t/p} once for each distinct prime divisor \eqn{p} of \eqn{n}.
For example, 12 has prime divisors 2 and 3, so the updates give 6 and
then 4. The second factor of 2 requires no further update.

For an interval starting at 1, the sieve visits the multiples of each
prime up to the upper endpoint. For an interval starting above 1, it
only needs primes up to the square root of that endpoint. It removes
all copies of each such prime from a separate remainder. Any remainder
greater than 1 is prime and contributes one final update. In parallel,
each worker uses the endpoints of its own interval.
}
\value{
A vector of totients in order of increasing input, even for reversed
bounds. Its type is \code{integer} if the upper endpoint is at most
\code{.Machine$integer.max}, and \code{double} otherwise.
}
\author{
Joseph Wood
}
\note{
The maximum allowed value is \eqn{2^{53} - 1}{2^53 - 1}.
}
\references{
\itemize{
\item \href{https://en.wikipedia.org/wiki/Euler\%27s_totient_function}{Euler's totient function}
\item \href{https://ridiculousfish.com/}{ridiculousfish (author of libdivide)}
\item \href{https://github.com/ridiculousfish/libdivide}{github.com/ridiculousfish/libdivide}
\item \href{https://en.wikipedia.org/wiki/Double-precision_floating-point_format}{53-bit significand precision}
}
}
\seealso{
\code{\link{primePhi}} for the different partial-sieve function
\eqn{\Phi(n, a)} used in prime counting.
}
\examples{
eulerPhiSieve(10, namedVector = TRUE)
eulerPhiSieve(12, 10, namedVector = TRUE)  ## 10, 11, 12 in that order
eulerPhiSieve(243, 243)  ## phi(3^5) = 2 * 3^4

## The first of two equal chunks ends at 3^10
phi <- eulerPhiSieve(49050, 69049, nThreads = 2)
phi[10000]  ## 39366
}
\keyword{phi}
\keyword{prime}
\keyword{euler}
\keyword{totient}
\keyword{number theory}
