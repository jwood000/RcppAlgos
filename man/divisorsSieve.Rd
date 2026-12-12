\name{divisorsSieve}
\alias{divisorsSieve}
\title{
Positive Divisors over an Interval
}
\description{
List the positive divisors of each integer in the interval, including
1 and the integer itself.
}
\usage{
divisorsSieve(bound1, bound2 = NULL, namedList = FALSE, nThreads = NULL)
}
\arguments{
    \item{bound1}{A single positive whole number.}
    \item{bound2}{A second positive whole number, or \code{NULL} to use 1.
    Both endpoints are included and may be supplied in either order.}
    \item{namedList}{If \code{TRUE}, name the result by the integers
    in the interval. The default is \code{FALSE}.}
    \item{nThreads}{Requested number of threads. The default is
    \code{NULL} for serial execution. Requests are capped by the available
    hardware and the useful work in the calculation. Small or simple cases
    may use fewer threads.}
}
\details{
The sieve first counts the divisors to allocate each result vector.
For an interval starting above 1, it fills the vectors from both ends.
Divisors up to the square root of the upper endpoint go at the front
in increasing order. Larger partners go at the back in decreasing order
as they are found. The square root of a perfect square appears only once.

Use \code{\link{numDivisorSieve}} if you need only the counts, or
\code{\link{divisorsRcpp}} for nonconsecutive inputs.
}
\value{
A list with one vector per integer in increasing input order, even
for a single integer. Each vector contains the divisors in increasing
order. The only divisor of 1 is 1.

Each vector has type \code{integer} if the upper endpoint is at most
\code{.Machine$integer.max}, and type \code{double} otherwise.
}
\author{
Joseph Wood
}
\note{
The maximum value for either of the bounds is \eqn{2^{53} - 1}{2^53 - 1}.
}
\references{
\itemize{
\item \href{https://en.wikipedia.org/wiki/Divisor}{Divisor}
\item \href{https://ridiculousfish.com/}{ridiculousfish (author of libdivide)}
\item \href{https://github.com/ridiculousfish/libdivide}{github.com/ridiculousfish/libdivide}
\item \href{https://en.wikipedia.org/wiki/Double-precision_floating-point_format}{53-bit significand precision}
}
}
\seealso{
\code{\link{divisorsRcpp}}, \code{\link{numDivisorSieve}},
\code{\link{primeFactorizeSieve}}
}
\examples{
divisorsSieve(5, namedList = TRUE)
divisorsSieve(12, 10, namedList = TRUE)
divisorsSieve(16, 16)[[1]]  ## 1, 2, 4, 8, 16

divisors <- divisorsSieve(20000, nThreads = 2)
identical(lengths(divisors), numDivisorSieve(20000))
}
\keyword{prime}
\keyword{sieve}
\keyword{factor}
\keyword{divisor}
\keyword{number theory}
\keyword{factorization}
