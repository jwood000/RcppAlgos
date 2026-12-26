\name{numDivisorSieve}
\alias{numDivisorSieve}
\title{
Count Positive Divisors over an Interval
}
\description{
Count the positive divisors of each integer \eqn{n} in the interval.
This count is denoted by \eqn{\tau(n)}{tau(n)} or \eqn{\sigma_0(n)}{sigma_0(n)}.
For example, 12 has six positive divisors: 1, 2, 3, 4, 6 and 12.
}
\usage{
numDivisorSieve(bound1, bound2 = NULL, namedVector = FALSE, nThreads = NULL)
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
The sieve counts divisors without storing their lists. It accounts
for 1 and the number itself first, counting just one divisor for 1.

Let \eqn{S} be the integer part of the square root of the upper endpoint.
For each proper divisor \eqn{d} from 2 through \eqn{S}, the sieve counts
\eqn{d} and also counts its partner \eqn{n/d} if that partner exceeds
\eqn{S}. Smaller partners are counted in their own iterations. This
counts the square root of a perfect square exactly once.
}
\value{
An integer vector of counts in order of increasing input, even when
the upper endpoint exceeds \code{.Machine$integer.max}.
}
\author{
Joseph Wood
}
\note{
The maximum allowed value is \eqn{2^{53} - 1}{2^53 - 1}.
}
\references{
\itemize{
\item \href{https://en.wikipedia.org/wiki/Divisor_function}{Divisor function}
\item \href{https://en.wikipedia.org/wiki/Double-precision_floating-point_format}{53-bit significand precision}
}
}
\seealso{
\code{\link{divisorsSieve}}, \code{\link{divisorsRcpp}}
}
\examples{
numDivisorSieve(10, namedVector = TRUE)
numDivisorSieve(12, 10, namedVector = TRUE)
numDivisorSieve(16, 16)  ## 5 divisors, including 4 just once

counts <- numDivisorSieve(20000, nThreads = 2)
counts[12]  ## 6
}
\keyword{tau}
\keyword{factor}
\keyword{divisor}
\keyword{number theory}
