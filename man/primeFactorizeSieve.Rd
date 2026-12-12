\name{primeFactorizeSieve}
\alias{primeFactorizeSieve}
\title{
Prime Factorizations over an Interval
}
\description{
Return the prime factors of each integer in the interval, in
nondecreasing order and with repetitions.
}
\usage{
primeFactorizeSieve(bound1, bound2 = NULL, namedList = FALSE, nThreads = NULL)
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
The sieve visits multiples of successive powers of each prime up to
the square root of the upper endpoint. For example, 12 is a multiple
of both 2 and 4, so its factorization contains two copies of 2.

Use \code{\link{primeFactorize}} for individual numbers or a vector
of values that need not be consecutive.
}
\value{
A list with one vector per integer in increasing input order, even
for a single integer. The entry for 1 is an empty vector.

Each vector has type \code{integer} if the upper endpoint is at most
\code{.Machine$integer.max}, and type \code{double} otherwise.
}
\note{
The maximum value for either of the bounds is \eqn{2^{53} - 1}{2^53 - 1}.
}
\references{
\itemize{
\item \href{https://en.wikipedia.org/wiki/Prime_factor}{Prime Factor}
\item \href{https://ridiculousfish.com/}{ridiculousfish (author of libdivide)}
\item \href{https://github.com/ridiculousfish/libdivide}{github.com/ridiculousfish/libdivide}
\item \href{https://en.wikipedia.org/wiki/Double-precision_floating-point_format}{53-bit significand precision}
}
}
\author{
Joseph Wood
}
\seealso{
\code{\link{primeFactorize}}, \code{\link{divisorsSieve}}, \code{\link[gmp]{factorize}}
}
\examples{
primeFactorizeSieve(5, namedList = TRUE)
primeFactorizeSieve(12, 10, namedList = TRUE)
primeFactorizeSieve(12, 12)[[1]]  ## 2, 2, 3

factors <- primeFactorizeSieve(20000, nThreads = 2)
factors[[243]]  ## five copies of 3
}
\keyword{prime}
\keyword{sieve}
\keyword{factor}
\keyword{divisor}
\keyword{number theory}
\keyword{factorization}
