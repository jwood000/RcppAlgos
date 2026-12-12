\name{divisorsRcpp}
\alias{divisorsRcpp}
\title{
List the Divisors of Each Number in a Vector
}
\description{
Return the divisors of each number in \code{v} in increasing order.
}
\usage{
divisorsRcpp(v, namedList = FALSE, nThreads = NULL)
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
The function uses the prime factorization of the absolute value
(see \code{\link{primeFactorize}}). For each prime with exponent
\eqn{a}, a divisor can contain that prime to any power from 0 to \eqn{a}.
The function forms all such products and sorts them.
}
\value{
For a single input, an unnamed vector. Otherwise, a list in input order
with one vector per element of \code{v}. Empty input gives an empty list.

All result vectors have type \code{integer} if every absolute input value
is at most \code{.Machine$integer.max}, and type \code{double} otherwise.

A positive input gives all its positive divisors, including 1 and the
input itself. A negative input gives both signs of every positive divisor
of its absolute value. By convention, zero gives an empty vector.
}
\references{
\itemize{
\item \href{https://en.wikipedia.org/wiki/Divisor}{Divisor}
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
\code{\link{primeFactorize}}, \code{\link{divisorsSieve}},
\code{\link{numDivisorSieve}}
}
\examples{
divisorsRcpp(12)  ## 1, 2, 3, 4, 6, 12
divisorsRcpp(c(-6, 0, 1, 6), namedList = TRUE)
divisorsRcpp(c(12, -2^31), nThreads = 2)  ## both vectors are doubles
}
\keyword{prime}
\keyword{factor}
\keyword{divisor}
\keyword{number theory}
\keyword{factorization}
