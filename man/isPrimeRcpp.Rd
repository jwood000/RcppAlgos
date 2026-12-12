\name{isPrimeRcpp}
\alias{isPrimeRcpp}
\title{
Vectorized Primality Test
}
\description{
Test each positive whole number in \code{v} for primality.
}
\usage{
isPrimeRcpp(v, namedVector = FALSE, nThreads = NULL)
}
\arguments{
    \item{v}{An integer or numeric vector of positive whole numbers.
    Fractional values, \code{NA} and \code{NaN} are rejected.}
    \item{namedVector}{If \code{TRUE}, name the result by the values of
    \code{v}. The default is \code{FALSE}.}
    \item{nThreads}{Requested number of threads. The default is
    \code{NULL} for serial execution. Requests are capped by the available
    hardware and the useful work in the calculation. Small or simple cases
    may use fewer threads.}
}
\note{
The maximum value for each element in \eqn{v} is \eqn{2^{53} - 1}{2^53 - 1}.
}
\details{
The test first handles 1 and even numbers, then checks for small prime
divisors by trial division. The table ends at 3989. Since the next prime
is 4001, trial division suffices for candidates below \eqn{4001^2}.

For remaining candidates below \eqn{10^9}, Miller-Rabin tests screen
for composites. To establish primality, the native implementation uses
Lucas's criterion with the prime factors of \eqn{n - 1}. Modular products
are computed directly in signed 64-bit integers: both residues are less
than the modulus, so their product is less than \eqn{2^{62}}{2^62} for
any native modulus up to \code{.Machine$integer.max}.

For remaining candidates at least \eqn{10^9}, the function calls
\code{mpz_probab_prime_p} from \href{https://gmplib.org}{GMP} with
\code{reps = 25}. Both prime and probable-prime results give \code{TRUE}.
}
\value{
A logical vector of the same length and in the same order as \code{v}.
A value of \code{TRUE} indicates a prime or probable prime as described
above. The result for 1 is \code{FALSE}; 1 is neither prime nor composite.
}
\references{
\itemize{
\item \href{https://www.math.uconn.edu/~kconrad/blurbs/ugradnumthy/millerrabin.pdf}{Keith Conrad, The Miller-Rabin Test}
\item \href{https://en.wikipedia.org/wiki/Double-precision_floating-point_format}{53-bit significand precision}
}
}
\seealso{
\code{\link{primeFactorize}}, \code{\link[gmp]{isprime}}
}
\examples{
isPrimeRcpp(c(1, 2, 9, 17), namedVector = TRUE)
isPrimeRcpp(c(3989, 3989^2, 4001^2))
isPrimeRcpp(c(999999937, 10^9, 1000000007), nThreads = 2)
}
\keyword{prime}
\keyword{miller rabin}
\keyword{number theory}
