\name{partitionsRank}
\alias{partitionsRank}
\alias{compositionsRank}
\title{
Rank Partitions/Compositions
}
\description{
    \itemize{
        \item Generate the rank (lexicographically) of partitions/compositions. These functions are the complement to \code{partitions/compositionsSample}. See the examples below.
        \item GMP support allows for exploration of partitions/compositions of vectors with many elements.
    }
}
\usage{
partitionsRank(..., v, repetition = FALSE, freqs = NULL,
               target = NULL, nThreads = NULL)

compositionsRank(..., v, repetition = FALSE, freqs = NULL,
                 target = NULL, weak = FALSE, nThreads = NULL)
}
\arguments{
  \item{...}{vectors or matrices to be ranked.}
  \item{v}{Integer or numeric source vector. If \code{v} is a positive integer, it will be converted to the sequence \code{1:v}. If \code{v} is a negative integer, it will be converted to the sequence \code{v:-1}.}
  \item{repetition}{Logical value indicating whether partitions/compositions should be with or without repetition. The default is \code{FALSE}.}
  \item{freqs}{A vector of frequencies used for producing all partitions of a multiset of \code{v}. Each element of \code{freqs} represents how many times each element of the source vector, \code{v}, is repeated. It is analogous to the \code{times} argument in \code{\link[base]{rep}}. The default value is \code{NULL}.}
  \item{target}{Number to be partitioned. If \code{NULL}, \code{max(v)} will be used.}
  \item{weak}{(Compositions only) Logical flag indicating whether to allow terms of the sequence to be zero.}
  \item{nThreads}{Requested number of threads. The default is
  \code{NULL} for serial execution. Requests are capped by the available
  hardware and the useful work in the calculation. Small or simple cases
  may use fewer threads.}
 }
\details{
With \code{repetition = TRUE} and \code{freqs = NULL}, ranks use the
distinct non-missing values in \code{v} in increasing order, just as
\code{\link{partitionsGeneral}} and \code{\link{compositionsGeneral}} do.

These algorithms rely on efficiently ranking the \eqn{n^{th}}{nth} lexicographical partition.
Supported multiset partitions can be ranked using \code{freqs}, including
cases with GMP-sized ranks. General multiset compositions can be counted with
\code{\link{compositionsCount}}, but are not supported by \code{compositionsRank}.
}
\value{A vector of class \code{integer}, \code{numeric}, or \code{bigz} determined by the total number of partitions/compositions}
\references{
\href{https://en.wikipedia.org/wiki/Lexicographical_order}{Lexicographical order}
\href{https://rosettacode.org/wiki/Permutations/Rank_of_a_permutation}{ranking/unranking}
}
\seealso{
\code{\link{partitionsSample}}, \code{\link{compositionsSample}}
}
\author{
Joseph Wood
}
\note{
    \code{v} must be supplied.
}
\examples{
mySamp = partitionsSample(30, 8, TRUE, n = 5, seed = 10, namedSample = TRUE)
myRank = partitionsRank(mySamp, v = 30, repetition = TRUE)
all.equal(as.integer(rownames(mySamp)), myRank)

## Recover the ranks of sampled multiset partitions
indices <- c(1L, 4L)
parts <- partitionsSample(1:5, 3, freqs = rep(2, 5), target = 9,
                          sampleVec = indices)
identical(partitionsRank(parts, v = 1:5, freqs = rep(2, 5), target = 9),
          indices)
}
\keyword{random}
\keyword{sample}
\keyword{rank}
\keyword{integer}
\keyword{unrank}
\keyword{partitions}
\keyword{combinatorics}
