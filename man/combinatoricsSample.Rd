\name{comboSample}
\alias{comboSample}
\alias{comboSample.integer}
\alias{comboSample.numeric}
\alias{comboSample.factor}
\alias{comboSample.logical}
\alias{comboSample.default}
\alias{comboSample.table}
\alias{comboSample.list}
\alias{permuteSample}
\alias{permuteSample.integer}
\alias{permuteSample.numeric}
\alias{permuteSample.factor}
\alias{permuteSample.logical}
\alias{permuteSample.default}
\alias{permuteSample.table}
\alias{permuteSample.list}
\title{
Sample Combinations and Permutations
}
\description{
    \itemize{
        \item Generate a specific (lexicographically) or random sample of combinations/permutations.
        \item Produce results in parallel using the \code{Parallel} or \code{nThreads} arguments.
        \item GMP support allows for exploration of combinations/permutations of vectors with many elements.
    }
}
\usage{
comboSample(v, m = NULL, ...)
permuteSample(v, m = NULL, ...)

\method{comboSample}{numeric}(v, m = NULL, repetition = FALSE, freqs = NULL, n = NULL,
            sampleVec = NULL, seed = NULL, FUN = NULL, Parallel = FALSE,
            nThreads = NULL, namedSample = FALSE, FUN.VALUE = NULL, ...)

\method{permuteSample}{numeric}(v, m = NULL, repetition = FALSE, freqs = NULL, n = NULL,
              sampleVec = NULL, seed = NULL, FUN = NULL, Parallel = FALSE,
              nThreads = NULL, namedSample = FALSE, FUN.VALUE = NULL, ...)

\method{comboSample}{factor}(
    v, m = NULL, repetition = FALSE, freqs = NULL, n = NULL,
    sampleVec = NULL, seed = NULL, FUN = NULL, Parallel = FALSE,
    nThreads = NULL, namedSample = FALSE, FUN.VALUE = NULL, ...
)
\method{permuteSample}{factor}(
    v, m = NULL, repetition = FALSE, freqs = NULL, n = NULL,
    sampleVec = NULL, seed = NULL, FUN = NULL, Parallel = FALSE,
    nThreads = NULL, namedSample = FALSE, FUN.VALUE = NULL, ...
)

\method{comboSample}{default}(
    v, m = NULL, repetition = FALSE, freqs = NULL, n = NULL, sampleVec = NULL,
    seed = NULL, FUN = NULL, namedSample = FALSE, FUN.VALUE = NULL, ...
)
\method{permuteSample}{default}(
    v, m = NULL, repetition = FALSE, freqs = NULL, n = NULL, sampleVec = NULL,
    seed = NULL, FUN = NULL, namedSample = FALSE, FUN.VALUE = NULL, ...
)

\method{comboSample}{table}(
    v, m = NULL, n = NULL, sampleVec = NULL, seed = NULL, FUN = NULL,
    Parallel = FALSE, nThreads = NULL, namedSample = FALSE, FUN.VALUE = NULL, ...
)
\method{permuteSample}{table}(
    v, m = NULL, n = NULL, sampleVec = NULL, seed = NULL, FUN = NULL,
    Parallel = FALSE, nThreads = NULL, namedSample = FALSE, FUN.VALUE = NULL, ...
)

\method{comboSample}{list}(
    v, m = NULL, repetition = FALSE, freqs = NULL, n = NULL,
    sampleVec = NULL, seed = NULL, namedSample = FALSE, ...
)
\method{permuteSample}{list}(
    v, m = NULL, repetition = FALSE, freqs = NULL, n = NULL,
    sampleVec = NULL, seed = NULL, namedSample = FALSE, ...
)
}
\arguments{
  \item{v}{A nonempty source vector. A positive integer expands to
  \code{1:v} and a negative integer to \code{v:-1}. Zero is a single value.
  A factor of length one supplies one value, even if it has unused levels.
  All atomic types are supported (see \code{\link{is.atomic}}).}
  \item{m}{Number of elements to choose.  If \code{repetition = TRUE} or \code{freqs} is utilized, \code{m} can exceed the length of \code{v}. If \code{m = NULL}, the length will default to \code{length(v)} or \code{sum(freqs)}.}
  \item{\dots}{Further arguments passed to methods.}
  \item{repetition}{Logical value indicating whether combinations/permutations should be with or without repetition. The default is \code{FALSE}.}
  \item{freqs}{A vector of frequencies used for producing all combinations/permutations of a multiset of \code{v}. Each element of \code{freqs} represents how many times each element of the source vector, \code{v}, is repeated. It is analogous to the \code{times} argument in \code{\link[base]{rep}}. The default value is \code{NULL}.}
  \item{n}{Number of combinations/permutations to return. The default is \code{NULL}.}
  \item{sampleVec}{A vector of indices representing the lexicographical combination/permutations to return. Accepts whole numbers as well as vectors of class \code{bigz} as well as vectors of characters}
  \item{seed}{Random seed initialization. The default is \code{NULL}. N.B. If the gmp library is needed, this parameter must be set in order to have reproducible results (\emph{E.g} \code{set.seed()} has no effect in these cases).}
  \item{FUN}{Function to be applied to each combination/permutation. The default is \code{NULL}.}
  \item{Parallel}{Logical value indicating whether combinations/permutations
  should be generated in parallel. The default is \code{FALSE}. If
  \code{TRUE} and \code{nThreads = NULL}, up to \eqn{n - 1} threads
  are used, where \eqn{n} is the number of threads available on your
  system (both threads may be used on a two-thread system).
  This is also capped by the number of results requested (\emph{e.g.}
  with 16 available threads and 5 results requested, up to 5 threads
  may be used, since \code{min(16 - 1, 5) = 5}).
  If \code{nThreads} is not \code{NULL}, it will be given preference
  (\emph{e.g.} with 8 available threads, \code{Parallel = TRUE} and
  \code{nThreads = 4}, up to 4 threads may be used). In either case,
  the actual number of threads depends on the useful work in the
  calculation; small or simple cases may use fewer threads.
  If your system is single-threaded, the arguments \code{Parallel}
  and \code{nThreads} are ignored.}
  \item{nThreads}{Requested number of threads. The default is
  \code{NULL} for serial execution unless \code{Parallel = TRUE}.
  Requests are capped by the available hardware and the useful work in
  the calculation. Small or simple cases may use fewer threads.
  See \code{Parallel}.}
  \item{namedSample}{If \code{TRUE}, sampled positions label the elements of
  a vector or list, or the rows of a matrix or array. Repeated positions
  retain their labels. The default is \code{FALSE}.}
  \item{FUN.VALUE}{An example of what \code{FUN} is expected to return.
  See \code{\link[base]{vapply}} for more information. The default is
  \code{NULL}.}
 }
\details{
These algorithms rely on efficiently generating the \eqn{n^{th}}{nth} lexicographical combination/permutation. This is the process of \href{https://rosettacode.org/wiki/Permutations/Rank_of_a_permutation}{unranking}.
}
\value{
    \itemize{
        \item In general, a matrix with \eqn{m} or \eqn{m + 1} columns, depending on the value of \code{keepResults}
        \item When \code{FUN} is supplied, the result follows the same
        \code{FUN.VALUE} rules as \code{\link{comboGeneral}}, with one
        result per sampled position.
    }
}
\references{
\href{https://en.wikipedia.org/wiki/Lexicographical_order}{Lexicographical order}
}
\seealso{
\code{\link{comboRank}}, \code{\link{permuteRank}}
}
\author{
Joseph Wood
}
\note{
    \itemize{
        \item {\code{Parallel} and \code{nThreads} will be ignored in the following cases:
            \itemize{
                \item If the class of the vector passed is \code{character} (N.B. \code{Rcpp::CharacterMatrix} is not thread safe). Alternatively, you can generate an indexing matrix in parallel.
                \item If \code{FUN} is utilized.
            }
        }
        \item \code{n} and \code{sampleVec} cannot both be \code{NULL}.
        \item If \code{v} is a factor, each row keeps its class and all its
        levels, including unused levels. If you supply \code{FUN}, it
        receives that factor. For example, \code{FUN = as.character}
        returns the level labels.
    }
}

\examples{
## generate 10 random combinations
comboSample(30, 8, TRUE, n = 5, seed = 10)

## Using sampleVec to generate specific permutations
fqs   = c(1,2,2,1,2,2,1,2,1,2,2,1,2,1,1)
s_idx = c(1, 10^2, 10^5, 10^8, 10^11)

permuteSample(15, 10, freqs = fqs, sampleVec = s_idx)

## Same example using 'table' method
permuteSample(table(rep(1:15, times = fqs)), 10, sampleVec = s_idx)

## Generate each result one by one...
## Same, but not as efficient as generating iteratively
all.equal(comboSample(10, 5, sampleVec = 1:comboCount(10, 5)),
          comboGeneral(10, 5))

## Examples with enormous number of total permutations
num = permuteCount(10000, 20)
gmp::log2.bigz(num)

first  = gmp::urand.bigz(n = 1, size = 265, seed = 123)
mySamp = do.call(c, lapply(0:10, function(x) gmp::add.bigz(first, x)))

class(mySamp)

## using permuteSample
pSamp = permuteSample(10000, 20, sampleVec = mySamp)

## using permuteGeneral
pGeneral = permuteGeneral(10000, 20,
                          lower = first,
                          upper = gmp::add.bigz(first, 10))

identical(pSamp, pGeneral)

## Using nThreads
permPar = permuteSample(10000, 50, n = 8, seed = 10, nThreads = 2)

## Using FUN
permuteSample(10000, 50, n = 4, seed = 10, FUN = sd)

\dontrun{
## Using Parallel
permuteSample(10000, 50, n = 80, seed = 10, Parallel = TRUE)
}
}
\keyword{random}
\keyword{sample}
\keyword{rank}
\keyword{unrank}
\keyword{combinations}
\keyword{permutations}
\keyword{combinatorics}
