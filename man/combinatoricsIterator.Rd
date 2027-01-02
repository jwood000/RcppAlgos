\name{comboIter}
\alias{comboIter}
\alias{comboIter.integer}
\alias{comboIter.numeric}
\alias{comboIter.factor}
\alias{comboIter.logical}
\alias{comboIter.default}
\alias{comboIter.table}
\alias{comboIter.list}
\alias{permuteIter}
\alias{permuteIter.integer}
\alias{permuteIter.numeric}
\alias{permuteIter.factor}
\alias{permuteIter.logical}
\alias{permuteIter.default}
\alias{permuteIter.table}
\alias{permuteIter.list}
\title{
Combination and Permutation Iterator
}
\description{
    \itemize{
        \item Returns an iterator for iterating over combinations or permutations of a vector with or without constraints.
        \item Supports random access via the \code{[[} method.
        \item GMP support allows for exploration of combinations/permutations of vectors with many elements.
        \item The output is in lexicographical order for the \code{next} methods and reverse lexicographical order for the \code{prev} methods.
        \item Learn more in \code{vignette("iterators")}.
    }
}
\usage{
comboIter(v, m = NULL, ...)
permuteIter(v, m = NULL, ...)

\method{comboIter}{numeric}(v, m = NULL, repetition = FALSE, freqs = NULL,
          constraintFun = NULL, comparisonFun = NULL,
          limitConstraints = NULL, keepResults = NULL,
          FUN = NULL, Parallel = FALSE, nThreads = NULL,
          tolerance = NULL, FUN.VALUE = NULL, ...)

\method{permuteIter}{numeric}(v, m = NULL, repetition = FALSE, freqs = NULL,
            constraintFun = NULL, comparisonFun = NULL,
            limitConstraints = NULL, keepResults = NULL,
            FUN = NULL, Parallel = FALSE, nThreads = NULL,
            tolerance = NULL, FUN.VALUE = NULL, ...)

\method{comboIter}{factor}(
    v, m = NULL, repetition = FALSE, freqs = NULL, FUN = NULL,
    Parallel = FALSE, nThreads = NULL, FUN.VALUE = NULL, ...
)
\method{permuteIter}{factor}(
    v, m = NULL, repetition = FALSE, freqs = NULL, FUN = NULL,
    Parallel = FALSE, nThreads = NULL, FUN.VALUE = NULL, ...
)

\method{comboIter}{default}(
    v, m = NULL, repetition = FALSE, freqs = NULL,
    FUN = NULL, FUN.VALUE = NULL, ...
)
\method{permuteIter}{default}(
    v, m = NULL, repetition = FALSE, freqs = NULL,
    FUN = NULL, FUN.VALUE = NULL, ...
)

\method{comboIter}{table}(
    v, m = NULL, constraintFun = NULL, comparisonFun = NULL,
    limitConstraints = NULL, keepResults = NULL, FUN = NULL,
    Parallel = FALSE, nThreads = NULL, tolerance = NULL, FUN.VALUE = NULL, ...
)
\method{permuteIter}{table}(
    v, m = NULL, constraintFun = NULL, comparisonFun = NULL,
    limitConstraints = NULL, keepResults = NULL, FUN = NULL,
    Parallel = FALSE, nThreads = NULL, tolerance = NULL, FUN.VALUE = NULL, ...
)

\method{comboIter}{list}(v, m = NULL, repetition = FALSE, freqs = NULL, ...)
\method{permuteIter}{list}(v, m = NULL, repetition = FALSE, freqs = NULL, ...)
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
  \item{constraintFun}{Function to be applied to the elements of \code{v} that should be passed as a string (\emph{e.g.} \code{constraintFun = "sum"}). The possible constraint functions are: \code{"sum"}, \code{"prod"}, \code{"mean"}, \code{"max"}, & \code{"min"}. The default is \code{NULL}, meaning no function is applied.}
  \item{comparisonFun}{Comparison operator that will be used to compare \code{limitConstraints} with the result of \code{constraintFun} applied to \code{v}. It should be passed as a string or a vector of two strings (\emph{e.g.} \code{comparisonFun = "<="} or  \code{comparisonFun = c(">","<")}). The possible comparison operators are: \code{"<"}, \code{">"}, \code{"<="}, \code{">="}, \code{"=="}. The default is \code{NULL}.

  When \code{comparisonFun} is a vector of two comparison strings, \emph{e.g} \code{comparisonFun = c(comp1, comp2)}, and \code{limitConstraints} is a vector of two numerical values, \emph{e.g} \code{limitConstraints = c(x1, x2)}, the combinations/permutations will be filtered in one of the following two ways:
  \enumerate{
      \item{When \code{comp1} is one of the 'greater-than' operators (\emph{i.e.} ">=" or ">"), \code{comp2} is one of the 'less-than' operators (\emph{i.e.} "<=" or "<"), and \code{x1 < x2}, the combinations/permutations that are returned will have a value (after \code{constraintFun} has been applied) between \code{x1} and \code{x2}.}
      \item{When \code{comp1} and \code{comp2} are defined as in #1 and \code{x1 > x2}, the combinations/permutations that are returned will have a value outside the range of \code{x1} and \code{x2}. See the examples below.}
        }
  In other words, the first comparison operator is applied to the first limit and the second operator is applied to the second limit.}
  \item{limitConstraints}{This is the value(s) that will be used for comparison. Can be passed as a single value or a vector of two numerical values. The default is \code{NULL}. See the definition of \code{comparisonFun} as well as the examples below for more information.}
  \item{keepResults}{A logical flag indicating if the result of \code{constraintFun} applied to \code{v} should be displayed; if \code{TRUE}, an additional column of results will be added to the resulting matrix. The default is \code{FALSE}. If user is only applying \code{constraintFun}, \code{keepResults} will default to \code{TRUE}.}
  \item{FUN}{Function to be applied to each combination/permutation. The default is \code{NULL}.}
  \item{Parallel}{Logical value indicating whether combinations/permutations
  should be generated in parallel. The default is \code{FALSE}. If
  \code{TRUE} and \code{nThreads = NULL}, up to \eqn{n - 1} threads
  are used, where \eqn{n} is the number of threads available on your
  system (both threads may be used on a two-thread system).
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
  \item{tolerance}{A nonnegative tolerance for numeric comparisons.
  The default is zero when the values and comparison limits are whole
  numbers. Otherwise it is \code{sqrt(.Machine$double.eps)} (about
  \eqn{1.5e-8}). For means, the comparison uses the sum and the limits
  multiplied by \code{m}.
  Integer comparisons are exact and ignore \code{tolerance}. A fractional
  limit can require a numeric comparison even when \code{v} is integer.}
  \item{FUN.VALUE}{An example of what \code{FUN} is expected to return.
  See \code{\link[base]{vapply}} for more information. The default is
  \code{NULL}.}
}

\value{
    \itemize{
        \item If \code{nextIter} or \code{prevIter} is called, a vector is returned
        \item Otherwise, a matrix with \eqn{m} or \eqn{m + 1} columns, depending on the value of \code{keepResults}
        \item When \code{FUN} is supplied, single positions such as
        \code{nextIter()} return the value of \code{FUN} directly. Batches
        such as \code{nextNIter(n)} follow the \code{FUN.VALUE} rules of
        \code{\link{comboGeneral}}, even when the batch contains one row.
    }
}
\details{
When filtering rows with \code{repetition = TRUE} and \code{freqs = NULL},
\code{sourceVector()} shows the distinct non-missing values in increasing
order. Without a filter it keeps the original order and any duplicates.

If you use \code{constraintFun = "prod"} with integer input and every
row must include a zero, the product is always zero. The result stays
integer unless the comparison limits require double precision.

When filtering permutations by sum, \code{permuteIter} adds up
candidate rows. It can return doubles even if the requested sum fits
in an integer, since a partial sum can be larger than the final sum.

Once you initialize a new iterator, the following methods are available via \code{@} (\emph{e.g.} \code{a@nextIter()}) or \code{$} (\emph{e.g.} \code{a$nextIter()}). The preferred practice is to use \code{@} as it is much more efficient (See examples below). Also note that not all of the methods below are available in all cases. See \code{\link{Combo-class}}, \code{\link{Constraints-class}}, and \code{\link{Partitions-class}}:
  \describe{
    \item{\code{nextIter}}{Retrieve the \bold{next} lexicographical result}
    \item{\code{nextNIter}}{Pass an integer \emph{n} to retrieve the \bold{next} \emph{n} lexicographical results}
    \item{\code{nextRemaining}}{Retrieve all remaining lexicographical results}
    \item{\code{currIter}}{Returns the current iteration}
    \item{\code{prevIter}}{Retrieve the \bold{previous} lexicographical result (the \bold{next} \emph{reverse} lexicographical result)}
    \item{\code{prevNIter}}{Pass an integer \emph{n} to retrieve the \bold{previous} \emph{n} lexicographical results (the \bold{next} \emph{n} \emph{reverse} lexicographical results)}
    \item{\code{prevRemaining}}{Retrieve all remaining \emph{reverse} lexicographical results}
    \item{\code{startOver}}{Resets the iterator}
    \item{\code{sourceVector}}{View the source vector}
    \item{\code{summary}}{Returns a list of summary information about the iterator}
    \item{\code{front}}{Retrieve the \bold{first} lexicographical result}
    \item{\code{back}}{Retrieve the \bold{last} lexicographical result}
    \item{\code{[[}}{Random access method. Pass a single value or a vector of valid indices. If a single value is passed, the internal index of the iterator will be updated, however if a vector is passed the internal state will not change. GMP support allows for flexible indexing.}
  }
}
\note{
    \itemize{
        \item {\code{Parallel} and \code{nThreads} will be ignored in the following cases:
            \itemize{
                \item When the output is constrained (except for most partitions cases).
                \item For special constraints (see the Details section of \code{\link{comboGeneral}}), \code{nThreads} is ignored and generation is performed serially. Unlike an explicitly supplied \code{lower} in the general interface, an iterator's current position does not define a range of candidates that can be safely divided among threads.
                \item If the class of the vector passed is \code{character}, \code{raw}, and \code{complex} (N.B. \code{Rcpp::CharacterMatrix} is not thread safe). Alternatively, you can generate an indexing matrix in parallel.
                \item If \code{FUN} is utilized.
            }
        }
        \item If either \code{constraintFun}, \code{comparisonFun} or \code{limitConstraints} is \code{NULL} --or-- if the class of the vector passed is \code{logical}, \code{character}, \code{raw}, \code{factor}, or \code{complex}, the constraint check will not be carried out. This is equivalent to simply finding all combinations/permutations of \eqn{v} choose \eqn{m}.
        \item The maximum number of combinations/permutations that can be generated at one time is \eqn{2^{31} - 1}{2^31 - 1}.
        \item If \code{v} is a factor, each row keeps its class and all its
        levels, including unused levels. If you supply \code{FUN}, it
        receives that factor. For example, \code{FUN = as.character}
        returns the level labels.
        \item Lexicographical ordering isn't guaranteed for permutations if the output is constrained.
        \item \code{FUN} will be ignored if the constraint check is satisfied.
        \item If an error occurs while generating results, the iterator's internal state is not guaranteed to remain at its previous position. Call \code{startOver()} before continuing to use the iterator.
    }
}
\seealso{
\code{\link{comboGeneral}}, \code{\link{permuteGeneral}}
}
\references{
    \itemize{
        \item{\href{https://en.wikipedia.org/wiki/Lexicographical_order}{Lexicographical Order}}
        \item{\href{https://oeis.org/wiki/Orderings#Reverse_lexicographic_order}{Reverse Lexicographical Order}}
    }
}
\author{
Joseph Wood
}
\examples{
## Typical usage
a = permuteIter(unique(state.region))
a@nextIter()
a@nextNIter(3)
a@front()
a@nextRemaining()
a@prevIter()
a@prevNIter(15)
a@summary()
a@back()
a@prevRemaining()
a[[5]]
a@summary()
a[[c(1, 17, 3)]]
a@summary()

## See examples for comboGeneral where lower and upper are used
set.seed(1009)
mySamp = sort(rnorm(75, 997, 23))

b = comboIter(mySamp, 7,
              constraintFun = "sum",
              comparisonFun = ">",
              limitConstraints = 7200)
b@nextIter()
b@nextNIter(3)
b@summary()
b@currIter()

\dontrun{
## We don't have random access or previous methods
b@back()
#> Error: no slot of name "back" for this object of class "Constraints"
b@prevIter()
#> Error: no slot of name "prevIter" for this object of class "Constraints"
}
}
\keyword{iterator}
\keyword{combinations}
\keyword{permutations}
\keyword{combinatorics}
