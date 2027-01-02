\name{comboGeneral}
\alias{comboGeneral}
\alias{comboGeneral.integer}
\alias{comboGeneral.numeric}
\alias{comboGeneral.factor}
\alias{comboGeneral.logical}
\alias{comboGeneral.default}
\alias{comboGeneral.table}
\alias{comboGeneral.list}
\alias{permuteGeneral}
\alias{permuteGeneral.integer}
\alias{permuteGeneral.numeric}
\alias{permuteGeneral.factor}
\alias{permuteGeneral.logical}
\alias{permuteGeneral.default}
\alias{permuteGeneral.table}
\alias{permuteGeneral.list}
\title{
Generate Combinations and Permutations of a Vector with/without Constraints
}
\description{
    \itemize{
        \item Generate combinations or permutations of a vector with or without constraints.
        \item Produce results in parallel using the \code{Parallel} or \code{nThreads} arguments. You can also apply each of the five compiled functions given by the argument \code{constraintFun} in parallel.
        \item The arguments \code{lower} and \code{upper} make it possible to generate combinations/permutations in chunks allowing for parallelization via the \code{\link{parallel-package}}. This is convenient when you want to apply a custom function to the output in parallel.
        \item Attack integer partition and general subset sum problems.
        \item GMP support allows for exploration of combinations/permutations of vectors with many elements.
        \item Unconstrained output is in lexicographical order. For constrained
        permutations, ordering depends on whether \code{lower} is supplied;
        see \emph{Ordering and bounds} in Details.
    }
}
\usage{
comboGeneral(v, m = NULL, ...)
permuteGeneral(v, m = NULL, ...)

\method{comboGeneral}{numeric}(v, m = NULL, repetition = FALSE, freqs = NULL,
             lower = NULL, upper = NULL, constraintFun = NULL,
             comparisonFun = NULL, limitConstraints = NULL,
             keepResults = NULL, FUN = NULL, Parallel = FALSE,
             nThreads = NULL, tolerance = NULL, FUN.VALUE = NULL, ...)

\method{permuteGeneral}{numeric}(v, m = NULL, repetition = FALSE, freqs = NULL,
               lower = NULL, upper = NULL, constraintFun = NULL,
               comparisonFun = NULL, limitConstraints = NULL,
               keepResults = NULL, FUN = NULL, Parallel = FALSE,
               nThreads = NULL, tolerance = NULL, FUN.VALUE = NULL, ...)

\method{comboGeneral}{factor}(
    v, m = NULL, repetition = FALSE, freqs = NULL, lower = NULL, upper = NULL,
    FUN = NULL, Parallel = FALSE, nThreads = NULL, FUN.VALUE = NULL, ...
)
\method{permuteGeneral}{factor}(
    v, m = NULL, repetition = FALSE, freqs = NULL, lower = NULL, upper = NULL,
    FUN = NULL, Parallel = FALSE, nThreads = NULL, FUN.VALUE = NULL, ...
)

\method{comboGeneral}{default}(v, m = NULL, repetition = FALSE,
             freqs = NULL, lower = NULL, upper = NULL,
             FUN = NULL, FUN.VALUE = NULL, ...)
\method{permuteGeneral}{default}(v, m = NULL, repetition = FALSE,
               freqs = NULL, lower = NULL, upper = NULL,
               FUN = NULL, FUN.VALUE = NULL, ...)

\method{comboGeneral}{table}(
    v, m = NULL, lower = NULL, upper = NULL, constraintFun = NULL,
    comparisonFun = NULL, limitConstraints = NULL, keepResults = NULL,
    FUN = NULL, Parallel = FALSE, nThreads = NULL, tolerance = NULL,
    FUN.VALUE = NULL, ...
)
\method{permuteGeneral}{table}(
    v, m = NULL, lower = NULL, upper = NULL, constraintFun = NULL,
    comparisonFun = NULL, limitConstraints = NULL, keepResults = NULL,
    FUN = NULL, Parallel = FALSE, nThreads = NULL, tolerance = NULL,
    FUN.VALUE = NULL, ...
)

\method{comboGeneral}{list}(v, m = NULL, repetition = FALSE,
             freqs = NULL, lower = NULL, upper = NULL, ...)
\method{permuteGeneral}{list}(v, m = NULL, repetition = FALSE,
               freqs = NULL, lower = NULL, upper = NULL, ...)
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
  \item{lower}{The lower bound, using one-based ranks. Without constraints,
  this is the rank of the first combination/permutation to generate
  (\emph{e.g.} \code{comboGeneral(5, 3, lower = 6)} is equivalent to
  \code{comboGeneral(5, 3)[6:choose(5, 3), ]}). For constrained
  \code{permuteGeneral}, this always selects ordinary permutation ranks to
  test, including when \code{lower = 1}. It does not select the rank of a
  matching result. See \emph{Ordering and bounds} in Details for the
  distinction from supported partition calls through \code{comboGeneral}.}
  \item{upper}{The upper bound. Similar to \code{lower}, however this parameter allows the user to \emph{stop} generation at a specific combination/permutation (\emph{e.g.} \code{comboGeneral(5, 3, upper = 5)} is equivalent to \code{comboGeneral(5, 3)[1:5, ]})

  For constrained \code{permuteGeneral} and generic constrained searches,
  if \code{lower} isn't supplied,
  \code{upper} caps the number of matching results returned. For example,
  \code{upper = 100} alone returns the first 100 matches, while
  \code{lower = 1} and \code{upper = 100} test the first 100 candidates.

  When \code{comboGeneral} uses a supported partition algorithm with
  \code{constraintFun = "sum"} and \code{comparisonFun = "=="}, including
  multiset partitions, both bounds index matching partitions in
  lexicographical order. These calls use the same bounds as
  \code{\link{partitionsGeneral}}: supplying \code{lower = 1} or omitting
  \code{lower} returns the same prefix when matches exist. If there are
  no matches, omitting both bounds returns an empty matrix; explicit
  positive bounds exceed the zero result count and raise an error.

  In addition to the benefits listed for \code{lower}, this parameter is useful when the total number of combinations/permutations without constraint is large and you expect/need a small number of combinations/permutations that meet a certain criteria. Using \code{upper} can improve run time if used judiciously as we call the member function \href{https://en.cppreference.com/cpp/container/vector/reserve}{reserve} of \href{https://en.cppreference.com/cpp/container/vector}{std::vector}. See examples below.}
  \item{constraintFun}{Function to be applied to the elements of \code{v} that should be passed as a string (\emph{e.g.} \code{constraintFun = "sum"}). The possible constraint functions are: \code{"sum"}, \code{"prod"}, \code{"mean"}, \code{"max"}, & \code{"min"}. The default is \code{NULL}, meaning no function is applied.}
  \item{comparisonFun}{Comparison operator that will be used to compare \code{limitConstraints} with the result of \code{constraintFun} applied to \code{v}. It should be passed as a string or a vector of two strings (\emph{e.g.} \code{comparisonFun = "<="} or  \code{comparisonFun = c(">","<")}). The possible comparison operators are: \code{"<"}, \code{">"}, \code{"<="}, \code{">="}, \code{"=="}. The default is \code{NULL}.

  When \code{comparisonFun} is a vector of two comparison strings, \emph{e.g} \code{comparisonFun = c(comp1, comp2)}, and \code{limitConstraints} is a vector of two numerical values, \emph{e.g} \code{limitConstraints = c(x1, x2)}, the combinations/permutations will be filtered in one of the following two ways:
  \enumerate{
      \item{When \code{comp1} is one of the 'greater-than' operators (\emph{i.e.} ">=" or ">"), \code{comp2} is one of the 'less-than' operators (\emph{i.e.} "<=" or "<"), and \code{x1 < x2}, the combinations/permutations that are returned will have a value (after \code{constraintFun} has been applied) between \code{x1} and \code{x2}.}
      \item{When \code{comp1} and \code{comp2} are defined as in #1 and \code{x1 > x2}, the combinations/permutations that are returned will have a value outside the range of \code{x1} and \code{x2}. See the examples below.}
        }
  In other words, the first comparison operator is applied to the first limit and the second operator is applied to the second limit.}
  \item{limitConstraints}{This is the value(s) that will be used for comparison. Can be passed as a single value or a vector of two numerical values. The default is \code{NULL}. See the definition of \code{comparisonFun} as well as the examples below for more information.}
  \item{keepResults}{A logical flag indicating if the result of \code{constraintFun} applied to \code{v} should be displayed; if \code{TRUE}, an additional column of results will be added to the resulting matrix. The default is \code{FALSE}. If user is only applying \code{constraintFun}, \code{keepResults} will default to \code{TRUE}.

      \emph{E.g}. The following are equivalent and will produce a \eqn{4^{th}}{4th} column of row sums:
      \itemize{
            \item \code{comboGeneral(5, 3 constraintFun = "sum", keepResults = TRUE)}
            \item \code{comboGeneral(5, 3 constraintFun = "sum")}
        }
    }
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
        \item In general, a matrix with \eqn{m} or \eqn{m + 1} columns, depending on the value of \code{keepResults}
        \item If you supply \code{FUN}, you get a list with one result
        for each combination or permutation.
        \item If you also supply \code{FUN.VALUE}, the results are simplified
        much like those of \code{\link[base]{vapply}}. In a matrix or array,
        each row corresponds to one combination or permutation.
        \item For example, if \code{FUN} returns \code{list(x)}, the default
        \code{FUN.VALUE = NULL} keeps \code{list(x)} for each row.
        Use \code{FUN.VALUE = list(NULL)} to keep just \code{x}.
    }
}
\details{
When filtering rows with \code{repetition = TRUE} and \code{freqs = NULL},
each distinct non-missing value in \code{v} is one choice. For example,
at a fixed width, \code{c(1, 2, 1, 3)} gives the same results as \code{1:3}.
Without a filter, both copies of \code{1} count as separate choices.

If you use \code{constraintFun = "prod"} with integer input and every
row must include a zero, the product is always zero. The result stays
integer unless the comparison limits require double precision.

When filtering permutations by sum, \code{permuteGeneral} can return
a double matrix even if the requested sum fits in an integer. For
example, supplying \code{lower} makes it add up candidate rows, and
a partial sum can be larger than the final sum.

\subsection{Ordering and bounds}{
Without constraints, \code{permuteGeneral} generates ordinary permutations
in lexicographical order, and \code{lower} and \code{upper} index that order.

For supported partition cases with \code{constraintFun = "sum"} and
\code{comparisonFun = "=="}, omitting \code{lower} uses
\emph{partition-then-permute order}: matching partitions are visited in
lexicographical order, and all distinct permutations of each partition are
emitted in lexicographical order before moving to the next partition.
The combined output need not be globally lexicographical. This applies
also when an equivalent composition algorithm exists. \code{upper} alone
caps the number of matching rows and may stop within a permutation block.
These partition cases use integer-valued, evenly spaced source vectors
and an integer target, including supported mapped and multiset cases;
see \code{\link{partitionsGeneral}}.

For any constrained \code{permuteGeneral} call with \code{lower} supplied,
\code{lower} and \code{upper} instead specify an inclusive range of ordinary
permutation ranks, ignoring the constraint when assigning ranks. Only
matching candidates in that range are returned, in lexicographical order.
If \code{upper} is omitted, testing continues through the remaining
candidates. Thus \code{lower = 1} is not redundant: \code{upper = 100} alone
caps matches, whereas \code{lower = 1, upper = 100} tests 100 candidates
and can return fewer than 100 rows, including none.

\code{\link{compositionsGeneral}} generates supported compositions in
lexicographical order across all matching rows; its bounds index those
matching rows. Supported partition calls through \code{comboGeneral} also
use matching-result ranks. Other constrained calls without \code{lower}
use their applicable constraint algorithms; their output positions should
not be interpreted as composition ranks.
}

For the general case, finding all combinations/permutations with constraints is optimized by organizing them in such a way that when \code{constraintFun} is applied, a \emph{partially} monotonic sequence is produced. Combinations/permutations are added successively, until a particular combination exceeds the given constraint value for a given constraint/comparison function combo. After this point, we can safely skip several combinations knowing that they will exceed the given constraint value.

There are special cases where more efficient algorithms are dyncamically deployed. These cases center around the subject of integer partitions. See \code{\link{partitionsGeneral}} for more information.

When there are any negative values in \code{v}, \code{constraintFun = "prod"}, and \code{limitConstraints} is provided, producing a monotonic set is non-trivial for the general case. As a result, performance will suffer as all combinations/permutations must be tested against the constraint criteria. Throughout the documentation, this case is referred to as \emph{special constraints}.
}
\note{
    \itemize{
        \item {\code{Parallel} and \code{nThreads} will be ignored in the following cases:
            \itemize{
                \item When the output is constrained, except for most partition cases and special constraints when \code{lower} is explicitly supplied (see the last note below).
                \item If the class of the vector passed is \code{character}, \code{raw}, and \code{complex} (N.B. \code{Rcpp::CharacterMatrix} is not thread safe). Alternatively, you can generate an indexing matrix in parallel.
                \item If \code{FUN} is utilized.
            }
        }
        \item If either \code{constraintFun}, \code{comparisonFun} or \code{limitConstraints} is \code{NULL} --or-- if the class of the vector passed is \code{logical}, \code{character}, \code{raw}, \code{factor}, or \code{complex}, the constraint check will not be carried out. This is equivalent to simply finding all combinations/permutations of \eqn{v} choose \eqn{m}.
        \item The maximum number of combinations/permutations that can be generated at one time is \eqn{2^{31} - 1}{2^31 - 1}. Utilizing \code{lower} and \code{upper} makes it possible to generate additional combinations/permutations.
        \item If \code{v} is a factor, each row keeps its class and all its
        levels, including unused levels. If you supply \code{FUN}, it
        receives that factor. For example, \code{FUN = as.character}
        returns the level labels.
        \item Constrained \code{permuteGeneral} uses ordinary candidate ranks
        when \code{lower} is supplied. Without \code{lower}, supported
        sum/equality cases use partition-then-permute order. See
        \emph{Ordering and bounds} in Details.
        \item For generic constrained searches with \code{lower} supplied,
        candidates in the lexicographical range \code{lower} to \code{upper}
        are tested. If \code{upper} is omitted, testing continues through all
        remaining candidates. Supported partition calls through
        \code{comboGeneral} instead use matching-result ranks; see the
        definition of \code{upper}.
        \item \code{FUN} will be ignored if the constraint check is satisfied.
        \item For special constraints (see the Details section), multithreading is only available when \code{lower} is explicitly supplied. In this case, the search space can be divided among threads beginning at the requested lower bound. When \code{lower} is not supplied, RcppAlgos must continue searching until the requested number of results satisfying the constraints is found. Because the locations of these results are not known in advance, this search is performed serially, even when multiple threads are requested.
    }
}
\author{
Joseph Wood
}
\references{
    \itemize{
        \item{\href{https://gallery.rcpp.org/articles/passing-cpp-function-pointers/}{Passing user-supplied C++ functions}}
        \item{\href{https://en.wikipedia.org/wiki/Monotonic_function}{Monotonic Sequence}}
        \item{\href{https://en.wikipedia.org/wiki/Multiset}{Multiset}}
        \item{\href{https://en.wikipedia.org/wiki/Lexicographical_order}{Lexicographical Order}}
        \item{\href{https://en.wikipedia.org/wiki/Subset_sum_problem}{Subset Sum Problem}}
        \item{\href{https://en.wikipedia.org/wiki/Partition_(number_theory)}{Partition (Number Theory)}}
    }
}
\examples{
## No lower: permute each matching partition before moving to the next.
permuteGeneral(6, 3, repetition = TRUE, constraintFun = "sum",
               comparisonFun = "==", limitConstraints = 6, upper = 4)

## Explicit lower: test ordinary permutation ranks 1 through 4.
## Only (1, 1, 4) matches; upper is not a request for four matches.
permuteGeneral(6, 3, repetition = TRUE, constraintFun = "sum",
               comparisonFun = "==", limitConstraints = 6,
               lower = 1, upper = 4)

## Compositions: return the first four matching rows in lexicographic order.
compositionsGeneral(6, 3, repetition = TRUE, target = 6, upper = 4)

comboGeneral(4, 3)
permuteGeneral(3)

permuteGeneral(factor(letters[1:3]), repetition = TRUE)

## permutations of the multiset :
## c(1,1,1,2,2,3)
permuteGeneral(table(c(1,1,1,2,2,3)))

## Example with list
comboGeneral(
    v = list(
        p1 = matrix(1:10, ncol = 2),
        p2 = data.frame(a = letters, b = 1:26),
        p3 = as.complex(1:10)
    ),
    m = 2
)

#### Examples using "upper" and "lower":
## See specific range of permutations
permuteGeneral(75, 10, freqs = rep(1:3, 25),
               lower = 1e12, upper = 1e12 + 10)

## Researcher only needs 10 7-tuples of mySamp
## such that the sum is greater than 7200.
## Generate some random data
set.seed(1009)
mySamp = rnorm(75, 997, 23)
comboGeneral(mySamp, 7, constraintFun = "sum",
             comparisonFun = ">", limitConstraints = 7200, upper = 10)

## Similarly, you can use "lower" to obtain the last rows.
## Generate the last 10 rows
comboGeneral(mySamp, 7, lower = choose(75, 7) - 9)

## Or if you would like to generate a specific chunk,
## use both "lower" and "upper". E.g. Generate one
## million combinations starting with the 900,000,001
## lexicographic combination.
t1 = comboGeneral(mySamp, 7,
                  lower = 9*10^8 + 1,
                  upper = 9*10^8 + 10^6)

## class of the source vector is preserved
class(comboGeneral(5,3)[1,]) == class(1:5)
class(comboGeneral(c(1,2:5),3)[1,]) == class(c(1,2:5))
class(comboGeneral(factor(month.name),3)[1,]) == class(factor(month.name))

## Using keepResults will add a column of results
comboGeneral(-3, 6, TRUE,
             constraintFun = "sum",
             comparisonFun = "==",
             limitConstraints = -8,
             keepResults = TRUE)

## Using multiple constraints:

## Get combinations such that the product
## is between 3000 and 4000 inclusive
comboGeneral(5, 7, TRUE, constraintFun = "prod",
             comparisonFun = c(">=","<="),
             limitConstraints = c(3000, 4000),
             keepResults = TRUE)

## Or, get the combinations such that the
## product is less than or equal to 10 or
## greater than or equal to 40000
comboGeneral(5, 7, TRUE, constraintFun = "prod",
             comparisonFun = c("<=",">="),
             limitConstraints = c(10, 40000),
             keepResults = TRUE)

#### General subset sum problem
set.seed(516781810)
comboGeneral(runif(100, 0, 42), 5, constraintFun = "mean",
             comparisonFun = "==", limitConstraints = 30,
             tolerance = 0.0000002)


#### Integer Partitions
comboGeneral(0:5, 5, TRUE, constraintFun = "sum",
             comparisonFun = "==", limitConstraints = 5)


## Using FUN
## Return a list of sums
comboGeneral(5, 3, FUN = sum)

## Return a vector of sums
comboGeneral(5, 3, FUN = sum, FUN.VALUE = integer(1))

## Return a matrix containing the minimum and maximum
## of each combination
comboGeneral(5, 3, FUN = range, FUN.VALUE = integer(2))

## Store each combination in the first column of a list matrix
## and its sum in the second
comboGeneral(5, 3, FUN = function(x) list(x, sum(x)),
             FUN.VALUE = list(NULL, NULL))

comboGeneral(10000, 5, lower = 20, upper = 22,
             FUN = function(x) {
                 which(cummax(x) \%\% 2 == 1)
             })

\dontrun{
## Parallel example generating more than 2^31 - 1 combinations.
library(parallel)
numCores = detectCores() - 1

## 10086780 evenly divides choose(35, 15) and is "small enough" to
## generate quickly in chunks.
system.time(mclapply(seq(1, comboCount(35, 15), 10086780), function(x) {
    a = comboGeneral(35, 15, lower = x, upper = x + 10086779)
    ## do something
    x
}, mc.cores = numCores))


## Find 13-tuple combinations of 1:25 such
## that the mean is less than 10
system.time(myComb <- comboGeneral(25, 13, FALSE,
                                   constraintFun = "mean",
                                   comparisonFun = "<",
                                   limitConstraints = 10))

## Alternatively, you must generate all combinations and subsequently
## subset to obtain the combinations that meet the criteria
system.time(myComb2 <- combn(25, 13))
system.time(myCols <- which(colMeans(myComb2) < 10))
system.time(myComb2 <- myComb2[, myCols])

## Any variation is much slower
system.time(myComb2 <- combn(25, 13)[,combn(25, 13, mean) < 10])

## Test equality with myComb above
all.equal(myComb, t(myComb2))

## Fun example... see stackoverflow:
## https://stackoverflow.com/q/22218640/4408538
system.time(permuteGeneral(seq(0L,100L,10L), 8, TRUE,
                           constraintFun = "sum",
                           comparisonFun = "==",
                           limitConstraints = 100))

## These are called weak integer compositions. Below, we call
## compositionsGeneral which gives the same output except it
## in lexicographical order. See 'Note' above
system.time(compositionsGeneral(seq(0L,100L,10L), 8, TRUE, weak = TRUE))
}
}
\keyword{combinations}
\keyword{permutations}
\keyword{combinatorics}
