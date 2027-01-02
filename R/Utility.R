stdThreadMax <- function() {
    nThreads <- .Call(`_RcppAlgos_cpp11GetNumThreads`)

    if (is.null(nThreads) || is.na(nThreads) || nThreads < 1L) {
        nThreads <- 1L
    }

    as.integer(nThreads)
}

## Check before matching ranks or converting a list or table. In particular,
## length(list()) is 0L, which is a valid source containing one zero.
NonEmptyLength <- function(v) {
    n <- length(v)
    if (n == 0L) stop("v must not be empty")
    n
}

GetV <- function(v) {
    if (!is.atomic(v) || (is.raw(v) && !is.null(attributes(v)))) {
        stop("Only atomic types are supported for v")
    }

    n <- NonEmptyLength(v)
    if (is.numeric(v) && n == 1L) {
        return(if (v < 0) v:-1L else if (v == 0) 0 else 1:v)
    }

    return(v)
}

## Currently only used when an object of class table is passed
ResolveVFreqs <- function(v) {

    NonEmptyLength(v)
    nms <- names(v)

    suppressWarnings({
        ## round-trip conversion methodology.
        ##
        ## N.B. We are unable to get back factors.
        ##
        ## N.B. We don't test for class raw as table doesn't support them
        ## Error in order(y) : unimplemented type 'raw' in 'orderVector1'
        conv_v <- if (identical(nms, as.character(as.integer(nms)))) {
            as.integer(nms)
        } else if (identical(nms, as.character(as.logical(nms)))) {
            as.logical(nms)
        } else if (isTRUE(all.equal(nms, as.character(as.numeric(nms))))) {
            as.numeric(nms)
        } else if (isTRUE(all.equal(nms, as.character(as.complex(nms))))) {
            as.complex(nms)
        } else {
            nms
        }
    })

    ## Get the tabulated frequencies
    attributes(v) <- NULL
    return(list(v = conv_v, freqs = v))
}

GetTarget <- function(v, target) {
    if (is.null(target)) {target <- max(v, na.rm = TRUE)}
    return(target)
}

GetRank <- function(..., v, repetition = FALSE, freqs = NULL,
                    IsComb = TRUE, nThreads = NULL) {

    n_args <- length(arg_s <- list(...))

    if (!n_args) {
        if (!missing(v)) NonEmptyLength(v)
        return(integer(0))
    } else if (n_args > 1L) {
        arg_s <- list(arg_s)
    } else if (!is.atomic(arg_s[[1]])) {
        stop("Input must be atomic")
    }

    input <- arg_s[[1L]]
    msg   <- "Inputs must be a subset of v"
    v     <- GetV(v)

    if (is.list(input)) {
        return(
            Map(function(obj) {
                if (!is.atomic(obj)) stop("Inputs must be atomic")
                idx <- match(if (is.matrix(obj)) t(obj) else obj, v)
                if (any(is.na(idx))) stop(msg)
                .Call(`_RcppAlgos_RankCombPerm`, idx, v, repetition, freqs,
                      if (is.matrix(obj)) ncol(obj) else length(obj), IsComb,
                      nThreads, pkgEnv$maxThreads)
            }, input)
        )
    } else if (is.matrix(input)) {
        idx <- match(t(input), v)
        if (any(is.na(idx))) stop(msg)
        return(.Call(`_RcppAlgos_RankCombPerm`, idx, v,
                     repetition, freqs, ncol(input), IsComb,
                     nThreads, pkgEnv$maxThreads));
    } else {
        idx <- match(input, v)
        if (any(is.na(idx))) stop(msg)
        return(.Call(`_RcppAlgos_RankCombPerm`, idx, v,
                     repetition, freqs, length(input), IsComb,
                     nThreads, pkgEnv$maxThreads));
    }
}

GetRankPart <- function(
    ..., v, repetition = FALSE, freqs = NULL, target = NULL,
    IsComposition = FALSE, weak = FALSE, nThreads = NULL
) {

    n_args   <- length(arg_s <- list(...))
    target   <- GetTarget(v, target)
    msg_sub  <- "Inputs must be a subset of v"
    msg_part <- paste("Inputs must be a partition of", target)
    msg_cls  <- "Inputs must be of class numeric or integer"

    if (!n_args) {
        return(integer(0))
    } else if (n_args > 1L) {
        arg_s <- list(arg_s)
    } else if (!is.numeric(arg_s[[1]])) {
        stop(msg_cls)
    }

    input <- arg_s[[1L]]
    v     <- GetV(v)

    if (!is.numeric(v)) {
        stop("v must be of class numeric or integer")
    }

    ## Match rows against the same choices, in the same order, as generation.
    ## Supplied frequencies take precedence over repetition.
    if (isTRUE(repetition) && is.null(freqs) && !is.matrix(v)) {
        if (anyNA(v) || is.unsorted(v, strictly = TRUE)) {
            v <- sort(unique(v))
            if (!length(v)) stop("v must contain at least one non-missing value")
        }
    }

    if (is.list(input)) {
        return(
            Map(function(obj) {
                if (!is.numeric(obj)) stop(msg_cls)

                if (is.matrix(obj)) {
                    if (any(rowSums(obj) != target)) stop(msg_part)
                } else {
                    if (sum(obj) != target) stop(msg_part)
                }

                idx <- match(if (is.matrix(obj)) t(obj) else obj, v)
                if (any(is.na(idx))) stop(msg_sub)

                .Call(`_RcppAlgos_RankPartitionMain`, idx, v, repetition, freqs,
                      if (is.matrix(obj)) ncol(obj) else length(obj),
                      "==", target, NULL, IsComposition, weak,
                      nThreads, pkgEnv$maxThreads)
            }, input)
        )
    } else if (!is.numeric(input)) {
        stop(msg_cls)
    } else if (is.matrix(input)) {
        if (any(rowSums(input) != target)) stop(msg_part)
        idx <- match(t(input), v)
        if (any(is.na(idx))) stop(msg_sub)
        return(.Call(`_RcppAlgos_RankPartitionMain`, idx, v,
                     repetition, freqs, ncol(input), "==", target,
                     NULL, IsComposition, weak, nThreads, pkgEnv$maxThreads));
    } else {
        if (sum(input) != target) stop(msg_part)
        idx <- match(input, v)
        if (any(is.na(idx))) stop(msg_sub)
        return(.Call(`_RcppAlgos_RankPartitionMain`, idx, v,
                     repetition, freqs, length(input), "==", target,
                     NULL, IsComposition, weak, nThreads, pkgEnv$maxThreads));
    }
}

GridInputs <- function(...) {
    ## This is from expand.grid
    n_args <- length(arg_s <- list(...))

    if (any(sapply(arg_s, is.null))) {
        return(list(
            early_return = TRUE,
            res = expand.grid(arg_s)
        ))
    }

    if (!n_args) {
        return(list(
            early_return = TRUE,
            res = as.data.frame(list())
        ))
    }

    if (n_args == 1L && is.list(a1 <- arg_s[[1L]])) {
        n_args <- length(arg_s <- a1)
    }

    if (n_args == 0L) {
        return(list(
            early_return = TRUE,
            res = as.data.frame(list())
        ))
    }

    iArgs <- seq_len(n_args)
    nmc   <- paste0("Var", iArgs)
    nm    <- names(arg_s)

    if (is.null(nm)) {
        nm <- nmc
    } else if (any(ng0 <- nzchar(nm))) {
        nmc[ng0] <- nm[ng0]
    }

    idx_nas <- which(sapply(arg_s, function(x) all(is.na(x))))

    pools <- arg_s
    names(pools) <- nmc
    early_return <- length(idx_nas) == n_args

    return(
        list(
            early_return = early_return,
            n = n_args,
            i = idx_nas,
            p = pools,
            nmc = nmc,
            iArgs = iArgs,
            res = if (early_return) as.data.frame(pools) else NULL
        )
    )
}

PermuteArgs <- function(...) {
    n_args <- length(arg_s <- list(...))

    if (n_args > 0) {
        nm <- names(arg_s)
        tar_nm <- c("constraintFun", "comparisonFun", "limitConstraints")

        if (all(tar_nm %in% nm) &&
            identical(as.character(arg_s[["constraintFun"]]), "sum") &&
            identical(as.character(arg_s[["comparisonFun"]]), "==")  &&
            is.numeric(arg_s[["limitConstraints"]])) {

            return(
                list(
                    is_part = TRUE,
                    target = arg_s[["limitConstraints"]]
                )
            )
        }
    }

    return(
        list(
            is_part = FALSE,
            target = NULL
        )
    )
}
