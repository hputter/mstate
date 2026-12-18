# Matrix exponential of a transition rate matrix
#
# The functions in this file are copied, with small modifications, from the
# 'survival' package (version 3.8-14, files R/survexpm.R and R/pade.R):
#
#   Therneau T (2024). A Package for Survival Analysis in R.
#   https://CRAN.R-project.org/package=survival
#   https://github.com/therneau/survival
#   Copyright (C) Terry M. Therneau. Licensed under LGPL (>= 2).
#
# In survival, pade() is described as a trimmed copy of the Pade
# approximation in the 'expm' package (Goulet, Dutang, Maechler, Firth,
# Shapira, Stadelmann; GPL (>= 2)), optimised for transition matrices.
#
# They are included here because survexpm() is not exported from survival,
# and calling it with ':::' is not allowed for CRAN packages.
#
# Modifications relative to survival 3.8-14:
#   - survexpm(): removed the 'setup' and 'eps' arguments and the branch that
#     calls survival's compiled routine Ccdecomp (the fast method for upper
#     triangular matrices).  That branch is only used when 'setup' is
#     supplied; mstate never supplied it, so results are unchanged.
#   - survexpm(): the zero-matrix case now returns the identity directly.
#     In the original its value was discarded and the computation fell
#     through to pade(), which also returns the identity.
#   - pade(): removed the optional 'deriv' argument (derivatives of the
#     matrix exponential), which survexpm() does not use.
#   - pade() renamed to survexpm_pade() to avoid clashes inside mstate.


#' Matrix exponential of a transition rate matrix
#'
#' Computes \code{exp(rmat * time)} for a multi-state transition rate matrix
#' (non-negative off-diagonal elements, rows summing to zero). Simple
#' structures are handled in closed form; otherwise a Pade approximation
#' is used. Adapted from the unexported \code{survexpm} in the
#' \pkg{survival} package.
#'
#' @param rmat A square transition rate matrix.
#' @param time Time interval; the result is \code{exp(rmat * time)}.
#' @return A matrix of transition probabilities, the same size as
#'   \code{rmat}.
#' @keywords internal
#' @noRd
survexpm <- function(rmat, time = 1.0) {
    # rmat is a transition matrix, so the diagonal elements are 0 or negative
    if (length(rmat) == 1) return(exp(rmat * time))  # failsafe

    nonzero <- (diag(rmat) != 0)
    zcol    <- colSums(rmat > 0) > 0

    if (sum(nonzero) == 0) {
        diag(nrow(rmat))                  # expm(0 matrix) = identity
    }
    else if (sum(nonzero) == 1) {         # only one state had departures
        j <- which(nonzero)
        emat <- diag(nrow(rmat))
        temp <- exp(rmat[j, j] * time)
        emat[j, j] <- temp
        emat[j, -j] <- (1 - temp) * rmat[j, -j] / sum(rmat[j, -j])
        emat
    }
    else if (sum(zcol) == 1) {            # only one state has additions
        k <- which(zcol)
        emat <- diag(exp(-rmat[, k] * time))
        emat[-k, k] <- 1 - diag(emat)[-k]
        emat
    }
    else survexpm_pade(rmat * time)
}


#' Pade approximation to the matrix exponential
#'
#' Scaling-and-squaring Pade approximation, tuned for transition rate
#' matrices (no balancing, plain matrices only). Adapted from
#' \code{pade} in the \pkg{survival} package.
#'
#' @param A A square numeric matrix.
#' @return \code{exp(A)}.
#' @keywords internal
#' @noRd
survexpm_pade <- function(A) {
    n  <- nrow(A)
    nA <- max(colSums(abs(A)))
    I  <- diag(n)

    ## If the norm is small enough, use the Pade approximation directly
    if (nA <= 2.1) {
        t <- c(0.015, 0.25, 0.95, 2.1)
        ## the minimal order m for the approximation
        l <- which.max(nA <= t)

        C <- rbind(c(120, 60, 12, 1, 0, 0, 0, 0, 0, 0),
                   c(30240, 15120, 3360, 420, 30, 1, 0, 0, 0, 0),
                   c(17297280, 8648640, 1995840, 277200, 25200, 1512, 56, 1,
                     0, 0),
                   c(17643225600, 8821612800, 2075673600, 302702400,
                     30270240, 2162160, 110880, 3960, 90, 1))
        A2 <- A %*% A
        P <- I
        U <- C[l, 2] * I
        V <- C[l, 1] * I
        for (k in 1:l) {
            P <- P %*% A2
            U <- U + C[l, (2 * k) + 2] * P
            V <- V + C[l, (2 * k) + 1] * P
        }
        U <- A %*% U
        X <- solve(V - U, V + U)
    }
    else {
        ## Scaling and squaring with a degree-13 approximant (rarely needed)
        s <- log2(nA / 5.4)
        B <- A
        if (s > 0) {
            s <- ceiling(s)
            B <- B / (2^s)
        }

        c. <- c(64764752532480000, 32382376266240000, 7771770303897600,
                1187353796428800, 129060195264000, 10559470521600,
                670442572800, 33522128640, 1323241920, 40840800, 960960,
                16380, 182, 1)
        B2 <- B %*% B
        B4 <- B2 %*% B2
        B6 <- B2 %*% B4

        U <- B %*% (B6 %*% (c.[14] * B6 + c.[12] * B4 + c.[10] * B2) +
                    c.[8] * B6 + c.[6] * B4 + c.[4] * B2 + c.[2] * I)
        V <- B6 %*% (c.[13] * B6 + c.[11] * B4 + c.[9] * B2) +
            c.[7] * B6 + c.[5] * B4 + c.[3] * B2 + c.[1] * I

        X <- solve(V - U, V + U)
        if (s > 0) for (i in 1:s) X <- X %*% X
    }
    X
}
