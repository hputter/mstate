#-------------------------------------------------------------------------------
# Expected length of stay, expected numbers of transitions and expected costs
# in (s, tau], given the state at time s, from the hazard increments of a
# msfit object, under the product-limit or the matrix-exponential approach.
#
# Augmented row vector (n = 2K + T entries, T transitions):
#   p (K): discounted state occupation e^{-rho(u-s)} P(s, u)
#   e (T): expected discounted numbers of transitions so far
#   l (K): expected discounted time spent in each state so far
# Every interval between consecutive event times maps this vector linearly,
# x -> x Phi, so all targets come from one product of n x n matrices.
#   prodlim: drift over the interval, then the jump at its end:
#     Phi = expm(h [[-rI, 0, I], [0, 0, 0], [0, 0, 0]]) %*% [[I + dA, B(dA), 0], [0, I, 0], [0, 0, I]]
#   exp: constant intensities dA / h over the interval of length h:
#     Phi = expm([[dA - r h I, B(dA), h I], [0, 0, 0], [0, 0, 0]])     (Van Loan, 1978)
# with B(dA)[j, q] = dA_q for transition q = j -> k. As in probtrans(), all
# increments at event times v > s are used in full.
# Weights W(v, q) = d theta / d dA_q(v) follow from F_{r-1} (d Phi_r) B_r with
# forward products F and backward products B; for exp, d Phi_r is the Frechet
# derivative of expm, the upper-right block of expm([[X, E], [0, X]]).
#-------------------------------------------------------------------------------

# increments, transitions and states from an msfit object
los_setup <- function(object) {
  if (!inherits(object, "msfit")) stop("object must be an msfit object")
  tmat <- object$trans
  if (is.null(tmat)) stop("msfit object has no transition matrix; call msfit() with argument trans")
  tr <- to.trans2(tmat)
  ntr <- nrow(tr)
  K <- nrow(tmat)
  states <- rownames(tmat)
  if (is.null(states)) states <- paste0("state", seq_len(K))
  inc <- object$increments
  if (is.null(inc)) {
    # point estimates only: increments from the cumulative hazards
    Haz <- object$Haz
    times <- sort(unique(Haz$time))
    Hm <- matrix(0, length(times), ntr)
    for (q in seq_len(ntr)) {
      hq <- Haz[Haz$trans == q, ]
      Hm[match(hq$time, times), q] <- hq$Haz
    }
    dA <- apply(rbind(0, Hm), 2, diff)
    dA <- matrix(dA, length(times), ntr)
    keep <- rowSums(dA) > 0
    inc <- list(times = times[keep], dA = dA[keep, , drop = FALSE])
  }
  list(tmat = tmat, from = tr$from, to = tr$to, ntr = ntr, K = K,
       states = states, names = paste0(states[tr$from], "->", states[tr$to]),
       inc = inc)
}

# expm(Y) and phi1(Y) = int_0^1 expm(u Y) du, from one block exponential
los_expm_phi <- function(Y) {
  m <- nrow(Y)
  big <- matrix(0, 2 * m, 2 * m)
  big[1:m, 1:m] <- Y
  big[1:m, m + 1:m] <- diag(m)
  ex <- as.matrix(Matrix::expm(big))
  list(E = ex[1:m, 1:m, drop = FALSE], phi = ex[1:m, m + 1:m, drop = FALSE])
}

# derivative of the augmented generator / jump with respect to dA_q
los_dX <- function(q, st, n) {
  E <- matrix(0, n, n)
  j <- st$from[q]; k <- st$to[q]
  E[j, k] <- 1; E[j, j] <- -1; E[j, st$K + q] <- 1
  E
}

# the chain from t0 to tau, starting rows U (m x n); accumulation (and
# discounting) only after s. Returns F (m x n) and the weights
# W (nv * ntr x m * n), rows ordered (time index, transition).
los_chain <- function(st, U, t0, s, tau, discount, method_pt, weights = TRUE) {
  K <- st$K; ntr <- st$ntr; n <- 2 * K + ntr
  inc <- st$inc; times <- inc$times; nv <- length(times)
  iev <- which(times > t0 & times <= tau)
  bnd <- sort(unique(c(t0, s, times[iev], tau)))
  bnd <- bnd[bnd >= t0 & bnd <= tau]
  R <- length(bnd) - 1
  Phi <- vector("list", R)
  evi <- integer(R)                 # index of the event time ending interval r
  dPhi <- vector("list", R)
  Ln <- diag(n)
  for (r in seq_len(R)) {
    a <- bnd[r]; b <- bnd[r + 1]; h <- b - a
    acc <- a >= s
    ii <- match(b, times)
    if (is.na(ii) || b <= t0) ii <- 0L
    evi[r] <- ii
    dA <- matrix(0, K, K); Bm <- matrix(0, K, ntr)
    if (ii > 0) {
      dAv <- inc$dA[ii, ]
      dA[cbind(st$from, st$to)] <- dAv
      diag(dA) <- -rowSums(dA)
      if (acc) Bm[cbind(st$from, seq_len(ntr))] <- dAv
    }
    rho <- if (acc) discount else 0
    if (method_pt == "prodlim") {
      Dr <- diag(n)
      if (acc) {
        Dr[1:K, 1:K] <- exp(-rho * h) * diag(K)
        Dr[1:K, K + ntr + 1:K] <- (if (rho > 0) (1 - exp(-rho * h)) / rho else h) * diag(K)
      }
      J <- diag(n)
      J[1:K, 1:K] <- diag(K) + dA
      J[1:K, K + 1:ntr] <- Bm
      Phi[[r]] <- Dr %*% J
      if (weights && ii > 0)
        dPhi[[r]] <- lapply(seq_len(ntr), function(q) {
          E <- los_dX(q, st, n)
          if (!acc) E[st$from[q], K + q] <- 0
          Dr %*% E
        })
    } else {
      X11 <- dA - rho * h * diag(K)
      X12 <- cbind(Bm, if (acc) h * diag(K) else matrix(0, K, K))
      ex <- los_expm_phi(X11)
      P1 <- diag(n)
      P1[1:K, 1:K] <- ex$E
      P1[1:K, K + 1:(ntr + K)] <- ex$phi %*% X12
      Phi[[r]] <- P1
      if (weights && ii > 0)
        dPhi[[r]] <- lapply(seq_len(ntr), function(q) {
          j <- st$from[q]; k <- st$to[q]
          E11 <- matrix(0, K, K); E11[j, k] <- 1; E11[j, j] <- -1
          E12 <- matrix(0, K, ntr + K); if (acc) E12[j, q] <- 1
          ey <- los_expm_phi(rbind(cbind(X11, E11), cbind(matrix(0, K, K), X11)))
          d1 <- matrix(0, n, n)
          d1[1:K, 1:K] <- ey$E[1:K, K + 1:K]
          d1[1:K, K + 1:(ntr + K)] <- ey$phi[1:K, 1:K] %*% E12 +
            ey$phi[1:K, K + 1:K] %*% X12
          d1
        })
    }
  }
  # forward products
  Fl <- vector("list", R + 1); Fl[[1]] <- U
  for (r in seq_len(R)) Fl[[r + 1]] <- Fl[[r]] %*% Phi[[r]]
  Ff <- Fl[[R + 1]]
  if (!weights) return(list(F = Ff))
  m <- nrow(U)
  W <- matrix(0, nv * ntr, m * n)
  Bk <- diag(n)
  for (r in rev(seq_len(R))) {
    if (evi[r] > 0) for (q in seq_len(ntr)) {
      W[(evi[r] - 1) * ntr + q, ] <- c(Fl[[r]] %*% dPhi[[r]][[q]] %*% Bk)
    }
    Bk <- Phi[[r]] %*% Bk
  }
  list(F = Ff, W = W)
}

# all targets for the starting states (and the start distribution):
# vector est with P (K), E (ntr), L (K) per starting row, and weights W
los_targets <- function(st, from, r, s, tau, discount, start, method_pt, weights) {
  dl <- los_discount(discount)
  tg <- los_targets1(st, from, r, s, tau, dl[["los"]], start, method_pt, weights)
  if (dl[["transitions"]] != dl[["los"]]) {
    # expected numbers of transitions with their own discount rate
    tt <- los_targets1(st, from, r, s, tau, dl[["transitions"]], start, method_pt, weights)
    ec <- st$K + seq_len(st$ntr)
    tg$F[, ec] <- tt$F[, ec]
    if (weights) {
      idx <- c(outer(seq_len(tg$m), (ec - 1) * tg$m, "+"))
      tg$W[, idx] <- tt$W[, idx]
    }
  }
  tg
}

# discount rates for time (los) and for transitions: a number (both) or a
# list / named vector with elements los and transitions
los_discount <- function(discount) {
  if (is.list(discount)) discount <- unlist(discount)
  if (!is.numeric(discount) || any(is.na(discount)) || any(discount < 0))
    stop("discount must be a non-negative number, or a list with elements los and transitions")
  if (length(discount) == 1 && is.null(names(discount)))
    return(c(los = discount, transitions = discount))
  if (is.null(names(discount)) || !all(names(discount) %in% c("los", "transitions")))
    stop("discount: use a number or list(los = , transitions = )")
  out <- c(los = 0, transitions = 0)
  out[names(discount)] <- discount
  out
}

los_targets1 <- function(st, from, r, s, tau, discount, start, method_pt, weights) {
  K <- st$K; ntr <- st$ntr; n <- 2 * K + ntr
  U <- diag(n)[from, , drop = FALSE]
  ch <- los_chain(st, U, r, s, tau, discount, method_pt, weights)
  Fm <- ch$F; W <- ch$W
  if (!is.null(start)) {
    if (is.list(start)) {
      g <- start$from; t0 <- start$time
      if (t0 > s) stop("start$time must not be after s")
      ch2 <- los_chain(st, diag(n)[g, , drop = FALSE], t0, s, tau, discount,
                       method_pt, weights)
    } else {
      ch2 <- list(F = matrix(start, 1) %*% los_chain(st, diag(n)[1:K, , drop = FALSE],
                                                     s, s, tau, discount, method_pt,
                                                     FALSE)$F)
      if (weights) {
        chK <- los_chain(st, diag(n)[1:K, , drop = FALSE], s, s, tau, discount,
                         method_pt, TRUE)
        Wk <- array(chK$W, c(nrow(chK$W), K, n))
        ch2$W <- matrix(apply(Wk, c(1, 3), function(w) sum(w * start)), nrow(chK$W))
      }
    }
    Fm <- rbind(Fm, ch2$F)
    if (weights) {
      m1 <- length(from)
      Wa <- array(W, c(nrow(W), m1, n)); Wb <- array(ch2$W, c(nrow(W), 1, n))
      Wc <- array(0, c(nrow(W), m1 + 1, n))
      Wc[, 1:m1, ] <- Wa; Wc[, m1 + 1, ] <- Wb
      W <- matrix(Wc, nrow(W))
    }
  }
  fac <- exp(discount * (tau - s))
  cols <- c(rep(fac, K), rep(1, ntr + K))
  Fm <- sweep(Fm, 2, cols, "*")
  if (weights) W <- sweep(W, 2, rep(cols, each = nrow(Fm)), "*")
  list(F = Fm, W = W, m = nrow(Fm))
}

# covariance of contrasts: theta = c(F) %*% A, A (m*n x Q)
los_cov <- function(st, W, A, variance) {
  inc <- st$inc; ntr <- st$ntr
  WA <- W %*% A                                        # (nv*ntr) x Q
  Q <- ncol(A); nv <- length(inc$times)
  Wv <- array(WA, c(ntr, nv, Q))                       # [q, v, target]
  p <- if (is.null(inc$G)) 0 else dim(inc$G)[3]
  WG <- matrix(0, Q, p)
  if (p > 0) for (v in seq_len(nv)) WG <- WG + t(Wv[, v, ]) %*% inc$G[v, , , drop = TRUE]
  if (variance == "model") {
    C <- matrix(0, Q, Q)
    for (v in seq_len(nv)) {
      Wq <- matrix(Wv[, v, ], ntr, Q)
      C <- C + t(Wq) %*% matrix(inc$D[v, , ], ntr, ntr) %*% Wq
    }
    if (p > 0) C <- C + WG %*% inc$vcov %*% t(WG)
  } else {
    rb <- inc$robust
    if (is.null(rb)) stop("robust covariance needs subject ids; call msfit() with argument id")
    H <- ncol(rb$S0)
    nid <- length(rb$ids)
    IF <- matrix(0, nid, Q)
    times <- inc$times
    for (h in seq_len(H)) {
      qs <- which(inc$stratum == h)
      if (!length(qs)) next
      ah <- matrix(0, nv, Q)
      for (q in qs) ah <- ah + inc$rq[q] * matrix(Wv[q, , ], nv, Q)
      S0 <- rb$S0[, h]
      ah <- ah / ifelse(S0 > 0, S0, Inf)
      ah <- matrix(ah, nv, Q)
      Cum <- rbind(0, apply(ah * rb$dL0[, h], 2, cumsum))
      rows <- which(rb$stratum == h)
      i1 <- findInterval(rb$Tstart[rows], times) + 1
      i2 <- findInterval(rb$Tstop[rows], times) + 1
      contr <- -rb$risk[rows] * (Cum[i2, , drop = FALSE] - Cum[i1, , drop = FALSE])
      evr <- rb$status[rows] == 1
      contr[evr, ] <- contr[evr, ] + ah[match(rb$Tstop[rows][evr], times), , drop = FALSE]
      IF <- IF + los_rowsum(contr, rb$id[rows], nid)
    }
    if (p > 0) IF <- IF + rb$dfbeta %*% t(WG)
    C <- crossprod(IF)
  }
  C
}

los_rowsum <- function(x, g, n) {
  out <- matrix(0, n, ncol(x))
  rs <- rowsum(x, g)
  out[as.integer(rownames(rs)), ] <- rs
  out
}

# common engine: quantities(Fm) returns list(values, labels, A) where A maps
# c(Fm) to the values
los_engine <- function(object, from, s, tau, r, discount, start, quantities,
                       level, method_pt, variance) {
  method_pt <- los_method(method_pt)
  st <- los_setup(object)
  K <- st$K; n <- 2 * K + st$ntr
  if (missing(tau)) tau <- max(st$inc$times)
  if (tau <= s) stop("tau must be larger than s")
  if (r > s) stop("r must not be after s")
  fromn <- los_states(from, st)
  if (!is.null(start)) {
    if (is.list(start)) start$from <- los_states(start$from, st)
    else {
      start <- los_values(start, st$states, "start")
      if (abs(sum(start) - 1) > 1e-8) stop("start must sum to one")
    }
  }
  variance <- match.arg(variance, c("robust", "model", "none"))
  if (variance != "none" && is.null(object$increments$D)) {
    variance <- "none"
  }
  if (variance == "robust" && is.null(object$increments$robust)) {
    warning("no subject ids available for the robust covariance; using the model-based covariance")
    variance <- "model"
  }
  tg <- los_targets(st, fromn, r, s, tau, discount, start, method_pt, variance != "none")
  qq <- quantities(tg$F, st, c(st$states[fromn], if (!is.null(start)) "start"))
  out <- qq$labels
  out$estimate <- qq$values
  vc <- NULL
  if (variance != "none") {
    vc <- los_cov(st, tg$W, qq$A, variance)
    se <- sqrt(pmax(diag(vc), 0))
    z <- stats::qnorm(1 - (1 - level) / 2)
    out$se <- se
    out$lower <- out$estimate - z * se
    out$upper <- out$estimate + z * se
  }
  attr(out, "vcov") <- vc
  attr(out, "settings") <- list(r = r, s = s, tau = tau, discount = discount,
                                start = start, level = level,
                                method_pt = method_pt, variance = variance)
  class(out) <- c("msexpect", "data.frame")
  out
}

# "expm" (matrix exponential), with "exp" as in probtrans() as an alias
los_method <- function(method_pt) {
  method_pt <- match.arg(method_pt, c("prodlim", "expm", "exp"))
  if (method_pt == "exp") "expm" else method_pt
}

los_discount_text <- function(discount) {
  d <- los_discount(discount)
  if (all(d == 0)) return("")
  if (d[["los"]] == d[["transitions"]]) return(sprintf(", discount rate %g", d[["los"]]))
  sprintf(", discount rates %g (time) and %g (transitions)", d[["los"]], d[["transitions"]])
}

los_states <- function(x, st) {
  if (is.null(x)) {
    absorbing <- apply(is.na(st$tmat), 1, all)
    return(which(!absorbing))
  }
  if (is.character(x)) {
    m <- match(x, st$states)
    if (anyNA(m)) stop("unknown state(s) ", paste(x[is.na(m)], collapse = ", "))
    return(m)
  }
  if (any(x < 1 | x > st$K)) stop("states must be between 1 and ", st$K)
  as.integer(x)
}

# values by name (or in order); with fill = TRUE missing names are 0
los_values <- function(x, nm, what, fill = FALSE) {
  if (!is.numeric(x)) stop(what, " must be numeric")
  if (is.null(names(x))) {
    if (length(x) != length(nm)) stop(what, " must have ", length(nm),
                                      " values, or be named")
    return(unname(x))
  }
  m <- match(names(x), nm)
  if (anyNA(m)) stop(what, ": unknown name(s) ", paste(names(x)[is.na(m)], collapse = ", "))
  out <- numeric(length(nm))
  out[m] <- x
  if (!fill && length(x) != length(nm))
    stop(what, ": a value is needed for every element (", paste(nm, collapse = ", "), ")")
  out
}

# selection matrix for block `cols` (columns of Fm) of all rows
los_select <- function(m, n, cols) {
  A <- matrix(0, m * n, m * length(cols))
  k <- 0
  for (g in seq_len(m)) for (cc in cols) {   # by starting row, then column
    k <- k + 1
    A[(cc - 1) * m + g, k] <- 1
  }
  A
}

#' Expected length of stay, numbers of transitions and costs
#'
#' For a multi-state model with cumulative hazards estimated by
#' \code{\link{msfit}}, a time \code{s} and a horizon \code{tau}: the expected
#' (discounted) time spent in each state in \eqn{(s, \tau]} (\code{los()}),
#' the expected number of each transition in \eqn{(s, \tau]}
#' (\code{transitions()}), and the expected total cost (\code{costs()}): a cost
#' per unit of time in each state (or a quality-of-life weight, giving QALYs)
#' plus a cost per transition. All are given for each starting state at time
#' \code{s} and, with \code{start}, averaged over a distribution of the state
#' at time \code{s}. The names and arguments follow the functions of the same
#' names in the \pkg{icms} package.
#'
#' Two approaches are available. With \code{method_pt = "prodlim"} the
#' transition probabilities are the Aalen-Johansen product-limit estimator,
#' as in \code{\link{probtrans}}, and the expected numbers of transitions are
#' \eqn{\int_{(s,\tau]} P_{gj}(s, u-) dA_{jk}(u)}. With
#' \code{method_pt = "expm"} the intensities are taken constant between
#' consecutive event times, with the estimated increment spread over the
#' interval; the integrals are then computed exactly with the block-matrix
#' exponential of Van Loan (1978), and the transition probabilities are the
#' products of matrix exponentials of \code{probtrans(..., method_pt = "expm")}.
#' \code{"exp"} is accepted as an alias of \code{"expm"}.
#'
#' Standard errors are obtained by the functional delta method. The weights
#' \eqn{W(v, q)}, the derivatives of an estimate with respect to the hazard
#' increment of transition \eqn{q} at event time \eqn{v}, are computed exactly
#' by forward and backward products. With \code{variance = "model"} the
#' covariance is the Markov (model-based) one,
#' \eqn{\sum_v W(v)' D(v) W(v) + (\sum_v W(v)' G(v)) \Sigma_\beta (\ldots)'},
#' with \eqn{D} the martingale variance of the increments and \eqn{G} their
#' derivative with respect to the regression coefficients of the Cox model.
#' With \code{variance = "robust"} (the default) the martingale part is
#' replaced by subject-level residuals, and the regression part by the
#' dfbeta residuals of the Cox model; this is the infinitesimal jackknife,
#' valid also when subjects contribute correlated transitions (for instance
#' under non-Markov data with landmarking). Both need
#' \code{msfit(..., increments = TRUE)}; otherwise only estimates are given.
#' The covariance matrix of all estimates, also across starting states, is
#' returned as the attribute \code{"vcov"} (in the order of the rows).
#'
#' @param object An object of class \code{"msfit"}, preferably obtained with
#'   \code{increments = TRUE} (needed for standard errors).
#' @param from Starting states at time \code{s} (numbers or names);
#'   \code{NULL}: all transient states.
#' @param s Start of the interval \eqn{(s, \tau]} over which times and
#'   transitions are counted.
#' @param r Time at which the starting state \code{from} is given,
#'   \eqn{r \le s}; the default is \code{s}. With \eqn{r < s}, the expected
#'   values are conditional on \eqn{X(r) = g}, so that subjects may already
#'   have left (or died) before \code{s}.
#' @param tau Horizon; if missing, the last event time.
#' @param discount Continuous discount rate \eqn{\rho}: time spent in a state
#'   at time \eqn{u}, and a transition at time \eqn{u}, are weighted by
#'   \eqn{e^{-\rho(u - s)}}. For an annual discount rate of 3\% (and time in
#'   years) use \code{log(1.03)}. Either one number, used for both, or a
#'   list with separate rates for the time spent in the states and for the
#'   transitions, e.g. \code{list(los = log(1.03), transitions = 0)}; a
#'   missing element is 0. In \code{costs()} the state costs are discounted
#'   with the first and the transition costs with the second.
#' @param start Distribution of the state at time \code{s}, for averages over
#'   the starting states (rows with \code{from = "start"}): \code{NULL}; a
#'   vector of probabilities, one per state (fixed); or
#'   \code{list(from = , time = )}: \eqn{P(X(s) = k \mid X(time) = from)}
#'   from the model, with its uncertainty included in the standard errors.
#' @param state_costs Costs per unit of time in each state (or utilities),
#'   one per state, named by state or in the order of the states.
#' @param transition_costs Costs per transition, named by transition (e.g.
#'   \code{"Tx->PR"}) or one per transition in their order; \code{NULL} for
#'   none.
#' @param level Confidence level.
#' @param method_pt \code{"prodlim"} (default) or \code{"expm"}, see Details.
#' @param variance \code{"robust"} (default), \code{"model"} or \code{"none"}.
#' @return A data frame of class \code{"msexpect"} with columns \code{from}
#'   (starting state, or \code{"start"}), \code{state} or \code{transition}
#'   (not for \code{costs()}), \code{estimate}, and, with standard errors,
#'   \code{se}, \code{lower}, \code{upper}; attributes \code{"vcov"} and
#'   \code{"settings"}.
#' @references Van Loan CF (1978). Computing integrals involving the matrix
#'   exponential. \emph{IEEE Transactions on Automatic Control} 23, 395--404.
#' @seealso \code{\link{msfit}}, \code{\link{probtrans}}, \code{\link{ELOS}}
#' @examples
#' data(ebmt3)
#' tmat <- transMat(x = list(c(2, 3), c(3), c()),
#'                  names = c("Tx", "PR", "RelDeath"))
#' msbmt <- msprep(time = c(NA, "prtime", "rfstime"),
#'                 status = c(NA, "prstat", "rfsstat"),
#'                 data = ebmt3, trans = tmat, keep = "age")
#' c0 <- coxph(Surv(Tstart, Tstop, status) ~ strata(trans), data = msbmt)
#' msf0 <- msfit(c0, trans = tmat, increments = TRUE)
#' los(msf0, s = 0, tau = 365 * 5)
#' transitions(msf0, s = 0, tau = 365 * 5, method_pt = "expm")
#' # length of stay in (1, 5] years, given in Tx at time 0
#' los(msf0, r = 0, s = 365, tau = 365 * 5)
#' costs(msf0, state_costs = c(Tx = 1, PR = 1, RelDeath = 0),
#'       transition_costs = c("PR->RelDeath" = 100), tau = 365 * 5)
#' @export
los <- function(object, from = NULL, s = 0, tau, r = s, discount = 0, start = NULL,
                level = 0.95, method_pt = c("prodlim", "expm"),
                variance = c("robust", "model", "none")) {
  quantities <- function(Fm, st, fromlab) {
    K <- st$K; n <- 2 * K + st$ntr; m <- nrow(Fm)
    A <- los_select(m, n, K + st$ntr + 1:K)
    list(values = c(c(Fm) %*% A),
         labels = data.frame(from = rep(fromlab, each = K),
                             state = rep(st$states, m)),
         A = A)
  }
  los_engine(object, from, s, tau, r, discount, start, quantities, level,
             method_pt[1], variance[1])
}

#' @rdname los
#' @export
transitions <- function(object, from = NULL, s = 0, tau, r = s, discount = 0,
                        start = NULL, level = 0.95,
                        method_pt = c("prodlim", "expm"),
                        variance = c("robust", "model", "none")) {
  quantities <- function(Fm, st, fromlab) {
    K <- st$K; n <- 2 * K + st$ntr; m <- nrow(Fm)
    A <- los_select(m, n, K + 1:st$ntr)
    list(values = c(c(Fm) %*% A),
         labels = data.frame(from = rep(fromlab, each = st$ntr),
                             transition = rep(st$names, m)),
         A = A)
  }
  los_engine(object, from, s, tau, r, discount, start, quantities, level,
             method_pt[1], variance[1])
}

#' @rdname los
#' @export
costs <- function(object, state_costs, transition_costs = NULL, from = NULL,
                  s = 0, tau, r = s, discount = 0, start = NULL, level = 0.95,
                  method_pt = c("prodlim", "expm"),
                  variance = c("robust", "model", "none")) {
  st0 <- los_setup(object)
  cs <- los_values(state_costs, st0$states, "state_costs")
  ct <- if (is.null(transition_costs)) numeric(st0$ntr) else
    los_values(transition_costs, st0$names, "transition_costs", fill = TRUE)
  quantities <- function(Fm, st, fromlab) {
    K <- st$K; ntr <- st$ntr; n <- 2 * K + ntr; m <- nrow(Fm)
    A <- matrix(0, m * n, m)
    for (g in seq_len(m)) {
      A[(K + ntr + 1:K - 1) * m + g, g] <- cs
      A[(K + 1:ntr - 1) * m + g, g] <- ct
    }
    list(values = c(c(Fm) %*% A), labels = data.frame(from = fromlab), A = A)
  }
  los_engine(object, from, s, tau, r, discount, start, quantities, level,
             method_pt[1], variance[1])
}

#' @rdname los
#' @param x An object of class \code{"msexpect"}.
#' @param digits Number of significant digits.
#' @param ... Not used.
#' @export
print.msexpect <- function(x, digits = 4, ...) {
  st <- attr(x, "settings")
  cat(sprintf("Expected values over (%g, %g]%s%s (%s%s)\n", st$s, st$tau,
              if (st$r < st$s) sprintf(", given the state at time %g", st$r) else "",
              los_discount_text(st$discount),
              st$method_pt,
              if (st$variance != "none") paste0(", ", st$variance, " covariance") else ""))
  y <- as.data.frame(unclass(x))
  attr(y, "vcov") <- NULL; attr(y, "settings") <- NULL
  num <- vapply(y, is.numeric, TRUE)
  y[num] <- lapply(y[num], signif, digits)
  print(y, row.names = FALSE)
  invisible(x)
}

# Joint estimates and covariance of P, E and L (not exported, for now)
# Conditional on X(r) = g for g in from; E and L over (s, tau], P = P(r, tau).
# Returns list(est, vcov) with names "P[g,h]", "E[g,j->k]", "L[g,h]".
los_joint <- function(object, from = NULL, r = s, s = 0, tau, discount = 0,
                      method_pt = c("prodlim", "expm"),
                      variance = c("robust", "model", "none")) {
  method_pt <- los_method(method_pt[1])
  variance <- match.arg(variance)
  st <- los_setup(object)
  K <- st$K; ntr <- st$ntr; n <- 2 * K + ntr
  if (missing(tau)) tau <- max(st$inc$times)
  if (r > s) stop("r must not be after s")
  fromn <- los_states(from, st)
  if (variance != "none" && is.null(object$increments$D)) variance <- "none"
  if (variance == "robust" && is.null(object$increments$robust)) variance <- "model"
  tg <- los_targets(st, fromn, r, s, tau, discount, NULL, method_pt,
                    variance != "none")
  m <- length(fromn)
  Fm <- tg$F
  g <- st$states[fromn]
  nm <- c(outer(g, st$states, function(a, b) sprintf("P[%s,%s]", a, b)),
          outer(g, st$names, function(a, b) sprintf("E[%s,%s]", a, b)),
          outer(g, st$states, function(a, b) sprintf("L[%s,%s]", a, b)))
  est <- stats::setNames(c(Fm), nm)
  vc <- NULL
  if (variance != "none") {
    vc <- los_cov(st, tg$W, diag(m * n), variance)
    dimnames(vc) <- list(nm, nm)
  }
  list(est = est, vcov = vc, settings = list(r = r, s = s, tau = tau,
       discount = discount, method_pt = method_pt, variance = variance))
}
