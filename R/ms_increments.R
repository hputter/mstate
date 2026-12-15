#-------------------------------------------------------------------------------
# Hazard increments and their uncertainty, for a stratified coxph() fit and a
# covariate profile (one row of newdata per transition), as needed by los(),
# transitions() and costs().
#
# For transition q, belonging to stratum s(q), with covariate vector z_q and
# risk r_q = exp(beta' z_q), at each event time v (union over all strata):
#   dA_q(v)       = r_q dL0_s(v)                         (Breslow or Efron)
#   D_qq'(v)      = r_q r_q' dV0_s(v)  if s(q) = s(q')   (martingale part)
#   G_q(v)        = d dA_q(v) / d beta = r_q [z_q dL0_s(v) - dXbar_s(v)]
# with, for d tied events at v, risk-set sums S0, S1 and event sums S0d, S1d,
# and c_j = 0 (Breslow) or j/d (Efron), j = 0, ..., d-1:
#   dL0  = sum_j 1 / (S0 - c_j S0d)
#   dV0  = sum_j 1 / (S0 - c_j S0d)^2
#   dXbar = sum_j (S1 - c_j S1d) / (S0 - c_j S0d)^2
# Covariance of a functional theta with weights W(v, q) = d theta / d dA_q(v):
#   model:  sum_v W(v)' D(v) W(v) + (sum_v W(v)' G(v)) vcov(beta) (...)'
#   robust: sum_i IF_i IF_i', IF_i = sum_v sum_q W(v,q) r_q dM_i(v) / S0_s(v)
#                                    + (sum_v W(v)' G(v)) dfbeta_i
# All quantities use the centred linear predictor of coxph(); the centring
# cancels from dA, D and G.
#-------------------------------------------------------------------------------

ms_increments <- function(object, newdata, trans, id = NULL)
{
  Terms <- stats::terms(object)
  if (is.null(attr(Terms, "specials")$strata))
    stop("object has to have strata() term")
  method <- object$method
  if (!(method %in% c("breslow", "efron")))
    stop("Only \"efron\" and \"breslow\" methods for ties supported")
  mf <- model.frame(object)
  y <- stats::model.response(mf)
  if (attr(y, "type") == "right") y <- cbind(-Inf, y)
  else if (attr(y, "type") != "counting")
    stop("Cannot handle \"", attr(y, "type"), "\" type survival data")
  n <- nrow(y)
  stangle <- untangle.specials(Terms, "strata")
  strata <- if (length(stangle$vars) == 1) mf[[stangle$vars]] else
    strata(mf[, stangle$vars], shortlabel = TRUE)
  strata <- as.integer(as.factor(strata))
  H <- max(strata)
  nvar <- length(object$coefficients)
  coef <- ifelse(is.na(object$coefficients), 0, object$coefficients)
  if (nvar > 0) {
    x <- model.matrix(object, data = mf)
    x <- sweep(x, 2, object$means)
    risk <- exp(c(x %*% coef))
  } else {
    x <- matrix(0, n, 0)
    risk <- rep(1, n)
  }

  # newdata: one row per transition, with column strata
  labels <- attr(Terms, "term.labels")
  only_strata <- length(labels) == 1 && grepl("^strata\\(", labels)
  if (missing(newdata) || is.null(newdata)) {
    if (!only_strata) stop("newdata missing")
    ntr <- H
    z <- matrix(0, ntr, 0)
    nstrat <- seq_len(H)
  } else {
    Terms2 <- delete.response(Terms)
    if (nvar > 0) {
      Terms2 <- Terms2[-untangle.specials(Terms2, "strata")$terms]
      xlev <- object$xlevels[match(attr(Terms2, "term.labels"),
                                   names(object$xlevels), nomatch = 0)]
      if (!length(xlev)) xlev <- NULL
      mf2 <- model.frame(Terms2, data = newdata, xlev = xlev)
      z <- model.matrix(Terms2, mf2)[, -1, drop = FALSE]
      z <- sweep(z, 2, object$means)
    } else z <- matrix(0, nrow(newdata), 0)
    if (is.null(newdata$strata)) stop("no \"strata\" column present in newdata")
    nstrat <- newdata$strata
    ntr <- nrow(newdata)
  }
  if (!missing(trans) && !is.null(trans) && ntr != sum(!is.na(trans)))
    stop("number of transitions in trans and in newdata differ")
  rq <- if (nvar > 0) exp(c(z %*% coef)) else rep(1, ntr)

  # event times and per-stratum increments
  ev <- y[, 3] == 1
  times <- sort(unique(y[ev, 2]))
  nv <- length(times)
  dL0 <- dV0 <- S0mat <- matrix(0, nv, H)
  dXbar <- array(0, c(nv, H, nvar))
  for (h in seq_len(H)) {
    ih <- which(strata == h)
    if (!length(ih)) next
    evh <- ih[ev[ih]]
    vt <- sort(unique(y[evh, 2]))
    for (v in vt) {
      a <- match(v, times)
      atrisk <- ih[y[ih, 1] < v & y[ih, 2] >= v]
      dd <- evh[y[evh, 2] == v]
      d <- length(dd)
      S0 <- sum(risk[atrisk]); S0d <- sum(risk[dd])
      S1 <- if (nvar) colSums(x[atrisk, , drop = FALSE] * risk[atrisk]) else numeric(0)
      S1d <- if (nvar) colSums(x[dd, , drop = FALSE] * risk[dd]) else numeric(0)
      cj <- if (method == "efron") (seq_len(d) - 1) / d else rep(0, d)
      den <- S0 - cj * S0d
      dL0[a, h] <- sum(1 / den)
      dV0[a, h] <- sum(1 / den^2)
      S0mat[a, h] <- S0
      if (nvar) dXbar[a, h, ] <- colSums(outer(1 / den^2, rep(1, nvar)) *
                                          (outer(rep(1, d), S1) - outer(cj, S1d)))
    }
  }

  dA <- sweep(dL0[, nstrat, drop = FALSE], 2, rq, "*")
  D <- array(0, c(nv, ntr, ntr))
  for (q1 in seq_len(ntr)) for (q2 in seq_len(ntr))
    if (nstrat[q1] == nstrat[q2])
      D[, q1, q2] <- rq[q1] * rq[q2] * dV0[, nstrat[q1]]
  G <- array(0, c(nv, ntr, nvar))
  for (q in seq_len(ntr)) for (k in seq_len(nvar))
    G[, q, k] <- rq[q] * (z[q, k] * dL0[, nstrat[q]] - dXbar[, nstrat[q], k])

  # subject-level pieces for the robust covariance
  robust <- NULL
  if (is.null(id)) {
    dat <- tryCatch(eval(object$call$data, environment(formula(object))),
                    error = function(e) NULL)
    if (!is.null(dat) && !is.null(dat$id)) {
      id <- dat$id
      if (!is.null(object$na.action)) id <- id[-object$na.action]
    }
  }
  if (!is.null(id) && length(id) == n) {
    uid <- unique(id)
    idn <- match(id, uid)
    dfb <- if (nvar) rowsum(stats::residuals(object, type = "dfbeta"), idn, reorder = TRUE) else
      matrix(0, length(uid), 0)
    robust <- list(Tstart = y[, 1], Tstop = y[, 2], status = y[, 3],
                   stratum = strata, risk = risk, id = idn, ids = uid,
                   dfbeta = dfb, S0 = S0mat, dL0 = dL0)
  }
  list(times = times, dA = dA, D = D, G = G,
       vcov = if (nvar) object$var else matrix(0, 0, 0),
       stratum = nstrat, rq = rq, robust = robust, method = method)
}
