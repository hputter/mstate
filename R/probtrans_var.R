#-------------------------------------------------------------------------------
# Delta-method covariance of vec(P) for probtrans(), from the hazard increments
# of msfit(..., increments = TRUE), for the product-limit and the
# matrix-exponential estimator, forward and fixed horizon.
#
# With E(v) = I + dA(v) (prodlim) or expm(dA(v)) (expm), and
# d vec(E) = Kf M d dA_q, Kf the Jacobian of the Frechet derivative of expm
# (identity for prodlim) and M the map from transition increments to vec(dA):
#   forward:      P <- P E,  V <- A1 V A1' + B D B',  J <- A1 J + B G,
#                 A1 = E' (x) I, B = (I (x) P) Kf M
#   fixed horizon: P <- E P, A1 = I (x) E, B = (P' (x) I) Kf M
# and Cov(vec P) = V + J vcov(beta) J'. V is the martingale part, J the
# derivative with respect to beta; increments of different event times are
# uncorrelated given beta, so the beta part is carried by J (see the note
# "Variance of the matrix-exponential estimator").
# (Theory and prototype: Theory thread of the project, pt_expm_var.R.)
#-------------------------------------------------------------------------------

# vec(L(A, E)) = Kf vec(E): upper-right block of expm([[I (x) A, I], [0, A' (x) I]])
pt_frechet_kron <- function(A) {
  S <- nrow(A); I <- diag(S); m <- S^2
  big <- matrix(0, 2 * m, 2 * m)
  big[1:m, 1:m] <- kronecker(I, A)
  big[1:m, m + 1:m] <- diag(m)
  big[m + 1:m, m + 1:m] <- kronecker(t(A), I)
  as.matrix(Matrix::expm(big))[1:m, m + 1:m]
}

# covariance matrices of vec(P) at the given row times
pt_var_increments <- function(object, predt, direction, method_pt, rowtimes) {
  inc <- object$increments; tmat <- object$trans
  S <- nrow(tmat); tr <- to.trans2(tmat); ntr <- nrow(tr)
  M <- matrix(0, S^2, ntr)
  for (q in seq_len(ntr)) {
    M[(tr$to[q] - 1) * S + tr$from[q], q] <- 1
    M[(tr$from[q] - 1) * S + tr$from[q], q] <- -1
  }
  p <- if (length(dim(inc$G)) == 3) dim(inc$G)[3] else 0
  IS <- diag(S)
  if (direction == "forward") {
    iv <- which(inc$times > predt)
  } else {
    iv <- rev(which(inc$times <= predt))
  }
  P <- IS; V <- matrix(0, S^2, S^2); J <- matrix(0, S^2, p)
  # covariance after processing all events up to (forward) or from (fixed
  # horizon) each row time
  nr <- length(rowtimes)
  out <- array(0, c(S^2, S^2, nr))
  ord <- if (direction == "forward") order(rowtimes) else order(rowtimes, decreasing = TRUE)
  k <- 1
  store <- function() {
    Vt <- V
    if (p) Vt <- Vt + J %*% inc$vcov %*% t(J)
    Vt
  }
  for (v in iv) {
    tv <- inc$times[v]
    # store rows that come before this event
    while (k <= nr && ((direction == "forward" && rowtimes[ord[k]] < tv) ||
                       (direction != "forward" && rowtimes[ord[k]] >= tv))) {
      out[, , ord[k]] <- store(); k <- k + 1
    }
    dA <- matrix(c(M %*% inc$dA[v, ]), S, S)
    if (method_pt == "prodlim") {
      E <- IS + dA; KM <- M
    } else {
      E <- as.matrix(Matrix::expm(dA)); KM <- pt_frechet_kron(dA) %*% M
    }
    Dv <- matrix(inc$D[v, , ], ntr, ntr)
    if (direction == "forward") {
      A1 <- kronecker(t(E), IS); B <- kronecker(IS, P) %*% KM
      P <- P %*% E
    } else {
      A1 <- kronecker(IS, E); B <- kronecker(t(P), IS) %*% KM
      P <- E %*% P
    }
    V <- A1 %*% V %*% t(A1) + B %*% Dv %*% t(B)
    if (p) J <- A1 %*% J + B %*% matrix(inc$G[v, , ], ntr, p)
  }
  while (k <= nr) { out[, , ord[k]] <- store(); k <- k + 1 }
  out
}
