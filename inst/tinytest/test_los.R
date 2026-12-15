# los(), transitions(), costs() and msfit(..., increments = TRUE)

data(ebmt3)
ebmt3$age40 <- as.numeric(ebmt3$age == ">40")
tmat <- transMat(x = list(c(2, 3), c(3), c()), names = c("Tx", "PR", "RelDeath"))
ms <- msprep(time = c(NA, "prtime", "rfstime"), status = c(NA, "prstat", "rfsstat"),
             data = ebmt3, trans = tmat, keep = "age40")
ms <- expand.covs(ms, "age40")
nd <- data.frame(trans = 1:3, strata = 1:3, age40.1 = c(1, 0, 0),
                 age40.2 = c(0, 1, 0), age40.3 = c(0, 0, 1))

c0 <- coxph(Surv(Tstart, Tstop, status) ~ strata(trans), data = ms)
c1 <- coxph(Surv(Tstart, Tstop, status) ~ age40.1 + age40.2 + age40.3 + strata(trans),
            data = ms)
msf0 <- msfit(c0, trans = tmat, increments = TRUE)
msf1 <- msfit(c1, newdata = nd, trans = tmat, increments = TRUE)

## ---- increments reproduce the cumulative hazards of msfit (Efron) ----
for (m in list(msf0, msf1)) {
  inc <- m$increments
  H <- apply(inc$dA, 2, cumsum)
  for (q in 1:3) {
    hq <- m$Haz[m$Haz$trans == q, ]
    expect_equal(hq$Haz[match(inc$times, hq$time)], H[, q], tolerance = 1e-10)
  }
}

## ---- P and L agree with probtrans() and ELOS() ----
s <- 100; tau <- 2000
st <- mstate:::los_setup(msf1)
n <- 2 * 3 + 3
for (meth in c("prodlim", "exp")) {
  Fm <- mstate:::los_chain(st, diag(n)[1:3, ], s, s, tau, 0, meth, FALSE)$F
  pt <- probtrans(msf1, predt = s, method_pt = meth, variance = FALSE)
  row <- max(which(pt[[1]]$time <= tau))
  for (g in 1:2)
    expect_equal(unname(Fm[g, 1:3]), unname(unlist(pt[[g]][row, 2:4])), tolerance = 1e-10)
  # balance: P - I = inflow - outflow
  E <- Fm[, 4:6]; P <- Fm[, 1:3]
  expect_equal(cbind(-E[, 1] - E[, 2], E[, 1] - E[, 3], E[, 2] + E[, 3]), P - diag(3),
               tolerance = 1e-10)
  # sojourn times add up to tau - s
  expect_equal(rowSums(Fm[, 7:9]), rep(tau - s, 3))
}
pt <- probtrans(msf1, predt = s, variance = FALSE)
L <- los(msf1, s = s, tau = tau, variance = "none")
expect_equal(L$estimate[L$from == "Tx"], unname(ELOS(pt, tau = tau)[1, ]), tolerance = 1e-8)

## ---- weights W by finite differences ----
for (meth in c("prodlim", "exp")) {
  ch <- mstate:::los_chain(st, diag(n)[1:3, ], s, s, tau, 0.001, meth, TRUE)
  ii <- which(st$inc$times > s)[c(3, 40)]
  for (i in ii) for (q in 1:3) {
    eps <- 1e-6
    st2 <- st; st2$inc$dA[i, q] <- st$inc$dA[i, q] + eps
    f2 <- mstate:::los_chain(st2, diag(n)[1:3, ], s, s, tau, 0.001, meth, FALSE)$F
    st2$inc$dA[i, q] <- st$inc$dA[i, q] - eps
    f1 <- mstate:::los_chain(st2, diag(n)[1:3, ], s, s, tau, 0.001, meth, FALSE)$F
    expect_equal(ch$W[(i - 1) * 3 + q, ], c(f2 - f1) / (2 * eps), tolerance = 1e-5)
  }
}

## ---- derivative with respect to beta ----
fb <- function(b) {
  cc <- coxph(Surv(Tstart, Tstop, status) ~ age40.1 + age40.2 + age40.3 + strata(trans),
              data = ms, init = b, control = coxph.control(iter.max = 0))
  m <- msfit(cc, newdata = nd, trans = tmat, increments = TRUE)
  los(m, from = 1, s = s, tau = tau, variance = "none", method_pt = "exp")$estimate
}
b0 <- coef(c1)
J <- sapply(seq_along(b0), function(k) {
  h <- 1e-5; b1 <- b2 <- b0; b1[k] <- b0[k] + h; b2[k] <- b0[k] - h
  (fb(b1) - fb(b2)) / (2 * h)
})
tg <- mstate:::los_targets(st, 1, s, s, tau, 0, NULL, "expm", TRUE)
A <- mstate:::los_select(1, n, 7:9)
Wv <- array(tg$W %*% A, c(3, length(st$inc$times), 3))
WG <- 0
for (v in seq_along(st$inc$times)) WG <- WG + t(Wv[, v, ]) %*% st$inc$G[v, , ]
expect_equal(WG, J, tolerance = 1e-5, check.attributes = FALSE)

## ---- model-based covariance without covariates: Aalen-type W'DW ----
# standard errors of P are close to, but not identical with, those of the
# Aalen recursion in probtrans (differences of about 1%)
c0b <- coxph(Surv(Tstart, Tstop, status) ~ strata(trans), data = ms, method = "breslow")
m0b <- msfit(c0b, trans = tmat, increments = TRUE)
stb <- mstate:::los_setup(m0b)
tg <- mstate:::los_targets(stb, 1, s, s, tau, 0, NULL, "prodlim", TRUE)
A <- mstate:::los_select(1, n, 1:3)
Cp <- mstate:::los_cov(stb, tg$W, A, "model")
ptb <- probtrans(m0b, predt = s)
row <- max(which(ptb[[1]]$time <= tau))
expect_equal(sqrt(diag(Cp)), unname(unlist(ptb[[1]][row, 5:7])), tolerance = 0.02)

## ---- costs are linear combinations; start distributions ----
cs <- c(Tx = 2, PR = 1, RelDeath = 0); ct <- c("PR->RelDeath" = 50)
co <- costs(msf1, state_costs = cs, transition_costs = ct, s = s, tau = tau)
L <- los(msf1, s = s, tau = tau); E <- transitions(msf1, s = s, tau = tau)
expect_equal(co$estimate[1], sum(L$estimate[1:3] * cs) + 50 * E$estimate[3])
co2 <- costs(msf1, state_costs = cs, s = s, tau = tau, start = c(0.3, 0.7, 0))
expect_equal(co2$estimate[3], 0.3 * co2$estimate[1] + 0.7 * co2$estimate[2])
# start = list(from, time = s) is the same as starting in that state
co3 <- costs(msf1, state_costs = cs, s = s, tau = tau, start = list(from = "Tx", time = s))
expect_equal(co3$estimate[3], co3$estimate[1])
expect_equal(co3$se[3], co3$se[1])
# discounting lowers the expected length of stay
Ld <- los(msf1, s = s, tau = tau, discount = 0.001, variance = "none")
expect_true(all(Ld$estimate <= L$estimate + 1e-10))
# without increments: estimates only
m_noinc <- msfit(c1, newdata = nd, trans = tmat)
L2 <- los(m_noinc, s = s, tau = tau)
expect_equal(L2$estimate, L$estimate, tolerance = 1e-10)
expect_null(L2$se)

## ---- joint covariance of P, E and L ----
jt <- mstate:::los_joint(msf1, from = 1, r = s, s = s, tau = tau, variance = "model")
Lm <- los(msf1, from = 1, s = s, tau = tau, variance = "model")
expect_equal(unname(jt$est[c("L[Tx,Tx]", "L[Tx,PR]", "L[Tx,RelDeath]")]), Lm$estimate)
expect_equal(unname(sqrt(diag(jt$vcov))[c("L[Tx,Tx]", "L[Tx,PR]", "L[Tx,RelDeath]")]), Lm$se)
# net flow into PR equals P[Tx,PR], also in variance
a <- setNames(numeric(length(jt$est)), names(jt$est))
a[c("E[Tx,Tx->PR]", "E[Tx,PR->RelDeath]")] <- c(1, -1)
b <- setNames(numeric(length(jt$est)), names(jt$est)); b["P[Tx,PR]"] <- 1
expect_equal(sum(a * jt$est), sum(b * jt$est), tolerance = 1e-10)
expect_equal(c(t(a) %*% jt$vcov %*% a), c(t(b) %*% jt$vcov %*% b), tolerance = 1e-8)

## ---- conditioning at r < s ----
r0 <- 50
Lr <- los(msf1, from = 1, r = r0, s = s, tau = tau, variance = "model")
Ls <- los(msf1, from = 1, s = s, tau = tau, start = list(from = 1, time = r0),
          variance = "model")
expect_equal(Lr$estimate, Ls$estimate[Ls$from == "start"])
expect_equal(Lr$se, Ls$se[Ls$from == "start"])
expect_equal(sum(Lr$estimate), tau - s) # all states, incl. absorbing
jt2 <- mstate:::los_joint(msf1, from = 1:2, r = r0, s = s, tau = tau, variance = "model")
Er <- transitions(msf1, from = 1:2, r = r0, s = s, tau = tau, variance = "model")
expect_equal(unname(sqrt(diag(jt2$vcov))[grep("^E", names(jt2$est))]),
             Er$se[order(rep(1:3, 2))], tolerance = 1e-10)
# "expm" and its alias "exp" agree; probtrans accepts "expm"
expect_equal(los(msf1, s = s, tau = tau, method_pt = "exp")$estimate,
             los(msf1, s = s, tau = tau, method_pt = "expm")$estimate)
expect_equal(probtrans(msf1, predt = s, method_pt = "expm", variance = FALSE)[[1]],
             probtrans(msf1, predt = s, method_pt = "exp", variance = FALSE)[[1]])

## ---- separate discount rates for time and transitions ----
dl <- list(los = 0.001, transitions = 0)
L1 <- los(msf1, s = s, tau = tau, discount = dl, variance = "model")
L2 <- los(msf1, s = s, tau = tau, discount = 0.001, variance = "model")
E1 <- transitions(msf1, s = s, tau = tau, discount = dl, variance = "model")
E2 <- transitions(msf1, s = s, tau = tau, discount = 0, variance = "model")
expect_equal(L1$estimate, L2$estimate); expect_equal(L1$se, L2$se)
expect_equal(E1$estimate, E2$estimate); expect_equal(E1$se, E2$se)
co <- costs(msf1, state_costs = cs, transition_costs = ct, s = s, tau = tau,
            discount = dl, variance = "model")
expect_equal(co$estimate[1], sum(L2$estimate[1:3] * cs) + 50 * E2$estimate[3])
jt3 <- mstate:::los_joint(msf1, from = 1, s = s, tau = tau, discount = dl, variance = "model")
a <- setNames(numeric(length(jt3$est)), names(jt3$est))
a[c("L[Tx,Tx]", "L[Tx,PR]", "E[Tx,PR->RelDeath]")] <- c(2, 1, 50)
expect_equal(sqrt(c(t(a) %*% jt3$vcov %*% a)), co$se[1], tolerance = 1e-10)
expect_error(los(msf1, s = s, tau = tau, discount = list(costs = 0.1)))
