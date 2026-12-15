# probtrans() variances from msfit(..., increments = TRUE): covariates and expm

data(ebmt3)
ebmt3$age40 <- as.numeric(ebmt3$age == ">40")
tmat <- transMat(x = list(c(2, 3), c(3), c()), names = c("Tx", "PR", "RelDeath"))
ms <- msprep(time = c(NA, "prtime", "rfstime"), status = c(NA, "prstat", "rfsstat"),
             data = ebmt3, trans = tmat, keep = "age40")
ms <- expand.covs(ms, "age40")
nd <- data.frame(trans = 1:3, strata = 1:3, age40.1 = c(1, 0, 0),
                 age40.2 = c(0, 1, 0), age40.3 = c(0, 0, 1))
c1 <- coxph(Surv(Tstart, Tstop, status) ~ age40.1 + age40.2 + age40.3 + strata(trans),
            data = ms)
m1 <- msfit(c1, newdata = nd, trans = tmat, increments = TRUE)

for (meth in c("prodlim", "expm")) {
  # forward: same as the joint covariance of los_joint()
  pt <- probtrans(m1, predt = 100, method_pt = meth, covariance = TRUE)
  row <- max(which(pt[[1]]$time <= 2000))
  tt <- pt[[1]]$time[row]
  jt <- mstate:::los_joint(m1, from = 1:3, s = 100, tau = tt, method_pt = meth,
                           variance = "model")
  ip <- grep("^P", names(jt$est))
  expect_equal(unname(pt$varMatrix[, , row]), unname(jt$vcov[ip, ip]), tolerance = 1e-10)
  expect_equal(unname(unlist(pt[[1]][row, 5:7])),
               unname(sqrt(diag(jt$vcov))[ip][c(1, 4, 7)]), tolerance = 1e-10)
  # fixed horizon P(0, tt) agrees with forward from 0 at tt
  pf <- probtrans(m1, predt = tt, direction = "fixedhorizon", method_pt = meth,
                  covariance = TRUE)
  p0 <- probtrans(m1, predt = 0, method_pt = meth, covariance = TRUE)
  r0 <- which(p0[[1]]$time == tt)
  expect_equal(unname(pf$varMatrix[, , which(pf[[1]]$time == 0)[1]]),
               unname(p0$varMatrix[, , r0]), tolerance = 1e-10)
  # no warning about missing variances for expm
  expect_silent(probtrans(m1, predt = 100, method_pt = meth))
}

# without increments, probtrans() is unchanged (Aalen recursion)
m0 <- msfit(c1, newdata = nd, trans = tmat)
p_old <- probtrans(m0, predt = 100)
expect_true(all(c("se1", "se2", "se3") %in% names(p_old[[1]])))
