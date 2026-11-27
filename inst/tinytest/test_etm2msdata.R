# etm2msdata() / msdata2etm(): conversion between msdata and etm formats.
# Covers the trans attribute of the result, a non-default id column with
# covariates, etm-style state names and censoring label, and models where
# every state has the same number of outgoing transitions (apply() used to
# simplify to a matrix there, silently producing wrong rows).

cols <- c("id", "from", "to", "trans", "Tstart", "Tstop", "status")

data(ebmt3)
tmat <- transMat(x = list(c(2, 3), c(3), c()), names = c("Tx", "PR", "RelDeath"))
ms <- msprep(
  time = c(NA, "prtime", "rfstime"), status = c(NA, "prstat", "rfsstat"),
  data = ebmt3, trans = tmat, keep = c("age", "dissub")
)
ms_sorted <- as.data.frame(ms)[order(ms$id, ms$Tstart, ms$to), ]

## ---- round trip msdata -> etm -> msdata, with covariates ----
et <- msdata2etm(ms, id = "id", covs = "age")
back <- etm2msdata(et, id = "id", tra = trans2tra(tmat), covs = "age")
expect_equal(as.data.frame(back)[, c(cols, "age")], ms_sorted[, c(cols, "age")],
             check.attributes = FALSE)

## ---- result is a proper msdata object ----
expect_inherits(back, "msdata")
expect_true(is.matrix(attr(back, "trans")))
expect_equal(attr(back, "trans"), tmat, check.attributes = FALSE)
expect_equal(dimnames(attr(back, "trans")), dimnames(tmat))
expect_silent(events(back))

## ---- default msdata2etm output is unchanged: state numbers, censoring 99 ----
et0 <- msdata2etm(ms, id = "id")
expect_equal(names(et0), c("id", "entry", "exit", "from", "to"))
expect_true(is.numeric(et0$from))
expect_true(all(et0$to %in% c(2, 3, 99)))
expect_equal(et0[1:2, "to"], c(2, 99)) # subject 1: Tx -> PR, then censored

## ---- id column with a name other than "id", with covariates ----
ms2 <- ms
names(ms2)[names(ms2) == "id"] <- "pid"
et2 <- msdata2etm(ms2, id = "pid", covs = "age")
expect_equal(et2, et)

et_pid <- et
names(et_pid)[names(et_pid) == "id"] <- "pid"
back2 <- etm2msdata(et_pid, id = "pid", tra = trans2tra(tmat), covs = "age")
expect_equal(as.data.frame(back2)[, c(cols, "age")], as.data.frame(back)[, c(cols, "age")],
             check.attributes = FALSE)

## ---- etm-style state names and censoring label ----
etn <- msdata2etm(ms, id = "id", state.names = TRUE, cens = "cens")
expect_true(all(etn$from %in% c("Tx", "PR")))
expect_true(all(etn$to %in% c("PR", "RelDeath", "cens")))
backn <- etm2msdata(etn, id = "id", tra = trans2tra(tmat))
expect_equal(as.data.frame(backn)[, cols], as.data.frame(back)[, cols],
             check.attributes = FALSE)

## ---- every state has the same number of outgoing transitions ----
tmatF <- transMat(x = list(c(2, 3), c(1, 3), c(1, 2)))
etF <- data.frame(id = 1, entry = c(0, 2, 4), exit = c(2, 4, 6),
                  from = c(1, 2, 3), to = c(2, 3, 99))
msF <- etm2msdata(etF, id = "id", tra = trans2tra(tmatF))
expect_equal(msF$from, c(1, 1, 2, 2, 3, 3))
expect_equal(msF$to, c(2, 3, 1, 3, 1, 2))
expect_equal(msF$trans, 1:6)
expect_equal(msF$status, c(1, 0, 0, 1, 0, 0))

## ---- tra may also be given as an mstate transition matrix ----
back_tmat <- etm2msdata(et, id = "id", tra = tmat, covs = "age")
expect_equal(as.data.frame(back_tmat), as.data.frame(back), check.attributes = FALSE)
expect_equal(attr(back_tmat, "trans"), tmat)

## an mstate matrix keeps its own transition numbering
tmat_rev <- tmat
tmat_rev[!is.na(tmat)] <- 3:1
expect_equal(sort(unique(etm2msdata(et, id = "id", tra = tmat_rev)$trans)), 1:3)
expect_equal(unique(etm2msdata(et, id = "id", tra = tmat_rev)$trans[1:2]), c(3, 2))

## ---- invalid input ----
expect_error(etm2msdata(et, id = "id", tra = tmat[1:2, ]), "square")
expect_error(etm2msdata(et, id = "id", tra = matrix("a", 3, 3)), "logical")
expect_error(etm2msdata(data.frame(id = 1, entry = 0, exit = 1, from = "X", to = "PR"),
                        id = "id", tra = trans2tra(tmat)),
             "not found")
expect_error(etm2msdata(data.frame(id = 1, entry = 0, exit = 1, from = 3, to = 99),
                        id = "id", tra = trans2tra(tmat)),
             "absorbing")
