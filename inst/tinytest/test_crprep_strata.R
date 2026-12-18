# crprep() with stratified censoring weights (strata=).
# Since the weights are evaluated at the event times of all strata, the rows of
# an individual with a competing event can extend beyond the last follow-up time
# in its own stratum. summary.survfit() then dropped those times (extend=FALSE),
# which gave either an error ("replacement has x rows, data has y") or, when the
# number of rows happened to be a multiple, silently recycled wrong weights.

## Reference: omega weights computed independently from a reverse Kaplan-Meier
## per stratum (censorings placed just after events at the same time; the curve
## is carried forward after its last time).
ref_weights <- function(w, d, time, status, cens, id, strata) {
  dd <- d[match(w[[id]], d[[id]]), ]
  out <- rep(1, nrow(w))
  for (s in unique(d[[strata]][!is.na(d[[strata]])])) {
    ds <- d[d[[strata]] %in% s, ]
    km <- survfit(Surv(ds[[time]] + 1e-8 * (ds[[status]] == cens),
                       ds[[status]] == cens) ~ 1, timefix = FALSE)
    G <- stepfun(km$time, c(1, km$surv))
    sel <- dd[[strata]] %in% s & w$Tstop > dd[[time]]   # rows after a competing event
    out[sel] <- G(w$Tstop[sel]) / G(dd[[time]][sel])
  }
  out
}

## Checks every weighted data set should pass
check_weights <- function(w, d, ...) {
  ok <- !is.na(w$weight.cens)
  expect_true(all(w$weight.cens[ok] > 0 & w$weight.cens[ok] <= 1))
  # non-increasing within individual and failcode
  incr <- tapply(w$weight.cens[ok], paste(w$failcode, w$patnr)[ok],
                 function(x) any(diff(x) > 1e-12))
  expect_false(any(incr))
  expect_equal(w$weight.cens[ok], ref_weights(w, d, ...)[ok], tolerance = 1e-6)
}

data(aidssi)

## 1. Original aidssi data: last SI event (WW) is after the end of follow-up in WM.
##    Used to stop with "replacement has 414 rows, data has 426".
w1 <- crprep("time", "cause", data = aidssi, trans = c("AIDS", "SI"),
             cens = "event-free", id = "patnr", strata = "ccr5")
check_weights(w1, aidssi, time = "time", status = "cause",
              cens = "event-free", id = "patnr", strata = "ccr5")

## 2. Modified data where the lengths divide (110 rows evaluated, 220 needed), so
##    the old code ran without error and recycled the weights silently.
lv <- levels(aidssi$cause); lv5 <- levels(aidssi$ccr5)
d2 <- subset(aidssi, !patnr %in% c(74, 100, 190, 243, 245, 308))
d2 <- rbind(d2,
  data.frame(patnr = 1001:1005, time = c(13.40, 13.42, 13.44, 13.46, 13.48),
             status = 1, cause = factor("AIDS", lv), ccr5 = factor("WM", lv5)),
  data.frame(patnr = 2001:2009, time = 14 + (1:9)/10,
             status = 2, cause = factor("SI", lv), ccr5 = factor("WW", lv5)))
w2 <- crprep("time", "cause", data = d2, trans = c("AIDS", "SI"),
             cens = "event-free", id = "patnr", strata = "ccr5")
check_weights(w2, d2, time = "time", status = "cause",
              cens = "event-free", id = "patnr", strata = "ccr5")
# WM's last observation (13.495) is a censoring, so WM individuals with an AIDS
# event leave the SI risk set before the later WW events
expect_true(all(w2$Tstop[w2$ccr5 %in% "WM" & w2$failcode == "SI"] <= 13.495))
# the weighted data set can be used directly in coxph
expect_silent(coxph(Surv(Tstart, Tstop, status == "SI") ~ ccr5, data = w2,
                    weights = weight.cens, subset = failcode == "SI", cluster = patnr))

## 3. Small data set with weights that can be checked by hand
toy <- data.frame(patnr = 1:10,
                  time = c(2, 3, 4, 5, 6,   1, 2.5, 3.5, 7, 10),
                  status = c(2, 1, 0, 1, 0,  2, 1, 0, 1, 1),
                  grp = rep(c("A", "B"), each = 5))
wt <- crprep("time", "status", data = toy, trans = 1, cens = 0,
             id = "patnr", strata = "grp")
# A: censored at 4 (3 at risk) and 6 (1 at risk): G = 2/3 after 4, 0 after 6
p1 <- wt[wt$patnr == 1, ]
expect_equal(p1$Tstart, c(0, 2, 3))
expect_equal(p1$Tstop, c(2, 3, 5))
expect_equal(p1$weight.cens, c(1, 1, 2/3))
# B: censored at 3.5 (3 at risk): G = 2/3 from 3.5 onwards, up to the last event
p6 <- wt[wt$patnr == 6, ]
expect_equal(p6$Tstart, c(0, 1, 3))
expect_equal(p6$Tstop, c(1, 3, 10))
expect_equal(p6$weight.cens, c(1, 1, 2/3))

## 4. Result does not depend on the order of the input rows
set.seed(1)
wt.shuffled <- crprep("time", "status", data = toy[sample(nrow(toy)), ], trans = 1,
                      cens = 0, id = "patnr", strata = "grp")
wt.shuffled <- wt.shuffled[order(wt.shuffled$patnr, wt.shuffled$Tstart), ]
expect_equivalent(wt.shuffled[, c("patnr", "Tstart", "Tstop", "weight.cens")],
                  wt[order(wt$patnr, wt$Tstart), c("patnr", "Tstart", "Tstop", "weight.cens")])
