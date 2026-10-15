# GitHub issue #23 (and #8, same root cause): mssample() gave wildly
# different output for clock="forward" vs clock="reset" whenever
# history$time != 0, even for a single-transition model where gap time
# and clock time are the same thing. Root cause: in mssample1(), the
# "reset" branch's additive step double-counted history$time on top of a
# crsample() draw that was already left-truncated at that same point.
# https://github.com/hputter/mstate/issues/23
# https://github.com/hputter/mstate/issues/8
#
# history$time is read here as the gap-time already elapsed in the
# starting state when sampling begins (confirmed against the upstream
# issue threads; see the PATCH comment in R/mssample.R for the full
# investigation and why this reading was chosen over the alternative).

trans <- matrix(NA, 2, 2)
trans[1, 2] <- 1
Haz <- data.frame(time = 1:20, Haz = 0.1 * (1:20), trans = 1)
tvec <- 0:20

## For a single-transition model, truncating at t0 == tcond == history$time
## and then NOT re-adding history$time means clock="forward" and
## clock="reset" draw from the exact same conditional distribution for the
## first (only) transition -- not just statistically close, but identical
## given the same seed. True at history$time == 0 (where the old bug was
## invisible) and, critically, at a non-zero history$time (where it wasn't).
for (histime in c(0, 10)) {
  set.seed(42)
  res_fwd <- mssample(Haz, trans, history = list(state = 1, time = histime),
                       clock = "forward", tvec = tvec, M = 500)
  set.seed(42)
  res_reset <- mssample(Haz, trans, history = list(state = 1, time = histime),
                         clock = "reset", tvec = tvec, M = 500)
  expect_equal(res_fwd$pstate1, res_reset$pstate1)
}

## Issue #8's own reprex: a 3-state illness-death model, history$time=2,
## clock="reset". Before the fix, the minimum simulated Tstop/duration for
## the first transition was always >= history$time*2 (here >=4, due to the
## double-counting); after the fix it must be able to go down to just
## above history$time (here > 2), as the reporter expected.
trans8 <- matrix(c(NA, 1, 2, NA, NA, 3, NA, NA, NA), ncol = 3, byrow = TRUE)
Haz8 <- data.frame(
  time = rep(seq(0, 9.9, 0.1), 3), Haz = rep(seq(0, 0.99, 0.01), 3),
  trans = rep(c(1, 2, 3), each = 100)
)
set.seed(7)
alt <- mssample(
  Haz = Haz8, trans = trans8, history = list(time = 2, state = 1),
  clock = "reset", M = 500, output = "data"
)
minTstop <- min(alt$Tstop[alt$trans == 1])
expect_true(minTstop > 2 && minTstop < 4)
