# GitHub issue #43: mssample() failed with "incorrect number of
# probabilities" when a subject was in a transient state at the last time
# point of the hazards, since crsample() then had no time points left to
# sample from. The subject should stay in that state, until censoring if
# there is any.
# https://github.com/hputter/mstate/issues/43

tmat <- transMat(list(c(2, 3), c(3), c()), names = c("healthy", "ill", "dead"))
tt <- seq(0.5, 5, by = 0.5)
Haz <- rbind(
  data.frame(time = tt, Haz = 0.4 * tt, trans = 1),
  data.frame(time = tt, Haz = 0.1 * tt, trans = 2),
  data.frame(time = tt, Haz = 0.2 * tt, trans = 3)
)

## Starting at the last time point: no further transitions, from states with
## one (ill) or several (healthy) outgoing transitions
for (clock in c("forward", "reset")) {
  for (state in 1:2) {
    res <- mssample(Haz, tmat, history = list(state = state, time = 5),
                    clock = clock, M = 1, output = "data")
    expect_equal(nrow(res), sum(!is.na(tmat[state, ])))
    expect_true(all(res$from == state))
    expect_true(all(res$Tstart == 5))
    expect_true(all(res$Tstop == Inf))
    expect_true(all(res$status == 0))
  }
}

## Entering the transient state at the last time point during simulation
set.seed(1)
res <- mssample(Haz, tmat, history = list(state = 1, time = 0),
                clock = "forward", M = 500, output = "data")
late <- res[res$from == 2 & res$Tstart == 5, ]
expect_true(nrow(late) > 0) # otherwise this does not test anything
expect_true(all(late$Tstop == Inf))
expect_true(all(late$status == 0))

## With censoring, follow-up ends at the censoring time instead of at Inf
cens <- data.frame(time = 6, surv = 0, Haz = 1)
res <- mssample(Haz, tmat, history = list(state = 2, time = 5),
                clock = "forward", M = 1, output = "data", cens = cens)
expect_equal(res$Tstop, 6)
expect_equal(res$status, 0)
