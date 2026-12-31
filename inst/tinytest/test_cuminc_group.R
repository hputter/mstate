# Rows of a later group were dropped when its Surv equalled that of an earlier
# group, which happens in groups of the same size
d <- data.frame(
  time = c(1:10, 1:10 + 0.5),
  status = c(1, 2, 1, 2, 1, 1, 2, 1, 2, 0, 2, 2, 2, 1, 1, 2, 1, 2, 1, 0),
  arm = rep(c("A", "B"), each = 10)
)
ci <- Cuminc("time", "status", data = d, group = "arm")
for (arm in c("A", "B")) {
  sep <- Cuminc("time", "status", data = d[d$arm == arm, ])
  expect_equivalent(as.data.frame(ci[ci$group == arm, -1]), as.data.frame(sep))
}
# No censoring before t = 9: the cumulative incidences are simple proportions
expect_equal(ci$CI.1[ci$group == "B"], c(0, 0, 0, 1, 2, 2, 3, 3, 4) / 10)
expect_equal(ci$CI.2[ci$group == "B"], c(1, 2, 3, 3, 3, 4, 4, 5, 5) / 10)
