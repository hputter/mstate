# GitHub issue #39: msprep() silently drops a subject's remaining
# transitions once that subject is the only one left at risk. Root cause
# was a matrix-to-vector collapse (missing drop=FALSE) inside
# msprepEngine's recursive Recall() call.
# https://github.com/hputter/mstate/issues/39

data(ebmt4)
ebmt <- ebmt4

# Reproduce the reporter's scenario: add a 7th state ("Rel2") that only
# subject id==2 ever reaches, followed by one more transition (Rel2 ->
# Death) that only that same subject makes -- so by the time that last
# transition needs processing, id==2 is the sole remaining subject.
ebmt2 <- ebmt
ebmt2$srv.s <- ifelse(ebmt2$id == 2, 1, ifelse(ebmt2$rel.s == 1, 0, ebmt2$srv.s))
ebmt2$rel2 <- ifelse(ebmt2$id == 2, ebmt2$rel + 1, ebmt2$srv)
ebmt2$rel2.s <- ifelse(ebmt2$id == 2, 1, 0)

tmat3 <- transMat(
  x = list(c(2, 3, 5, 6), c(4, 5, 6), c(4, 5, 6), c(5, 6), c(6, 7), c(), c(6)),
  names = c("Tx", "Rec", "AE", "Rec+AE", "Rel", "Death", "Rel2")
)

ms2 <- suppressWarnings(msprep(
  data = ebmt2, trans = tmat3,
  time = c(NA, "rec", "ae", "recae", "rel", "srv", "rel2"),
  status = c(NA, "rec.s", "ae.s", "recae.s", "rel.s", "srv.s", "rel2.s")
))

## ---- the specific row that used to be silently dropped ----
row39 <- ms2[ms2$id == 2 & ms2$from == 7 & ms2$to == 6, ]

expect_equal(nrow(row39), 1)
expect_equal(row39$Tstart, 423)
expect_equal(row39$Tstop, 579)
expect_equal(row39$status, 1)

## subject 2 goes through 5 steps (4+3+2+2+1 reachable-state rows)
expect_equal(nrow(ms2[ms2$id == 2, ]), 12)

## ---- general regression guard against the whole bug class ----
## In an acyclic model, if a subject's very last processed round (rows
## sharing the maximum Tstart -- NOT Tstop, since a later round can have
## zero duration and tie on Tstop with an earlier one) contains an actual
## transition (status == 1), it must land in an absorbing state. A subject
## silently truncated mid-trajectory (like id==2 was, before the fix)
## fails this: their last recorded round is a real transition into a
## non-absorbing state with no further round at all (not even a
## censoring round). Ending in censoring instead is always fine,
## regardless of which state that leaves them in.
absorbing <- which(apply(!is.na(tmat3), 1, sum) == 0)
last_event_to <- sapply(split(ms2, ms2$id), function(d) {
  last_round <- d[d$Tstart == max(d$Tstart), ]
  ev <- last_round[last_round$status == 1, ]
  if (nrow(ev) == 0) return(NA) # subject's story ends in censoring -> fine
  ev$to[1]
})
last_event_to <- unlist(last_event_to[!is.na(last_event_to)])
expect_true(all(last_event_to %in% absorbing))
