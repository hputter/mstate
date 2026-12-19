# msboxes(): automatic box-and-arrow diagram of a multi-state model.
# Plots go to a null device; the checks are on the returned counts, layout,
# boxes, arrows and labels.

data(ebmt3)
data(ebmt4)
tmat3 <- trans.illdeath(names = c("Tx", "PR", "RelDeath"))
ms3 <- msprep(time = c(NA, "prtime", "rfstime"), status = c(NA, "prstat", "rfsstat"),
              data = ebmt3, trans = tmat3)
tmat4 <- transMat(x = list(c(2, 3, 5, 6), c(4, 5, 6), c(4, 5, 6), c(5, 6), c(), c()),
                  names = c("Tx", "Rec", "AE", "Rec+AE", "Rel", "Death"))
ms4 <- msprep(data = ebmt4, trans = tmat4, time = c(NA, "rec", "ae", "recae", "rel", "srv"),
              status = c(NA, "rec.s", "ae.s", "recae.s", "rel.s", "srv.s"))

pdf(NULL)

## ---- counts agree with events() ----
res <- msboxes(ms3)
freq <- events(ms3)$Frequencies
expect_equal(names(res), c("counts", "layout", "boxes", "arrows", "labels"))
expect_equal(res$counts$states$nstart, c(nrow(ebmt3), 0, 0))
expect_equal(res$counts$states$noevent, as.vector(freq[, "no event"]))
expect_equal(res$arrows$n, c(freq["Tx", "PR"], freq["Tx", "RelDeath"], freq["PR", "RelDeath"]))
expect_equal(res$labels$text, res$arrows$n)

## ---- situation at a time point ----
res365 <- msboxes(ms3, atTime = 365)
ms365 <- ms3[ms3$Tstart <= 365, ]
ms365$status[ms365$Tstop > 365] <- 0
ms365$Tstop[ms365$Tstop > 365] <- 365
freq365 <- events(ms365)$Frequencies
expect_equal(res365$arrows$n, c(freq365["Tx", "PR"], freq365["Tx", "RelDeath"],
                                freq365["PR", "RelDeath"]))
expect_equal(res365$arrows$n[1], sum(ms365$status[ms365$trans == 1]))
expect_equal(res365$counts$states$noevent, as.vector(freq365[, "no event"]))
expect_true(all(res365$arrows$n <= res$arrows$n))
expect_false(res365$counts$endfu)

## ---- layout: left to right in state order, absorbing states last ----
lay3 <- res$layout
expect_true(lay3$x[1] < lay3$x[2] && lay3$x[2] < lay3$x[3])
lay4 <- msboxes(ms4)$layout
expect_equal(lay4$x[lay4$name == "Rec"], lay4$x[lay4$name == "AE"]) # shared column
expect_equal(lay4$x[lay4$name == "Rel"], lay4$x[lay4$name == "Death"])
expect_true(all(lay4$x[1:4] < lay4$x[5]))
expect_true(length(unique(msboxes(ms4, share = FALSE)$layout$x)) == 5)
lay_o <- msboxes(ms4, share = FALSE, order = c("Tx", "AE", "Rec", "Rec+AE", "Rel", "Death"))$layout
expect_true(lay_o$x[lay_o$name == "AE"] < lay_o$x[lay_o$name == "Rec"])
# absorbing states stay in the last column whatever their position in 'order'
lay_a <- msboxes(ms3, order = c("Tx", "RelDeath", "PR"))$layout
expect_true(lay_a$x[3] > lay_a$x[2])

## ---- no arrow runs through a box it does not connect ----
through <- function(res) {
  b <- res$boxes
  any(sapply(seq_len(nrow(res$arrows)), function(r) {
    a <- res$arrows[r, ]
    s <- c(a$x0, a$y0, a$x1, a$y1)
    any(sapply(setdiff(seq_len(nrow(b)), c(a$from, a$to)), function(k)
      mstate:::seg_hits_box(s, b$x[k], b$y[k], b$w[k] / 2, b$h[k] / 2)))
  }))
}
expect_false(through(res))
expect_false(through(msboxes(ms4)))

## ---- rows and layout overrides ----
expect_equal(msboxes(ms3, rows = c(2, 1, 3))$layout$y, c(0, 2.6, -2.6))
lay <- lay4
lay$y[lay$name %in% c("Rel", "Death")] <- lay$y[lay$name %in% c("Death", "Rel")]
expect_equal(msboxes(ms4, layout = lay)$layout$y, lay$y)
expect_equal(msboxes(ms3, layout = res$layout)$boxes, res$boxes) # same plot when passed back

## ---- names, unused transitions ----
expect_equal(msboxes(ms3, names = c("A", "B", "C"))$boxes$name, c("A", "B", "C"))
ms_nopr <- ms3
ms_nopr$status[ms_nopr$trans == 3] <- 0
expect_equal(msboxes(ms_nopr)$arrows$lty, c(1, 1, 3))
expect_equal(nrow(msboxes(ms_nopr, show.unused = FALSE)$arrows), 2)

## ---- transitions in both directions are drawn side by side ----
tm <- transMat(list(c(2, 3), c(1, 3), c()), names = c("H", "I", "D"))
et <- data.frame(id = c(1, 1, 1, 2), entry = c(0, 1, 2, 0), exit = c(1, 2, 3, 2),
                 from = c(1, 2, 1, 1), to = c(2, 1, 3, 99))
ar <- msboxes(etm2msdata(et, tra = tm))$arrows
hi <- ar[ar$from == 1 & ar$to == 2, ]
ih <- ar[ar$from == 2 & ar$to == 1, ]
# parallel, opposite directions, and apart
expect_equal((hi$x1 - hi$x0) * (ih$y1 - ih$y0) - (hi$y1 - hi$y0) * (ih$x1 - ih$x0), 0,
             tolerance = 1e-8)
expect_true(abs(hi$y0 - ih$y1) > 0.1 || abs(hi$x0 - ih$x1) > 0.1)

## ---- labels do not overlap ----
lab <- msboxes(ms4)$labels
lab <- lab[!is.na(lab$text), ]
ov <- outer(seq_len(nrow(lab)), seq_len(nrow(lab)), function(i, j)
  i < j & abs(lab$x[i] - lab$x[j]) < (lab$w[i] + lab$w[j]) / 2 & abs(lab$y[i] - lab$y[j]) < lab$h[i])
expect_false(any(ov))

## ---- labels avoid other arrows where they can, and follow their arrow ----
hits <- function(res, r) {
  a <- res$arrows
  l <- res$labels[r, ]
  sum(sapply(setdiff(seq_len(nrow(a)), r), function(o)
    mstate:::seg_hits_label(c(a$x0[o], a$y0[o], a$x1[o], a$y1[o]),
                            l$x, l$y, l$angle, l$w / 2, l$h / 2)))
}
res4 <- msboxes(ms4)
r160 <- which(res4$arrows$from == 1 & res4$arrows$to == 6) # Tx -> Death
expect_equal(hits(res4, r160), 0)
# at least as few label/arrow crossings as at the arrow midpoints
mid <- res4
mid$labels$x <- (mid$arrows$x0 + mid$arrows$x1) / 2
mid$labels$y <- (mid$arrows$y0 + mid$arrows$y1) / 2
expect_true(sum(sapply(seq_len(nrow(res4$arrows)), hits, res = res4)) <=
              sum(sapply(seq_len(nrow(mid$arrows)), hits, res = mid)))
# rotated labels have the slope of their arrow (kept upright), else horizontal
ang <- atan2(res4$arrows$y1 - res4$arrows$y0, res4$arrows$x1 - res4$arrows$x0)
expect_equal(tan(res4$labels$angle), tan(ang), tolerance = 1e-8)
expect_true(all(abs(res4$labels$angle) <= pi / 2))
expect_true(all(msboxes(ms4, rotate.labels = FALSE)$labels$angle == 0))

## ---- a long title is shrunk to fit, not cut off ----
long <- paste(rep("a long title", 20), collapse = " ")
expect_silent(msboxes(ms3, title = long))

## ---- graphics settings are restored ----
op <- par(c("mar", "cex"))
msboxes(ms3, cex = 2)
expect_equal(par(c("mar", "cex")), op)

## ---- boxes placed by hand with boxes_layout() ----
bl <- boxes_layout(x = c(20, 80, 80), y = c(50, 80, 20), w = 30, h = 20)
expect_equal(bl$state, 1:3)
expect_equal(bl$x, c(20, 80, 80))
expect_equal(bl$y, c(50, 80, 20))
expect_true(all(bl$w == 30) && all(bl$h == 20))
expect_true(isTRUE(attr(bl, "fixed")))
expect_equal(boxes_layout(x = c(20, 80, 80), y = c(50, 80, 20), w = rep(30, 3), h = rep(20, 3)), bl)
# drawn at exactly the given positions and sizes, same counts as automatic
rb <- msboxes(ms3, layout = bl)
expect_equal(rb$boxes[, c("x", "y", "w", "h")], data.frame(x = c(20, 80, 80), y = c(50, 80, 20),
                                                           w = 30, h = 20))
expect_equal(rb$counts, res$counts)
expect_false(through(rb))
expect_true(isTRUE(attr(rb$layout, "fixed")))
expect_equal(msboxes(ms3, layout = rb$layout)$boxes, rb$boxes) # same plot when passed back
# matched to the states by name, whatever the order
bn <- boxes_layout(x = c(RelDeath = 80, PR = 80, Tx = 20), y = c(20, 80, 50), w = 30, h = 20)
expect_equal(msboxes(ms3, layout = bn)$boxes[, c("x", "y", "w", "h")],
             rb$boxes[, c("x", "y", "w", "h")])
# two-way arrows stay side by side with large boxes
blt <- boxes_layout(x = c(10, 90, 50), y = c(80, 80, 10), w = 20, h = 15)
art <- msboxes(etm2msdata(et, tra = tm), layout = blt)$arrows
hi2 <- art[art$from == 1 & art$to == 2, ]
ih2 <- art[art$from == 2 & art$to == 1, ]
expect_true(abs(hi2$y0 - ih2$y1) > 0.5)
# invalid input
expect_error(boxes_layout(), "missing")
expect_error(boxes_layout(x = 1:3, y = 1:2, w = 1, h = 1), "'y'")
expect_error(boxes_layout(x = 1:3, y = 1:3, w = 1:2, h = 1), "'w'")
expect_error(boxes_layout(x = c("a", "b"), y = 1:2, w = 1, h = 1), "'x'")
expect_error(boxes_layout(x = c(1, NA, 3), y = 1:3, w = 1, h = 1), "finite")
expect_error(boxes_layout(x = 1:3, y = 1:3, w = 1, h = -1), "positive")
expect_error(msboxes(ms3, layout = boxes_layout(x = c(A = 1, B = 2, C = 3), y = 1:3, w = 1, h = 1)),
             "each state exactly once")

## ---- a plain layout without a 'state' column ----
plain <- data.frame(x = c(20, 80, 80), y = c(50, 80, 20), w = 30, h = 20)
expect_silent(rp <- msboxes(ms3, layout = plain))
expect_equal(rp$layout$state, 1:3)

## ---- start and box.col ----
expect_equal(msboxes(ms3, start = "Tx")$counts$states$nstart, c(length(unique(ms3$id)), 0, 0))
expect_equal(msboxes(ms3, start = 2)$counts$states$nstart, c(0, length(unique(ms3$id)), 0))
expect_silent(msboxes(ms3, box.col = c("black", "red", "blue")))
expect_error(msboxes(ms3, start = "nope"), "one state")
expect_error(msboxes(ms3, box.col = c("red", "blue")), "box.col")

## ---- invalid input ----
expect_error(msboxes(as.data.frame(ms3)), "msdata")
expect_error(msboxes(ms3, names = c("A", "B")), "one element per state")
expect_error(msboxes(ms3, rows = c(1, 2)), "one element per state")
expect_error(msboxes(ms3, order = c(1, 1, 2)), "exactly once")
expect_error(msboxes(ms3, layout = res$layout[1:2, ]), "one row per state")
expect_error(msboxes(ms3, id = "pid"), "column 'pid' not found")
expect_error(msboxes(ms3, atTime = -1), "before the start of follow-up")
expect_error(msboxes(ms3, atTime = "1 year"), "one number")
expect_error(msboxes(ms3, atTime = c(1, 2)), "one number")
expect_silent(msboxes(ms3, atTime = 0))
expect_error(msboxes(ms3, cex = 0), "'cex' must be one positive number")
expect_error(msboxes(ms3, box.lwd = -1), "'box.lwd'")
expect_error(msboxes(ms3, arrow.length = NA), "'arrow.length'")
expect_error(msboxes(ms3, share = NA), "'share' must be TRUE or FALSE")
expect_error(msboxes(ms3, rotate.labels = "yes"), "'rotate.labels'")

dev.off()
