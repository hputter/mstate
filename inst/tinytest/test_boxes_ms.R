# boxes_ms(): box-and-arrow diagram of a multi-state model with counts.
# Plots go to a null device; the checks are on the returned box and arrow
# data frames.

tmat <- trans.illdeath(names = c("Tx", "PR", "RelDeath"))
data(ebmt3)
msbmt <- msprep(time = c(NA, "prtime", "rfstime"), status = c(NA, "prstat", "rfsstat"),
                data = ebmt3, trans = tmat)
freq <- events(msbmt)$Frequencies
pos <- list(xleft = c(5, 65, 65), ytop = c(60, 90, 30), box.width = 30, box.height = 20)
bx <- function(...) do.call(boxes_ms, c(list(msbmt), pos, list(...)))

pdf(NULL)

## ---- counts at the end of follow-up ----
res <- bx(return_df = TRUE)
expect_equal(names(res), c("boxes", "arrows"))
expect_equal(res$boxes$nstart, c(nrow(ebmt3), 0, 0))
expect_equal(res$boxes$noevent, as.vector(freq[, "no event"]))
expect_equal(res$arrows$text, c(freq["Tx", "PR"], freq["Tx", "RelDeath"], freq["PR", "RelDeath"]))
expect_equal(res$arrows$lty, c(1, 1, 1))

## ---- box geometry from box.width / box.height or from corners ----
expect_equal(res$boxes$xright, c(35, 95, 95))
expect_equal(res$boxes$ybottom, c(40, 70, 10))
res2 <- boxes_ms(msbmt, xleft = c(5, 65, 65), ytop = c(60, 90, 30),
                 xright = c(35, 95, 95), ybottom = c(40, 70, 10), return_df = TRUE)
expect_equal(res2$boxes, res$boxes)

## ---- situation at a time point ----
res365 <- bx(atTime = 365, return_df = TRUE)
ms365 <- msbmt[msbmt$Tstart <= 365, ]
ms365$status[ms365$Tstop > 365] <- 0
expect_equal(res365$arrows$text[1], sum(ms365$status[ms365$trans == 1]))
expect_true(all(res365$arrows$text <= res$arrows$text))

## ---- starting state: default counts first rows; 'start' puts everyone there ----
expect_equal(bx(start = "Tx", return_df = TRUE)$boxes$nstart, c(nrow(ebmt3), 0, 0))
expect_equal(bx(start = 2, return_df = TRUE)$boxes$nstart, c(0, nrow(ebmt3), 0))

## ---- names ----
expect_equal(bx(names = c("A", "B", "C"), return_df = TRUE)$boxes$name, c("A", "B", "C"))
expect_equal(bx(replace_old = "Rel", replace_new = "Relapse/", return_df = TRUE)$boxes$name,
             c("Tx", "PR", "Relapse/Death"))

## ---- unobserved transitions: dotted, or dropped with show.unused = FALSE ----
ms_nopr <- msbmt
ms_nopr$status[ms_nopr$trans == 3] <- 0
res_u <- boxes_ms(ms_nopr, xleft = pos$xleft, ytop = pos$ytop, box.width = 30,
                  box.height = 20, return_df = TRUE)
expect_equal(res_u$arrows$lty, c(1, 1, 3))
expect_true(is.na(res_u$arrows$text[3]))
res_h <- boxes_ms(ms_nopr, xleft = pos$xleft, ytop = pos$ytop, box.width = 30,
                  box.height = 20, show.unused = FALSE, return_df = TRUE)
expect_equal(nrow(res_h$arrows), 2)
expect_equal(rownames(res_h$boxes), c("Tx", "PR", "RelDeath"))

## ---- transitions in both directions are drawn side by side ----
tm <- transMat(list(c(2, 3), c(1, 3), c()), names = c("H", "I", "D"))
et <- data.frame(id = c(1, 1, 1, 2), entry = c(0, 1, 2, 0), exit = c(1, 2, 3, 2),
                 from = c(1, 2, 1, 1), to = c(2, 1, 3, 99))
ms_rev <- etm2msdata(et, tra = tm)
## H and I side by side: horizontal arrows, shifted apart vertically
ar <- boxes_ms(ms_rev, xleft = c(10, 60, 35), ytop = c(85, 85, 30), box.width = 30,
               box.height = 20, return_df = TRUE)$arrows
hi <- ar[ar$from == "H" & ar$to == "I", ]
ih <- ar[ar$from == "I" & ar$to == "H", ]
expect_equal(hi$y0, hi$y1)
expect_true(hi$y0 != ih$y0)
## H above I: vertical arrows, shifted apart horizontally
ar <- boxes_ms(ms_rev, xleft = c(10, 10, 60), ytop = c(90, 40, 65), box.width = 30,
               box.height = 20, return_df = TRUE)$arrows
hi <- ar[ar$from == "H" & ar$to == "I", ]
ih <- ar[ar$from == "I" & ar$to == "H", ]
expect_equal(hi$x0, hi$x1)
expect_true(hi$x0 != ih$x0)

## ---- graphics settings are restored ----
op <- par(c("mar", "cex"))
bx(cex = 2, margins = c(1, 1, 1, 1))
expect_equal(par(c("mar", "cex")), op)

## ---- invalid input ----
expect_error(boxes_ms(as.data.frame(msbmt), xleft = pos$xleft, ytop = pos$ytop), "msdata")
expect_error(boxes_ms(msbmt, xleft = 1:2, ytop = 1:2), "one element per state")
expect_error(boxes_ms(msbmt, xleft = pos$xleft, ytop = pos$ytop), "box.width")

dev.off()
