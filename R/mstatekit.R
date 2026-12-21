# Box-and-arrow diagrams of multi-state models: msboxes() and boxes_layout().
#
# msboxes() counts the transitions (msboxes_counts), finds a layout
# (msboxes_layout, or one given by the user), sizes the text and boxes, draws
# the boxes and the arrows (msboxes_arrows), and places the counts on the
# arrows (msboxes_labels). The exported functions come first, then the
# drawing helpers, then counting, layout, arrows and labels.



#' Box-and-arrow diagram of a multi-state model
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Draws one box per state and one arrow per possible transition, with the
#' observed numbers. The boxes are placed automatically, or by hand with
#' \code{\link{boxes_layout}}. The layout search and the arguments may still
#' change.
#'
#' @details
#' Each arrow shows the number of observed transitions; transitions never
#' observed are dotted. Each box shows the number of subjects starting in the
#' state (bottom left) and the number with no further event (bottom right), at
#' the end of follow-up or at \code{atTime}.
#'
#' Automatic layout: states go from left to right in the order of the
#' transition matrix (or \code{order}), absorbing states in the last column.
#' The heights are chosen to avoid arrows through boxes and crossing arrows.
#' Each count is placed where it is clear of other arrows.
#'
#' To adjust a layout, edit the \code{layout} element of the result and pass
#' it back. A layout from \code{\link{boxes_layout}} is drawn at exactly the
#' given positions and sizes.
#'
#' The diagram is based on the box diagram script by Eva A. S. Koster.
#'
#' @param ms_data An \code{"msdata"} object, as made by \code{\link{msprep}}
#' @param atTime Time point to show; \code{NA} (default) is the end of
#' follow-up
#' @param order Left-to-right order of the states (numbers or names)
#' @param rows Vertical position per state (1 = top, 2 = middle, 3 = bottom),
#' instead of the search
#' @param layout A layout from \code{\link{boxes_layout}}, or a data frame
#' with columns \code{x}, \code{y}, \code{w}, \code{h} (and optionally
#' \code{state}) such as the \code{layout} element of the result. Overrides
#' \code{order}, \code{rows} and \code{share}
#' @param share If \code{TRUE}, consecutive states without a transition
#' between them may share a column
#' @param names Names shown in the boxes
#' @param title Plot title; by default it describes the time point
#' @param show.unused If \code{FALSE}, transitions never observed are not drawn
#' @param cex Text size; text shrinks if needed to fit the boxes
#' @param box.lwd Line width of the boxes
#' @param arrow.length Length of the arrow heads, in cm
#' @param rotate.labels If \code{TRUE}, counts follow the direction of their
#' arrow
#' @param id Name of the subject id column
#' @param start Count all subjects as starting in this state (number or name)
#' @param box.col Colour of the box borders (one, or one per state)
#' @return Invisibly, a list with \code{counts}, \code{layout} (can be edited
#' and passed back), \code{boxes}, \code{arrows} and \code{labels}.
#' @seealso \code{\link{boxes_layout}}, \code{\link{events}}
#' @keywords hplot
#' @examples
#' tmat <- trans.illdeath(names=c("Tx","PR","RelDeath"))
#' data(ebmt3)
#' msbmt <- msprep(time=c(NA,"prtime","rfstime"), status=c(NA,"prstat","rfsstat"),
#'                 data=ebmt3, trans=tmat)
#' msboxes(msbmt)
#' msboxes(msbmt, atTime=365)    # after one year (time in days)
#'
#' # adjust the automatic layout: put PR at the bottom
#' res <- msboxes(msbmt)
#' lay <- res$layout
#' lay$y[lay$name == "PR"] <- -lay$y[lay$name == "PR"]
#' msboxes(msbmt, layout=lay)
#'
#' # boxes placed by hand
#' msboxes(msbmt, layout=boxes_layout(x=c(20, 80, 80), y=c(50, 80, 20), w=30, h=20))
#'
#' @importFrom graphics par plot.new plot.window polygon rect segments strheight strwidth text title
#' @export
#' @md
msboxes <- function(ms_data, atTime = NA, order = NULL, rows = NULL, layout = NULL,
                    share = TRUE, names = NULL, title = NULL, show.unused = TRUE,
                    cex = 1, box.lwd = 2, arrow.length = 0.25, rotate.labels = TRUE,
                    id = "id", start = NULL, box.col = "black")
{
  # check the input
  if (!inherits(ms_data, "msdata"))
    stop("'ms_data' must be an object of class \"msdata\"")
  tmat <- attr(ms_data, "trans")
  K <- nrow(tmat)
  if (!id %in% colnames(ms_data))
    stop("column '", id, "' not found in 'ms_data'")
  if (length(atTime) != 1 || !(is.na(atTime) || is.numeric(atTime)))
    stop("'atTime' must be one number, or NA for the end of follow-up")
  if (!is.na(atTime) && atTime < min(ms_data$Tstart))
    stop("'atTime' is before the start of follow-up (", min(ms_data$Tstart), ")")
  for (arg in c("cex", "box.lwd", "arrow.length")) {
    v <- get(arg)
    if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v <= 0)
      stop("'", arg, "' must be one positive number")
  }
  for (arg in c("share", "show.unused", "rotate.labels")) {
    v <- get(arg)
    if (!is.logical(v) || length(v) != 1 || is.na(v))
      stop("'", arg, "' must be TRUE or FALSE")
  }
  if (!is.null(names) && length(names) != K)
    stop("'names' must have one element per state (", K, ")")
  if (!is.null(rows) && (length(rows) != K || !all(rows %in% 1:3)))
    stop("'rows' must have one element per state (", K, "), each 1, 2 or 3")
  if (!length(box.col) %in% c(1, K))
    stop("'box.col' must have one element, or one per state (", K, ")")
  box.col <- rep_len(box.col, K)

  # counts and layout
  counts <- msboxes_counts(ms_data, atTime, id, start)
  # a layout from boxes_layout() is drawn at exactly the given sizes
  fixed <- isTRUE(attr(layout, "fixed"))
  if (is.null(layout)) {
    layout <- msboxes_layout(tmat, order, rows, share = share)
  } else {
    layout <- msboxes_check_layout(layout, rownames(tmat))
  }
  if (is.null(layout$name)) layout$name <- counts$states$name
  if (!is.null(names)) layout$name <- names
  trans <- counts$trans
  if (!show.unused) trans <- trans[trans$n > 0, ]

  # draw: window and title, text and box sizes, boxes, arrows, counts
  op <- par(c("mar", "cex"))
  on.exit(par(op))
  par(mar = c(0.5, 0.5, 2, 0.5))
  plot.new()
  boxes <- msboxes_window(layout, fixed)
  msboxes_title(title, counts$endfu, atTime)
  txt <- msboxes_text(boxes, counts$states, cex)
  if (fixed) {
    # boxes keep their size; spacing of two-way arrows follows the text size
    arrows <- msboxes_arrows(boxes, trans, offset = 0.5 * txt$lineh, gap = 0.25 * txt$lineh)
  } else {
    boxes$w <- txt$w
    boxes$h <- txt$h
    arrows <- msboxes_arrows(boxes, trans)
  }
  msboxes_draw_boxes(boxes, counts$states, txt, box.lwd, box.col)
  for (r in seq_len(nrow(arrows))) {
    a <- arrows[r, ]
    draw_arrow(a$x0, a$y0, a$x1, a$y1, length = arrow.length, lwd = 1.3, lty = a$lty)
  }
  labels <- msboxes_labels(arrows, boxes, txt$cex, rotate = rotate.labels)
  msboxes_draw_labels(labels, txt$cex)

  if (fixed) attr(layout, "fixed") <- TRUE
  invisible(list(counts = counts, layout = layout, boxes = boxes,
                 arrows = arrows, labels = labels))
}

#' Boxes placed by hand, for msboxes()
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Makes a layout for \code{\link{msboxes}} from box positions given by hand.
#' The boxes are drawn at exactly these positions and sizes.
#'
#' @details
#' \code{x} and \code{y} are the box centres, \code{w} and \code{h} the box
#' sizes. Any units can be used; y increases upwards. Boxes are matched to
#' the states by name if \code{x} has names, otherwise in the order of the
#' transition matrix.
#'
#' Based on the box diagram script by Eva A. S. Koster.
#'
#' @param x,y Centre of each box (one value per state)
#' @param w,h Width and height of the boxes (one value, or one per state)
#' @return A data frame with columns \code{state}, \code{x}, \code{y},
#' \code{w}, \code{h}, for the \code{layout} argument of \code{\link{msboxes}}.
#' @seealso \code{\link{msboxes}}
#' @keywords hplot
#' @examples
#' tmat <- trans.illdeath(names=c("Tx","PR","RelDeath"))
#' data(ebmt3)
#' msbmt <- msprep(time=c(NA,"prtime","rfstime"), status=c(NA,"prstat","rfsstat"),
#'                 data=ebmt3, trans=tmat)
#' # three 30 x 20 boxes on a 0-100 canvas
#' lay <- boxes_layout(x=c(20, 80, 80), y=c(50, 80, 20), w=30, h=20)
#' msboxes(msbmt, layout=lay)
#' # the same, matched to the states by name
#' lay <- boxes_layout(x=c(RelDeath=80, PR=80, Tx=20), y=c(20, 80, 50), w=30, h=20)
#' msboxes(msbmt, layout=lay)
#'
#' @export
#' @md
boxes_layout <- function(x, y, w, h)
{
  K <- length(x)
  num <- function(v, what, k) {
    if (!is.numeric(v) || !length(v) %in% k)
      stop("'", what, "' must be numeric, with ",
           if (length(k) == 1) "one element per box (" else "one element or one per box (",
           K, ")")
    rep_len(unname(v), K)
  }
  nm <- names(x)
  x <- num(x, "x", K)
  y <- num(y, "y", K)
  w <- num(w, "w", c(1, K))
  h <- num(h, "h", c(1, K))
  if (any(!is.finite(c(x, y, w, h)))) stop("box coordinates must be finite numbers")
  if (any(w <= 0) || any(h <= 0)) stop("boxes must have a positive width and height")
  lay <- data.frame(state = if (is.null(nm)) seq_len(K) else nm, x = x, y = y, w = w, h = h)
  attr(lay, "fixed") <- TRUE
  lay
}

# Check a layout passed to msboxes() and put its rows in the order of the
# states. The optional column 'state' (numbers or names) says which row is
# which state; without it, rows are taken in the order of the states.
msboxes_check_layout <- function(layout, states)
{
  K <- length(states)
  if (!is.data.frame(layout) || nrow(layout) != K ||
      !all(c("x", "y", "w", "h") %in% colnames(layout)))
    stop("'layout' must have one row per state (", K, ") and columns x, y, w and h")
  layout <- as.data.frame(layout)
  if (is.null(layout$state)) layout$state <- seq_len(K)
  idx <- if (is.numeric(layout$state)) layout$state else match(as.character(layout$state), states)
  if (anyNA(idx) || anyDuplicated(idx) || !setequal(idx, seq_len(K)))
    stop("'state' in 'layout' must contain each state exactly once, as number or name")
  layout <- layout[order(idx), , drop = FALSE]
  layout$state <- seq_len(K)
  rownames(layout) <- NULL
  layout
}

## ---- drawing helpers for msboxes() ----

# Set up the plot window around the boxes (aspect ratio 1). An automatic
# layout that is narrower than the plot is spread out horizontally (at most
# twice as wide); a layout from boxes_layout() is drawn as given.
msboxes_window <- function(boxes, fixed)
{
  W <- diff(range(boxes$x)) + max(boxes$w)
  H <- diff(range(boxes$y)) + max(boxes$h)
  pin <- par("pin")
  if (!fixed && W / H < pin[1] / pin[2] && diff(range(boxes$x)) > 0) {
    stretch <- min(2, (pin[1] / pin[2] * H - max(boxes$w)) / diff(range(boxes$x)))
    if (stretch > 1) boxes$x <- boxes$x * stretch
  }
  pad <- if (fixed) 0.02 * max(W, H) else 0.4
  plot.window(xlim = range(boxes$x - boxes$w / 2, boxes$x + boxes$w / 2) + c(-pad, pad),
              ylim = range(boxes$y - boxes$h / 2, boxes$y + boxes$h / 2) + c(-pad, pad),
              asp = 1)
  boxes
}

# Title, made smaller if it is wider than the figure.
msboxes_title <- function(title, endfu, atTime)
{
  if (is.null(title))
    title <- if (endfu) "status at end of follow-up" else paste("status at time", atTime)
  cex.main <- par("cex.main")
  tw <- strwidth(title, units = "inches", cex = cex.main, font = par("font.main"))
  if (tw > 0.95 * par("fin")[1]) cex.main <- cex.main * 0.95 * par("fin")[1] / tw
  graphics::title(main = title, cex.main = cex.main)
}

# Text size and the box size the text needs: the name on the first line, the
# two counts on the second. If the boxes in the layout are smaller than that,
# all text shrinks by the same factor. Returns the text size (cex), the line
# height (lineh) and the box width and height for that text (w, h).
msboxes_text <- function(boxes, states, cex)
{
  needw <- max(strwidth(boxes$name, cex = cex),
               strwidth(states$nstart, cex = cex) + strwidth(states$noevent, cex = cex) +
                 strwidth("        ", cex = cex)) + strwidth("    ", cex = cex)
  lineh <- strheight("Xg", cex = cex) * 1.6
  needh <- 2.6 * lineh
  shrink <- min(1, min(boxes$w) / needw, min(boxes$h) / needh)
  list(cex = cex * shrink, lineh = lineh * shrink, w = needw * shrink, h = needh * shrink)
}

# Boxes with the state name on top, the number starting there bottom left
# and the number with no further event bottom right.
msboxes_draw_boxes <- function(boxes, states, txt, box.lwd, box.col)
{
  inset <- strwidth("  ", cex = txt$cex)
  for (i in seq_len(nrow(boxes))) {
    b <- boxes[i, ]
    top <- b$y + b$h / 2
    bottom <- b$y - b$h / 2 + 0.3 * txt$lineh
    rect(b$x - b$w / 2, b$y - b$h / 2, b$x + b$w / 2, top, lwd = box.lwd,
         border = box.col[i])
    text(b$x, top - 0.3 * txt$lineh, b$name, adj = c(0.5, 1), cex = txt$cex, font = 2)
    text(b$x - b$w / 2 + inset, bottom, states$nstart[i], adj = c(0, 0), cex = txt$cex)
    text(b$x + b$w / 2 - inset, bottom, states$noevent[i], adj = c(1, 0), cex = txt$cex)
  }
}

# Counts on the arrows, each on a white background turned with the label,
# so that it only interrupts its own arrow.
msboxes_draw_labels <- function(labels, cex)
{
  for (r in which(!is.na(labels$text))) {
    l <- labels[r, ]
    hw <- l$w / 2
    hh <- l$h / 2.4
    cx <- c(-hw, hw, hw, -hw)
    cy <- c(-hh, -hh, hh, hh)
    polygon(l$x + cx * cos(l$angle) - cy * sin(l$angle),
            l$y + cx * sin(l$angle) + cy * cos(l$angle), col = "white", border = NA)
    text(l$x, l$y, l$text, cex = cex, srt = l$angle * 180 / pi)
  }
}

# Draw a line with a filled triangular head at (x1, y1); length is the
# length of the head in cm, independent of the aspect ratio of the plot.
#' @importFrom graphics grconvertX grconvertY polygon segments
#' @noRd
draw_arrow <- function(x0, y0, x1, y1, length, lwd = 1, head.lwd = 1, lty = 1,
                       col = "black")
{
  segments(x0, y0, x1, y1, lwd = lwd, lty = lty, col = col)
  xi <- grconvertX(c(x0, x1), "user", "inches")
  yi <- grconvertY(c(y0, y1), "user", "inches")
  angle <- atan2(yi[2] - yi[1], xi[2] - xi[1])
  len <- length / 2.54
  hx <- xi[2] - len * cos(angle + c(-1, 1) * pi / 10)
  hy <- yi[2] - len * sin(angle + c(-1, 1) * pi / 10)
  polygon(grconvertX(c(xi[2], hx), "inches", "user"),
          grconvertY(c(yi[2], hy), "inches", "user"),
          col = col, border = col, lwd = head.lwd)
}

## ---- counting, layout, arrows and labels ----

# Numbers shown by msboxes(): per state the number starting there and the
# number with no further event, per transition the number observed, all
# optionally at time point atTime.
msboxes_counts <- function(ms_data, atTime = NA, id = "id", start = NULL)
{
  tmat <- attr(ms_data, "trans")
  K <- nrow(tmat)
  endfu <- is.na(atTime) || atTime > max(ms_data$Tstop)
  if (!endfu) {
    ms_data <- ms_data[ms_data$Tstart <= atTime, ]
    ms_data$status[ms_data$Tstop > atTime] <- 0
    ms_data$Tstop[ms_data$Tstop > atTime] <- atTime
  }
  freq <- events(ms_data)$Frequencies
  ord <- order(ms_data[[id]], ms_data$Tstart)
  first <- ms_data[ord, ][!duplicated(ms_data[[id]][ord]), ]
  if (is.null(start)) {
    nstart <- tabulate(first$from, nbins = K)
  } else {
    if (is.character(start)) start <- match(start, rownames(tmat))
    if (length(start) != 1 || is.na(start) || !start %in% seq_len(K))
      stop("'start' must be one state, as number or name")
    nstart <- replace(integer(K), start, nrow(first))
  }
  states <- data.frame(state = seq_len(K), name = rownames(freq),
                       nstart = nstart, noevent = as.vector(freq[, "no event"]))
  ft <- which(!is.na(tmat), arr.ind = TRUE)
  ft <- ft[order(ft[, 1], ft[, 2]), , drop = FALSE]
  trans <- data.frame(from = ft[, 1], to = ft[, 2], trans = tmat[ft], n = freq[ft])
  list(states = states, trans = trans, endfu = endfu)
}

# Box positions (centres x, y) and reserved box sizes (w, h) in layout units.
# Columns follow the state order, absorbing states share the last column;
# vertical positions are searched over 5 levels per state, minimising
# msboxes_cost(), exhaustively when feasible and greedily otherwise.
msboxes_layout <- function(tmat, order = NULL, rows = NULL, w = 2.6, h = 1.5,
                           dx = 4, dy = 2.6, share = TRUE, max.grid = 20000)
{
  K <- nrow(tmat)
  if (is.null(order)) order <- seq_len(K)
  if (is.character(order)) order <- match(order, rownames(tmat))
  if (length(order) != K || !setequal(order, seq_len(K)))
    stop("'order' must contain each state exactly once")
  absorbing <- apply(is.na(tmat), 1, all)
  tr <- order[!absorbing[order]]
  ab <- order[absorbing[order]]
  conn <- !is.na(tmat) | t(!is.na(tmat))
  # with share = TRUE, consecutive states without a transition between them
  # share a column (e.g. Rec and AE in ebmt4)
  col <- integer(K)
  cur <- 1
  for (k in seq_along(tr)) {
    s <- tr[k]
    if (k > 1) {
      incol <- tr[seq_len(k - 1)][col[tr[seq_len(k - 1)]] == cur]
      if (!share || any(conn[s, incol])) cur <- cur + 1
    }
    col[s] <- cur
  }
  col[ab] <- max(c(0, col[tr])) + 1
  x <- (col - 1) * dx
  e <- which(!is.na(tmat), arr.ind = TRUE)
  e <- unique(t(apply(e, 1, sort)))
  e <- e[e[, 1] != e[, 2], , drop = FALSE]

  y <- numeric(K)
  if (length(ab) > 1)
    y[ab] <- (rev(seq_along(ab)) - (length(ab) + 1) / 2) * min(dy, h + 0.7)
  free <- c(tr, if (length(ab) == 1) ab)
  if (!is.null(rows)) {
    y <- (2 - rows) * dy
  } else {
    levels <- c(0, 0.5, -0.5, 1, -1) * dy
    # states sharing a column must not overlap
    valid <- function(y)
      all(sapply(split(y, col), function(v) length(v) < 2 || min(diff(sort(v))) >= h + 0.4))
    cost <- function(y) if (!valid(y)) Inf else msboxes_cost(x, y, e, w, h, dy, order[1])
    if (length(levels)^length(free) <= max.grid) {
      grid <- as.matrix(expand.grid(rep(list(levels), length(free))))
      costs <- apply(grid, 1, function(g) { y[free] <- g; cost(y) })
      y[free] <- grid[which.min(costs), ]
    } else {
      for (s in free) y[s] <- levels[(match(s, free) - 1) %% length(levels) + 1]
      for (pass in 1:5) for (s in free) {
        cand <- sapply(levels, function(l) { y[s] <- l; cost(y) })
        y[s] <- levels[which.min(cand)]
      }
    }
  }
  data.frame(state = seq_len(K), name = rownames(tmat), x = x, y = y, w = w, h = h)
}

# Layout score: arrows through (100) or close to (3) a box they do not
# connect, two arrows at a box at almost the same angle (5), crossing arrows
# (1), plus small penalties for spreading out and for the first state leaving
# the middle line.
msboxes_cost <- function(x, y, edges, w, h, dy, first)
{
  K <- length(x)
  cost <- 0
  segs <- cbind(x[edges[, 1]], y[edges[, 1]], x[edges[, 2]], y[edges[, 2]])
  for (e in seq_len(nrow(edges))) {
    for (k in setdiff(seq_len(K), edges[e, ])) {
      if (seg_hits_box(segs[e, ], x[k], y[k], w / 2 + 0.3, h / 2 + 0.3))
        cost <- cost + 100
      else if (seg_hits_box(segs[e, ], x[k], y[k], w / 2 + 1, h / 2 + 1))
        cost <- cost + 3
    }
    for (f in seq_len(e - 1)) {
      shared <- intersect(edges[e, ], edges[f, ])
      if (length(shared) > 0) {
        s <- shared[1]
        oe <- setdiff(edges[e, ], s)
        of <- setdiff(edges[f, ], s)
        ae <- atan2(y[oe] - y[s], x[oe] - x[s])
        af <- atan2(y[of] - y[s], x[of] - x[s])
        if (abs(atan2(sin(ae - af), cos(ae - af))) < 12 * pi / 180) cost <- cost + 5
      } else if (segs_cross(segs[e, ], segs[f, ])) cost <- cost + 1
    }
  }
  cost + 0.1 * sum(abs(y)) / dy + 0.5 * abs(y[first]) / dy
}

# Does segment s = c(x0, y0, x1, y1) intersect the rectangle with centre
# (cx, cy) and half-sizes hw, hh? (Liang-Barsky clipping)
seg_hits_box <- function(s, cx, cy, hw, hh)
{
  dx <- s[3] - s[1]
  dy <- s[4] - s[2]
  p <- c(-dx, dx, -dy, dy)
  q <- c(s[1] - (cx - hw), (cx + hw) - s[1], s[2] - (cy - hh), (cy + hh) - s[2])
  t0 <- 0
  t1 <- 1
  for (k in 1:4) {
    if (p[k] == 0) {
      if (q[k] < 0) return(FALSE)
    } else {
      t <- q[k] / p[k]
      if (p[k] < 0) t0 <- max(t0, t) else t1 <- min(t1, t)
      if (t0 > t1) return(FALSE)
    }
  }
  TRUE
}

# Do segments a and b (each c(x0, y0, x1, y1)) properly cross?
segs_cross <- function(a, b)
{
  orient <- function(p, q, r) sign((q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1]))
  orient(a[1:2], a[3:4], b[1:2]) * orient(a[1:2], a[3:4], b[3:4]) < 0 &&
    orient(b[1:2], b[3:4], a[1:2]) * orient(b[1:2], b[3:4], a[3:4]) < 0
}

# Arrow end points: the line between the box centres, cut at the box edges.
# Arrows between two states in both directions are each moved to their own
# right, so they are drawn side by side at any angle.
msboxes_arrows <- function(boxes, trans, offset = 0.18, gap = 0.08)
{
  exit_point <- function(px, py, ux, uy, b) {
    tx <- if (ux != 0) (b$x + sign(ux) * b$w / 2 - px) / ux else Inf
    ty <- if (uy != 0) (b$y + sign(uy) * b$h / 2 - py) / uy else Inf
    min(tx, ty)
  }
  out <- trans
  out[, c("x0", "y0", "x1", "y1")] <- NA_real_
  for (r in seq_len(nrow(trans))) {
    bi <- boxes[trans$from[r], ]
    bj <- boxes[trans$to[r], ]
    len <- sqrt((bj$x - bi$x)^2 + (bj$y - bi$y)^2)
    ux <- (bj$x - bi$x) / len
    uy <- (bj$y - bi$y) / len
    two_way <- any(trans$from == trans$to[r] & trans$to == trans$from[r])
    ox <- if (two_way) uy * offset else 0
    oy <- if (two_way) -ux * offset else 0
    px <- bi$x + ox
    py <- bi$y + oy
    qx <- bj$x + ox
    qy <- bj$y + oy
    ts <- exit_point(px, py, ux, uy, bi) + gap
    te <- exit_point(qx, qy, -ux, -uy, bj) + gap
    out[r, c("x0", "y0", "x1", "y1")] <- c(px + ts * ux, py + ts * uy,
                                           qx - te * ux, qy - te * uy)
  }
  out$lty <- ifelse(out$n > 0, 1, 3)
  rownames(out) <- NULL
  out
}

# Label positions on the arrows. Each label is tried at positions from 15%
# to 85% along its arrow and placed where it is crossed by the fewest other
# arrows and does not overlap earlier labels or boxes; ties are broken towards
# 40% from the source, or 65% when more arrows leave the source than enter
# the target (fan-out). With rotate = TRUE, labels follow their arrow (kept
# upright); 'angle' is in radians.
msboxes_labels <- function(arrows, boxes, cex, rotate = TRUE,
                           fracs = seq(0.15, 0.85, by = 0.025))
{
  nout <- table(factor(arrows$from, levels = boxes$state))
  nin <- table(factor(arrows$to, levels = boxes$state))
  pref <- ifelse(nout[arrows$from] > pmax(2, nin[arrows$to]), 0.65, 0.4)
  lab <- data.frame(x = rep(NA_real_, nrow(arrows)), y = NA_real_, angle = 0,
                    text = ifelse(arrows$n > 0, arrows$n, NA))
  bw <- strwidth(lab$text, cex = cex) * 1.4
  bh <- strheight("0", cex = cex) * 1.9
  segs <- cbind(arrows$x0, arrows$y0, arrows$x1, arrows$y1)
  placed <- NULL
  for (r in which(!is.na(lab$text))) {
    angle <- 0
    if (rotate) {
      angle <- atan2(segs[r, 4] - segs[r, 2], segs[r, 3] - segs[r, 1])
      if (angle > pi / 2) angle <- angle - pi
      if (angle < -pi / 2) angle <- angle + pi
    }
    best <- Inf
    for (f in fracs) {
      x <- segs[r, 1] + f * (segs[r, 3] - segs[r, 1])
      y <- segs[r, 2] + f * (segs[r, 4] - segs[r, 2])
      score <- abs(f - pref[r]) +
        10 * sum(sapply(setdiff(seq_len(nrow(segs)), r), function(o)
          seg_hits_label(segs[o, ], x, y, angle, bw[r] / 2 + bh / 2, bh)))
      if (!is.null(placed) && any(abs(placed[, 1] - x) < (placed[, 3] + bw[r]) / 2 + bh / 2 &
                                  abs(placed[, 2] - y) < 1.2 * bh))
        score <- score + 20
      if (any(abs(boxes$x - x) < (boxes$w + bw[r]) / 2 & abs(boxes$y - y) < (boxes$h + bh) / 2))
        score <- score + 20
      if (score < best) {
        best <- score
        lab$x[r] <- x
        lab$y[r] <- y
      }
    }
    lab$angle[r] <- angle
    placed <- rbind(placed, c(lab$x[r], lab$y[r], bw[r]))
  }
  lab$w <- bw
  lab$h <- bh
  lab
}

# Does segment s = c(x0, y0, x1, y1) hit the rectangle with centre (x, y),
# half-sizes hw, hh, rotated by 'angle' (radians)?
seg_hits_label <- function(s, x, y, angle, hw, hh)
{
  ca <- cos(-angle)
  sa <- sin(-angle)
  rot <- function(px, py) c((px - x) * ca - (py - y) * sa, (px - x) * sa + (py - y) * ca)
  seg_hits_box(c(rot(s[1], s[2]), rot(s[3], s[4])), 0, 0, hw, hh)
}
