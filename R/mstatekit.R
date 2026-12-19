# Functions adapted from the mstatekit toolkit and related user contributions.

#' Box-and-arrow diagram of a multi-state model with observed counts
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Draws one box per state and one arrow per possible transition of the
#' multi-state model underlying \code{ms_data}. Arrows are labelled with the
#' number of observed transitions; possible transitions that were never
#' observed are drawn dotted. In each box, the number of subjects starting in
#' that state is shown bottom left, and the number of subjects with no further
#' event from that state bottom right. Optionally, the situation at a given
#' time point \code{atTime} is shown instead of that at the end of follow-up.
#'
#' @details
#' The plot uses a fixed coordinate system from 0 to 100 in both directions;
#' box positions are given in these coordinates. Each box is specified by
#' \code{xleft} and \code{ytop}, plus either \code{xright} and
#' \code{ybottom}, or \code{box.width} and \code{box.height}. Arrows between
#' boxes that overlap horizontally (vertically) are drawn vertically
#' (horizontally); arrows in both directions between the same two boxes are
#' drawn side by side.
#'
#' @param ms_data An object of class \code{"msdata"}, such as output by
#' \code{\link{msprep}}, with a \code{"trans"} attribute
#' @param atTime Time point at which to show the situation; default \code{NA}
#' shows the situation at the end of follow-up
#' @param box.lwd Line width of the boxes
#' @param arrow.length Length of the arrow heads, in cm
#' @param arrow.lwd Line width of the border of the arrow heads
#' @param title Plot title; if \code{""} (default), a title describing the
#' time point is used
#' @param xleft,ytop Numeric vectors (one element per state) with the x
#' coordinate of the left side and the y coordinate of the top of each box
#' @param xright,ybottom Numeric vectors with the x coordinate of the right
#' side and the y coordinate of the bottom of each box; only used when
#' \code{box.width} and \code{box.height} are not given
#' @param box.width,box.height Width and height of the boxes (scalars or one
#' element per state)
#' @param box.col Colour of the box borders (scalar or one element per state)
#' @param margins Plot margins, passed to \code{par(mar=)}
#' @param arrow_text_adj_x,arrow_text_adj_y Horizontal and vertical shift of
#' the arrow labels
#' @param names Character vector with the names to show in the boxes; by
#' default the state names of the transition matrix
#' @param replace_old,replace_new Character vectors of patterns and
#' replacements applied with \code{\link{sub}} to the state names, as an
#' alternative to \code{names}
#' @param return_df Logical; if \code{TRUE}, the data frames describing the
#' boxes and arrows are returned (invisibly)
#' @param show.unused Logical; if \code{FALSE}, transitions that were never
#' observed are not drawn, nor are states not involved in any observed
#' transition
#' @param start Starting state (number or name). If given, all subjects are
#' counted as starting in this state. If \code{NULL} (default), each subject
#' is counted in the state of its first row in \code{ms_data}
#' @param cex Character expansion for the text in the boxes and at the arrows
#' @param id Column name identifying the subject id
#' @return If \code{return_df = TRUE}, invisibly a list with data frames
#' \code{boxes} and \code{arrows} describing the plot; otherwise \code{NULL}
#' (invisibly). Called for its side effect of drawing a plot.
#' @author E. Koster
#' @seealso \code{\link{events}}
#' @keywords hplot
#' @examples
#'
#' tmat <- trans.illdeath(names=c("Tx","PR","RelDeath"))
#' data(ebmt3)
#' msbmt <- msprep(time=c(NA,"prtime","rfstime"), status=c(NA,"prstat","rfsstat"),
#'                 data=ebmt3, trans=tmat)
#' boxes_ms(msbmt, xleft=c(5, 65, 65), ytop=c(60, 90, 30),
#'          box.width=30, box.height=20)
#' # situation after one year (time in days)
#' boxes_ms(msbmt, atTime=365, xleft=c(5, 65, 65), ytop=c(60, 90, 30),
#'          box.width=30, box.height=20)
#'
#' @importFrom graphics grconvertX grconvertY par plot polygon rect segments text
#' @export
#' @md
boxes_ms <- function(ms_data, atTime = NA, box.lwd = 3, arrow.length = 0.3,
                     arrow.lwd = 0.3, title = "", xleft, ytop, xright = NA,
                     ybottom = NA, box.width = NA, box.height = NA,
                     box.col = "black", margins = c(0, 0, 2, 0) + 0.1,
                     arrow_text_adj_x = 0, arrow_text_adj_y = 0, names = NA,
                     replace_old = NA, replace_new = NA, return_df = FALSE,
                     show.unused = TRUE, start = NULL, cex = 1, id = "id")
{
  if (!inherits(ms_data, "msdata"))
    stop("'ms_data' must be an object of class \"msdata\"")
  tmat <- attr(ms_data, "trans")
  K <- nrow(tmat)
  if (length(xleft) != K || length(ytop) != K)
    stop("'xleft' and 'ytop' must have one element per state (", K, ")")

  # restrict the data to the situation at atTime
  endfu <- is.na(atTime) || atTime > max(ms_data$Tstop)
  if (!endfu) {
    ms_data <- ms_data[ms_data$Tstart <= atTime, ]
    ms_data$status[ms_data$Tstop > atTime] <- 0
    ms_data$Tstop[ms_data$Tstop > atTime] <- atTime
  }
  freq <- events(ms_data)$Frequencies
  states <- rownames(freq)

  # number of subjects starting in each state
  if (is.null(start)) {
    ord <- order(ms_data[[id]], ms_data$Tstart)
    first <- ms_data[ord, ][!duplicated(ms_data[[id]][ord]), ]
    nstart <- tabulate(first$from, nbins = K)
  } else {
    if (is.character(start)) start <- match(start, states)
    nstart <- rep(0, K)
    nstart[start] <- length(unique(ms_data[[id]]))
  }

  # boxes
  if (all(is.na(ybottom))) ybottom <- ytop - box.height
  if (all(is.na(xright))) xright <- xleft + box.width
  if (any(is.na(c(xright, ybottom))))
    stop("give either 'xright' and 'ybottom', or 'box.width' and 'box.height'")
  df_plot <- data.frame(xleft = xleft, ybottom = ybottom, xright = xright,
                        ytop = ytop, row.names = states)
  df_plot$xmid <- (df_plot$xleft + df_plot$xright) / 2
  df_plot$ymid <- (df_plot$ybottom + df_plot$ytop) / 2
  df_plot$name <- states
  if (all(is.na(names)) && any(!is.na(replace_old))) {
    for (i in seq_along(replace_old))
      df_plot$name <- sub(replace_old[i], replace_new[i], df_plot$name)
  } else if (any(!is.na(names))) {
    df_plot$name <- names
  }
  df_plot$col <- box.col
  df_plot$nstart <- nstart
  df_plot$noevent <- as.vector(freq[, "no event"])

  # arrows: vertical if the boxes overlap horizontally, else horizontal
  ft <- which(!is.na(tmat), arr.ind = TRUE)
  ft <- ft[order(ft[, 1], ft[, 2]), , drop = FALSE]
  df_arrows <- data.frame(x0 = numeric(0), x1 = numeric(0), y0 = numeric(0),
                          y1 = numeric(0), lty = numeric(0), text = numeric(0),
                          text_x = numeric(0), text_y = numeric(0),
                          from = character(0), to = character(0))
  for (r in seq_len(nrow(ft))) {
    i <- ft[r, 1]
    j <- ft[r, 2]
    bi <- df_plot[i, ]
    bj <- df_plot[j, ]
    if ((bi$xleft <= bj$xleft & bi$xright > bj$xleft) |
        (bj$xleft <= bi$xleft & bj$xright > bi$xleft)) {
      x0 <- x1 <- max(bi$xleft, bj$xleft) +
        (min(bi$xright, bj$xright) - max(bi$xleft, bj$xleft)) / 2
      if (bi$ymid > bj$ymid) {
        y0 <- bi$ybottom
        y1 <- bj$ytop
      } else {
        y0 <- bi$ytop
        y1 <- bj$ybottom
      }
    } else if (bi$xmid > bj$xmid) {
      x0 <- bi$xleft
      x1 <- bj$xright
      y0 <- bi$ymid
      y1 <- bj$ymid
    } else {
      x0 <- bi$xright
      x1 <- bj$xleft
      y0 <- bi$ymid
      y1 <- bj$ymid
    }
    text_x <- (x0 + x1) / 2 + ifelse(y0 == y1, 0, ifelse(x0 >= x1, 2, -2))
    text_y <- (y0 + y1) / 2 + ifelse(x0 == x1, 0, ifelse(y0 >= y1, -2, 2))
    n <- freq[i, j]
    df_arrows <- rbind(df_arrows,
                       data.frame(x0 = x0, x1 = x1, y0 = y0, y1 = y1,
                                  lty = ifelse(n != 0, 1, 3),
                                  text = ifelse(n != 0, n, NA),
                                  text_x = text_x, text_y = text_y,
                                  from = states[i], to = states[j]))
  }

  # arrows in both directions between the same two boxes are drawn side by
  # side; other arrows leaving from the same point are shifted along
  for (i in seq_len(nrow(df_arrows))) {
    for (j in seq_len(nrow(df_arrows))) {
      if (df_arrows$x0[i] == df_arrows$x1[j] & df_arrows$x1[i] == df_arrows$x0[j] &
          df_arrows$y0[i] == df_arrows$y1[j] & df_arrows$y1[i] == df_arrows$y0[j]) {
        if (df_arrows$x0[i] == df_arrows$x1[i]) {
          for (k in seq_len(nrow(df_arrows))) {
            if (!k %in% c(i, j) & df_arrows$x0[i] == df_arrows$x0[k] &
                df_arrows$y0[i] == df_arrows$y0[k]) {
              df_arrows$x0[k] <- df_arrows$x0[k] - 2
              df_arrows$text_x[k] <- df_arrows$text_x[k] - 1.5
            }
          }
          df_arrows$x0[i] <- df_arrows$x0[i] - 2
          df_arrows$x1[i] <- df_arrows$x1[i] - 2
          df_arrows$text_x[i] <- df_arrows$text_x[i] - 3
          df_arrows$x0[j] <- df_arrows$x0[j] + 2
          df_arrows$x1[j] <- df_arrows$x1[j] + 2
          df_arrows$text_x[j] <- df_arrows$text_x[j] + 7
        } else if (df_arrows$y0[i] == df_arrows$y1[i]) {
          for (k in seq_len(nrow(df_arrows))) {
            if (!k %in% c(i, j) & df_arrows$x0[i] == df_arrows$x0[k] &
                df_arrows$y0[i] == df_arrows$y0[k]) {
              df_arrows$y0[k] <- df_arrows$y0[k] - 2
              df_arrows$text_y[k] <- df_arrows$text_y[k] - 1.5
            }
          }
          df_arrows$y0[i] <- df_arrows$y0[i] - 2
          df_arrows$y1[i] <- df_arrows$y1[i] - 2
          df_arrows$text_y[i] <- df_arrows$text_y[i] - 3
          df_arrows$y0[j] <- df_arrows$y0[j] + 2
          df_arrows$y1[j] <- df_arrows$y1[j] + 2
          df_arrows$text_y[j] <- df_arrows$text_y[j] + 7
        }
      }
    }
  }
  df_arrows$text_x <- df_arrows$text_x + arrow_text_adj_x
  df_arrows$text_y <- df_arrows$text_y + arrow_text_adj_y

  # optionally drop unobserved transitions, and states not involved in any
  # observed transition
  if (!show.unused) {
    df_arrows <- df_arrows[df_arrows$lty == 1, ]
    df_plot <- df_plot[rownames(df_plot) %in% c(df_arrows$from, df_arrows$to), ]
  }

  # plot
  op <- par(c("mar", "cex"))
  on.exit(par(op))
  par(mar = margins)
  if (title == "") {
    title <- if (endfu) "status at end of follow-up" else paste("status at time", atTime)
  }
  plot(NA, xlim = c(0, 100), ylim = c(0, 100), axes = FALSE, xlab = "",
       ylab = "", main = title)
  par(cex = cex)
  for (i in seq_len(nrow(df_plot))) {
    b <- df_plot[i, ]
    rect(xleft = b$xleft, ybottom = b$ybottom, xright = b$xright, ytop = b$ytop,
         lwd = box.lwd, border = b$col)
    text(x = b$xmid, y = b$ytop, b$name, pos = 1)
    text(x = b$xleft + 1, y = b$ybottom + 1, b$nstart, adj = c(0, 0))
    text(x = b$xright - 1, y = b$ybottom + 1, b$noevent, adj = c(1, 0))
  }
  for (i in seq_len(nrow(df_arrows))) {
    a <- df_arrows[i, ]
    draw_arrow(a$x0, a$y0, a$x1, a$y1, length = arrow.length,
               lwd = 1.5, head.lwd = arrow.lwd, lty = a$lty)
    if (!is.na(a$text))
      text(x = a$text_x, y = a$text_y, a$text)
  }

  rownames(df_arrows) <- NULL
  if (isTRUE(return_df))
    return(invisible(list(boxes = df_plot, arrows = df_arrows)))
  invisible(NULL)
}

# Draw a line with a filled triangular head at (x1, y1); length is the
# length of the head in cm, independent of the aspect ratio of the plot.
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
  if (!inherits(ms_data, "msdata"))
    stop("'ms_data' must be an object of class \"msdata\"")
  tmat <- attr(ms_data, "trans")
  K <- nrow(tmat)
  if (!is.null(names) && length(names) != K)
    stop("'names' must have one element per state (", K, ")")
  if (!is.null(rows) && (length(rows) != K || !all(rows %in% 1:3)))
    stop("'rows' must have one element per state (", K, "), each 1, 2 or 3")
  if (!length(box.col) %in% c(1, K))
    stop("'box.col' must have one element, or one per state (", K, ")")
  box.col <- rep_len(box.col, K)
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

  op <- par(c("mar", "cex"))
  on.exit(par(op))
  par(mar = c(0.5, 0.5, 2, 0.5))
  plot.new()
  # spread the columns when the layout is narrower than the plotting region
  boxes <- layout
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
  if (is.null(title))
    title <- if (counts$endfu) "status at end of follow-up" else paste("status at time", atTime)
  cex.main <- par("cex.main")
  tw <- strwidth(title, units = "inches", cex = cex.main, font = par("font.main"))
  if (tw > 0.95 * par("fin")[1]) cex.main <- cex.main * 0.95 * par("fin")[1] / tw
  graphics::title(main = title, cex.main = cex.main)

  # boxes sized to their text: name on the first line, counts on the second.
  # Text is drawn at 'cex' unless the boxes would then exceed the space the
  # layout reserved for them, in which case everything shrinks together.
  st <- counts$states
  needw <- max(strwidth(boxes$name, cex = cex),
               strwidth(st$nstart, cex = cex) + strwidth(st$noevent, cex = cex) +
                 strwidth("        ", cex = cex)) + strwidth("    ", cex = cex)
  lineh <- strheight("Xg", cex = cex) * 1.6
  needh <- 2.6 * lineh
  shrink <- min(1, min(boxes$w) / needw, min(boxes$h) / needh)
  cex <- cex * shrink
  lineh <- lineh * shrink
  if (fixed) {
    # boxes keep their size; spacing of two-way arrows follows the text size
    arrows <- msboxes_arrows(boxes, trans, offset = 0.5 * lineh, gap = 0.25 * lineh)
  } else {
    boxes$w <- needw * shrink
    boxes$h <- needh * shrink
    arrows <- msboxes_arrows(boxes, trans)
  }

  inset <- strwidth("  ", cex = cex)
  for (i in seq_len(K)) {
    b <- boxes[i, ]
    rect(b$x - b$w / 2, b$y - b$h / 2, b$x + b$w / 2, b$y + b$h / 2, lwd = box.lwd,
         border = box.col[i])
    text(b$x, b$y + b$h / 2 - 0.3 * lineh, b$name, adj = c(0.5, 1), cex = cex, font = 2)
    text(b$x - b$w / 2 + inset, b$y - b$h / 2 + 0.3 * lineh, st$nstart[i],
         adj = c(0, 0), cex = cex)
    text(b$x + b$w / 2 - inset, b$y - b$h / 2 + 0.3 * lineh, st$noevent[i],
         adj = c(1, 0), cex = cex)
  }
  for (r in seq_len(nrow(arrows))) {
    a <- arrows[r, ]
    draw_arrow(a$x0, a$y0, a$x1, a$y1, length = arrow.length, lwd = 1.3, lty = a$lty)
  }
  labels <- msboxes_labels(arrows, boxes, cex, rotate = rotate.labels)
  for (r in which(!is.na(labels$text))) {
    l <- labels[r, ]
    # white background rotated with the label, so it only interrupts its own arrow
    hw <- l$w / 2
    hh <- l$h / 2.4
    cx <- c(-hw, hw, hw, -hw)
    cy <- c(-hh, -hh, hh, hh)
    polygon(l$x + cx * cos(l$angle) - cy * sin(l$angle),
            l$y + cx * sin(l$angle) + cy * cos(l$angle), col = "white", border = NA)
    text(l$x, l$y, l$text, cex = cex, srt = l$angle * 180 / pi)
  }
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
#' Based on the box diagram script by E. Koster.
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
