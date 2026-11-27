#' msdata to etm format
#' 
#' @param msdata Multi-state data in \code{msdata} format, as used in
#' \code{mstate}
#' @param cens Value used in the \code{to} column of the result for
#' censored rows. Default is 99.
#' @param state.names Logical; if \code{TRUE}, \code{from} and \code{to} are
#' given as state names, taken from the dimnames of the \code{"trans"}
#' attribute of \code{msdata}, instead of state numbers. Default is
#' \code{FALSE}.
#' @inheritParams etm2msdata
#'
#' @export
msdata2etm <- function(msdata, id, covs, cens = 99, state.names = FALSE)
{
  if (missing(id)) id <- "id"
  msdata <- as.data.frame(msdata)
  msdata$tostat <- msdata$to * msdata$status
  aggr <- aggregate(msdata[, c("status", "tostat")],
                    by=list(id=msdata[, id], from=msdata$from, Tstart=msdata$Tstart, Tstop=msdata$Tstop),
                    FUN=max)
  names(aggr)[names(aggr)=="tostat"] <- "to"
  ord <- c(1, 3, 4, 2, 6)
  etm <- aggr[, ord]
  names(etm)[2:5] <- c("entry", "exit", "from", "to")
  if (state.names) {
    snames <- rownames(attr(msdata, "trans"))
    if (is.null(snames))
      stop("state.names=TRUE requires dimnames on the \"trans\" attribute of msdata")
    etm$from <- snames[etm$from]
    etm$to <- ifelse(etm$to == 0, NA, snames[pmax(etm$to, 1)])
  }
  etm$to[etm$to == 0 | is.na(etm$to)] <- cens
  # the result always uses "id" for the subject column, as etm expects
  etm <- etm[order(etm$id, etm$entry), ]

  # Add covariates
  if (missing(covs)) covs <- NULL
  ncovs <- length(covs)
  if (ncovs > 0) {
    msdatacovs <- msdata[!duplicated(msdata[, id]), c(id, covs), drop = FALSE]
    names(msdatacovs)[1] <- "id"
    etm <- merge(etm, msdatacovs, by="id")
  }
  rownames(etm) <- NULL
  etm
}

#' Convert transition matrix from mstate to etm format
#' 
#' @param trans Transition matrix in \code{mstate} format
#' 
#' @export
trans2tra <- function(trans)
  return(!(is.na(trans)))


#' Converts between etm and msdata format
#' 
#' Converts multi-state data back and forth between etm and msdata formats.
#' Covariates have to be dealt with separately.
#' 
#' \code{msdata2etm} will convert from \code{msdata} format to \code{etm}
#' format; \code{etm2msdata} will convert from \code{etm} format to
#' \code{msdata} format. Both \code{msdata2etm} and \code{etm2msdata} work with
#' basic time-fixed covariates. Time-dependent covariates are not supported.
#' The function \code{msdata2etm} will work for transition-specific covariates,
#' but the result does not really make much sense when used in etm.
#' 
#' @aliases etm2msdata tra2trans
#' @param id Column name identifying the subject id
#' @param etmdata Multi-state data in \code{etm} format
#' @param tra Transition matrix, either in \code{etm} format (logical) or in
#' \code{mstate} format (transition numbers, \code{NA} elsewhere, as made by
#' \code{\link{transMat}})
#' @param covs Vector of column names containing covariates to be included
#' @author Hein Putter \email{H.Putter@@lumc.nl}
#' @keywords datagen
#' @examples
#' 
#' # Transition matrix for illness-death model
#' tmat <- trans.illdeath()
#' # Data in wide format, for transition 1 this is dataset E1 of
#' # Therneau & Grambsch (T&G)
#' tg <- data.frame(id=1:6,illt=c(1,1,6,6,8,9),ills=c(1,0,1,1,0,1),
#'                  dt=c(5,1,9,7,8,12),ds=c(1,1,1,1,1,1),
#'                  x1=c(1,1,1,0,0,0),x2=c(6:1))
#' # Data in long format using msprep
#' tglong <- msprep(time=c(NA,"illt","dt"),status=c(NA,"ills","ds"),
#'                  data=tg,keep=c("x1","x2"),trans=tmat, id="id")
#' # Same thing in etm format
#' tra <- trans2tra(tmat)
#' tgetm <- msdata2etm(tglong, id="id")
#' tgetm <- msdata2etm(tglong, id="id", covs=c("x1", "x2")) # with covariates
#' # And back
#' etm2msdata(tgetm, id="id", tra=tra)
#' etm2msdata(tgetm, id="id", tra=tra, covs=c("x1", "x2")) # with covariates
#' @export
etm2msdata <- function(etmdata, id, tra, covs)
{
  # tra may be the etm (logical) or the mstate (transition numbers, NA
  # elsewhere) form; an mstate matrix is used as is, keeping its numbering
  if (!is.matrix(tra) || nrow(tra) != ncol(tra))
    stop("\"tra\" should be a square matrix")
  if (is.logical(tra) && !any(is.na(tra))) {
    tmat <- tra2trans(tra)
  } else if (is.numeric(tra) || all(is.na(tra))) {
    tmat <- tra
    tra <- trans2tra(tmat)
  } else stop("\"tra\" should be a logical (etm) or numeric (mstate) transition matrix")
  nout <- apply(tra, 1, sum)
  # lapply over rows, not apply(): apply() simplifies to a matrix when all
  # states have the same number of outgoing transitions
  to <- lapply(seq_len(nrow(tmat)), function(i) unname(which(!is.na(tmat[i, ]))))
  transno <- lapply(seq_len(nrow(tmat)), function(i) unname(tmat[i, !is.na(tmat[i, ])]))
  if (missing(id)) id <- "id"
  etmdata <- as.data.frame(etmdata)
  # states may be given as numbers or, as in etm, as names matching dimnames(tra);
  # any value of "to" that is not a state counts as censoring
  if (is.numeric(etmdata$from)) {
    from <- etmdata$from
    eto <- etmdata$to
    eto[!(eto %in% seq_len(nrow(tra)))] <- NA
  } else {
    snames <- rownames(tra)
    if (is.null(snames))
      stop("\"from\" contains state names but \"tra\" has no dimnames")
    from <- match(as.character(etmdata$from), snames)
    if (any(is.na(from)))
      stop("\"from\" contains states not found in dimnames(tra)")
    eto <- match(as.character(etmdata$to), snames)
  }
  if (any(nout[from] == 0))
    stop("\"from\" contains absorbing states")
  nrep <- nout[from]
  msdata <- data.frame(id = rep(etmdata[, id], nrep),
                       from = rep(from, nrep),
                       to = unlist(lapply(from, function(x) to[[x]])),
                       trans = unlist(lapply(from, function(x) transno[[x]])),
                       Tstart = rep(etmdata$entry, nrep),
                       Tstop = rep(etmdata$exit, nrep),
                       time = NA,
                       status = rep(eto, nrep))
  msdata$time <- msdata$Tstop - msdata$Tstart
  msdata$status <- as.numeric(!is.na(msdata$status) & msdata$status == msdata$to)

  # Add covariates
  if (missing(covs)) covs <- NULL
  ncovs <- length(covs)
  if (ncovs > 0) {
    etmdatacovs <- etmdata[!duplicated(etmdata[, id]), c(id, covs), drop = FALSE]
    names(etmdatacovs)[1] <- "id"
    msdata <- merge(msdata, etmdatacovs, by="id")
  }

  class(msdata) <- c("msdata", "data.frame")
  attr(msdata, "trans") <- tmat
  return(msdata)
}

#' @export
tra2trans <- function(tra)
{
  ttrans <- t(matrix(as.numeric(tra), nrow(tra), ncol(tra)))
  ntr <- sum(tra)
  ttrans[ttrans==1] <- 1:ntr
  ttrans[ttrans==0] <- NA
  trans <- t(ttrans)
  dimnames(trans) <- dimnames(tra)
  return(trans)
}

