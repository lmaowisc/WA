#' @importFrom stats ecdf median
LRfitone=function(id, time, status, wH, wD, rec=TRUE){
  #=========================
  # Pre-processing
  #=========================
  o = order(id,time)
  id = id[o]
  time = time[o]
  status = status[o]

  use = (time > 0) & (status %in% c(0,1,2))
  id = id[use]
  time = time[use]
  status = status[use]

  # Nonrecurrent Event
  if(!rec){
    first = !duplicated(id)
    id = id[first]
    time = time[first]
    status = status[first]
  }

  t = sort(unique(time[status!=0])) # Unique event times (excluding censoring)
  m=length(t)
  dt=t-c(0,t[-m])

  X = as.numeric(tapply(time, id, max)) # Subject-level follow-up time

  # Basic descriptive summary
  desc <- c(length(unique(id)),sum(status==1),sum(status==2),median(X))
  names(desc) <- c("N","N_R","N_D","MedFU")

  uid=unique(id)
  n=length(uid)
  dL=matrix(0,n,m)  # weighted loss increment
  dN=matrix(0,n,m)  # counting process (event/death)
  Y=matrix(0,n,m)   # at-risk indicator

  for (i in 1:n){
    Y[i,]=(X[i] >= t)

    ind_i=(id==uid[i])
    time_i=time[ind_i]
    status_i=status[ind_i]

    ind_i_event=(status_i==1)
    mi=sum(ind_i_event)  # Number of Events
    ind_i_death=(status_i==2)

    if (mi>0){
      dLi=wH(time_i[ind_i_event],1:mi)
      rank_i_event=round(m*ecdf(t)(time_i[ind_i_event]))
      dL[i,rank_i_event]=dLi
      if(!rec){dN[i, rank_i_event]=1}
    }
    if (any(ind_i_death)){
      dNi=wD(time_i[ind_i_death])
      rank_i_death=round(m*ecdf(t)(time_i[ind_i_death]))
      dN[i,rank_i_death]=1
      dL[i,rank_i_death]=dL[i,rank_i_death]+dNi
    }
  }

  pai=colSums(Y)/n               # pai(t) = Pr(X ≥ t)
  dR=colSums(dL)/colSums(Y)      # E[dL(t)| X ≥ t]
  dLambda=colSums(dN)/colSums(Y) # Hazard function
  S=cumprod(1-dLambda)           # S(t) = Pr(X > t) (K-M Estimator)
  S_lag=c(1, S[-length(S)])      # S(0)=1


  #=========================
  # Helper Functions
  #=========================
  # Cumulative Loss
  muR.fn <- function(tp){
    if(tp < min(t)){
      return(0)
    }
    else{
      nu <- tail(which(t <= tp), 1)
      res <- cumsum(S_lag * (colSums(dL) / colSums(Y)))[nu]
      return(res)
    }
  }


  # RMST
  muD.fn <- function(tp){
    if(tp < min(t)){
      return(tp)
    }
    else{
      nu <- tail(which(t <= tp), 1)
      res <-cumsum(dt*S_lag)[nu] + (tp-t[nu])*S[nu]
      return(res)
    }
  }


  # Incidence Density
  inc.d.fn <- function(tp){
    numer <- sum(time[status == 1] <= tp)

    t.max_i <- tapply(time, id, max)
    denom <- sum(pmin(t.max_i, tp))

    return(c(numer, denom))
  }


  paiM<-matrix(rep(pai,each=n),n,m)
  dRM<-matrix(rep(dR,each=n),n,m)
  dLambdaM<-matrix(rep(dLambda,each=n),n,m)
  SM<-matrix(rep(S,each=n),n,m)
  S_lagM <- matrix(rep(S_lag,each=n),n,m)
  dtM<-matrix(rep(dt,each=n),n,m)

  # IF of S(t)
  IF.S <- (-SM) * t(apply( (dN-Y*dLambdaM)/paiM, 1, cumsum ))
  IF.S_lag <- cbind(0, IF.S[, -ncol(IF.S)])

  # IF of dR(t) := E[dL(H)(t) | X ≥ t]
  IF.dR <- (dL - Y*dRM) / paiM

  # IF of muR
  IFmuR.fn <- function(tp){
    if(tp < min(t)){
      return(matrix(rep(0, n), n, 1))
    }
    else{
      nu <- tail(which(t <= tp), 1)
      Q.j <- (IF.S_lag * dRM) + (IF.dR * S_lagM)
      res <- t(apply(Q.j, 1, cumsum))[, nu, drop = FALSE]
      return(res)
    }
  }

  # IF of muD
  IFmuD.fn <- function(tp) {
    if(tp < min(t)){
      return(matrix(rep(0, n), n, 1))
    }
    else{
      nu <- tail(which(t <= tp), 1)
      W.j <- dtM * IF.S_lag
      res <- t(apply(W.j, 1, cumsum))[, nu, drop = FALSE] +
        (tp-t[nu]) * IF.S[, nu, drop = FALSE]
      return(res)
    }
  }


  #========================================
  # Statistic on each time point
  #========================================
  muR = sapply(t, muR.fn)
  muD = sapply(t, muD.fn)
  lr = muR / muD
  llr = ifelse(lr == 0, NA, log(lr))
  IFmuR = sapply(t, IFmuR.fn)
  IFmuD = sapply(t, IFmuD.fn)

  IFlmuR = IFmuR / matrix(rep(muR,each=n),n,m)
  IFlmuD = IFmuD / matrix(rep(muD,each=n),n,m)
  IFllr = IFlmuR - IFlmuD
  sqrt(colMeans(IFlmuR^2)/(n-1))
  se_lmuR = sqrt(colSums(IFlmuR^2) / n^2)
  se_lmuD = sqrt(colSums(IFlmuD^2) / n^2)
  se_llr = sqrt(colSums(IFllr^2) / n^2)


  out <- list(
    # Data
    id = id,
    time = time,
    status = status,
    X = X,
    t = t,

    # Results
    desc = desc,
    muR = muR,
    muD = muD,
    lr = lr,
    llr = llr,
    IFmuR = IFmuR,
    IFmuD = IFmuD,
    IFlmuR = IFlmuR,
    IFlmuD = IFlmuD,
    IFllr = IFllr,
    se_lmuR = se_lmuR,
    se_lmuD = se_lmuD,
    se_llr = se_llr,

    # Helper functions
    muR.fn = muR.fn,
    muD.fn = muD.fn,
    inc.d.fn = inc.d.fn,
    IFmuR.fn = IFmuR.fn,
    IFmuD.fn = IFmuD.fn
    )

  return(out)
}



#' Estimate the while-alive loss rate
#'
#' Estimate and make inference on the while-alive loss (or event) rate
#' across \eqn{J} groups under a user-specified loss function
#'
#' @param id A vector of id variable.
#' @param time A vector of follow-up times.
#' @param status A vector of event indicators:
#' \code{0 = censoring}, \code{1 = event}, \code{2 = death}.
#' @param trt A vector indicating treatment group (binary or multiclass).
#' @param Dweight A non-negative weight for death relative to the event.
#' Used only when \code{wD} is not supplied. Default is 0.
#' @param wH A function of \eqn{t} and \eqn{m} to weight recurrent events;
#' \eqn{t}: time, \eqn{m}: number of previous events.
#' Default is a constant function equal to 1.
#' @param wD A function of \eqn{t} to weight death.
#' Default is a constant function equal to \code{Dweight}.
#' @param rec Logical; if \code{TRUE}, allow recurrent events.
#' If \code{FALSE}, only the first event per subject is used (non-recurrent setting).
#'
#' @return An object of class \code{LRfit}, a list with components
#' \code{content} and \code{call}. The \code{content} component stores
#' group-specific fitted quantities and helper functions used by
#' downstream methods.
#'
#' @examples
#' data(hfaction_cpx12)
#' dat <- hfaction_cpx12
#' obj <- LRfit(dat$id, dat$time, dat$status, dat$trt)
#' print(obj)
#' summary(obj, tau = 4)
#' plot(obj, window = c(2, 4))
#'
#' @keywords LRfit
#'
#' @seealso \code{\link{print.LRfit}}, \code{\link{plot.LRfit}},
#' \code{\link{summary.LRfit}}
#' @export

LRfit=function(id,time,status,trt,Dweight=0,wH=NULL,wD=NULL,rec=TRUE){

  if (is.null(wH)){
    wH=function(t,k){
      return(1)
    }
  }
  if (is.null(wD)){
    wD=function(t){
      return(Dweight)
    }
  }

  groups <- sort(unique(trt))

  LRfit_g=function(g){
    return(LRfitone(id[trt==g],time[trt==g],status[trt==g],wH,wD,rec=rec))
  }

  obj <- sapply(groups,LRfit_g)
  colnames(obj) <- groups

  obj <- list(obj,match.call())
  names(obj) <-c("content","call")

  class(obj) <- "LRfit"
  return(obj)
}



LRfit_eval <- function(x, tau=NULL, window=NULL, common.tau=TRUE){

  groups <- colnames(x)

  # Maximum possible truncation time for comparison
  if (common.tau) {
    t.cmp <- min(sapply(x["X", ], max))
  }

  if (!is.null(tau) & !is.null(window)) {
    stop("Ambiguous input: Please provide either 'tau' or 'window', but not both.")
  }

  results <- lapply(groups, function(g) {
    x_g    <- x[, g]
    n      <- length(unique(x_g$id))
    X      <- x_g$X
    time   <- x_g$time
    status <- x_g$status
    t.g    <- max(X)  # group-specific truncation time

    muR.fn   <- x_g$muR.fn
    muD.fn   <- x_g$muD.fn
    IFmuR.fn <- x_g$IFmuR.fn
    IFmuD.fn <- x_g$IFmuD.fn
    inc.d.fn <- x_g$inc.d.fn

    # Evaluation horizon
    t.use <- if (common.tau) t.cmp else t.g

    # Window setting
    if(!is.null(tau) & is.null(window)) {
      if (tau > t.use) {
        window.g <- c(0, t.use)
      }
      else {
        window.g <- c(0, tau)
      }
    }

    if(is.null(tau) & !is.null(window)) {
      window.g <- sort(unique(c(0, window)))
      if (max(window.g) > t.use) {
        window.g <- window.g[window.g < t.use]
        window.g <- c(window.g, t.use)
      }
    }

    if(is.null(tau) & is.null(window)) {
      window.g <- c(0, t.use)
    }

    k <- length(window.g) - 1
    N_a <- N_b <- N_R <- N_D <- numeric(k)
    inc.d <- muR <- lmuR <- muD <- lmuD <- lr <- llr <- numeric(k)
    se_lmuR <- se_lmuD <- se_llr <- numeric(k)
    IF <- vector("list", k)

  for (j in 1:k) {
    a <- window.g[j]
    b <- window.g[j+1]

    # Summary statistics
    N_a[j] <- sum(X >= a)
    N_b[j] <- sum(X >= b)
    N_R[j] <- sum(status == 1 & time > a & time <= b)
    N_D[j] <- sum(status == 2 & time > a & time <= b)

    # Estimates
    inc.d[j] <- (inc.d.fn(b) - inc.d.fn(a))[1] / (inc.d.fn(b) - inc.d.fn(a))[2]
    muR[j] <- muR.fn(b) - muR.fn(a)
    muD[j] <- muD.fn(b) - muD.fn(a)
    lr[j] <- muR[j] / muD[j]

    lmuR[j] <- ifelse(muR[j]==0, NA_real_, log(muR[j]))
    lmuD[j] <- log(muD[j])
    llr[j] <-ifelse(lr[j]==0, NA_real_, log(lr[j]))

    # Influence Functions (IF) & SE
      IFlmuD.j <- (IFmuD.fn(b) - IFmuD.fn(a)) / muD[j]
      se_lmuD[j] <- sqrt(sum(IFlmuD.j^2) / n^2)

    if (lr[j]==0) {
      message(sprintf("Group %s: No event observed in interval (%.2f, %.2f].", g, a, b))
      IFlmuR.j <- matrix(NA_real_, nrow = n, ncol = 1)
      IFllr.j  <- matrix(NA_real_, nrow = n, ncol = 1)
      se_lmuR[j] <- NA_real_
      se_llr[j] <- NA_real_
    } else {
      IFlmuR.j <- (IFmuR.fn(b) - IFmuR.fn(a)) / muR[j]
      IFllr.j <- IFlmuR.j - IFlmuD.j
      se_lmuR[j] <- sqrt(sum(IFlmuR.j^2) / n^2)
      se_llr[j] <- sqrt(sum(IFllr.j^2) / n^2)
    }
    IF[[j]] <- cbind(IFllr.j, IFlmuR.j, IFlmuD.j)
  }

    return(list(
      tab = data.frame(
        group = g,
        a = window.g[1:k],
        b = window.g[2:(k+1)],
        inc.d = inc.d,
        lr = lr,
        llr = llr,
        se_llr = se_llr,
        N_a = N_a,
        N_b = N_b,
        N_R = N_R,
        N_D = N_D,
        muR = muR,
        lmuR = lmuR,
        se_lmuR = se_lmuR,
        muD = muD,
        lmuD = lmuD,
        se_lmuD = se_lmuD
        ),
      IF = IF
    ))
  })
  names(results) <- groups
  return(results)
}

