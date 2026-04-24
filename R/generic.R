#' Print method for LRfit objects
#'
#' Display overall summary statistics and interval-specific estimates
#' of while-alive loss rates for each treatment group.
#'
#' @param x An object returned by \code{\link{LRfit}}.
#' @param tau Optional scalar evaluation horizon. If provided, results
#' are summarized over \eqn{(0, \tau]}.
#' @param window Optional numeric vector of cut points defining
#' interval-specific summaries. Intervals are formed as \eqn{(a, b]}.
#' @param ... Further arguments passed to or from other methods.
#'
#' @return No return value; prints output to the console.
#'
#' @seealso \code{\link{LRfit}}, \code{\link{summary.LRfit}},
#' \code{\link{plot.LRfit}}, \code{\link{print.summary.LRfit}}
#'
#' @examples
#' data(hfaction_cpx12)
#' dat <- hfaction_cpx12
#'
#' # fit the model
#' obj <- LRfit(dat$id, dat$time, dat$status, dat$trt)
#'
#' # (1) overall summary
#' print(obj)
#'
#' # (2) summary up to a fixed horizon
#' print(obj, tau = 4)
#'
#' # (3) interval-specific summary
#' print(obj, window = c(2, 4))
#'
#' @export

print.LRfit <- function(x, tau=NULL, window=NULL, ...){
  op <- options(scipen = 999)
  on.exit(options(op))

  cat("Call:\n")
  print(x$call)

  x <- x$content
  J <- ncol(x)
  group <- colnames(x)

  # Overall #
  desc <- matrix(unlist(x["desc",]), J, 4, byrow=TRUE)
  desc <- data.frame(
    group = group,
    desc,
    row.names = NULL
  )
  colnames(desc) <- c("Group", "N", "Rec. event", "Death", "Med. Follow-up")
  cat("\nOverall summary:\n")
  print(desc, row.names = FALSE, ...)

  # Window / tau-specific summary #
  eval <- LRfit_eval(x, tau = tau, window = window, common.tau=FALSE)

  cat("\n")
  for(i in 1:J){
    tab_i <- eval[[i]]$tab

    out <- tab_i[, c("a", "b", "inc.d", "lr", "llr", "se_llr",
                     "N_a", "N_b", "N_R", "N_D", "muR", "muD")]

    colnames(out) <- c("Start", "End", "Inc.D", "LR", "logLR", "se(logLR)",
                       "At risk(a)", "At risk(b)", "Event", "Death",
                       "Cum.loss", "RMST")

    cat("Group =",group[i],"\n")
    print(out, row.names = FALSE, ...)
    cat("\n")
  }
}

utils::globalVariables("p.est")

#' Plot method for LRfit objects
#'
#' Plot results from while-alive loss rate analysis.
#' Depending on the arguments, this function produces either
#' survival-completed cumulative loss curves or interval-specific
#' point estimates with confidence intervals. If \code{tau} or
#' \code{window} is specified, interval-specific plots are produced.
#'
#' @param x An object returned by \code{\link{LRfit}}.
#' @param tau Optional scalar evaluation horizon.
#' @param window Optional numeric vector defining comparison intervals.
#' @param ref Optional reference group. If specified, the plot shows
#' loss rate ratios relative to the reference group.
#' @param group Treatment groups to be plotted. Defaults to all groups.
#' @param group.col A vector of colors for the plotted groups.
#' Its length must be at least the number of displayed groups.
#' @param conf Logical; if \code{TRUE}, add confidence intervals.
#' @param main A main title for the plot.
#' @param xlim,ylim Axis limits.
#' @param xlab,ylab Axis labels.
#' @param conf.lty Line type for confidence intervals.
#' @param size Point size for the error bar plot.
#' @param shape Point shape for the error bar plot.
#' @param lwd Line width.
#' @param dodge Horizontal dodge width for grouped error bar plots.
#' @param font.size Base font size for the ggplot theme.
#' @param level Confidence level for interval estimation. Default is \code{0.95}.
#' @param legend Logical; if \code{TRUE}, display the legend.
#' The placement depends on the plot type:
#' bottom right corner of the graph for cumulative-loss curves
#' and bottom for interval-specific ggplot displays.
#' If \code{FALSE}, no legend is shown.
#' @param ... Additional arguments passed to the underlying plotting function.
#'
#' @return A plot is produced. For cumulative loss curves, the function is called
#' for its side effects. For interval-specific plots, a ggplot object is returned.
#'
#' @seealso \code{\link{LRfit}}, \code{\link{summary.LRfit}},
#' \code{\link{print.LRfit}}
#'
#' @importFrom stats qnorm
#' @importFrom graphics lines legend plot
#' @importFrom ggplot2 ggplot aes geom_point scale_color_manual labs theme_minimal
#' @importFrom ggplot2 scale_y_log10 geom_hline coord_cartesian theme geom_errorbar
#' @importFrom ggplot2 position_dodge
#' @importFrom utils tail
#'
#' @examples
#' data(hfaction_cpx12)
#' dat <- hfaction_cpx12
#' obj <- LRfit(dat$id, dat$time, dat$status, dat$trt)
#'
#' # cumulative loss curves
#' plot(obj, conf = TRUE)
#'
#' # interval-specific loss rates
#' plot(obj, window = c(2, 4))
#'
#' # interval-specific loss rate ratios
#' plot(obj, window = c(2, 4), ref = 0)
#'
#' @export

plot.LRfit=function(x,tau=NULL,window=NULL,ref=NULL,group=NULL,group.col=NULL,conf=NULL,
                    main=NULL,xlim=NULL, ylim=NULL,xlab=NULL,ylab=NULL,
                    conf.lty=NULL,size=NULL,shape=NULL,lwd=NULL, dodge=NULL,font.size=NULL,level=0.95,
                    legend=TRUE,...){
  wd <- !is.null(tau) || !is.null(window)  # If tau or window is specified

  x <- x$content

  group <- if(is.null(group)) colnames(x) else as.character(group)

  # number of groups to be plotted
  J <- if(is.null(ref)) length(group) else length(group)-1

  if (is.null(group.col)){
    group.col<-c("red","blue","purple","yellow","green","brown")
  }

  if (length(group.col)<J){
    stop(paste0("Please specify a ", J,"-vector of colors in the group.col argument."))
  }

  if(is.null(xlab)) xlab="Follow-up time"


  ##======================================================
  ## Survival-completed cumulative loss
  ##======================================================
  if(!wd & is.null(ref)){
    if(is.null(ylab)) ylab="Survival-completed cumulative loss"
    if(is.null(conf)) conf=FALSE
    if(is.null(conf.lty)) conf.lty=3
    if(is.null(lwd)) lwd=2

    results<-list()
    xmax<-0
    ymax<-0
    za<-qnorm(0.5+level/2)

    for (j in 1:J){
      xj<-x[,group[j]]
      tj<-xj$t
      Lj<-tj * xj$lr
      sej<-xj$se_llr
      Lj_lo<-Lj*exp(-za*sej)
      Lj_hi<-Lj*exp(za*sej)

      results[[j]]=rbind(tj,Lj,Lj_lo,Lj_hi)
      xmax<-max(xmax,tj)
      ymax<-if(conf) max(ymax, Lj_hi, na.rm = TRUE) else max(ymax, Lj, na.rm=TRUE)
    }
    if(is.null(xlim)) xlim<-c(0,xmax)
    if(is.null(ylim)) ylim<-c(0,ymax)

    plot(NULL,xlab=xlab,ylab=ylab,main=main,xlim=xlim,ylim=ylim,...)

    # plot the curves
    for(j in 1:J){
      rj<-results[[j]]
      tj<-c(0,rj["tj",])
      Lj<-c(0,rj["Lj",])
      Lj_lo<-c(0,rj["Lj_lo",])
      Lj_hi<-c(0,rj["Lj_hi",])

      lines(tj,Lj,lty=1,lwd=lwd,col=group.col[j])
      if (conf){
        lines(tj,Lj_lo,lty=conf.lty,lwd=lwd,col=group.col[j])
        lines(tj,Lj_hi,lty=conf.lty,lwd=lwd,col=group.col[j])
      }
    }
    # if legend is true, print legend on the bottom right corner
    if (legend){
      legend("bottomright",lty=1,lwd=lwd,col=group.col[1:J],group)
    }
  }


  ##======================================================
  ## Error bar plot
  ##======================================================
  if(wd || !is.null(ref)){
    if(is.null(main)) main=""
    if(is.null(conf)) conf=TRUE
    if(is.null(size)) size=2
    if(is.null(shape)) shape=19
    if(is.null(conf.lty)) conf.lty=1
    if(is.null(lwd)) lwd=0.1
    if(is.null(dodge)) dodge=0.2
    if(is.null(font.size)) font.size=12

    eval <- LRfit_eval(x[, group, drop = FALSE], tau=tau, window=window, common.tau=TRUE)
    tab_list <- lapply(eval, function(z) z$tab)

    ## Loss Rate with C.I. ##
    tab <- do.call(rbind, tab_list)

    if(is.null(ref)){
      if(is.null(ylab)) ylab="Loss Rate (log-scale)"
      tab$p.est <- tab$lr
      tab$Lower <- exp(tab$llr - qnorm(0.5+level/2) * tab$se_llr)
      tab$Upper <- exp(tab$llr + qnorm(0.5+level/2) * tab$se_llr)
    }


    ## Loss Rate Ratio with C.I. ##
    if(!is.null(ref)){
      if(is.null(ylab)) ylab="Loss Rate Ratio (trt/ref)"

      ref <- as.character(ref)
      if (!ref %in% group){
        stop("Reference level specified is not a valid level of the treatment variable.\n")
      }
      group <- c(ref, setdiff(group, ref))
      tab_list <- tab_list[group]

      ctrl <- tab_list[[1]]
      tab <- list()

      for (j in 1:J){
        trt <- tab_list[[j+1]]
        lratio <- trt$llr - ctrl$llr
        ratio <- exp(lratio)
        se_lratio <- sqrt(trt$se_llr^2 + ctrl$se_llr^2)
        Lower <- exp(lratio - qnorm(0.5+level/2) * se_lratio)
        Upper <- exp(lratio + qnorm(0.5+level/2) * se_lratio)
        tab[[j]] <- data.frame(
          a=ctrl$a,
          b=ctrl$b,
          p.est=ratio,
          Lower=Lower,
          Upper=Upper,
          group = group[j+1]
        )
      }
      tab <- do.call(rbind, tab)
    }

    tab$window <- as.factor(paste0("(", round(tab$a,2), ", ", round(tab$b,2), "]"))
    tab$window <- factor(
      tab$window, levels = unique(tab$window[order(tab$b)])
    )
    tab <- subset(tab, p.est != 0)


    # Plotting
    pd <- position_dodge(width = dodge)

    p<- ggplot(tab, aes(x = window, group = group, color = group)) +
      geom_point(aes(y = p.est), shape = shape, size = size, position = pd) +
      scale_color_manual(values = group.col[1:J], name = "Group") +
      labs(x = xlab, y = ylab, title = main) +
      theme_minimal(base_size = font.size) +
      scale_y_log10()

    if(!is.null(ref)){
      p <- p + geom_hline(yintercept = 1, linetype = "dashed", color = "black")
    }
    if(!is.null(ylim)){
      p <- p + coord_cartesian(ylim = ylim)

    }
    if (legend){
      p <- p + theme(legend.position = "bottom",
                     legend.direction = "horizontal")
    } else{
      p <- p + theme(legend.position = "none")
    }
    if (conf){
      p <- p + geom_errorbar(aes(ymin = Lower, ymax = Upper),
                             position = pd, width = 0.1,
                             linetype = conf.lty, linewidth = lwd)
    }
    p
  }
}



#' Summary of the analysis results
#'
#' Summarize inferential results for while-alive log loss rates and
#' loss rate ratios over comparison intervals from an \code{LRfit} object.
#' Optionally, joint inference with log RMST can also be performed.
#'
#' @param object An object returned by \code{\link{LRfit}}.
#' @param tau Optional scalar evaluation horizon. If provided, results
#' are summarized over \eqn{(0, \tau]}.
#' @param window Optional numeric vector of cut points defining
#' comparison intervals. Intervals are formed as \eqn{(a, b]}.
#' @param ref The label of the group to be set as the reference.
#' Default is the first level by numerical or alphabetical order.
#' @param joint.test Logical; if \code{TRUE}, perform joint inference for
#' while-alive log loss rate and log RMST. Default is \code{FALSE}.
#' @param ... Further arguments passed to or from other methods.
#'
#' @return An object of class \code{summary.LRfit} with components
#' \itemize{
#'   \item \code{wd_tab}: a list of interval-specific inference tables for the
#'   log loss rate, with columns \code{Estimate}, \code{Std.Err},
#'   \code{Z value}, and \code{Pr(>|z|)}.
#'   \item \code{Dtab}: a list of interval-specific inference tables for
#'   log RMST.
#'   \item \code{chisq}, \code{pval}: interval-specific chi-square statistics
#'   and p-values for group differences in log loss rate.
#'   \item \code{joint_chisq}, \code{joint_pval}: interval-specific chi-square
#'   statistics and p-values for joint inference on log loss rate and log RMST,
#'   returned when \code{joint.test = TRUE}.
#'   \item \code{a}, \code{b}: interval start and end times.
#'   \item \code{J}: number of groups.
#'   \item \code{K}: number of comparison intervals.
#'   \item \code{joint.test}: logical indicator of whether joint inference
#'   was requested.
#' }
#'
#' @seealso \code{\link{LRfit}}, \code{\link{print.summary.LRfit}},
#' \code{\link{plot.LRfit}}
#'
#' @importFrom stats pchisq pnorm
#'
#' @examples
#' data(hfaction_cpx12)
#' dat <- hfaction_cpx12
#' obj <- LRfit(dat$id, dat$time, dat$status, dat$trt)
#'
#' # overall comparison
#' summary(obj)
#'
#' # comparison up to a fixed horizon
#' summary(obj, tau = 4)
#'
#' # interval-specific comparison
#' summary(obj, window = c(2, 4))
#'
#' # interval-specific comparison with joint test
#' summary(obj, window = c(2, 4), joint.test = TRUE)
#'
#' @export

summary.LRfit=function(object, tau=NULL, window=NULL, ref=NULL, joint.test=FALSE,...){

  x <- object$content
  call <- object$call

  # number of groups
  J <- ncol(x)
  group <- colnames(x)

  eval <- LRfit_eval(x, tau=tau, window=window, common.tau=TRUE)
  tab <- lapply(eval, function(z) z$tab)
  IF <- lapply(eval, function(z) z$IF)

  ## check on the reference level ##
  if (is.null(ref)){
    ref <- group[1]
  }else{
    ref <- as.character(ref)
    if (!ref %in% group){
      stop("Reference level specified is not a valid level of the treatment variable.\n")
    }else{
      group <- c(ref, setdiff(group, ref))
    }
  }

  tab <- tab[group]
  IF <- IF[group]

  ## Window-specific setup ##
  a = tab[[1]]$a
  b = tab[[1]]$b
  K = nrow(tab[[1]]) # number of windows

  ## Storage for window-specific inference results ##
  wd_tab = vector("list", K)
  chisq = numeric(K)
  pval = numeric(K)

  ## Storage for joint inference (LR + RMST) ##
  Rtab <- vector("list", K)
  Dtab <- vector("list", K)
  joint_chisq <- rep(NA_real_, K)
  joint_pval <- rep(NA_real_, K)


  for(k in 1:K){
    ## ----------------------------
    ## LR-only table
    ## ----------------------------
    ## Coefficient matrix for LR-only test ##
    # M: (J-1) x J
    # -1  1
    # -1    1
    # ...     1
    # -1        1
    M <- matrix(0,J-1,J)
    M[,1] <- -1
    for (j in 2:J){
      M[j-1,j]=1
    }

    tab.k = matrix(NA,J,4)
    rownames(tab.k) = c(paste0("Ref (Group ",group[1],")"),
                        paste0("Group ",group[2:J]," vs ",ref))
    colnames(tab.k) = c("Estimate", "Std.Err", "Z value", "Pr(>|z|)")

    llr <- sapply(tab, function(x) x$llr[k])
    se_llr <- sapply(tab, function(x) x$se_llr[k])
    tab.k[1,1] <- llr[1]
    tab.k[1,2] <- se_llr[1]

    # tab.k[2:J,1] <- M%*%llr
    # tab.k[2:J,2] <- sqrt(diag(M%*%diag(se_llr^2)%*%t(M)))

    for (j in 2:J) {
      tab.k[j,1] <- if (is.na(llr[j]) || is.na(llr[1])) NA else llr[j] - llr[1]
      tab.k[j,2] <- if (is.na(se_llr[j]) || is.na(se_llr[1])) NA else sqrt(se_llr[j]^2 + se_llr[1]^2)
    }

    tab.k[,3] <- tab.k[,1] / tab.k[,2]
    tab.k[,4] <- 2 * (1 - pnorm(abs(tab.k[,3])))

    wd_tab[[k]] <- tab.k

    ## (J-1)-d.f. test on Ratio ##
    chisq[k] <- t(M%*%llr) %*% solve(M%*%diag(se_llr^2)%*%t(M)) %*% (M%*%llr)
    pval[k] <- 1-pchisq(chisq[k], J-1)


    ## ----------------------------
    ## Joint test with lmuD
    ## ----------------------------
    if (joint.test) {
      ## Coefficient matrix for joint tests ##
      # M2: 2(J-1) x 2J
      # -1    1
      #    -1   1
      # -1        1
      #    -1       1
      # ...
      # -1              1
      #    -1             1
      M2 <- matrix(0, 2*(J-1), 2*J)
      M2[seq(1, 2*J-3, by = 2), 1] <- -1
      M2[seq(2, 2*J-2, by = 2), 2] <- -1
      for (j in 2:J){
        M2[(2*j - 3):(2*j - 2), (2*j - 1):(2*j)] <- diag(1, nrow = 2)
      }

      lmuR <- sapply(tab, function(z) z$lmuR[k])
      se_lmuR <- sapply(tab, function(z) z$se_lmuR[k])
      lmuD <- sapply(tab, function(z) z$lmuD[k])
      se_lmuD <- sapply(tab, function(z) z$se_lmuD[k])

      ## tables for lmuR and lmuD
      Rtab.k <- matrix(NA, J, 4)
      Dtab.k <- matrix(NA, J, 4)
      rownames(Rtab.k) <- rownames(tab.k)
      rownames(Dtab.k) <- rownames(tab.k)
      colnames(Rtab.k) <- colnames(tab.k)
      colnames(Dtab.k) <- colnames(tab.k)

      Rtab.k[1, 1] <- lmuR[1]
      Rtab.k[1, 2] <- se_lmuR[1]
      Dtab.k[1, 1] <- lmuD[1]
      Dtab.k[1, 2] <- se_lmuD[1]

      for (j in 2:J) {
        Rtab.k[j, 1] <- if (is.na(lmuR[j]) || is.na(lmuR[1])) NA else lmuR[j] - lmuR[1]
        Rtab.k[j, 2] <- if (is.na(se_lmuR[j]) || is.na(se_lmuR[1])) NA else sqrt(se_lmuR[j]^2 + se_lmuR[1]^2)

        Dtab.k[j, 1] <- if (is.na(lmuD[j]) || is.na(lmuD[1])) NA else lmuD[j] - lmuD[1]
        Dtab.k[j, 2] <- if (is.na(se_lmuD[j]) || is.na(se_lmuD[1])) NA else sqrt(se_lmuD[j]^2 + se_lmuD[1]^2)
      }

      Rtab.k[, 3] <- Rtab.k[, 1] / Rtab.k[, 2]
      Rtab.k[, 4] <- 2 * (1 - pnorm(abs(Rtab.k[, 3])))
      Dtab.k[, 3] <- Dtab.k[, 1] / Dtab.k[, 2]
      Dtab.k[, 4] <- 2 * (1 - pnorm(abs(Dtab.k[, 3])))

      Rtab[[k]] <- Rtab.k
      Dtab[[k]] <- Dtab.k

      ## build theta and covariance
      llr_lmuD <- rep(NA, 2*J)
      S_LRD <- matrix(0, 2*J, 2*J)

      for (j in 1:J) {
        llr_lmuD[(2*j - 1):(2*j)] <- c(llr[j], lmuD[j])

        IF.j <- IF[[j]][[k]]  # IF matrix for group j in window k
        n.j <- nrow(IF.j)
        V.j <- t(IF.j) %*% IF.j / (n.j^2)
        S_LRD[(2*j - 1):(2*j), (2*j - 1):(2*j)] <- V.j[c(1, 3), c(1, 3)]
      }

      joint_chisq[k] <- t(M2%*%llr_lmuD) %*% solve(M2%*%S_LRD%*%t(M2)) %*% (M2%*%llr_lmuD)
      joint_pval[k] <- 1 - pchisq(joint_chisq[k], 2*(J-1))
    }
  }

  result <- list(
    wd_tab = wd_tab,
    Rtab = Rtab,
    Dtab = Dtab,
    chisq = chisq,
    pval = pval,
    joint_chisq = joint_chisq,
    joint_pval = joint_pval,
    J = J,
    a = a,
    b = b,
    K = K,
    call = call,
    joint.test = joint.test
  )
  class(result) <- "summary.LRfit"
  return(result)
}



#' Print method for summary.LRfit objects
#'
#' Print interval-specific inference results for while-alive log loss rates,
#' including Wald tests, interval-specific joint tests, and point and
#' interval estimates for loss rate ratios.
#'
#' @param x An object returned by \code{\link{summary.LRfit}}.
#' @param ... Further arguments passed to or from other methods.
#'
#' @return No return value; prints output to the console.
#'
#' @seealso \code{\link{summary.LRfit}}, \code{\link{LRfit}}, \code{\link{print.LRfit}}
#'
#' @importFrom stats qnorm printCoefmat
#'
#' @export

print.summary.LRfit=function(x,...){

  cat("Call:\n")
  print(x$call)
  cat("\n")

  J = x$J; a = x$a; b = x$b; K = x$K
  chisq = x$chisq; pval = x$pval
  joint.test  <- x$joint.test

  for(k in 1:K){
    ## LR table
    tab.k<-x$wd_tab[[k]]
    cat("While-Alive log LR for (",a[k], ", ", b[k], "]", ":\n",sep="")
    printCoefmat(tab.k, P.values=TRUE, has.Pvalue=TRUE)
    cat("\n")

    cat("Test of group difference in LR\n")
    cat("X-squared = ", chisq[k], ", df = ",J-1,", p = ",pval[k], sep="")

    ## exponentiated LR ratio table
    beta <- tab.k[2:J,1]
    se <- tab.k[2:J,2]
    LRR <- cbind(exp(beta), exp(beta-qnorm(0.975)*se), exp(beta+qnorm(0.975)*se))
    colnames(LRR)<-c("LR ratio","95% lower CL","95% higher CL")
    rownames(LRR)<-rownames(tab.k)[2:J]
    cat("\n\n")
    cat("Point and interval estimates for the LR ratio:\n")
    print(LRR)

    if (joint.test){
      Rtab.k <- x$Rtab[[k]]
      Dtab.k <- x$Dtab[[k]]
      joint_chisq.k <- x$joint_chisq[k]
      joint_pval.k <- x$joint_pval[k]

      # cat("\n\n")
      # cat("Analysis of log cumulative loss for (", a[k], ", ", b[k], "]:\n", sep = "")
      # printCoefmat(Rtab.k, P.values = TRUE, has.Pvalue = TRUE)

      cat("\n\n")
      cat("Analysis of log RMST for (", a[k], ", ", b[k], "]:\n", sep = "")
      printCoefmat(Dtab.k, P.values = TRUE, has.Pvalue = TRUE)

      cat("\n\n")
      cat("Test of group difference in while-alive LR and RMST\n")
      cat("X-squared = ", joint_chisq.k, ", df = ", 2*(J-1),
          ", p = ", joint_pval.k, sep = "")
    }

    if (k != K) {
      cat("\n---------------------------------------------\n\n")
    } else {
      cat("\n")
    }
  }
}

