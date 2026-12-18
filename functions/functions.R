###################################################################################################
######################### Script with additional functions ########################################
###################################################################################################

#' Gaussian mixture modelling for the verification of reference intervals
#'
#' Fits a univariate Gaussian mixture using \code{Mclust()} and calculates the
#' 2.5th and 97.5th percentiles for each component on the original measurement
#' scale. The \code{mclust} package must be attached before calling this function.
#'
#' @param x Numeric vector of finite laboratory values. Missing and non-positive
#'   values are removed. At least 200 usable observations are recommended.
#' @param lognormal Required logical; if \code{TRUE}, clustering uses
#'   \code{log(x)} and component limits are back-transformed. If \code{FALSE},
#'   clustering uses the original values. There is no default.
#' @param remove.extremes Required logical; if \code{TRUE}, only values strictly
#'   below \code{median(x) + 6 * IQR(x)} are retained before fitting.
#' @param targets Optional numeric vector of length two containing lower and
#'   upper target limits to mark in the plot. These do not affect the fit.
#'   Default is \code{NULL}.
#' @param plot.it Logical; if \code{TRUE}, draws the histogram and mixture curves.
#'   Default is \code{TRUE}.
#' @param add.boxplot Logical; if \code{TRUE}, a boxplot is added to the histogram.
#'   Default is \code{TRUE}.
#' @param plot.legend Logical; if \code{TRUE}, adds component limits and
#'   percentages to the plot legend. Default is \code{TRUE}.
#' @param pos.legend Character string specifying the legend position, passed to
#'   \code{legend()}. Default is \code{"topright"}.
#' @param plot.bic Logical; if \code{TRUE} and \code{plot.it = TRUE}, also plots
#'   the Bayesian Information Criterion (BIC). Default is \code{FALSE}.
#' @param xlim Optional numeric vector of length two specifying the histogram's
#'   x-axis limits. Default is \code{NULL}, using the retained data range.
#' @param ylim Optional numeric vector of length two specifying the histogram's
#'   y-axis limits. Default is \code{NULL}, using the estimated density height.
#' @param main Character string specifying the plot title. Default is \code{""}.
#' @param xlab Character string specifying the x-axis label. Default is \code{""}.
#' @param hist.bins Integer giving the number of equally spaced histogram
#'   breakpoints when more than 200 values remain. Otherwise, Sturges' rule is
#'   used. Default is \code{50}.
#' @param model Optional variance model passed to \code{Mclust()}, for example
#'   \code{"E"} for equal or \code{"V"} for variable component variances.
#'   Default is \code{NULL}, allowing model selection by \code{Mclust()}.
#' @param n.cluster Optional integer or integer vector of candidate component
#'   counts passed as \code{G} to \code{Mclust()}. Default is \code{NULL}, using
#'   that function's candidate counts and BIC selection.
#' @param apply.rounding Logical; if \code{TRUE}, rounds component limits to
#'   \code{digits} decimal places. Default is \code{TRUE}. Component percentages
#'   and distribution parameters are always rounded separately.
#' @param digits Optional integer giving the decimal places for component limits
#'   and their legend labels. Default is \code{NULL}, deriving the precision from
#'   the median of the values used for clustering, on the log scale if requested.
#'
#' @return A named list with elements:
#' \describe{
#'   \item{n.cluster}{Selected component count, or text identifying the selected
#'     count and supplied candidates, wrapped in \code{noquote()}.}
#'   \item{stats}{Data frame with component limits \code{ll} and \code{ul},
#'     percentages, and \code{mean}/\code{sd} or \code{meanlog}/\code{sdlog}.}
#'   \item{y.max}{Height used to position plot annotations, or \code{NULL} when
#'     \code{plot.it = FALSE}.}
#'   \item{BIC}{BIC results returned by \code{Mclust()}.}
#' }
lab_mclust <- function(x, lognormal, remove.extremes, 
                       targets = NULL,
                       plot.it = TRUE, add.boxplot = TRUE, 
                       plot.legend = TRUE, pos.legend = "topright",
                       plot.bic = FALSE,
                       xlim = NULL, ylim = NULL,
                       main = "", xlab = "",
                       hist.bins = 50, model = NULL, n.cluster = NULL,
                       apply.rounding = TRUE, digits = NULL){
  
  x <- na.omit(as.numeric(x[x > 0]))
  lx <- length(x)
  
  if(lx < 200){
    warning(paste("The data has", lx, "numeric elements, where 200 are recommended."))
  }
  
  #x: original data (eventually truncated)
  if(remove.extremes){
    x <- x[x < (median(x) + 6 * IQR(x)) ]
  }
  
  #xx: logtransformed or untransformed data
  if(lognormal){
    xx <- log(x)
  }else{
    xx <- x
  }
  
  if(length(xx) < 200 & lx >= 200){
    warning(paste("After removal of extremes, the data has", length(xx), "numeric elements, where 200 are recommended."))
  }
  
  if(is.null(model)){
    mc <- Mclust(xx, G = n.cluster)
  }else{
    mc <- Mclust(xx, modelNames = model, G = n.cluster)
  }
  for (i in 1 : mc$G) {
    if(is.na(mc$parameters$variance$sigmasq[i])){
      mc$parameters$variance$sigmasq[i] <- mc$parameters$variance$sigmasq[1]
    }
  }
  res.tab <- data.frame(matrix(NA, mc$G, 5))
  for(i in 1 : mc$G){
    res.tab[i, 3] <- round(mc$parameters$pro[i] * 100, 1)
    res.tab[i, 4] <- round(mc$parameters$mean[i], 3)
    res.tab[i, 5] <- round(sqrt(mc$parameters$variance$sigmasq[i]), 3)
  }
  if(lognormal){
    colnames(res.tab) <- c("ll", "ul", "percent", "meanlog", "sdlog")
    for (i in 1 : mc$G) {
      res.tab[i, 1] <- qlnorm(0.025, mc$parameters$mean[i], sqrt(mc$parameters$variance$sigmasq[i]))
      res.tab[i, 2] <- qlnorm(0.975, mc$parameters$mean[i], sqrt(mc$parameters$variance$sigmasq[i]))
    }
  }else{
    colnames(res.tab) <- c("ll", "ul", "percent", "mean", "sd")
    for (i in 1 : mc$G) {
      res.tab[i, 1] <- qnorm(0.025, mc$parameters$mean[i], sqrt(mc$parameters$variance$sigmasq[i]))
      res.tab[i, 2] <- qnorm(0.975, mc$parameters$mean[i], sqrt(mc$parameters$variance$sigmasq[i]))
    }
  }
  if(is.null(digits)){
    digits <- 2 - floor(log10(median(xx)))
    if(digits < 0){digits <- 0}
  }
  if(apply.rounding){
    res.tab[, 1] <- round(res.tab[, 1], digits)
    res.tab[, 2] <- round(res.tab[, 2], digits)
  }
  
  y.max <- NULL
  if(plot.it){
    # the plot is made with original values x (not xx!)
    col = rainbow(max(9L, nrow(res.tab)))
    d <- density(x)
    y.max <- max(d$y) * 1.1
    if(add.boxplot){y.max <- y.max  * 1.4}
    if(length(x) > 200){
      breaks <- seq(0.9 * min(x), 1.1 * max(x), length.out = hist.bins)
    }else{
      breaks <- "Sturges"
    }
    if(is.null(xlim)){xlim <- c(min(x), max(x))}
    if(is.null(ylim)){ylim <- c(0, y.max * 1.1)}
    hist(x, freq = FALSE, 
         breaks = breaks,
         col = "white", border = "grey", 
         xlim = xlim, ylim = ylim, yaxt = "n",
         main = main, xlab = xlab, ylab = "")
    box()
    lines(d, lty = 2)
    if(add.boxplot){
      boxplot(x, horizontal = TRUE, at = y.max * 0.9, boxwex = y.max * 0.1, add = TRUE)
    }
    if(lognormal){
      for (i in 1 : nrow(res.tab)) {
        curve(dlnorm(x, meanlog = mc$parameters$mean[i], sdlog = sqrt(mc$parameters$variance$sigmasq[i])) * mc$parameters$pro[i],
              from = min(x), to = max(x), lwd = 2, col = col[i], add = TRUE)
      }
    }else{
      for (i in 1 : nrow(res.tab)) {
        curve(dnorm(x, mean = mc$parameters$mean[i], sd = sqrt(mc$parameters$variance$sigmasq[i])) * mc$parameters$pro[i],
              from = min(x), to = max(x), lwd = 2, col = col[i], add = TRUE)
      }
    }
    if(!is.null(targets)){
      lines(rep(targets[1], 2), c(0, y.max * 0.8), lty = 2)
      lines(rep(targets[2], 2), c(0, y.max * 0.8), lty = 2)
      text(targets, rep(y.max * 0.85, 2), targets)
    }
    if(plot.legend){
      legend(pos.legend, 
             paste0(round(res.tab$ll, digits), "-", round(res.tab$ul, digits),
                    " (", res.tab$percent, "%)"),
             lwd = 2, col = col[1 : nrow(res.tab)], cex = 0.8, bty = "n")
    }
    if(plot.bic){
      plot(mc$BIC)
    }
  }
  if(is.null(n.cluster)){n.c <- mc$G} else {
    n.c <- paste(mc$G, "from", deparse(n.cluster)) }
  return(list(n.cluster = noquote(n.c), 
              stats = res.tab, y.max = y.max,
              BIC = mc$BIC))
}

#' Apply the standard Box-Cox transformation
#'
#' Uses \code{log(x)} when \code{lambda = 0} and
#' \code{(x^lambda - 1) / lambda} otherwise. The transformation domain is not
#' checked by this helper.
#'
#' @param x Numeric vector of positive values to transform.
#' @param lambda Numeric scalar specifying the Box-Cox power parameter.
#'   Default is \code{1}.
#'
#' @return Numeric vector of transformed values, with the same length as
#'   \code{x}. Missing or out-of-domain values follow the usual R arithmetic
#'   behaviour.
box.cox.trans <- function(x,lambda=1){
  if (lambda==0){
    return(log(x))
  }else{
    return((x^lambda - 1)/lambda)
  }
}

#' Apply the inverse Box-Cox transformation
#'
#' Uses \code{exp(x)} when \code{lambda = 0} and
#' \code{(x * lambda + 1)^(1 / lambda)} otherwise. Inputs must lie in the
#' real-valued inverse transformation's domain; this helper does not validate it.
#'
#' @param x Numeric vector of values on the Box-Cox transformed scale.
#' @param lambda Numeric scalar specifying the Box-Cox power parameter used for
#'   the forward transformation. Default is \code{1}.
#'
#' @return Numeric vector on the original scale, with the same length as
#'   \code{x}. Invalid arithmetic can produce non-finite values.
box.cox.inv.trans <- function(x,lambda=1){
  if (lambda==0){
    return(exp(x))
  }else{
    return((x*lambda + 1)^(1/lambda))
  }
}

#' Approximate a standard-normal quantile confidence interval
#'
#' Calculates a symmetric normal-approximation interval around
#' \code{qnorm(p)} for a given sample size.
#'
#' @param p Numeric scalar strictly between zero and one specifying the quantile
#'   probability. Default is \code{0.975}.
#' @param alpha Numeric scalar strictly between zero and one specifying the
#'   significance level. Default is \code{0.1}, giving a 90 percent interval.
#' @param n Positive numeric scalar specifying the sample size.
#'   Default is \code{120}.
#'
#' @return Numeric vector of length two containing the lower and upper confidence
#'   bounds on the standard-normal scale.
i.norm <- function(p=0.975,alpha=0.1,n=120){
  half.width <- abs(qnorm(alpha/2)*sqrt(p*(1-p))/(dnorm(qnorm(p))*sqrt(n)))
  centre.point <- qnorm(p)
  return(c(centre.point-half.width,centre.point+half.width))
}

#' Transform lower and upper limits to a Box-Cox scale
#'
#' Applies \code{box.cox.trans()} separately to both limits. Despite its name,
#' this helper does not estimate a mean or standard deviation.
#'
#' @param ll Positive numeric lower limit.
#' @param ul Positive numeric upper limit.
#' @param lambda Numeric scalar specifying the Box-Cox power parameter.
#'   Default is \code{0}, using natural logarithms.
#'
#' @return Named list with \code{lower} and \code{upper}, containing the
#'   transformed lower and upper limits respectively.
compute.mu.sigma <- function(ll,ul,lambda=0){
  ll.t <- box.cox.trans(ll,lambda=lambda)
  ul.t <- box.cox.trans(ul,lambda=lambda)
  
  return(list(lower = ll.t, upper = ul.t))
}

#' Calculate VeRUS uncertainty margins on a Box-Cox scale
#'
#' Treats the supplied limits as the 2.5th and 97.5th percentiles, estimates the
#' corresponding normal mean and standard deviation after transformation, and
#' back-transforms quantile confidence bounds to the original scale. Inputs and
#' the inverse transformation's domain are not validated by this helper.
#'
#' @param ll Positive numeric scalar specifying the lower reference limit.
#' @param ul Positive numeric scalar greater than \code{ll}, specifying the upper
#'   reference limit.
#' @param lambda Required numeric scalar specifying the Box-Cox power parameter;
#'   \code{0} uses a logarithmic transformation.
#' @param delta Numeric scalar added to all bounds after back-transformation.
#'   Default is \code{0}.
#' @param p Numeric vector of length two specifying the probabilities whose
#'   confidence bounds are calculated. Default is \code{c(0.025, 0.975)}.
#' @param alpha Numeric scalar specifying the significance level of the quantile
#'   confidence intervals. Default is \code{0.1}, giving 90 percent intervals.
#' @param n Positive numeric scalar specifying the sample size used in the
#'   approximation. Default is \code{120}.
#'
#' @return A named list with elements:
#' \describe{
#'   \item{lower.lim.low}{Lower confidence bound for the first quantile.}
#'   \item{lower.lim.upp}{Upper confidence bound for the first quantile.}
#'   \item{upper.lim.low}{Lower confidence bound for the second quantile.}
#'   \item{upper.lim.upp}{Upper confidence bound for the second quantile.}
#' }
verus.limits <- function(ll, ul, lambda, delta=0, p=c(0.025,0.975), alpha=0.1, n=120){
  ll.t <- box.cox.trans(ll,lambda=lambda)
  ul.t <- box.cox.trans(ul,lambda=lambda)
  
  mu <- (ll.t + ul.t)/2
  sigma <- (ul.t - ll.t)/(qnorm(0.975)-qnorm(0.025)) #factor 3.92
  
  ll <- box.cox.inv.trans(i.norm(p=p[1],alpha=alpha,n=n)*sigma + mu,lambda=lambda) + delta 
  ul <- box.cox.inv.trans(i.norm(p=p[2],alpha=alpha,n=n)*sigma + mu,lambda=lambda) + delta 
  
  return(list(lower.lim.low=ll[1],lower.lim.upp=ll[2],upper.lim.low=ul[1],upper.lim.upp=ul[2]))
}

#' Calculate the mid-range coefficient of variation
#'
#' Expresses the interval width relative to the sum of its limits as
#' \code{(ul - ll) / (ul + ll)}.
#'
#' @param ll Numeric lower limit or vector of lower values.
#' @param ul Numeric upper limit or vector of upper values, compatible in length
#'   with \code{ll}.
#'
#' @return Numeric value or vector of relative widths. Missing values and zero
#'   denominators follow the usual R arithmetic behaviour.
mocov <- function(ll, ul){
  return((ul - ll) / (ul + ll))
}

### Modified for VeRUS from the reflimR package ###
#' Compare reference limits with target limits using uncertainty margins
#'
#' Calculates VeRUS margins for both intervals and assigns comparison colours
#' and deviation labels. An estimated limit inside its corresponding target
#' margin is green; otherwise, the estimated margin's endpoints are compared
#' with the target margin to select yellow or red.
#'
#' @param limits Numeric vector of length two containing positive, increasing
#'   lower and upper estimated reference limits.
#' @param targets Numeric vector of length two containing positive, increasing
#'   lower and upper target limits.
#' @param lambda Numeric scalar specifying the Box-Cox power parameter passed to
#'   \code{verus.limits()}. It must allow real-valued inverse transformations.
#'
#' @return A named list with elements:
#' \describe{
#'   \item{tol.lim}{Four uncertainty-margin bounds for the estimated limits.}
#'   \item{tol.tar}{Four uncertainty-margin bounds for the target limits.}
#'   \item{col.lim}{Two hexadecimal colours, including transparency, for the
#'     lower and upper estimated-limit comparisons.}
#'   \item{col.tar}{Two semitransparent grey colours for the target margins.}
#'   \item{dev.lim}{Named character vector for the lower and upper limits,
#'     describing agreement or the direction and degree of deviation.}
#' }
interpretation_VeRUS <- function(limits, targets, lambda){
  if(length(limits) != 2){stop("Limits must be a vector with length 2.")}
  if(limits[1] >= limits[2]){stop("The upper limit must be greater than the lower limit.")}
  if(limits[1] <= 0 | limits[2] <= 0){stop("Only positive limit values allowed.")}
  if(length(targets) != 2){stop("targets must be a vector with length 2.")}
  if(targets[1] >= targets[2]){stop("The upper target limit must be greater than the lower target limit.")}
  if(targets[1] <= 0 | targets[2] <= 0){stop("Only positive target values allowed.")}
  
  tol.lim <- unlist(verus.limits(limits[1], limits[2], lambda = lambda))
  col.lim <- c(lower.limit = rgb(0.7, 0.7, 0.7, 0.5), upper.limit = rgb(0.7, 0.7, 0.7, 0.5))
  dev.lim <- c(lower.limit = NA, upper.limit = NA)
  
  tol.tar <- unlist(verus.limits(targets[1], targets[2], lambda = lambda))
  col.tar <- col.lim
  if(limits[1] >= tol.tar[1] & limits[1] <= tol.tar[2]){
    col.lim[1] <-  rgb(0, 1, 0, 0.5)
  } else {
    if((tol.lim[1] >= tol.tar[1] & tol.lim[1] <= tol.tar[2]) |
       (tol.lim[2] >= tol.tar[1] & tol.lim[2] <= tol.tar[2])){
      col.lim[1] <- rgb(1, 1, 0, 0.5)
    } else {col.lim[1] <- rgb(1, 0, 0, 0.5)}
  }
  if(limits[2] >= tol.tar[3] & limits[2] <= tol.tar[4]){
    col.lim[2] <-  rgb(0, 1, 0, 0.5)
  } else {
    if((tol.lim[3] >= tol.tar[3] & tol.lim[3] <= tol.tar[4]) |
       (tol.lim[4] >= tol.tar[3] &  tol.lim[4] <= tol.tar[4])){
      col.lim[2] <- rgb(1, 1, 0, 0.5)
    } else {col.lim[2] <- rgb(1, 0, 0, 0.5)}
  }
  dev.lim[1 : 2] <- c("within tolerance", "within tolerance")
  for(i in 1 : 2){
    if(col.lim[i] == rgb(1, 1, 0, 0.5)){
      if(limits[i] < targets[i]){
        dev.lim[i] <- "slightly decreased"
      } else {
        dev.lim[i] <- "slightly increased"
      }
    }
    if(col.lim[i] == rgb(1, 0, 0, 0.5)){
      if(limits[i] < targets[i]){
        dev.lim[i] <- "markedly decreased"
      } else {
        dev.lim[i] <- "markedly increased"
      }
    }
  }
  return(list(tol.lim = tol.lim, tol.tar = tol.tar,
              col.lim = col.lim, col.tar = col.tar,
              dev.lim = dev.lim))
}

#' Parse numeric values from mixed CSV or Excel columns
#'
#' Converts decimal commas to decimal points and trims surrounding whitespace
#' before numeric conversion. Censored results such as \code{"<5"} are not
#' interpreted as measured numbers. Conversion warnings are suppressed.
#'
#' @param x Numeric vector, or a vector convertible to character, such as a
#'   character or factor column from an imported dataset.
#'
#' @return Numeric vector with the same length and order as \code{x}.
#'   Unparseable text becomes \code{NA}. Numeric input is returned as numeric;
#'   non-finite numeric values are not removed.
parse_numeric_values <- function(x) {
  if (is.numeric(x)) return(as.numeric(x))
  values <- chartr(",", ".", trimws(as.character(x)))
  suppressWarnings(as.numeric(values))
}

#' Check whether a result contains usable positive reference limits
#'
#' Tests the first two reference limits and the absence of a stored error.
#' Additional limits and other report fields are not checked.
#'
#' @param report Result list containing a numeric \code{limits} vector and an
#'   optional \code{error} field. May also be \code{NULL}.
#'
#' @return Single logical value: \code{TRUE} if \code{error} is \code{NULL}, at
#'   least two finite numeric limits exist, the lower limit is positive, and the
#'   upper limit is greater than the lower limit; otherwise \code{FALSE}.
has_valid_reference_limits <- function(report) {
  limits <- report$limits
  is.null(report$error) && is.numeric(limits) && length(limits) >= 2L &&
    all(is.finite(limits[1:2])) && limits[1] > 0 && limits[2] > limits[1]
}

#' Estimate reference limits while retaining warning messages
#'
#' Calls \code{reflimR::reflim()} and attaches unique warning messages to its
#' result so that they can be displayed in the application. Warnings are
#' captured without being muffled; errors propagate to the caller.
#'
#' @param ... Arguments passed unchanged to \code{reflimR::reflim()}, including
#'   the laboratory values and any estimation, target or plotting options.
#'
#' @return Result list returned by \code{reflimR::reflim()}, with an additional
#'   \code{warnings} character vector containing unique messages in their first
#'   occurrence order, or \code{character(0)} if no warnings occurred.
reflim_with_warnings <- function(...) {
  warnings <- character()
  result <- withCallingHandlers(
    reflimR::reflim(...),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
    }
  )
  result$warnings <- unique(warnings)
  result
}

#' Estimate reference intervals with VeRUS uncertainty margins
#'
#' Uses the distribution selection, iterative boxplot and truncated Q-Q
#' estimation helpers from \code{reflimR}, then calculates uncertainty margins
#' using the supplied Box-Cox parameter. The \code{reflimR} package must be
#' attached before calling this function.
#'
#' @param x Numeric vector of finite, positive laboratory values. Missing values
#'   are omitted. Non-numeric input is coerced using \code{as.numeric()}, and
#'   non-positive values are removed with a warning.
#' @param lognormal Logical selecting a lognormal distribution when \code{TRUE}
#'   or a normal distribution when \code{FALSE}. Default is \code{NULL}, choosing
#'   the distribution automatically with \code{lognorm()}.
#' @param targets Optional numeric vector of length two containing positive,
#'   increasing lower and upper target limits. Unsuitable targets are discarded
#'   with a warning. Default is \code{NULL}.
#' @param perc.trunc Numeric tail-truncation percentage passed to
#'   \code{iboxplot()} and \code{truncated_qqplot()}. Default is \code{2.5}.
#' @param n.min Recommended minimum number of usable observations before and
#'   after truncation. Default is \code{200}. Smaller samples trigger a warning
#'   and lower this threshold internally to 40; fewer than 40 values before or
#'   after truncation return a report with unavailable estimates.
#' @param apply.rounding Logical; if \code{TRUE}, rounds estimated limits and
#'   uncertainty margins using precision derived from the data median. Also
#'   passed to the \code{reflimR} estimation helpers. Default is \code{TRUE}.
#' @param plot.it Logical; if \code{TRUE}, draws the reference-interval histogram.
#'   Default is \code{TRUE}.
#' @param plot.all Logical; if \code{TRUE}, enables plotting and also displays
#'   distribution selection, iterative boxplot and Q-Q diagnostics in a
#'   four-panel layout. Default is \code{FALSE}.
#' @param print.n Logical; if \code{TRUE}, adds the observation count after
#'   truncation to the histogram. Default is \code{TRUE}.
#' @param main Character string specifying the histogram title.
#'   Default is \code{"Reference intervals"}.
#' @param xlab Character string specifying the plot's x-axis label.
#'   Default is \code{"x"}.
#' @param lambda Required numeric scalar specifying the Box-Cox power parameter
#'   for uncertainty margins. It must allow real-valued inverse transformations.
#'
#' @return A named result list with elements:
#' \describe{
#'   \item{stats}{Estimated mean and standard deviation, or \code{meanlog} and
#'     \code{sdlog}, together with counts before and after truncation.}
#'   \item{lognormal}{Distribution flag, or its input value on an early return.}
#'   \item{limits}{Lower and upper reference limits followed by four
#'     uncertainty-margin bounds; unavailable values are \code{NA}.}
#'   \item{targets}{Target limits followed by their four uncertainty-margin
#'     bounds; \code{NA} when targets are absent or discarded.}
#'   \item{perc.norm}{Estimated percentage attributed to the central
#'     distribution by \code{iboxplot()}.}
#'   \item{confidence.int}{Confidence bounds for the reference limits returned
#'     by \code{conf_int95()}, or \code{NA} placeholders on an early return.}
#'   \item{interpretation}{Lower and upper limit deviation labels, or
#'     \code{NA} when no target comparison is available.}
#'   \item{remarks}{Message describing a sample-size or estimation limitation,
#'     or \code{NA} if no remark was assigned.}
#' }
reflim_VeRUS <- function(x, lognormal = NULL, targets = NULL,
                         perc.trunc = 2.5, n.min = 200, apply.rounding = TRUE,
                         plot.it = TRUE, plot.all = FALSE, print.n = TRUE,
                         main = "Reference intervals", xlab = "x", lambda){
  
  xx <- na.omit(x)
  
  result <- list(stats = c(mean = NA, sd = NA, n.total = NA, n.trunc = NA),
                 lognormal = lognormal,
                 limits = c(lower.lim = NA, upper.lim = NA,
                            lower.lim.low = NA, lower.lim.upp = NA,
                            upper.lim.low = NA, upper.lim.upp = NA),
                 targets = c(lower.lim = NA, upper.lim = NA,
                             lower.lim.low = NA, lower.lim.up = NA,
                             upper.lim.low = NA, upper.lim.upp = NA),
                 perc.norm = NA,
                 confidence.int = c(lower.lim.low = NA, lower.lim.upp = NA,
                                    upper.lim.low = NA, upper.lim.upp = NA,
                                    n = NA),
                 interpretation = c(lower.limit = NA, upper.limit = NA),
                 remarks = NA)
  
  if(!is.numeric(xx)){
    warning("x must be numeric. Non-numeric values removed.")
    
    xx <- as.numeric(xx)
    xx <- na.omit(xx)
    
    result$remarks <- "Non-numeric values removed"
  }
  if(min(xx) <= 0){
    warning("Only positive values allowed. values <= 0 removed.")
    xx <- xx[xx > 0]
    result$remarks <- "Values <= 0 removed"
  }
  if(!is.null(targets)){
    
    targets <- na.omit(as.numeric(targets))
    
    if(length(targets) != 2){
      warning("targets must be a vector with length 2. NA not allowed. Targets removed.")
      targets = NULL
      result$remarks <- "Unsuitable target values removed"
    }
  }
  if(!is.null(targets)){
    if(is.na(targets[1]) | is.na(targets[2])){
      warning("Targets must be numeric. NA not allowed. Targets removed.")
      targets = NULL
      result$remarks <- "Unsuitable target values removed"
    }
  }
  if(!is.null(targets)){
    if(targets[1] >= targets[2]){
      warning("The upper target limit must be greater than the lower target limit. Targets removed. ")
      targets = NULL
      result$remarks <- "Unsuitable target values removed"
    }
  }
  if(!is.null(targets)){
    if(targets[1] <= 0 | targets[2] <= 0){
      warning("Only positive target values allowed. Targets removed.")
      targets = NULL
      result$remarks <- "Unsuitable target values removed"
    }
  }
  n <- length(xx)
  if(n < 40){
    warning(paste("n = ", n, ". The absolute minimum for reference limit estimation is 40. NAs returned."))
    result$stats[3] <- n
    result$remarks <- "Total n < 40"
    return(result)
  }
  if(n < n.min){
    warning(paste("n =", n, "where a minimum of", n.min, "is required. n.min has been set to 40 at a potential loss of accuracy."))
    result$stats[3] <- n
    result$remarks <- "Attention: low n."
    n.min <- 40
  }
  
  digits <- adjust_digits(median(xx))$digits
  if(is.null(lognormal)){
    plot.logtype <- TRUE
    lognormal <- lognorm(xx, plot.it = FALSE)$lognormal
  } else {
    plot.logtype <- FALSE
  }
  
  res.lognorm <- lognorm(xx, plot.it = FALSE)
  res.trunc <- iboxplot(xx, lognormal = lognormal,
                        perc.trunc = perc.trunc,
                        apply.rounding = apply.rounding,
                        plot.it = FALSE)
  n.trunc <- length(res.trunc$trunc)
  if(n.trunc < 40){
    warning(paste("n = ", n.trunc, "after truncation. The absolute minimum for reference limit estimation is 40. NAs returned."))
    result$stats[3] <- n
    result$stats[4] <- n.trunc
    result$remarks <- "n < 40 after truncation."
    return(result)
  }
  if(n.trunc < n.min){
    warning(paste("n.trunc =", n.trunc, "where a minimum of", n.min, "is required. n.min has been set to 40 at a potential loss of accuracy."))
    result$stats[3] <- n
    result$stats[4] <- n.trunc
    result$remarks <- "Low n after truncation."
    n.min <- 40
  }
  res.qq <- truncated_qqplot(res.trunc$trunc, lognormal = lognormal,
                             perc.trunc = perc.trunc, n.min = n.min,
                             apply.rounding = apply.rounding, plot.it = FALSE)$result
  res.ci <- conf_int95(n = n,
                       lower.limit = as.numeric(res.qq[3]),
                       upper.limit = as.numeric(res.qq[4]),
                       lognormal = lognormal, apply.rounding = apply.rounding)
  if(res.qq[3] > 0){
    res.pu <- unlist(verus.limits(as.numeric(res.qq[3]), as.numeric(res.qq[4]), lambda = lambda))
  } else {
    warning("Estimated lower limit <= 0. No tolerance limits calculated. No graphics produced.")
    res.pu <- rep(NA, 4)
    targets = NULL
    result$remarks <- "Lower limit <= 0"
  }
  
  res.lim <- c(as.numeric(res.qq[3 : 4]), as.numeric(res.pu))
  names(res.lim) <- c("lower.lim", "upper.lim", "lower.lim.low", "lower.lim.upp", "upper.lim.low", "upper.lim.upp")
  if(apply.rounding){res.lim <- round(res.lim, digits)}
  res.tar <- c(lower.lim = NA, upper.lim = NA,
               lower.lim.low = NA, lower.lim.up = NA,
               upper.lim.low = NA, upper.lim.upp = NA)
  dev.lim <- c(lower.limit = NA, upper.limit = NA)
  if(!is.null(targets)){
    ip <- interpretation_VeRUS(res.lim[1 : 2], targets, lambda)
    res.tar[1 : 2] <- targets
    res.tar[3 : 6] <- ip$tol.tar
    if(apply.rounding){res.tar <- round(res.tar, digits)}
    dev.lim <- ip$dev.lim
  }
  if(res.qq[3] > 0){
    if(plot.all){plot.it <- TRUE}
    if(plot.all){
      oldpar <- par(mfrow = c(2, 2))
      on.exit(par(oldpar))
    }
    if(plot.it){
      rh <- ri_hist_VeRUS(xx, lognormal = lognormal, stats = res.qq[1 : 2],
                          limits = res.qq[3 : 4], targets = targets,
                          perc.norm = res.trunc$perc.norm,
                          main = main, xlab = xlab, lambda = lambda)
      if(print.n){
        legend("topright", legend = paste("n =", n.trunc, "after truncation"),
               bty = "n", cex = 0.75)
      }
    }
    if(plot.all){
      lognorm(xx, main = "Step 1: Bowley skewness", xlab = "", plot.logtype = plot.logtype)
      iboxplot(xx, lognormal = lognormal, perc.trunc = perc.trunc,
               apply.rounding = apply.rounding,
               main = "Step 2: iBoxplot", xlab = "")
      truncated_qqplot(res.trunc$trunc, lognormal = lognormal,
                       perc.trunc = perc.trunc, n.min = n.min,
                       apply.rounding = apply.rounding,
                       main = "Step 3: Q-Q plot", xlab = "", ylab = "")
    }
  }
  
  result$stats = c(res.qq[1 : 2], n.total = n, n.trunc = n.trunc)
  result$lognormal = lognormal
  result$limits = res.lim
  result$targets = res.tar
  result$perc.norm = res.trunc$perc.norm
  result$confidence.int = res.ci[1 : 4]
  result$interpretation = dev.lim
  
  return(result)
}

#' Plot reference intervals and VeRUS uncertainty margins
#'
#' Draws a histogram, empirical and fitted densities, estimated reference limits,
#' and optional target limits with their uncertainty margins. The \code{reflimR}
#' package must be attached for the precision helper \code{adjust_digits()}.
#'
#' @param x Numeric vector of finite, positive laboratory values. Missing values
#'   are omitted. At least 40 observations are required before optional removal
#'   of extreme values.
#' @param lognormal Logical; if \code{TRUE}, draws the fitted lognormal density.
#'   If \code{FALSE}, draws the fitted normal density.
#' @param stats Numeric vector of length two containing the fitted mean and
#'   standard deviation, or \code{meanlog} and \code{sdlog} when
#'   \code{lognormal = TRUE}.
#' @param limits Numeric vector of length two containing positive, increasing
#'   lower and upper estimated reference limits.
#' @param perc.norm Numeric scalar giving the estimated percentage attributed to
#'   the central distribution; scales the fitted density by \code{perc.norm / 100}.
#' @param targets Optional numeric vector of length two containing positive,
#'   increasing lower and upper target limits. Default is \code{NULL}.
#' @param remove.extremes Logical; if \code{TRUE}, removes observations above
#'   \code{median(x) + 8 * IQR(x)} before plotting. Default is \code{TRUE}.
#' @param main Character string specifying the plot title.
#'   Default is \code{"reflim"}.
#' @param xlab Character string specifying the x-axis label. Default is \code{"x"}.
#' @param lambda Required numeric scalar specifying the Box-Cox power parameter
#'   for uncertainty margins. It must allow real-valued inverse transformations.
#'
#' @return Named list with \code{lognormal} (the supplied distribution flag),
#'   \code{percent_normal} (the supplied central-distribution percentage), and
#'   \code{interpretation} (lower and upper deviation labels, or \code{NA} when
#'   no target limits were supplied). The plot is drawn on the active device.
ri_hist_VeRUS <- function(x, lognormal, stats, limits, perc.norm,
                          targets = NULL, remove.extremes = TRUE,
                          main = "reflim", xlab = "x", lambda){
  
  xx <- na.omit(x)
  if(!is.numeric(xx)){stop("x must be numeric.")}
  if(min(xx) <= 0){stop("x must be a vector of positive numbers.")}
  if(length(stats) != 2){stop("stats must be a vector with length 2 containing mean (or meanlog) and sd (or sdlog).")}
  if(length(limits) != 2){stop("limits must be a vector with length 2.")}
  if(is.numeric(limits)){
    if(limits[1] >= limits[2]){stop("The upper limit must be greater than the lower limit.")}
    if(limits[1] <= 0 | limits[2] <= 0){stop("Only positive limit values allowed.")}
  }
  if(!is.null(targets)){
    if(length(targets) != 2){stop("targets must be a vector with length 2.")}
    if(targets[1] >= targets[2]){stop("The upper target limit must be greater than the lower target limit.")}
    if(targets[1] <= 0 | targets[2] <= 0){stop("Only positive limit values allowed.")}
  }
  
  digits <- adjust_digits(median(xx))$digits
  n <- length(xx)
  if(n < 40){{stop(paste0("n = ", n, ". The absolute minimum for reference limit estimation is 40."))}}
  
  if(remove.extremes){xx <- xx[xx <= median(xx) + 8 * IQR(xx)]}
  if(n < 200){breaks <- "Sturges"} else {
    difference <- max(xx) - min(xx)
    from = min(xx) - 0.1 * difference
    if(from < 0) {from <- 0}
    to = max(xx) + 0.1 * difference
    if(to < limits[2]) { to <- limits[2] + 0.1 * difference}
    breaks <- seq(from = from, to = to, by = (limits[2] - limits[1]) / 10)
  }
  d <- density(xx)
  d.max <- max(d$y)
  
  if(lognormal){
    d1 <- dlnorm(d$x, stats[1], stats[2])
  } else {
    d1 <- dnorm(d$x, stats[1], stats[2])
  }
  
  tol.lim <- unlist(verus.limits(limits[1], limits[2], lambda = lambda))
  col.lim <- c(rgb(0.7, 0.7, 0.7, 0.5), rgb(0.7, 0.7, 0.7, 0.5))
  dev.lim <- c(lower.limit = NA, upper.limit = NA)
  
  if(!is.null(targets)){
    ip <- interpretation_VeRUS(limits, targets, lambda)
    tol.lim <- ip$tol.lim
    tol.tar <- ip$tol.tar
    col.lim <- ip$col.lim
    col.tar <- ip$col.tar
    dev.lim <- ip$dev.lim
  }
  
  hist(xx, freq = FALSE, breaks = breaks, yaxt = "n",
       ylim = c(0, max(d.max, max(d1 * perc.norm / 100))),
       col = "white", border = "grey",
       main = main, xlab = xlab, ylab = "")
  
  if(!is.null(targets)){
    rect(tol.tar[1], 0, tol.tar[2], d.max * 0.8, col = col.tar[1], border = NA)
    rect(tol.tar[3], 0, tol.tar[4], d.max * 0.8, col = col.tar[2], border = NA)
  }
  rect(tol.lim[1], 0, tol.lim[2], d.max * 0.8, col = col.lim[1], border = NA)
  rect(tol.lim[3], 0, tol.lim[4], d.max * 0.8, col = col.lim[2], border = NA)
  
  lines(d, lty = 3)
  lines(d$x, d1 * perc.norm / 100, lwd = 2, col = "blue")
  d2 <- d$y - d1
  d2[d2 < 0] <- 0
  lines(d$x, d2, col = "red", lty = 2)
  
  lines(rep(limits[1], 2), c(0, d.max * 0.8), lty = 2)
  lines(rep(limits[2], 2), c(0, d.max * 0.8), lty = 2)
  text(limits, rep(d.max * 0.85, 2), round(limits, digits))
  if(!is.null(targets)){
    lines(rep(targets[1], 2), c(0, d.max * 0.8))
    lines(rep(targets[2], 2), c(0, d.max * 0.8))
    text(targets[1 : 2], rep(d.max * 0.92, 2),
         round(targets[1 : 2], digits), col = "grey")
  }
  return(list(lognormal = lognormal, percent_normal = perc.norm, interpretation = dev.lim))
}

#' Create distinct CSV basenames for reference-interval exports
#'
#' Replaces characters other than letters, digits, underscores and hyphens,
#' trims leading and trailing separators, and prefixes common reserved Windows
#' device names. Duplicate basenames are made unique without regard to case.
#'
#' @param analytes Character vector of analyte names, in the desired export order.
#'   Missing names and names that become empty are replaced with \code{"Analyte"}.
#'
#' @return Character vector of the same length and order as \code{analytes},
#'   containing basenames with a \code{.csv} extension and numeric suffixes where
#'   needed to avoid collisions. No files are created.
reference_interval_filenames <- function(analytes) {
  stems <- gsub("[^[:alnum:]_-]+", "_", analytes)
  stems <- gsub("^[-_]+|_+$", "", stems)
  stems[is.na(stems) | !nzchar(stems)] <- "Analyte"
  reserved <- grepl("^(CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])$", stems, ignore.case = TRUE)
  stems[reserved] <- paste0("Analyte_", stems[reserved])

  filenames <- character(length(stems))
  for (i in seq_along(stems)) {
    candidate <- stems[i]
    suffix <- 1L
    while (tolower(paste0(candidate, ".csv")) %in% tolower(filenames)) {
      candidate <- paste0(stems[i], "_", suffix)
      suffix <- suffix + 1L
    }
    filenames[i] <- paste0(candidate, ".csv")
  }
  filenames
}

#' Calculate zlog values relative to a reference interval
#'
#' Standardizes natural-log measurements so that the lower and upper reference
#' limits correspond approximately to -1.96 and +1.96. The denominator uses
#' \code{(log(U) - log(L)) / 3.919928}.
#'
#' @param x Numeric vector of laboratory values. Positive finite values have
#'   finite logarithms; zero yields \code{-Inf}, negative values yield
#'   \code{NaN}, and missing values remain \code{NA}.
#' @param L Finite positive numeric scalar specifying the lower reference limit.
#'   Default is \code{0}, which is treated as an invalid interval.
#' @param U Finite numeric scalar greater than \code{L}, specifying the upper
#'   reference limit. Default is \code{0}, which is treated as an invalid interval.
#'
#' @return Numeric vector of zlog values with the same length as \code{x}.
#'   Returns only \code{NA} values if the reference limits do not define a finite,
#'   positive, increasing interval.
zlog <- function(x,L=0,U=0){
  if (length(L) != 1L || length(U) != 1L ||
      !is.finite(L) || !is.finite(U) || L <= 0 || U <= L) {
    return(rep(NA_real_, length(x)))
  }
  
  logl <- log(L)
  logu <- log(U)
  mu.log <- (logl+logu)/2
  sigma.log <- (logu - logl)/(3.919928)
  
  result <- (log(x)-mu.log)/sigma.log
  result[is.na(x)] <- NA_real_
  return(result)
}

#' Round the numeric columns of a data frame
#'
#' Identifies columns with numeric mode and applies \code{round()} to them,
#' leaving other columns unchanged.
#'
#' @param x Data frame containing numeric and optionally non-numeric columns.
#' @param digits Numeric scalar specifying the number of decimal places passed
#'   to \code{round()}. Negative values round to powers of ten.
#'
#' @return Data frame with the same rows and columns as \code{x}, with numeric
#'   columns rounded to the requested precision.
round_df <- function(x, digits) {
  numeric_columns <- sapply(x, mode) == 'numeric'
  x[numeric_columns] <-  round(x[numeric_columns], digits)
  return(x)
}

#' Map zlog values to a blue-white-red colour gradient
#'
#' Calculates red, green and blue channels using sigmoid curves. The default
#' parameters give blue for low values, white near zero and red for high values.
#' Missing channel values are replaced with 255, giving white for missing input.
#' For each two-element parameter vector, the first element controls the red
#' and blue channels and the second controls green.
#'
#' @param x Numeric vector of zlog values to colour.
#' @param hex Logical selecting hexadecimal colour strings when \code{TRUE}, or
#'   numeric RGB channel values when \code{FALSE}. Default is \code{TRUE}.
#' @param a Numeric vector of length two specifying the channel offsets.
#'   Default is \code{c(0, 20)}.
#' @param w Numeric vector of length two specifying the channel amplitudes.
#'   Default is \code{c(255, 235)}.
#' @param t Positive numeric vector of length two specifying the sigmoid shape
#'   parameters. Default is \code{c(4, 4)}.
#' @param s Numeric vector of length two specifying the sigmoid slopes.
#'   Default is \code{c(1.5, 1.5)}.
#' @param m Numeric vector of length two specifying the sigmoid shifts.
#'   Default is \code{c(-4, -6)}.
#'
#' @return With \code{hex = TRUE}, a character vector of hexadecimal colours,
#'   one per input value. With \code{hex = FALSE}, a numeric vector containing
#'   all red channel values, then all green values, then all blue values, with
#'   total length \code{3 * length(x)}.
zlogcolor <- function(x, hex = TRUE,
                      a = c(0, 20), w = c(255, 235), t = c(4, 4),
                      s = c(1.5, 1.5), m = c(-4, -6)){
  
  R = round(a[1] + w[1] / ((1 + t[1] * exp(-s[1] * ( x - m[1]))) ^ (1 / t[1])))
  B = round(a[1] + w[1] / ((1 + t[1] * exp(-s[1] * (-x - m[1]))) ^ (1 / t[1])))
  
  G = round(a[2] + w[2] / ((1 + t[2] * exp(-s[2] * (-abs(x) - m[2]))) ^ (1 / t[2])))
  
  R[is.na(R)] <- 255
  B[is.na(B)] <- 255
  G[is.na(G)] <- 255
  
  ifelse (hex,
          return(rgb(R, G, B, max = 255)),
          return(c(R, G, B)))
  
}

#' Choose contrasting grayscale colours for zlog table cells
#'
#' Selects text or background colours using a one-sided zlog threshold. Missing
#' input values are assigned black in either mode.
#'
#' @param x Numeric vector of zlog values.
#' @param hex Logical selecting hexadecimal colour strings when \code{TRUE}, or
#'   numeric RGB channel values when \code{FALSE}. Default is \code{TRUE}.
#' @param threshold Numeric scalar specifying the threshold magnitude.
#'   Default is \code{8}.
#' @param background Logical selecting the colour rule. With \code{FALSE}, text
#'   is white below \code{-threshold} and black otherwise. With \code{TRUE}, the
#'   background is grey (channel value 192) above \code{threshold} and white
#'   otherwise. Default is \code{FALSE}.
#'
#' @return With \code{hex = TRUE}, a character vector of hexadecimal grayscale
#'   colours, one per input value. With \code{hex = FALSE}, a numeric vector
#'   containing all red channel values, then all green values, then all blue
#'   values, with total length \code{3 * length(x)}.
highzlogvalues <- function(x, hex = TRUE, threshold = 8, background = FALSE){
  
  if(!background){
    G = ifelse(x < -threshold, 255, 0)
  } else{
    G = ifelse(x > threshold, 192, 255)
  }

  G[is.na(G)] <- 0
  R = B = G
  
  ifelse (hex,
          return(rgb(R, G, B, max = 255)),
          return(c(R, G, B)))
}
