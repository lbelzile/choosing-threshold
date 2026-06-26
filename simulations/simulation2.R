#' Semiparametric threshold selection procedures
#'
#' This function takes as argument a data sequence and applies all semiparametric threshold selection procedures in the simulation study.
#' Some methods that require double bootstrap are computationally intensive.
#'
#' @inheritParams compute_summary
#' }
#' @return a list with elements
#' \itemize{
#' \item{timing}{timing of method (system time)}
#' \item{thresh}{threshold (quantile level)}
#' \item{k0}{number of order statistics retained}
#' \item{shape}{vector of tail index estimate}
#' }
#' @examples
#' data <- abs(rt(n = 2000, df = 6))
#' semiparametric_threshold_select(data)
semiparametric_threshold_select <-
  function(
    data,
    nmax = 1000L,
    tmax = 90,
    p = 0.999,
    methods = NULL
  ) {
    stopifnot(isTRUE(all(is.finite(data))), isTRUE(all(data > 0)))
    data <- sort(data, decreasing = TRUE)
    if (length(data) > nmax) {
      data <- data[1:nmax]
    }
    if (is.null(methods)) {
      methods <- 1:21
    } else {
      methods <- methods[methods %in% 1:21]
      stopifnot(length(methods) > 0)
    }
    n <- length(data)
    # Number of methods
    nm <- 21L
    timing <- rep(NA, nm)
    kopt <- rep(NA_integer_, nm)
    shape <- rep(NA_real_, nm)
    if (1 %in% methods) {
      # 1) eyeballing of Danielsson
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m1 <- try(tea::eye(data = data))
      })
      if (!inherits(m1, "try-error")) {
        timing[1] <- as.numeric(time[3])
        kopt[1] <- m1$k0
        shape[1] <- 1 / m1$tail.index
      }
    }
    if (2 %in% methods) {
      # 2) minimization of the asymptotic mean squared error of the Hill estimator
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m2 <- try(tea::dAMSE(data = data))
      })
      if (!inherits(m2, "try-error")) {
        timing[2] <- as.numeric(time[3])
        kopt[2] <- m2$k0
        shape[2] <- 1 / m2$tail.index
      }
    }
    if (3 %in% methods) {
      # 3) double bootstrap AMSE of Gomes et al. (2012)
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m3 <- try(tea::gomes(data = data))
      })
      if (!inherits(m3, "try-error")) {
        timing[3] <- as.numeric(time[3])
        kopt[3] <- m3$k0
        shape[3] <- 1 / m3$tail.index
      }
    }
    if (4 %in% methods) {
      # 4) Hall-Welsh (1985)
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m4 <- try(tea::HW(data = data))
      })
      if (!inherits(m4, "try-error")) {
        timing[4] <- as.numeric(time[3])
        kopt[4] <- pmin(m4$k0, n - 1)
        shape[4] <- 1 / m4$tail.index
      }
    }
    if (5 %in% methods) {
      # 5) Hall (1990)
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m5 <- try(tea::hall(data = data))
      })
      if (!inherits(m5, "try-error")) {
        timing[5] <- as.numeric(time[3])
        kopt[5] <- m5$k0
        shape[5] <- 1 / m5$tail.index
      }
    }
    if (6 %in% methods) {
      # 6) Danielsson et al. (2001) double bootstrap
      # COMPUTATIONALLY INTENSIVE
      time <- system.time({
        setTimeLimit(cpu = 3 * tmax, elapsed = 3 * tmax)
        m6 <- try(tea::danielsson(data = data))
      })
      if (!inherits(m6, "try-error")) {
        timing[6] <- as.numeric(time[3])
        kopt[6] <- m6$k0
        shape[6] <- 1 / m6$tail.index
      }
    }
    if (7 %in% methods) {
      # 7) Guillou and Hall (2001)
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m7 <- try(tea::GH(data = data))
      })
      if (!inherits(m7, "try-error")) {
        timing[7] <- as.numeric(time[3])
        kopt[7] <- m7$k0
        shape[7] <- 1 / m7$tail.index
      }
    }
    if (8 %in% methods) {
      # 8) random block maxima of Wager (2014)
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m8 <- try(mev::thselect.rbm(xdat = data))
      })
      if (!inherits(m8, "try-error")) {
        timing[8] <- as.numeric(time[3])
        kopt[8] <- as.integer(m8$k0)
        shape[8] <- as.numeric(m8$shape)
      }
    }
    if (9 %in% methods) {
      # 9) sample path stability of Gomes et al. (2013)
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m9 <- try(tea::PS(data = data))
      })
      if (!inherits(m9, "try-error")) {
        timing[9] <- as.numeric(time[3])
        kopt[9] <- m9$k0
        shape[9] <- 1 / m9$tail.index
      }
    }
    if (10 %in% methods) {
      # 10) Drees and Kaufmann (1998)
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m10 <- try(tea::DK(data = data))
      })
      if (!inherits(m10, "try-error") & is.list(m10)) {
        # the method can return an empty vector!
        timing[10] <- as.numeric(time[3])
        if (m10$k0 > 0) {
          kopt[10] <- m10$k0
          shape[10] <- 1 / m10$tail.index
        }
      }
    }
    if (11 %in% methods) {
      # 11) bootstrap with second-order index for Hall procedure
      # of Caeiro and Gomes (2014)
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m11 <- try(tea::Himp(data = data))
      })
      if (!inherits(m11, "try-error")) {
        timing[11] <- as.numeric(time[3])
        kopt[11] <- m11$k0
        shape[11] <- 1 / m11$tail.index
      }
    }
    if (12 %in% methods) {
      # 12) SAMSEE of Schneider et al. (2021)
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m12 <- try(mev::thselect.samsee(xdat = data))
      })
      if (!inherits(m12, "try-error")) {
        timing[12] <- as.numeric(time[3])
        kopt[12] <- m12$k0
        shape[12] <- m12$shape
      }
    }
    # }
    if (13 %in% methods) {
      # 13) Lower truncated Hill threshold selection of Bladt, Albrecher and Beirlant
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m13 <- try(mev::thselect.bab(xdat = data))
      })
      if (!inherits(m13, "try-error")) {
        timing[13] <- as.numeric(time[3])
        kopt[13] <- m13$k0
        shape[13] <- m13$shape
      }
    }
    if (any(14:15 %in% methods)) {
      # 14-15) Reiss and Thomas criterion
      # Returns two values:
      # one for absolute deviation
      # other for squared deviation
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m14 <- try(tea::RT(data = data, k = 5))
      })
      if (!inherits(m14, "try-error")) {
        timing[14:15] <- as.numeric(time[3])
        kopt[14:15] <- m14$k0
        shape[14:15] <- 1 / m14$tail.index
      }
    }
    if (any(16:17 %in% methods)) {
      # 16-17) Danielsson et al. (2019)
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m15a <- try(tea::mindist(data = data, method = "mad"))
      })
      if (!inherits(m15a, "try-error")) {
        timing[16] <- as.numeric(time[3])
        kopt[16] <- m15a$k0
        shape[16] <- 1 / m15a$tail.index
      }
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m15b <- try(tea::mindist(data = data, method = "ks"))
      })
      if (!inherits(m15b, "try-error")) {
        timing[17] <- as.numeric(time[3])
        kopt[17] <- m15b$k0
        shape[17] <- 1 / m15b$tail.index
      }
    }
    if (18 %in% methods) {
      # 18) Exponential generalized quantile threshold of Beirlant, Vynckier and Teugels (1996)
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m16 <- try(mev::thselect.expgqt(xdat = data, kmin = 10))
      })
      if (!inherits(m16, "try-error") & isTRUE(m16$convergence)) {
        timing[18] <- as.numeric(time[3])
        kopt[18] <- m16$k0
        shape[18] <- m16$shape
      }
    }
    if (19 %in% methods) {
      # 19) Goegebeur, Beirlant and de Wet (2008) with Jackson kernel
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m17 <- try(mev::thselect.gbw(xdat = data))
      })
      if (!inherits(m17, "try-error")) {
        timing[19] <- as.numeric(time[3])
        kopt[19] <- m17$k0
        shape[19] <- m17$shape
      }
    }
    if (20 %in% methods) {
      # 20) Victoria-Feser and Dupuis (2003) non-robust prediction criterion
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m18 <- try(mev::thselect.pec(xdat = data))
      })
      if (!inherits(m18, "try-error")) {
        timing[20] <- as.numeric(time[3])
        kopt[20] <- m18$k0
        shape[20] <- m18$shape
      }
    }
    # 21) Clauset, Shalizi and Newman (2009) minimum distance threshold selection procedure
    if (21 %in% methods) {
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        m19 <- try(mev::thselect.mdps(xdat = data))
      })
      if (!inherits(m19, "try-error")) {
        timing[21] <- as.numeric(time[3])
        kopt[21] <- m19$k0
        shape[21] <- m19$shape
      }
    }
    # Max number of exceedances
    if (isTRUE(any(kopt >= (n - 1), na.rm = TRUE))) {
      kopt <- pmin(kopt, n - 1)
      shape_m <- shape.hill(data, k = n - 1)
      shape[which(kopt == (n - 1))] <- shape_m
    }
    thresh0 <- ifelse(is.finite(kopt) & (kopt != 0), data[kopt + 1], NA)
    if (is.finite(p)) {
      wquant <- rep(NA, length.out = length(kopt))
      correct <- is.finite(shape) &
        is.finite(kopt) &
        is.finite(thresh0) &
        shape > 0 # Added Feb 2nd, 2025
      wquant[correct] <- try(
        mev::qweissman(
          p = 1 - p,
          k = kopt[correct],
          thresh = thresh0[correct],
          n = length(data),
          shape = shape[correct]
        ),
        silent = TRUE
      )
      if (!inherits(wquant, what = "try-error")) {
        df <- data.frame(
          k0 = kopt,
          thresh = thresh0,
          timing = timing,
          shape = shape,
          quantile = wquant
        )
      }
    } else {
      df <- data.frame(
        k0 = kopt,
        thresh = thresh0,
        timing = timing,
        shape = shape
      )
    }
    return(df)
  }


#' Simulation function for threshold exceedances
#'
#' @param n [integer] sample size
#' @param dist [integer] number indicating the distribution to sample from
#' @param scenario type of scenario, either \code{iid} for independent and identically distributed, \code{ar} for autoregressive (Gaussian), transformed to have the proper margins, or \code{rounding} for rounded data to the nearest 0.5
#' @param p [double] quantile level for the return level

simulation_workhorse2 <-
  function(
    n,
    dist = 1:16,
    scenario = c("iid", "ar", "rounding"),
    methods = 1:21,
    p = 0.999,
    nmax = 1000
  ) {
    dist <- as.integer(dist)
    n <- as.integer(n)
    stopifnot(
      length(n) == 1L,
      is.finite(n),
      n > 0,
      !is.na(dist),
      length(dist) == 1L,
      isTRUE(dist %in% 1:16)
    )
    if (is.na(nmax)) {
      nmax <- n
    }

    scenario <- match.arg(scenario)
    ar <- ifelse(scenario == "ar", 0.5, 0)
    rounding <- ifelse(scenario == "rounding", 0.5, 0)
    model_list <- list(
      # Model 1 - gamma
      list(family = "gamma", args = list(shape = 2, scale = 1)),
      # Model 2 - log-normal
      list(family = "lnorm", args = list(meanlog = 0, sdlog = 1)),
      # Model 3
      list(family = "weibull", args = list(shape = 0.75)),
      # Model 4 - Weibull
      list(family = "weibull", args = list(shape = 1.25)),
      # Model 5 - piecewise generalized Pareto
      list(
        family = "gppiece",
        args = list(scale = 1, shape = c(0.25, -0.25), thresh = c(0, 1.25))
      ),
      # Model 6 - unit exponential
      list(family = "exp", args = list(rate = 1)),
      # Model 7 - generalized Pareto, positive shape
      list(family = "gp", args = list(loc = 0, scale = 1, shape = 0.15)),
      # Model 8 - generalized Pareto, negative shape
      list(family = "gp", args = list(loc = 0, scale = 1, shape = -0.15)),
      # Model 9
      list(family = "ft", args = list(df = 6)),
      # Model 10 - Frechet (1/2)
      list(family = "gev", args = list(loc = 1, scale = 0.5, shape = 0.5)),
      # Model 11 - Cauchy
      list(family = "ft", args = list(df = 1)),
      # Model 12 - log-gamma
      list(family = "lgamma", args = list(shapelog = 2, ratelog = 1)),
      # Model 13 - from "actuar" package
      list(family = "burr", args = list(shape1 = 1, shape2 = 2, scale = 1)),
      # Model 14 - piecewise generalized Pareto
      list(
        family = "gppiece",
        # Threshold/switch at the 0.9 quantile
        args = list(scale = 1, shape = c(-0.5, 0.25), thresh = c(0, 1.367536))
      ),
      # Model 15 - extended generalized Pareto
      list(
        family = "egp",
        args = list(scale = 1, shape = -0.2, kappa = 0.25, model = "pt-power")
      ),
      # Model 16 - extended generalized Pareto
      list(
        family = "egp",
        args = list(scale = 1, shape = 0.2, kappa = 0.1, model = "exptilt")
      )
    )
    model <- model_list[[dist]]
    data <- simulate_parametric(
      n = n,
      model = model,
      rounding = rounding,
      seed = NULL,
      ar = ar
    )
    semiparametric_threshold_select(
      data = data,
      methods = methods,
      p = p,
      nmax = nmax
    )
  }


# Functions for the threshold selection simulation study

#' Simulate observations from parametric models
#'
#' @param n [integer] sample size
#' @param model [list] list with arguments \code{family}, a string indicating the parametric family and a list \code{args} for the distribution parameters
#' @param rounding [character] string indicating the level of rounding of observations. Default to \code{none}
#' @param seed [integer] seed for the simulation
#' @param ar [numeric] scalar indicating the strength of the first-order autocorrelation. If missing, default to \code{0} (uncorrelated samples)
#' @examples
#' simulate_parametric(
#'   n = 100,
#'   model = list(family = "weibull", args = list(shape = 1.25)),
#'   rounding = 0.5
#' )
#' @export
simulate_parametric <- function(
  n,
  model,
  rounding = 0,
  seed = NULL,
  ar = 0
) {
  stopifnot(
    is.numeric(rounding),
    is.finite(rounding),
    length(rounding) == 1L,
    rounding < 5,
    rounding >= 0
  )
  stopifnot(
    is.numeric(ar),
    is.finite(ar),
    isTRUE(all(ar < 1)),
    isTRUE(length(ar) >= 1)
  )
  serialdep <- !isTRUE(all.equal(ar, 0, check.attributes = FALSE))
  if (!is.null(seed)) {
    stopifnot(length(seed) == 1L, isTRUE(is.finite(seed)))
    set.seed(as.integer(seed))
  }
  # Users provide a list with arguments
  # 'family': the name of the model,
  #  with quantile/rng/df functions
  stopifnot(is.list(model))
  stopifnot(!is.null(model$family))
  family <- model$family
  args <- model$args
  # Get formal arguments
  argsnames <- formalArgs(paste0("r", family))[-1]
  if (!is.null(args)) {
    # Check arguments names
    stopifnot(isTRUE(all(
      names(args) %in% argsnames
    )))
  }
  if (!serialdep) {
    dat <- do.call(paste0("r", family), args = c(args, n = n))
  } else {
    # Simulate from an AR(1) model
    # Then use df / quantile transform
    # to change the marginal distribution
    nar <- length(ar)
    # This uses probability integral transform
    # to change the margins from normal
    # a poorman's attempt to create clustering
    args$p <-
      as.numeric(pnorm(
        arima.sim(
          model = list(
            order = c(nar, 0, 0),
            ar = ar
          ),
          rand.gen = rnorm,
          n = n
        )
      ))
    dat <- do.call(paste0("q", family), args = args)
  }
  # EGP family sometimes produces a zero for the smallest observation
  # due to numerical overflow - fix this in an ad hoc fashion
  if (min(dat) == 0) {
    dat[dat == 0] <- dat[dat == 0] + 1e-18
  }
  if (rounding > 0) {
    # Rounding
    # It is tempting to round quantiles on the uniform scale,
    # but then all of the largest observations are equal
    # and this in turn gives shape estimates of -1...
    # Instead, map the 95% to 100, then round to 0.1 or 0.5
    # and back-transform
    hquant <- 100 / do.call(paste0("q", family), args = c(args, p = 0.90))
    round_fn <- function(x, c) {
      ceiling(x / c) * c # round up to avoid zero exceedances
    }

    dat <- round_fn(hquant * dat, c = rounding) / hquant
  }
  return(dat)
}

#' Risk measures for selected parametric models
#'
#' Given a parametric distribution, compute selected risk
#' measures. These are used to benchmark the threshold methods
#' by comparing the bias, variance, mean absolute error,
#' root mean squared error relative to an oracle that picks the
#' threshold with the best performance, or the correct model if the tail
#' is exactly generalized Pareto above a threshold
#'
#' @param model [list] a list with argument \code{family} and additional arguments within list \code{args}
#' @param p [double] probability level for quantile and expectiles
#' @param risk [string] choice of risk function, either `quantile` or `maxquant` for `penultimate`
#' @param mlen [integer] length of block maximum
#' @export
#' @examples
#' # Compute return level of 1000 obs
#' risk_measures(
#'  model = list(family = "weibull",
#'               args = list(shape = 1.25)),
#'  p = 0.366,
#'  m = 1000L,
#'  risk = "maxquant")
#' risk_measures(
#'  model = list(family = "weibull",
#'               args = list(shape = 1.25)),
#'  p = 1-1/1000,
#'  risk = "quantile")
#' risk_measures(
#'  model = list(family = "weibull",
#'               args = list(shape = 1.25)),
#'  p = 0.366,
#'  mlen = 1000L,
#'  risk = "penultimate")
risk_measures <- function(
  model,
  p = 0.999,
  risk = c("quantile", "maxquant", "penultimate"),
  mlen = 1L
) {
  risk <- match.arg(risk)
  if (risk != "quantile") {
    mlen <- as.integer(mlen)
    stopifnot(length(mlen) == 1L, isTRUE(mlen >= 1L), is.finite(mlen))
  }
  stopifnot(is.numeric(p), is.finite(p), isTRUE(all(p < 1 & p > 0)))
  stopifnot(is.list(model))
  stopifnot(!is.null(model$family))
  family <- model$family
  args <- model$args
  # Get formal arguments
  argsnames <- formalArgs(paste0("r", family))[-1]
  if (!is.null(args)) {
    # Check arguments names
    stopifnot(isTRUE(all(
      names(args) %in% argsnames
    )))
  }
  if (risk == "quantile") {
    do.call(what = paste0("q", family), args = c(args, p = p))
  } else if (risk == "maxquant") {
    do.call(what = paste0("q", family), args = c(args, p = p^(1 / mlen)))
  } else {
    penult <-
      do.call(
        mev::smith.penult,
        args = c(list(family = family, method = "bm", m = mlen), model$args)
      )
    return(revdbayes::qgev(
      p = p,
      loc = penult$loc,
      scale = penult$scale,
      shape = penult$shape
    ))
  }
}


#' Quantiles from generalized Pareto
#'
#' This function fits the generalized Pareto distribution
#' at each threshold and returns the estimated quantile of the \code{mlen}
#' \code{p}th quantile (default is median) as measure of risk.
#' The function is vectorized over \code{thresh}.
#'
#' @export
#' @param data [numeric] vector of observations
#' @param thresh [numeric] vector of thresholds
#' @param p [numeric] scalar probability level for quantile
#' @param mlen [integer] scalar number of observations for the extrapolation.
compute_summary <-
  function(data, thresh, p = 0.5, mlen = 1000L) {
    stopifnot(
      is.finite(thresh),
      is.numeric(p),
      is.finite(p),
      is.integer(mlen),
      length(mlen) == 1L
    )
    thresh <- sort(thresh)
    risk <- rep(NA, length(thresh))
    # Fit generalized Pareto
    for (i in seq_along(thresh)) {
      fit <- try(mev::fit.gpd(data, threshold = thresh[i]))
      if (!inherits(fit, "try-error")) {
        nexc <- sum(data > thresh[i])
        # Get exponent
        pow <- 1 / (mlen * nexc / length(data))
        # Compute risk measure
        risk[i] <- revdbayes::qgp(
          p = p^pow,
          scale = coef(fit)['scale'],
          shape = coef(fit)['shape']
        )
      }
    }
    return(risk + thresh)
  }
