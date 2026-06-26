#' Forward stop
#'
#' @param p [vector] p-values
#' @return ForwardStop procedure for ordered p-values
forwardstop <- function(p) {
  m <- length(p)
  int <- seq(1, m, 1)
  cumsum(-log(1 - p[int])) / int
}


#' Threshold selection procedures
#'
#' This function takes as argument a data
#' series and a vector of thresholds and
#' applies a threshold selection procedure.
#' To avoid unduly long computational times, each function is allowed
#' to execute for a maximum of 500 seconds.
#'
#' @inheritParams compute_summary
#' @details The list of threshold selection methods
#' that are compared include the following:
#' \itemize{
#' \item{tsb}{threshold stability plots}
#' \item{mrl}{Langousian et al. (2016) automated mean residual life plot method, custom implementation}
#' \item{th}{Thompson (2009) sequential testing procedure, from \pkg{tea}}
#' \item{imt}{Suveges and Davison (2010) information matrix test with \eqn{k=1} lag}
#' \item{egp}{Extended generalized Pareto model of Jalbert and Gamet (2022), via Wald test for restriction to GPD}
#' \item{nc}{Northrop and Coleman (2014) piecewise generalized Pareto, from \code{mev}}
#' \item{naj}{Northrop, Attalides and Jonathan (2017) predictive measure with leave-one-out cross validation, from \pkg{threshr}}
#' \item{byz}{Bader, Yan and Zhang (2018) automated goodness-of-fit tests, from \pkg{eva}}
#' \item{cv}{del Castillo and Padilla (2014) test for coefficient of variation, custom implementation}
#' \item{wa}{Wadsworth (2016) white noise process, from \pkg{mev}}
#' \item{vt}{Varty et al. (2022+) metric-based assesments, with absolute error and exponential Q-Q plot}
#' \item{mvt}{Murphy et al. (2025) metric-based assesments, with mean squared error and GP Q-Q plot}
#' \item{alrs}{Automatic L-moment selection of Silva Lomba and Fraga Alves (2020)}
#' \item{ks}{Mahalanobis distance of Kiran and Srivinas (2021)}
#' \item{pic}{Pickands (1975) modification with MLE, using absolute distance between fitted GP distribution function and ECDF}
#' \item{cbm}{Caers et al. (1999) MSE for generalized Pareto via maximum likelihood, using bootstrap}
#' \item{go}{Gonzalo and Olmo (2004) Kolmogorov-Smirnov statistic}
#' \item{tails}{Collings et al. (2025) modification of Varty metric-based adjustment}
#' }
#' @return a list with elements
#' \itemize{
#' \item{timing}{timing of method (system time)}
#' \item{index}{index of largest threshold retained, \code{NA} if the procedure failed}
#' \item{forwardstop}{index of largest threshold retained with ForwardStop, \code{NA} if the procedure failed or is not applicable}
#' \item{weights}{weights from the Northrop, Attalides and Jonathan cross-validation scheme for Bayesian model averaging}
#' }
#' @examples
#' data <- rexp(2000)
#' thresh <- quantile(data, seq(0.8, 0.98, by = 0.02))
#' threshold_select(data, thresh)
threshold_select <-
  function(data, thresh, tmax = 500, methods = NULL, seed = NULL) {
    stopifnot(
      length(thresh) >= 1,
      isTRUE(all(is.finite(thresh))),
      isTRUE(all(data >= 0)) # = necessary for dist 15
    )

    nt <- length(thresh)
    nm <- 18L # TODO change if methods are added
    if (is.null(methods)) {
      methods <- 1:nm
    } else {
      methods <- as.integer(methods)
      stopifnot(isTRUE(all(is.finite(methods), methods > 0, methods <= nm)))
    }
    timing <- rep(NA, nm)
    thindex <- rep(NA_integer_, nm)
    thindex_fs <- rep(NA_integer_, nm)
    tw <- NA
    names(timing) <- names(thindex) <-
      names(thindex_fs) <-
        c(
          "tsb", # 1
          "mrl", # 2
          "th", # 3
          "imt", # 4
          "egp", # 5
          "nc", # 6
          "naj", # 7
          "byz", # 8
          "cv", # 9
          "wa", # 10
          "vt", # 11
          "mvt", # 12
          "alrs", # 13
          "ks", # 14
          "pic", # 15
          "cbm", # 16,
          "go", # 17
          "tails" #18
        )
    if (1L %in% methods) {
      # 1) Parameter stability plots
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        tsb_th <- try(mev::tstab.gpd(
          xdat = data,
          thresh = thresh,
          method = "wald",
          plot = FALSE
        ))
      })
      timing["tsb"] <- as.numeric(time[3])
      if (!inherits(tsb_th, "try-error")) {
        # What if NA's?
        indices <- which(is.finite(tsb_th$mle[, 'shape']))

        thindex["tsb"] <- max(indices)
        # Use shape estimates
        if (length(indices) > 1) {
          for (i in sort(indices, decreasing = TRUE)) {
            if (
              isTRUE(
                all(tsb_th$mle[i, 2] > tsb_th$lower[indices[indices > i], 2]) &
                  all(tsb_th$mle[i, 2] < tsb_th$upper[indices[indices > i], 2])
              )
            ) {
              thindex["tsb"] <- i
            } else {
              next # Including break exits the function?
            }
          }
        }
      }
    }
    if (2L %in% methods) {
      # 2) Mean residual life plot with weighted least squares
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        mrl_th <- try(mev::thselect.mrl(
          xdat = data,
          thresh = thresh,
          plot = FALSE
        ))
      })
      timing['mrl'] <- as.numeric(time[3])
      if (!inherits(mrl_th, "try-error")) {
        thindex['mrl'] <- as.integer(which(mrl_th$thresh0 == thresh))
      }
    }
    if (3L %in% methods) {
      # 3) Thompson's normality test: with ForwardStop
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        th_th <- try(tea::TH(data, thresh))
      })
      timing['th'] <- as.numeric(time[3])
      if (!inherits(th_th, "try-error")) {
        th_reject <- which(th_th[, "p.values"] < 0.05)
        if (length(th_reject) == 0L) {
          thindex['th'] <- 1L
        } else {
          thindex['th'] <- max(th_reject) + 1L
        }
        th_reject <- which(th_th[, "ForwardStop"] < 0.05)
        if (length(th_reject) == 0L) {
          thindex_fs['th'] <- 1L
        } else {
          thindex_fs['th'] <- max(th_reject) + 1L
        }
      }
    }
    if (4L %in% methods) {
      # 4) Suveges-Davison information matrix test
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        imt_th <- try(exdex::kgaps_imt(data = data, u = thresh, k = 1))
      })
      timing['imt'] <- as.numeric(time[3])
      if (!inherits(imt_th, "try-error")) {
        imt_reject <- which(as.numeric(imt_th$p) < 0.05)
        if (length(imt_reject) == 0L) {
          thindex['imt'] <- 1L
        } else {
          thindex['imt'] <- max(imt_reject) + 1L
        }
        imt_reject <- which(
          forwardstop(imt_th$p) < 0.05
        )
        if (length(imt_reject) == 0L) {
          thindex_fs['imt'] <- 1L
        } else {
          thindex_fs['imt'] <- max(imt_reject) + 1L
        }
      }
    }
    if (5L %in% methods) {
      # 5) Extended generalized Pareto
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        egp_th <- try(mev::thselect.egp(
          xdat = data,
          thresh = thresh,
          type = "lrt",
          model = "gj-beta",
          plot = FALSE
        ))
      })
      timing['egp'] <- as.numeric(time[3])
      if (!inherits(egp_th, "try-error")) {
        wegp <- which(egp_th$thresh %in% egp_th$thresh0)
        if (length(wegp) == 1L) {
          thindex['egp'] <- wegp
        }
        egp_reject <- which(
          forwardstop(egp_th$pval) < 0.05 & !is.na(egp_th$pval)
        )
        if (length(egp_reject) == 0L) {
          thindex_fs['egp'] <- 1L
        } else {
          thindex_fs['egp'] <- max(egp_reject) + 1L
        }
      }
    }
    if (6L %in% methods) {
      # 6) Northrop-Coleman piecewise GP score test
      # Returns a vector of p-values
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        nc_th <- try(mev::thselect.ncpgp(xdat = data, thresh = thresh))
      })
      timing['nc'] <- as.numeric(time[3])
      if (!inherits(nc_th, "try-error")) {
        thindex['nc'] <- which(thresh %in% nc_th$thresh0)
        nc_reject <- which(forwardstop(nc_th$pval) < 0.05)
        if (length(nc_reject) == 0L) {
          thindex_fs['nc'] <- 1L
        } else {
          thindex_fs['nc'] <- max(nc_reject) + 1L
        }
      }
    }
    if (7L %in% methods) {
      # 7) Bayesian goodness-of-fit with LOOCV
      # If Box-Cox ROU fails, weird results
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        loo_th <- {
          setTimeLimit(cpu = tmax, elapsed = tmax)
          suppressMessages(try(threshr::ithresh(data = data, u_vec = thresh)))
        }
      })
      timing['naj'] <- as.numeric(time[3])
      if (!inherits(loo_th, "try-error")) {
        # Extracted from threshr:::plot.ithresh method, it returns the threshold
        # posterior weigths for the mixture
        shoof <- matrix(
          colMeans(
            loo_th$pred_perf * !is.infinite(loo_th$pred_perf),
            na.rm = TRUE
          ),
          ncol = length(loo_th$v_vec),
          nrow = length(loo_th$u_vec),
          byrow = TRUE
        )
        # Weights of each threshold for model averaging
        tw <- as.numeric(apply(exp(loo_th$pred_perf - shoof), 2, function(x) {
          x / sum(x, na.rm = TRUE)
        }))
        thindex['naj'] <- which.max(tw)
      }
    }
    if (8L %in% methods) {
      # 8) Bader, Yan and Zhang: with ForwardStop
      # Computationally expensive
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = 6 * tmax)
        byz_th <- try(eva::gpdSeqTests(
          data = data,
          thresholds = thresh,
          method = "ad",
          nsim = 200
        ))
      })
      timing['byz'] <- as.numeric(time[3])
      if (!inherits(byz_th, "try-error")) {
        byz_reject <- which(byz_th$p.values < 0.05)
        if (length(byz_reject) == 0L) {
          thindex['byz'] <- 1L
        } else {
          thindex['byz'] <- max(byz_reject) + 1L
        }
        byz_reject <- which(forwardstop(byz_th$p.values) < 0.05)
        if (length(byz_reject) == 0L) {
          thindex_fs['byz'] <- 1L
        } else {
          thindex_fs['byz'] <- max(byz_reject) + 1L
        }
      }
    }
    if (9L %in% methods) {
      # 9) Coefficient of variation tests
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        cv_th <- try(mev::thselect.cv(
          xdat = data,
          method = "mle",
          lazy = TRUE,
          thresh = thresh
        ))
      })
      timing['cv'] <- as.numeric(time[3])
      if (!inherits(cv_th, "try-error")) {
        thindex['cv'] <- cv_th$cindex
      }
    }
    if (10L %in% methods) {
      # 10) Wadsworth point process: returns a single threshold
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = 3 * tmax)
        wa_th <- try(
          suppressWarnings(mev::thselect.wseq(
            xdat = data,
            thresh = thresh
          )),
          silent = TRUE
        )
      })
      timing['wa'] <- as.numeric(time[3])
      if (inherits(wa_th, "try-error")) {
        time <- system.time({
          setTimeLimit(cpu = tmax, elapsed = 3 * tmax)
          wa_th <- try(
            suppressMessages(suppressWarnings(mev::thselect.wseq(
              xdat = data + runif(length(data), min = -0.005, max = 0.005),
              model = "nhpp",
              thresh = thresh
            ))),
            silent = TRUE
          )
        })
      }
      if (!inherits(wa_th, "try-error")) {
        thindex['wa'] <- which(thresh %in% wa_th$thresh0)
      }
    }
    if (11L %in% methods) {
      # 11) Varty et al. metrics
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = 10 * tmax)
        vat_th <- try(mev::thselect.vmetric(
          xdat = data,
          thresh = thresh,
          type = "exp",
          dist = "l1",
          uq = FALSE,
          B = 100
        ))
      })
      timing['vt'] <- as.numeric(time[3])
      if (!inherits(vat_th, "try-error")) {
        thindex['vt'] <- as.integer(which(thresh %in% vat_th$thresh0))
      }
    }
    if (12L %in% methods) {
      # 12) Murphy, Varty and Tawn (2024) metrics
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = 10 * tmax)
        mvt_th <- try(mev::thselect.vmetric(
          xdat = data,
          thresh = thresh,
          type = "qq",
          dist = "l1",
          uq = FALSE,
          B = 100
        ))
      })
      timing['mvt'] <- as.numeric(time[3])
      if (!inherits(mvt_th, "try-error")) {
        thindex['mvt'] <- as.integer(which(thresh %in% mvt_th$thresh0))
      }
    }
    # 13) Automatic L-moment ratio method of Silva Lomba and Fraga Alves (2020)
    if (13L %in% methods) {
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        alrs_th <- try(mev::thselect.alrs(
          xdat = data,
          thresh = thresh
        ))
      })
      timing['alrs'] <- as.numeric(time[3])
      if (!inherits(alrs_th, "try-error")) {
        thindex['alrs'] <- as.integer(which(alrs_th$thresh0 == thresh))
      }
    }
    if (14L %in% methods) {
      # 14) Kiran and Srivinas (2021) Mahalanobis distance
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        ks_th <- try(mev::thselect.ksmd(
          xdat = data,
          thresh = thresh
        ))
      })
      timing['ks'] <- as.numeric(time[3])
      if (!inherits(ks_th, "try-error")) {
        thindex['ks'] <- as.integer(which(ks_th$thresh0 == thresh))
      }
    }
    if (15L %in% methods) {
      # 15) Pickands (1975) with MLE
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        pic_th <- try(mev::thselect.pickands(
          xdat = data,
          thresh = thresh
        ))
      })
      timing['pic'] <- as.numeric(time[3])
      if (!inherits(pic_th, "try-error")) {
        thindex['pic'] <- as.integer(which(pic_th$thresh0 == thresh))
      }
    }
    if (16L %in% methods) {
      # 16 Caers, Beirlant and Maes (1999)
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        cbm_th <- try(mev::thselect.cbm(xdat = data, thresh = thresh))
      })
      timing['cbm'] <- as.numeric(time[3])
      if (!inherits(cbm_th, "try-error")) {
        thindex['cbm'] <- as.integer(which(thresh %in% cbm_th$thresh0))
      }
    }
    if (17L %in% methods) {
      # 17 Gonzalo and Olmo (2004)
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = tmax)
        go_th <- try(mev::thselect.goks(
          xdat = data,
          thresh = thresh,
          test = FALSE
        ))
      })
      timing['go'] <- as.numeric(time[3])
      if (!inherits(go_th, "try-error")) {
        thindex['go'] <- as.integer(which(thresh %in% go_th$thresh0))
      }
    }
    if (18L %in% methods) {
      time <- system.time({
        setTimeLimit(cpu = tmax, elapsed = 10 * tmax)
        tails_th <- try(mev::thselect.vmetric(
          xdat = data,
          thresh = thresh,
          pp = seq(0.5, 1 - 10 / length(data), length.out = 250L),
          type = "tails",
          dist = "l1",
          uq = FALSE,
          B = 100
        ))
      })
      timing['tails'] <- as.numeric(time[3])
      if (!inherits(tails_th, "try-error")) {
        thindex['tails'] <- as.integer(which(thresh %in% tails_th$thresh0))
      }
    }
    list(
      timing = timing,
      index = thindex,
      forwardstop = thindex_fs,
      weights = tw,
      theta = imt_th$theta[thindex['imt']]
    )
  }

#' Simulation workhorse for threshold exceedances
#'
#' Simulate data with different rounding scenarios, run different
#' threshold selection routines on these for thresholds and compute
#' a measure of risk.
#'
#' @return Given parameter settings, return a list with components
#' \itemize{
#' \item{\code{timing}:} time to run
#' \item{\code{results}:} a data frame with two columns containing the risk for the quantile level.
#' \item{\code{qlev}:} quantile level of threshold selected
#' }
#' @param n [integer] sample size
#' @param dist [integer] number indicating the distribution to sample from
#' @param scenario type of scenario, either \code{iid} for independent and identically distributed, \code{ar} for autoregressive (Gaussian), transformed to have the proper margins, or \code{rounding} for rounded data to the nearest 0.5
#' @param p [double] quantile level for the \code{mlen} maximum distribution
#' @param mlen [integer] number of observations for extrapolation
#' @param fixthresh [logical] if \code{TRUE}, uses fixed thresholds (obtained from quantiles at level 0.8 to 0.98 by increments of 0.01). If \code{FALSE}, quantiles are obtained from empirical distribution by calling \code{quantile} function
#' @examples
#' simulation_workhorse(n = 1000, dist = 16)
simulation_workhorse <-
  function(
    n,
    dist = 1:16,
    scenario = c("iid", "ar", "rounding"),
    p = 0.5,
    mlen = 1000L,
    fixedthresh = FALSE,
    methods = NULL
  ) {
    scenario <- match.arg(scenario)
    ar <- ifelse(scenario == "ar", 0.5, 0)
    rounding <- ifelse(scenario == "rounding", 0.5, 0)

    dist <- as.integer(dist)
    n <- as.integer(n)
    mlen <- as.integer(mlen)
    stopifnot(
      length(n) == 1L,
      is.finite(n),
      n > 0,
      !is.na(dist),
      length(dist) == 1L,
      isTRUE(dist %in% 1:16),
      rounding >= 0,
      rounding <= 1 # rounding is a percentage
    )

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
      # Model 15- extended generalized Pareto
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
    data <- threshold::simulate_parametric(
      n = n,
      model = model,
      rounding = rounding,
      seed = NULL,
      ar = ar
    )
    qlev <- seq(0.8, 0.98, by = 0.01)
    if (n >= 3000L) {
      qlev <- c(qlev, 0.99)
    }
    true_risk <- risk_measures(
      model = model,
      p = p,
      risk = "maxquant",
      mlen = mlen
    )
    true_retlev <- do.call(
      paste0("q", model$family),
      args = c(list(p = 1 - 1 / mlen), model$args)
    )

    ## Select fixed true quantile as threshold
    ## Drawback is that there is a varying number of exceedances
    ## plus unrealistic in practice
    if (isTRUE(fixedthresh)) {
      args <- model$args
      args$p <- qlev
      thresh <- do.call(paste0("q", model$family), args = args)
    } else {
      # Typically fixed number of exceedances above the threshold
      # Number of exceedances may vary when there is rounding?
      thresh <- quantile(data, qlev)
    }
    thselect <- suppressWarnings(
      threshold_select(
        data = data,
        thresh = thresh,
        methods = methods
      )
    )
    pars <- as.data.frame(t(sapply(
      thresh,
      function(u) {
        fit <- mev::fit.gpd(data, thresh = u)
        c(
          pat = fit$pat,
          loc = fit$threshold,
          fit$estimate['scale'],
          fit$estimate['shape']
        )
      }
    )))
    retlev <- sapply(seq_along(thresh), function(i) {
      as.numeric(mev::qgp(
        p = 1 - 1 / (mlen * pars$pat[i]),
        loc = pars$loc[i],
        scale = pars$scale[i],
        shape = pars$shape[i]
      ))
    })
    risk <- threshold::compute_summary(
      data = data,
      thresh = thresh,
      p = p,
      mlen = as.integer(mlen)
    )
    # thselect$index['naj'] <- NA
    oracle_index_retlev <- as.integer(which.min(abs(risk - true_risk)))
    oracle_index_risk <- as.integer(which.min(abs(retlev - true_retlev)))
    # Combine everything in a data frame
    qlev_index <- with(
      thselect,
      as.numeric(
        c(
          index[is.finite(index)],
          oracle_index_risk,
          oracle_index_retlev,
          forwardstop[is.finite(forwardstop)]
        )
      )
    )
    names(qlev_index) <- with(
      thselect,
      c(
        names(index)[is.finite(index)],
        "or_risk",
        "or_retlev",
        paste0(names(forwardstop[is.finite(forwardstop)]), "_fs")
      )
    )
    list(
      timing = thselect$timing,
      results = data.frame(
        qlevel = c(qlev, "truth", "bma"),
        risk = c(risk, true_risk, sum(thselect$weights * risk)),
        retlev = c(retlev, true_retlev, sum(thselect$weights * retlev))
      ),
      pars = pars,
      qlev = qlev_index,
      weights = thselect$weights,
      theta = thselect$theta
    )
  }
