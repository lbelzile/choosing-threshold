rm(list = ls())
setwd(this.path::here())
library(simsalapar)
library(threshold)
library(longevity)
library(mev)
library(actuar)
library(ggplot2)
library(patchwork)
library(ggdist)
library(dplyr)
library(data.table)
generateFigures <- TRUE

# Results are stored in a simsalapar list
# Extract 'values' to get a list of data frames
results_sampsize <- readRDS("res-threshold-select2_FINAL_sampsize.rds")
results_scenarios <- readRDS("res-threshold-select2_FINAL_scenarios.rds")
results_candidate <- readRDS("res-threshold-select2_FINAL_candidate.rds")

# Number of simulation replications
ncores <- 75L
block <- 4L
nsim <- ncores * block
nrep <- 4L
Nsim <- nsim * nrep

varList <- simsalapar::varlist(
  n.sim = list(type = "N", expr = quote(N), value = Nsim),
  n = list(type = "grid", value = c(1000L, 2000L, 3000L, 4000L)),
  dist = list(type = "grid", value = 1:16),
  nmax = list(type = "frozen", value = NA),
  scenario = list(type = "frozen", value = "iid"),
  p = list(type = "frozen", value = 0.999)
)
grid <- mkGrid(varList)

varList2 <- simsalapar::varlist(
  n.sim = list(type = "N", expr = quote(N), value = Nsim),
  n = list(type = "frozen", value = c(2000L)),
  dist = list(type = "grid", value = 1:16),
  nmax = list(type = "frozen", value = 1000L),
  scenario = list(type = "grid", value = c("iid", "ar", "rounding")),
  p = list(type = "frozen", value = 0.999)
)

grid2 <- mkGrid(varList2)
grid3 <- as.data.frame(rbind(
  cbind(dist = grid[grid$n == 2000, ]$dist, nmax = "all"),
  cbind(dist = grid2[grid2$scenario == "iid", ]$dist, nmax = "restricted")
))


# Compute the quantiles of the reference distributions
model_list <- list(
  # Model 1 - gamma
  list(
    family = "gamma",
    args = list(shape = 2, scale = 1),
    fullname = "gamma(2,1)"
  ),
  # Model 2 - log-normal
  list(
    family = "lnorm",
    args = list(meanlog = 0, sdlog = 1),
    fullname = "lognormal"
  ),
  # Model 3
  list(
    family = "weibull",
    args = list(shape = 0.75),
    fullname = "Weibull(0.75)"
  ),
  # Model 4 - Weibull
  list(
    family = "weibull",
    args = list(shape = 1.25),
    fullname = "Weibull(1.25)"
  ),
  # Model 5 - piecewise generalized Pareto
  list(
    family = "gppiece",
    args = list(scale = 1, shape = c(0.25, -0.25), thresh = c(0, 1.25)),
    fullname = "piece. GP c(0.25, -0.25)"
  ),
  # Model 6 - unit exponential
  list(family = "exp", args = list(rate = 1), fullname = "exp(1)"),
  # Model 7 - generalized Pareto, positive shape
  list(
    family = "gp",
    args = list(loc = 0, scale = 1, shape = 0.15),
    fullname = "GP(0.15)"
  ),
  # Model 8 - generalized Pareto, negative shape
  list(
    family = "gp",
    args = list(loc = 0, scale = 1, shape = -0.15),
    fullname = "GP(-0.15)"
  ),
  # Model 9
  list(family = "ft", args = list(df = 6), fullname = "folded Student(6)"),
  # Model 10 - Frechet (1/2)
  list(
    family = "gev",
    args = list(loc = 1, scale = 0.5, shape = 0.5),
    fullname = "Fréchet(0.5)"
  ),
  # Model 11 - Cauchy
  list(family = "ft", args = list(df = 1), fullname = "Cauchy"),
  # Model 12 - log-gamma
  list(
    family = "lgamma",
    args = list(shapelog = 2, ratelog = 1),
    fullname = "loggamma(2)"
  ),
  # Model 13 - from "actuar" package
  list(
    family = "burr",
    args = list(shape1 = 1, shape2 = 2, scale = 1),
    fullname = "Burr(1,2)"
  ),
  # Model 14 NEW - piecewise generalized Pareto
  list(
    family = "gppiece",
    # Threshold/switch at the 0.9 quantile
    args = list(
      scale = 1,
      shape = c(-0.5, 0.25),
      thresh = c(0, 1.367536)
    ),
    fullname = "piece. GP(-0.5, 0.25)"
  ),
  # Model 15 NEW - extended generalized Pareto
  list(
    family = "egp",
    args = list(scale = 1, shape = -0.2, kappa = 0.25, model = "pt-power"),
    fullname = "ext. GP (power)"
  ),
  # Model 16 NEW - extended generalized Pareto
  list(
    family = "egp",
    args = list(scale = 1, shape = 0.2, kappa = 0.1, model = "exptilt"),
    fullname = "ext. GP (exp. tilting)"
  )
)

# Get penultimate shape at chosen quantile level
penult_shape <- function(model) {
  smith_list <- model$args
  smith_list$family <- model$family
  smith_list$method <- "pot"
  smith_list$qu <- 0.999
  smith_list$returnList <- FALSE
  do.call(what = "smith.penult", args = smith_list)
}

# Compute penultimate shape parameter
shape0 <- sapply(model_list, penult_shape)['shape', ]

# Index of heavy-tailed distributions among "dist" list + GP
heavy <- setdiff(which(shape0 >= 0), 7)
heavy <- c(8, 6, 7, heavy[order(shape0[heavy])])

# Compute the true quantiles at different levels for comparison
truerisk <- unlist(lapply(
  X = model_list,
  FUN = function(model) {
    risk_measures(
      model = model,
      p = 0.999,
      risk = "quantile",
      mlen = 1
    )
  }
))

truerisk2 <- unlist(lapply(
  X = model_list,
  FUN = function(model) {
    risk_measures(
      model = model,
      p = 0.995,
      risk = "quantile",
      mlen = 1
    )
  }
))
# Since for heavy tailed distributions (e.g., 11-12),
# the values are enormous, look at
# bias, std. dev, RMSE relative to true quantile

# Number of distributions
ndist <- length(unique(grid$dist))
methods_spar = c(
  "\\cite{Danielsson:2019} (eye-balling)", # 1
  "\\cite{Caeiro.Gomes:2016} (AMSE)", # 2
  "\\cite{Gomes.Figueiredo.Neves:2012}", # 3
  "\\cite{Hall.Welsh:1985}", # 4
  "\\cite{Hall:1990}", # 5
  "\\cite{Danielsson:2001}", # 6
  "\\cite{Guillou.Hall:2001}", # 7
  "\\cite{Wager:2014}", # 8
  "\\cite{Gomes:2013}", # 9
  "\\cite{Drees.Kaufmann:1998}", # 10
  "\\cite{Caeiro.Gomes:2014}", # 11
  "\\cite{Schneider:2021} (SAMSEE)", # 12
  "\\cite{Bladt:2020}", # 13
  "\\cite{Reiss.Thomas:2007} ($l_1$)", # 14
  "\\cite{Reiss.Thomas:2007} ($l_2$)", # 15
  "\\cite{Danielsson:2019} (MAD)", # 16
  "\\cite{Danielsson:2019} (KS)", # 17
  "\\cite{Beirlant.Vynckier.Teugels:1996b}", # 18
  "\\cite{Goegebeur.Beirlant.deWet:2008}", # 19
  "\\cite{Dupuis.Victoria-Feser:2003} (non-robust)", # 20
  "\\cite{Clauset.Shalizi.Newman:2009}" # 21
)
nmeth <- length(methods_spar)
years_spar <- sapply(
  stringr::str_extract_all(methods_spar, pattern = "[:digit:]"),
  function(x) {
    paste0(x[1:4], collapse = "")
  }
)
od <- order(years_spar) # 1:21

#############################################################################
# Results 1: comparison of methods for IID, n=2000
# Only 1000 largest observations retained
#############################################################################

subgrid <- which(grid2$scenario == "iid")
perfo <- array(data = NA_real_, dim = c(length(subgrid), ndist, nmeth))
ii <- 1
plots_k0 <- list()
plots_shape <- list()
plots_qratio <- list()
for (i in subgrid) {
  qutrue <- truerisk[i]
  quant <- timing <- k0 <- shape <- thresh <- qratio <-
    matrix(NA_real_, nrow = nsim * nrep, ncol = nmeth)
  ind_i <- c(
    sapply(1:nrep, function(x) {
      seq(
        from = 1 + (i - 1) * nsim + nrow(grid2) * nsim * (x - 1),
        by = 1L,
        length.out = nsim
      )
    })
  )
  for (j in seq_along(ind_i)) {
    if (!is.null(results_scenarios[[ind_i[j]]])) {
      thresh[j, ] <- results_scenarios[[ind_i[j]]]$thresh[od]
      timing[j, ] <- results_scenarios[[ind_i[j]]]$timing[od]
      k0[j, ] <- results_scenarios[[ind_i[j]]]$k0[od]
      shape[j, ] <- results_scenarios[[ind_i[j]]]$shape[od]
      # Compute quantile level for the Weissman estimator manually
      # since we have the threshold, order statistics and shapes
      k = ifelse(k0[j, ] < 5 | k0[j, ] == 999L, NA, k0[j, ])
      shape[j, is.na(k)] <- NA
      # TODO - we could look at multiple quantiles, provided
      # that Weissman estimator is defined (so not exceeding
      # the threshold level)
      quant[j, ] <- thresh[j, ] * (k / grid$n[i] / 0.001)^shape[j, ]
      qratio[j, ] <- quant[j, ] / qutrue
      results_scenarios[[ind_i[j]]]$quant <- quant[j, ]
    }
  }
  plots_k0[[ii]] <- ggplot(
    data = data.frame(
      k0 = c(k0),
      method = rep(
        factor(
          x = od,
          labels = paste0("S", 1:nmeth)
        ),
        each = nsim * nrep
      )
    ),
    mapping = aes(
      x = k0,
      y = method,
      fill = method
    )
  ) +
    ggdist::stat_interval() +
    stat_summary(
      geom = "point",
      fun = median,
      na.rm = TRUE,
      size = 0.4,
      col = "white"
    ) +
    scale_color_grey(end = 0.2, start = 0.7) +
    scale_fill_grey(end = 0.2, start = 0.7) +
    scale_x_continuous(
      limits = c(20, 1000),
      transform = "log10",
      expand = expansion()
    ) +
    scale_y_discrete(limits = rev) +
    theme_classic() +
    labs(
      subtitle = paste0(
        "distribution (",
        letters[grid2[i, "dist"]],
        "): ",
        model_list[[grid2[i, "dist"]]]$fullname
      ),
      x = expression(n[u])
    ) +
    theme(
      legend.position = "none",
      plot.subtitle.position = "plot",
      plot.subtitle = element_text(hjust = 1)
    )
  plots_qratio[[ii]] <- ggplot(
    data = data.frame(
      q = c(qratio),
      method = rep(
        factor(
          x = od,
          labels = paste0("S", 1:nmeth)
        ),
        each = nsim * nrep
      )
    ) |>
      dplyr::filter(method != "S3"),
    mapping = aes(
      x = q,
      y = method,
      fill = method
    )
  ) +
    ggdist::stat_interval(
      .width = c(0.5, 0.8)
    ) +
    stat_summary(
      geom = "point",
      fun = median,
      # fun.min = min,
      # fun.max = max,
      na.rm = TRUE,
      size = 0.4,
      col = "white"
    ) +
    geom_vline(
      xintercept = 1,
      alpha = 0.5,
      col = "white"
    ) +
    scale_color_grey(end = 0.2, start = 0.7) +
    scale_fill_grey(end = 0.2, start = 0.7) +
    scale_y_discrete(limits = rev) +
    scale_x_continuous(
      limits = c(0, 3),
      oob = scales::squish,
      expand = expansion()
    ) +
    theme_classic() +
    labs(
      subtitle = paste0(
        "distribution (",
        letters[grid2[i, "dist"]],
        "): ",
        model_list[[grid2[i, "dist"]]]$fullname
      ),
      x = "ratio of estimated to true 0.999 quantile"
    ) +
    theme(
      legend.position = "none",
      plot.subtitle.position = "plot",
      plot.subtitle = element_text(hjust = 1)
    )

  plots_shape[[ii]] <- ggplot(
    data = data.frame(
      x = c(shape),
      y = rep(
        factor(
          x = od,
          labels = paste0("S", 1:nmeth)
        ),
        each = nsim * nrep
      )
    ),
    mapping = aes(
      x = x,
      y = y
    )
  ) +
    ggdist::stat_interval() +
    stat_summary(
      geom = "point",
      fun = median,
      # fun.min = min,
      # fun.max = max,
      na.rm = TRUE,
      size = 0.4,
      col = "white"
    ) +
    geom_vline(xintercept = shape0[grid2[i, ]$dist]) +
    scale_color_grey(start = 0.8, end = 0.2) +
    scale_y_discrete(limits = rev) +
    scale_x_continuous(limits = c(0, NA)) +
    labs(
      subtitle = paste0(
        "distribution (",
        letters[grid2[i, "dist"]],
        "): ",
        model_list[[grid2[i, "dist"]]]$fullname
      ),
      x = "shape",
      y = "method"
    ) +
    theme_classic() +
    theme(
      legend.position = "none",
      plot.subtitle.position = "plot",
      plot.subtitle = element_text(hjust = 1)
    )
  ii <- ii + 1L

  # Relative bias
  perfo[i, 1, ] <- apply(
    quant - qutrue[grid2$dist[i]],
    2,
    median,
    na.rm = TRUE
  ) /
    qutrue[grid2$dist[i]]
  # Relative sd
  perfo[i, 2, ] <- apply(quant, 2, stats::mad, na.rm = TRUE) /
    qutrue[grid2$dist[i]]
  # Relative root mean squared error
  perfo[i, 3, ] <- apply(
    quant - qutrue[grid2$dist[i]],
    2,
    stats::sd,
    na.rm = TRUE
  ) /
    qutrue[grid2$dist[i]]
  # Percentage of failure - routine may also have been aborted
  perfo[i, 4, ] <- apply(quant, 2, function(x) {
    sum(is.na(x))
  })
  # Average timing - but censored at 60 (CPU, elapsed time).
  # applies to each line
  # Problem: the maximum recorded time is 140.559
  perfo[i, 5, ] <- apply(timing, 2, mean, na.rm = TRUE)
  # Shape parameter
  perfo[i, 6, ] <- apply(shape, 2, median, na.rm = TRUE)
  # Order statistic index
  perfo[i, 7, ] <- as.integer(apply(k0, 2, median, na.rm = TRUE))
}

if (generateFigures) {
  patchwork::wrap_plots(
    plots_k0[heavy][order(shape0[heavy])],
    nrow = 3,
    ncol = 4
  ) +
    plot_layout(axis_titles = "collect")

  ggsave(
    filename = "../../Paper/figures/Fig-orderstat_2K_semipar_none.pdf",
    width = 14,
    height = 10
  )

  patchwork::wrap_plots(
    plots_qratio[heavy][order(shape0[heavy])],
    nrow = 3,
    ncol = 4
  ) +
    plot_layout(axis_titles = "collect")
  ggsave(
    filename = "../../Paper/figures/Fig-quantratio_2K_semipar_none.pdf",
    width = 14,
    height = 10
  )

  patchwork::wrap_plots(
    plots_shape[heavy][order(shape0[heavy])],
    nrow = 3,
    ncol = 4
  ) +
    plot_layout(axis_titles = "collect")
  ggsave(
    filename = "../../Paper/figures/Fig-shape_2K_semipar_none.pdf",
    width = 14,
    height = 10
  )
}

##############################################################################
## Additional simulations
## Rather than k0, consider the proportion of k0/n chosen as n increases

subgrid <- seq_len(nrow(grid))
ii <- 0
# Compute the proportion of exceedances above the threshold
# relative to the maximum number of observations
# Only compute 0.05, 0.25, 0.5, 0.75 and 0.95 quantiles
for (i in subgrid) {
  ii <- ii + 1
  nmax <- grid$n[i]
  ind_i <- c(
    sapply(1:nrep, function(x) {
      seq(
        from = 1 + (i - 1) * nsim + nrow(grid) * nsim * (x - 1),
        by = 1L,
        length.out = nsim
      )
    })
  )
  p0_m <- array(NA_real_, dim = c(length(ind_i), nmeth))
  for (j in seq_along(ind_i)) {
    if (!is.null(results_sampsize[[ind_i[j]]])) {
      p0_m[j, ] <- results_sampsize[[ind_i[j]]]$k0[od]
    }
  }
  quants <- t(
    apply(
      p0_m,
      2,
      quantile,
      level = c(0.05, 0.25, 0.5, 0.75, 0.95),
      na.rm = TRUE
    ) /
      nmax
  )
  p0_m <- data.frame(
    n = as.integer(grid$n[i]),
    dist = as.integer(grid$dist[i]),
    method = rep(od, length.out = prod(dim(quants))),
    quant = c(quants),
    level = rep(c(0.05, 0.25, 0.5, 0.75, 0.95), each = nrow(quants))
  )
  if (ii > 1) {
    p0 <- rbind(p0, p0_m)
  } else {
    p0 <- p0_m
  }
}
p0_df <- p0 |>
  dplyr::mutate(
    dist = factor(dist),
    n = factor(
      n,
      levels = c(1000L, 2000L, 3000L, 4000L),
      labels = c("1K", "2K", "3K", "4K")
    ),
    method = factor(
      x = method,
      levels = od,
      labels = paste0("S", 1:21)
    ),
    level = factor(
      x = round(level * 100),
      levels = c(5L, 25L, 50L, 75L, 95L),
      labels = c("5%", "25%", "50%", "75%", "95%")
    )
  )

plots_prop <- list()
for (i in 1:16) {
  plots_prop[[i]] <- ggplot(
    data = p0_df |>
      dplyr::filter(
        dist == i,
        level %in% c("5%", "50%", "95%")
      ),
    mapping = aes(
      x = quant,
      y = method,
      color = n,
      shape = level
    )
  ) +
    geom_point(
      size = 3
    ) +
    MetBrewer::scale_color_met_d(name = "Hiroshige") +
    # scale_color_viridis_d(end = 0.9) +
    # scale_color_grey() +
    scale_shape_manual(
      #values = c(124, 1, 19, 1, 124)
      values = c(13, 19, 13) # c(60, 19, 62)
    ) +
    scale_y_discrete(limits = rev) +
    scale_x_continuous(
      limits = c(0, 1),
      # transform = "logit",
      expand = expansion(),
      breaks = seq(0, 1, by = 0.25),
      labels = c("0", "0.25", "0.5", "0.75", "1")
    ) +
    labs(
      shape = "level",
      subtitle = paste0(
        "distribution (",
        letters[i],
        "): ",
        model_list[[i]]$fullname
      ),
      x = "proportion of exceedances",
      y = "method"
    ) +
    theme_classic() +
    theme(
      # legend.position = "none",
      plot.subtitle = element_text(hjust = 1),
      plot.subtitle.position = "plot"
    )
}
plots_prop[[2]]


if (generateFigures) {
  patchwork::wrap_plots(
    plots_prop[heavy][order(shape0[heavy])],
    nrow = 3,
    ncol = 4
  ) +
    plot_layout(axis_titles = "collect", guides = "collect") &
    theme(legend.position = "bottom")

  ggsave(
    filename = "../../Paper/figures/Fig-prop_sampsize_semipar.pdf",
    width = 14,
    height = 10
  )
}

methods <- setdiff(1:21, c(1, 3, 4, 13))
plots_prop2 <- list()
for (i in seq_along(methods)) {
  meth <- methods[i]
  plots_prop2[[i]] <- ggplot(
    data = p0_df |>
      dplyr::filter(
        method == paste0("S", meth),
        dist %in% heavy,
        level %in% c("25%", "50%", "75%")
      ) |>
      dplyr::mutate(distL = factor(letters[dist])),
    mapping = aes(
      x = quant,
      y = distL,
      color = n,
      shape = level
    )
  ) +
    geom_point(
      size = 3
    ) +
    MetBrewer::scale_color_met_d(name = "Hiroshige") +
    # scale_color_viridis_d(end = 0.9) +
    # scale_color_grey() +
    scale_shape_manual(
      #values = c(124, 1, 19, 1, 124)
      values = c(1, 19, 1) # c(60, 19, 62)
    ) +
    scale_y_discrete(limits = rev) +
    # scale_x_continuous(
    #   limits = c(0, 1),
    #   # transform = "logit",
    #   expand = expansion(),
    #   breaks = seq(0, 1, by = 0.25),
    #   labels = c("0", "0.25", "0.5", "0.75", "1")
    # ) +
    labs(
      shape = "level",
      subtitle = bquote("method" ~ S[.(meth)]),
      x = "proportion of exceedances",
      y = "distribution"
    ) +
    theme_classic() +
    theme(
      # legend.position = "none",
      plot.subtitle = element_text(hjust = 1),
      axis.text.y = element_text(vjust = 0.5, hjust = 0.5)
    )
}

if (generateFigures) {
  patchwork::wrap_plots(
    plots_prop2,
    nrow = 6,
    ncol = 3
  ) +
    plot_layout(axis_titles = "collect", guides = "collect") &
    theme(legend.position = "bottom")
  ggsave(
    filename = "../../Paper/figures/Fig-prop_sampsize_semipar2.pdf",
    width = 10,
    height = 15
  )
}

#################### COMPARISON 3 ##################################
# Compare fixed proportion of values with only
# top 50% as candidate thresholds
####################################################################

# Check the distribution of k0 to see if this changes
# Check also the bias of quantiles
for (i in seq_len(nrow(grid3))) {
  qutrue <- truerisk[as.integer(grid3$dist[i])]
  qutrue2 <- truerisk2[as.integer(grid3$dist[i])]
  quant <- quant2 <- timing <- k0 <- shape <- thresh <- qratio <- qratio2 <-
    matrix(NA_real_, nrow = nsim * nrep, ncol = nmeth)
  ind_i <- c(
    sapply(1:nrep, function(x) {
      seq(
        from = 1 + (i - 1) * nsim + nrow(grid3) * nsim * (x - 1),
        by = 1L,
        length.out = nsim
      )
    })
  )
  for (j in seq_along(ind_i)) {
    if (!is.null(results_candidate[[ind_i[j]]])) {
      thresh[j, ] <- results_candidate[[ind_i[j]]]$thresh
      timing[j, ] <- results_candidate[[ind_i[j]]]$timing
      k0[j, ] <- results_candidate[[ind_i[j]]]$k0
      shape[j, ] <- results_candidate[[ind_i[j]]]$shape
      # Compute quantile level for the Weissman estimator manually
      # since we have the threshold, order statistics and shapes
      k = ifelse(k0[j, ] <= 10, NA, k0[j, ])
      shape[j, is.na(k)] <- NA
      # Compute quantiles at different prob level and quantile ratio
      # to the true - store them in original data frames
      quant[j, ] <- ifelse(
        shape[j, ] > 0,
        thresh[j, ] * (k / 2000 / 0.001)^shape[j, ],
        NA
      )
      qratio[j, ] <- quant[j, ] / qutrue
      results_candidate[[ind_i[j]]]$quant <- quant[j, ]
      results_candidate[[ind_i[j]]]$qratio <- qratio[j, ]
      results_candidate[[ind_i[j]]]$sim <- j
      results_candidate[[ind_i[j]]]$dist <- grid3$dist[i]
      results_candidate[[ind_i[j]]]$type <- grid3$nmax[i]
      results_candidate[[ind_i[j]]]$method <- od
      results_candidate[[ind_i[j]]]$quantile <- NULL
      # Make into data table as merge is faster
      results_candidate[[ind_i[j]]] <- data.table(results_candidate[[ind_i[j]]])
    }
  }
}
# Merge list of data frames into a unique one
cand_df <- data.table::rbindlist(
  l = results_candidate,
  use.names = FALSE,
  fill = TRUE,
  ignore.attr = TRUE
)


gc1 <- ggplot(
  data = cand_df |>
    dplyr::filter(
      dist %in% heavy
    ) |>
    dplyr::mutate(
      method = factor(method, levels = od, labels = paste0("S", 1:21)),
      type = factor(type),
      dist = factor(dist, levels = 1:16, labels = letters[1:16])
    ) |>
    dplyr::filter(method != "S4"),
  mapping = aes(
    x = k0 / 2000,
    y = dist, #forcats::fct_cross(dist, type),
    color = type,
    group = type
  )
) +
  stat_interval(
    point_interval = "median_hdci",
    position = "dodge",
    mapping = aes(color_ramp = after_stat(level)),
    linewidth = 1.5
  ) +
  facet_wrap(~method, ncol = 4, nrow = 5, scales = "free", shrink = TRUE) +
  # scale_x_continuous(limits = c(0, 3), oob = scales::squish) +
  scale_x_continuous(
    # limits = c(0, 0.5),
    oob = scales::squish
  ) +
  # scale_fill_viridis_d(end = 0.9, alpha = 0.8) +
  MetBrewer::scale_color_met_d(name = "Hiroshige") +
  scale_y_discrete(limits = rev) +
  labs(
    y = "distribution",
    col = "type",
    x = "proportion of exceedances"
  ) +
  theme_classic() +
  theme(legend.position = "bottom")
gc1


gc2 <- ggplot(
  data = cand_df |>
    dplyr::filter(
      dist %in% heavy
    ) |>
    dplyr::mutate(
      method = factor(method, levels = od, labels = paste0("S", 1:21)),
      type = factor(type),
      dist = factor(dist, levels = 1:16, labels = letters[1:16])
    ) |>
    dplyr::filter(!method %in% c("S3", "S4")),
  mapping = aes(
    x = qratio,
    y = dist, #forcats::fct_cross(dist, type),
    color = type,
    group = type
  )
) +
  geom_vline(xintercept = 1) +
  stat_interval(
    point_interval = "median_hdci",
    position = "dodge",
    mapping = aes(color_ramp = after_stat(level)),
    linewidth = 1.5
  ) +
  facet_wrap(~method, ncol = 4, nrow = 5, scales = "free", shrink = TRUE) +
  MetBrewer::scale_color_met_d(name = "Hiroshige") +
  scale_x_continuous(limits = c(0, 4), oob = scales::squish) +
  # scale_x_continuous(
  #   # limits = c(0, 0.5),
  #   oob = scales::squish
  # ) +
  scale_y_discrete(limits = rev) +
  labs(
    y = "distribution",
    x = "0.999 quantile ratio (estimated/truth)"
  ) +
  theme_classic() +
  theme(legend.position = "bottom")
gc2
gc3 <- list()
for (i in seq_along(heavy)) {
  di <- heavy[i]
  gc3[[i]] <- ggplot(
    data = cand_df |>
      dplyr::filter(
        dist == di,
        method != 4
      ) |>
      dplyr::mutate(
        method = factor(method, levels = od, labels = paste0("S", 1:21)),
        type = factor(type)
      ),
    mapping = aes(
      x = shape,
      y = method,
      color = type,
      group = type
    )
  ) +
    stat_interval(
      point_interval = "median_hdci",
      position = "dodge",
      mapping = aes(color_ramp = after_stat(level)),
      linewidth = 1.5
    ) +
    MetBrewer::scale_color_met_d(name = "Hiroshige") +
    scale_x_continuous(limits = c(0, 1.5), oob = scales::squish) +
    # scale_x_continuous(
    #   # limits = c(0, 0.5),
    #   oob = scales::squish
    # ) +
    geom_vline(xintercept = ifelse(shape0[di] < 0, NA, shape0[di])) +
    scale_y_discrete(limits = rev) +
    labs(
      subtitle = paste0(
        "distribution (",
        letters[di],
        "): ",
        model_list[[di]]$fullname
      ),
      x = "shape"
    ) +
    theme_classic() +
    theme(
      legend.position = "none",
      plot.subtitle.position = "plot",
      plot.subtitle = element_text(hjust = 1)
    )
}
patchwork::wrap_plots(
  gc3,
  nrow = 4,
  ncol = 3
) +
  plot_layout(axis_titles = "collect", guides = "collect") &
  theme(legend.position = "bottom")

if (generateFigures) {
  ggsave(
    filename = "../../Paper/figures/Fig-restrict_semipar_shape.pdf",
    width = 10,
    height = 15
  )
  ggsave(
    plot = gc1,
    filename = "../../Paper/figures/Fig-restrict_semipar_k0.pdf",
    width = 10,
    height = 15
  )
  ggsave(
    plot = gc2,
    filename = "../../Paper/figures/Fig-restrict_semipar_qratio.pdf",
    width = 10,
    height = 15
  )
}

#########################################################
## Comparison 4: rounding, time series and iid data
#########################################################

# results_scenarios <- list()
# Check the distribution of k0 to see if this changes
# Check also the bias of quantiles
for (i in seq_len(nrow(grid2))) {
  qutrue <- truerisk[as.integer(grid2$dist[i])]
  quant <- timing <- k0 <- shape <- thresh <- qratio <-
    matrix(NA_real_, nrow = nsim * nrep, ncol = nmeth)
  ind_i <- c(
    sapply(1:nrep, function(x) {
      seq(
        from = 1 + (i - 1) * nsim + nrow(grid2) * nsim * (x - 1),
        by = 1L,
        length.out = nsim
      )
    })
  )
  for (j in seq_along(ind_i)) {
    if (!is.null(results_scenarios[[ind_i[j]]])) {
      thresh[j, ] <- results_scenarios[[ind_i[j]]]$thresh
      k0[j, ] <- results_scenarios[[ind_i[j]]]$k0
      shape[j, ] <- results_scenarios[[ind_i[j]]]$shape
      # Compute quantile level for the Weissman estimator manually
      # since we have the threshold, order statistics and shapes
      k = ifelse(k0[j, ] <= 10, NA, k0[j, ])
      shape[j, is.na(k)] <- NA
      # Compute quantiles at different prob level and quantile ratio
      # to the true - store them in original data frames
      quant[j, ] <- ifelse(
        shape[j, ] > 0,
        thresh[j, ] * (k / 2000 / 0.001)^shape[j, ],
        NA
      )
      qratio[j, ] <- quant[j, ] / qutrue
      results_scenarios[[ind_i[j]]]$quant <- quant[j, ]
      results_scenarios[[ind_i[j]]]$qratio <- qratio[j, ]
      results_scenarios[[ind_i[j]]]$sim <- j
      results_scenarios[[ind_i[j]]]$dist <- grid2$dist[i]
      results_scenarios[[ind_i[j]]]$scenario <- grid2$scenario[i]
      results_scenarios[[ind_i[j]]]$method <- 1:21
      results_scenarios[[ind_i[j]]]$quantile <- NULL
      # Make into data table as merge is faster
      results_scenarios[[ind_i[j]]] <- data.table(results_scenarios[[ind_i[j]]])
    }
  }
}
# Merge list of data frames into a unique one
scenarios_df <- data.table::rbindlist(
  l = results_scenarios,
  use.names = FALSE,
  fill = TRUE,
  ignore.attr = TRUE
) |>
  dplyr::mutate(
    method = factor(method, levels = od, labels = paste0("S", 1:21)),
    scenario = factor(scenario),
    dist = factor(dist, levels = 1:16, labels = letters[1:16])
  ) |>
  dplyr::select(!c(timing, quant, sim, thresh)) |>
  dplyr::filter(
    !method %in% c("S3", "S4")
  )
# rm(results_scenarios)
# gc(verbose = FALSE)

gs1 <- ggplot(
  data = scenarios_df,
  mapping = aes(
    x = k0,
    y = dist,
    color = scenario,
    group = scenario
  )
) +
  stat_interval(
    point_interval = "median_hdci",
    position = "dodge",
    mapping = aes(color_ramp = after_stat(level)),
    linewidth = 1.5
  ) +
  facet_wrap(~method, ncol = 4, nrow = 5, scales = "free", shrink = TRUE) +
  # scale_x_continuous(limits = c(0, 3), oob = scales::squish) +
  scale_x_continuous(
    # limits = c(0, 0.5),
    oob = scales::squish
  ) +
  # scale_fill_viridis_d(end = 0.9, alpha = 0.8) +
  MetBrewer::scale_color_met_d(name = "Hiroshige") +
  scale_y_discrete(limits = rev) +
  labs(
    y = "distribution",
    col = "scenario",
    x = "number of exceedances"
  ) +
  theme_classic() +
  theme(legend.position = "bottom")
gs1


gs2 <- ggplot(
  data = scenarios_df,
  mapping = aes(
    x = qratio,
    y = dist,
    color = scenario
  )
) +
  stat_interval(
    point_interval = "median_hdci",
    position = "dodge",
    mapping = aes(color_ramp = after_stat(level)),
    linewidth = 1.5
  ) +
  geom_vline(xintercept = 1) +
  facet_wrap(
    ~method,
    ncol = 4,
    nrow = 5,
    scales = "free",
    shrink = TRUE
  ) +
  scale_x_continuous(
    limits = c(0, 4),
    oob = scales::squish
  ) +
  MetBrewer::scale_color_met_d(name = "Hiroshige") +
  scale_y_discrete(limits = rev) +
  labs(
    y = "distribution",
    col = "scenario",
    x = "0.999 quantile ratio (estimated/true)"
  ) +
  theme_classic() +
  theme(legend.position = "bottom")


gs3 <- list()
for (i in seq_along(heavy)) {
  di <- heavy[i]
  gs3[[i]] <- ggplot(
    data = scenarios_df |>
      dplyr::filter(
        dist == letters[di]
      ),
    mapping = aes(
      x = shape,
      y = method,
      color = scenario,
      group = scenario
    )
  ) +
    stat_interval(
      point_interval = "median_hdci",
      position = "dodge",
      mapping = aes(color_ramp = after_stat(level)),
      linewidth = 1.25
    ) +
    MetBrewer::scale_color_met_d(name = "Hiroshige") +
    #scale_x_continuous(limits = c(0, 1.5), oob = scales::squish) +
    # scale_x_continuous(
    #   # limits = c(0, 0.5),
    #   oob = scales::squish
    # ) +
    geom_vline(xintercept = shape0[di]) +
    scale_y_discrete(limits = rev) +
    labs(
      subtitle = paste0(
        "distribution (",
        letters[di],
        "): ",
        model_list[[di]]$fullname
      ),
      x = "shape"
    ) +
    theme_classic() +
    theme(
      legend.position = "none",
      plot.subtitle.position = "plot",
      plot.subtitle = element_text(hjust = 1)
    )
}
patchwork::wrap_plots(
  gs3,
  nrow = 4,
  ncol = 3
) +
  plot_layout(axis_titles = "collect", guides = "collect") &
  theme(legend.position = "bottom")

if (generateFigures) {
  ggsave(
    filename = "../../Paper/figures/Fig-scenarios_semipar_shape.pdf",
    width = 10,
    height = 15
  )
  ggsave(
    plot = gs1,
    filename = "../../Paper/figures/Fig-scenarios_semipar_k0.pdf",
    width = 10,
    height = 15
  )
  ggsave(
    plot = gs2,
    filename = "../../Paper/figures/Fig-scenarios_semipar_qratio.pdf",
    width = 10,
    height = 15
  )
}
