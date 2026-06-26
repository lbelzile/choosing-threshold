rm(list = ls())
setwd(this.path::here())

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(mev)
library(actuar)
library(longevity)
library(threshold)

qlp <- 80:98
nsim <- 1200L
simres_qlev <- readRDS("res-threshold-select1_qlev_FINAL_sampsize.rds")
## This is the 1000 observations return level
simres_risk <- readRDS("res-threshold-select1_risk_FINAL_sampsize.rds")
load("weightsBMA.RData")
dimnames(simres_qlev)
# Taking median, but this de facto a constant for all dimensions
truth <- apply(simres_risk["truth", , ], 2, median, na.rm = TRUE)


varList2 <- simsalapar::varlist(
  n.sim = list(type = "N", expr = quote(N), value = 1200),
  n = list(type = "grid", value = c(1000L, 2000L, 3000L, 4000L)),
  dist = list(type = "grid", value = 1:16),
  mlen = list(type = "frozen", value = 1000L),
  scenario = list(type = "frozen", value = "iid"),
  p = list(type = "frozen", value = 0.5)
)

grid <- simsalapar::mkGrid(varList2)
nscen <- nrow(grid)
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
    family = "piecewise GP",
    fullname = "piece. GP(0.25, -0.25)"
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
  # Model 14 - piecewise generalized Pareto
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
  # Model 15 - extended generalized Pareto
  list(
    family = "egp",
    args = list(scale = 1, shape = -0.2, kappa = 0.25, model = "pt-power"),
    fullname = "ext. GP (power)"
  ),
  # Model 16 - extended generalized Pareto
  list(
    family = "egp",
    args = list(scale = 1, shape = 0.2, kappa = 0.1, model = "exptilt"),
    fullname = "ext. GP (exp. tilting)"
  )
)

names_method <- c(dimnames(simres_qlev)$method, "bma")

# Keep only names of methods
nms <- names_method[
  !names_method %in%
    c(
      "imt_fs",
      "egp_fs",
      "th_fs",
      "nc_fs",
      "byz_fs",
      "or_risk",
      "cv"
    )
]

penult_shape <- function(model) {
  smith_list <- model$args
  smith_list$family <- model$family
  smith_list$method <- "pot"
  smith_list$qu <- 0.999
  smith_list$returnList <- FALSE
  do.call(what = "smith.penult", args = smith_list)
}


# Compute penultimate shape parameter
# This gets added to the plots for the "limiting value"
# when plotting the shape (vertical line)
shape0 <- sapply(model_list, penult_shape)['shape', ]

# Reorder methods and use the same naming convention as the paper

rename <- data.frame(
  acronym = c(paste0("P", 1:18), "OR"),
  names = c(
    "tsb",
    "cbm",
    "pic",
    "go",
    "th",
    "imt",
    "nc",
    # "cv", # discard this, as rubbish
    "mrl",
    "wa",
    "naj",
    "bma",
    "byz",
    "alrs",
    "ks",
    "vt",
    "egp",
    "mvt",
    "tails",
    "or_retlev"
  )
)
rename$latex <- c(paste0("$\\textsc{p}_{", 1:18, "}$"), "OR")

# Default results with IID, n=2000
subgrid <- with(grid, which(n == 2000))
nscen <- length(subgrid)
simres_risk <- simres_risk[,, subgrid]
simres_qlev <- simres_qlev[,, subgrid]
# Compute summary statistics of quantile level chosen
# modal quantile level (ordinal categorical data)

# Compute relative bias of risk measure (vs truth or oracle)
# Compute mean absolute error for risk measure
rel_risk <- array(
  NA,
  dim = c(1, 0, 0) + dim(simres_qlev) # add oracle
) #c(19, 1000, nscen))

tab_res <- apply(simres_qlev, c(1, 3), function(x) {
  table(factor(x, 1:19), exclude = FALSE, useNA = NULL)
})
or_pos <- which(names_method == "or_retlev")
bma_pos <- which(names_method == "bma")
oracle <- array(dim = c(nsim, nscen))
for (i_sim in seq_len(varList2$n.sim$value)) {
  for (j_scen in seq_len(nscen)) {
    if (isTRUE(!any(is.na(simres_risk[-20, i_sim, j_scen])))) {
      # probably does the same thing as length(wmin)  > 0
      true_risk <- truth[subgrid[j_scen]]
      wmin <- which.min(abs(
        simres_risk[1:19, i_sim, j_scen] - true_risk
      ))
      if (length(wmin) > 0) {
        oracle[i_sim, j_scen] <- wmin
        rel_risk[, i_sim, j_scen] <- c(
          simres_risk[, i_sim, j_scen][simres_qlev[, i_sim, j_scen]],
          simres_risk["bma", i_sim, j_scen]
        ) /
          true_risk
        rel_risk[or_pos, i_sim, j_scen] <- simres_risk[
          oracle[i_sim, j_scen],
          i_sim,
          j_scen
        ] /
          true_risk
      }
    }
  }
}
# Percentage of failures
sum(is.na(oracle)) / length(oracle)

# Make plots similar to Simulation Study 2 for the quantiles
mind <- setdiff(c(1:18, 20), which(names_method == "cv")) # remove cv = 9
plots_relbias <- list()
ii <- 1L
for (i in seq_along(subgrid)) {
  res <- t(rel_risk[mind, , i])
  plots_relbias[[ii]] <- ggplot(
    data = data.frame(
      q = c(res),
      method = factor(
        rep(names_method[mind], each = nsim),
        levels = rename$names,
        labels = rename$acronym
      )
    ),
    mapping = aes(
      x = q - 1,
      y = method,
      fill = method
    )
  ) +
    ggdist::stat_interval(
      point_interval = "median_qi",
      .width = c(0.5, 0.8, 0.95)
    ) +
    stat_summary(
      geom = "point",
      fun = median,
      na.rm = TRUE,
      size = 0.4,
      col = "white"
    ) +
    geom_vline(xintercept = 0, alpha = 0.5, col = "white") +
    scale_color_grey(end = 0.2, start = 0.7) +
    scale_fill_grey(end = 0.2, start = 0.7) +
    scale_y_discrete(limits = rev) +
    theme_classic() +
    labs(
      subtitle = paste0(
        "distribution (",
        letters[grid[subgrid[i], "dist"]],
        "): ",
        model_list[[grid[subgrid[i], "dist"]]]$fullname
      ),
      x = "bias of 0.999 quantile"
    ) +
    theme(
      legend.position = "none",
      plot.subtitle.position = "plot",
      plot.subtitle = element_text(hjust = 1)
    )
  ii <- ii + 1L
}
pdf(
  "../../Paper/figures/Fig-relbias_2K_param_none.pdf",
  width = 14,
  height = 14
)
patchwork::wrap_plots(
  plots_relbias[order(shape0)],
  nrow = 4,
  ncol = 4
) +
  plot_layout(axis_titles = "collect")
dev.off()

total_quant <- apply(tab_res, 1:2, function(wgt) {
  sum(wgt)
})

# Calculate the percentage for each quantile level
perc_quant <- total_quant / colSums(total_quant)

perc_quant_indiv <- array(dim = dim(tab_res))
for (i in seq_len(dim(tab_res)[3])) {
  perc_quant_indiv[,, i] <-
    t(t(tab_res[,, i]) / colSums(tab_res[,, i]))
}
# Add a column for NAs?

# Investigate the number of failures for Wadsworth
sapply(1:16, function(i) {
  colSums(tab_res[,, i])[which(names_method == "wa")]
})

# perc_tbl <-
#   data.frame(
#     method = factor(rep(colnames(perc_quant), each = 19)),
#     percentile = factor(rep(80:98, length.out = length(perc_quant))),
#     perc = c(perc_quant)
#   )
#
# perc_tbl[perc_tbl$method == "or_retlev", ]$perc <- table(
#   factor(oracle, 1:19),
#   exclude = FALSE,
#   useNA = NULL
# ) /
#   sum(!is.na(oracle))
#

perc_indiv_tbl <- data.frame(
  method = factor(rep(colnames(perc_quant), each = 19)),
  percentile = factor(rep(80:98, length.out = length(perc_quant))),
  dist = 1,
  perc = c(perc_quant_indiv[,, 1])
)

for (j in 2:dim(perc_quant_indiv)[3]) {
  perc_indiv_tbl <- rbind(
    perc_indiv_tbl,
    data.frame(
      method = factor(rep(colnames(perc_quant), each = 19)),
      percentile = factor(rep(80:98, length.out = length(perc_quant))),
      dist = j,
      perc = c(perc_quant_indiv[,, j])
    )
  )
}
perc_indiv_tbl <- perc_indiv_tbl |>
  dplyr::mutate(
    dist = factor(dist),
    percdist = forcats::fct_cross(percentile, dist)
  ) |>
  dplyr::filter(
    method != "cv",
    !stringr::str_detect(method, "_fs"),
    !stringr::str_detect(method, "_risk")
  )

# Get counts of how often each threshold is chosen, based on
# each distribution with sample size n=2000
tabs_counts <- lapply(seq_along(subgrid), function(j) {
  apply(simres_qlev[,, j], 1, function(x) {
    table(factor(x, 1:19), exclude = FALSE, useNA = NULL)
  })
})

# Transform list of tables to array for easier manipulation
tabs_counts_array <- array(dim = c(dim(tabs_counts[[1]]), length(tabs_counts)))
for (i in seq_along(tabs_counts)) {
  tabs_counts_array[,, i] <- t(t(tabs_counts[[i]]) / colSums(tabs_counts[[i]]))
}

# g1a <- ggplot(
#   data = perc_tbl |>
#     dplyr::filter(!stringr::str_detect(method, "_fs")) |>
#     dplyr::mutate(
#       method = factor(
#         method,
#         levels = rename$names,
#         labels = rename$acronym
#       )
#     ),
#   mapping = aes(
#     x = percentile,
#     y = method,
#     fill = perc
#   )
# ) +
#   geom_tile() +
#   scale_y_discrete(limits = rev) +
#   scale_fill_gradient(
#     low = "white",
#     high = "black",
#     breaks = seq(0, 1, by = 0.25),
#     labels = c("0", "0.25", "0.5", "0.75", "1")
#   ) +
#   labs(
#     subtitle = "threshold selection method across all distributions",
#     y = "",
#     x = "percentile level of threshold",
#     fill = "percentage"
#   ) +
#   theme_classic() +
#   theme(legend.position = "bottom")
#

# Two potential ways to display: quantile level on bottom, or distribution
# The plot made with the latter is very hard to interpret... so not an option
g1b <- ggplot(
  data = perc_indiv_tbl |>
    dplyr::filter(method %in% nms) |>
    dplyr::mutate(
      method = factor(
        method,
        levels = rename$names,
        labels = rename$acronym
      )
    ),
  mapping = aes(
    x = percdist,
    y = method,
    fill = perc
  )
) +
  geom_tile() +
  scale_y_discrete(limits = rev) +
  scale_x_discrete(
    labels = 80:98, #substring(levels(perc_indiv_tbl$percdist), 1, 2),
    breaks = levels(perc_indiv_tbl$percdist)[seq(1, length.out = 19, by = 16)],
  ) +
  scale_fill_gradient(
    low = "white",
    high = "black",
    breaks = seq(0, 1, by = 0.25),
    labels = c("0", "0.25", "0.5", "0.75", "1")
  ) +
  labs(
    y = "",
    x = "quantile level of threshold (%)",
    fill = "percentage"
  ) +
  theme_classic() +
  theme(legend.position = "bottom")


g1b
ggsave(
  filename = "../../Paper/figures/fig-simulation1-meanpercentile.pdf",
  width = 10,
  height = 6
)

## Quantile level selected the most often
# ggplot(data = df_modequant,
#        mapping = aes(x = quantile,
#                      y = method)) +
#   geom_point(alpha = 0.5) +
#   scale_y_discrete(limits=rev) +
#   labs(sub = "threshold selection method across all simulation scenarios",
#        y = "",
#        x = "mode percentile level") +
#   theme_classic()

# Performance relative to oracle
mean_perfo <- apply(
  rel_risk,
  c(1, 3),
  function(x) {
    median(abs(x - 1), na.rm = TRUE)
  }
)
mean_rel_perfo <- array(0, dim = dim(mean_perfo))
for (i in seq_len(nrow(mean_perfo))) {
  for (j in seq_len(ncol(mean_perfo))) {
    mean_rel_perfo[i, j] <- median(
      abs(rel_risk[i, , j] - 1) / abs(rel_risk[or_pos, , j] - 1),
      na.rm = TRUE
    )
  }
}
dk <- names_method %in% nms
nm <- names_method[dk]
tbl_perfo_relrisk <- 100 * mean_perfo[dk, ][match(rename$names, nm), ]
tbl_perfo_relperfo <- mean_rel_perfo[dk, ][match(rename$names, nm), ]


rownames(tbl_perfo_relrisk) <- rownames(tbl_perfo_relperfo) <- rename$latex

colnames(tbl_perfo_relrisk) <- colnames(tbl_perfo_relperfo) <- letters[1:16]

# Compare rather with ranking
apply(
  tbl_perfo_relrisk[-(rownames(tbl_perfo_relrisk) == "OR"), ],
  2,
  function(x) {
    rank(abs(x), ties.method = "min")
  }
)

tab_print <- apply(tbl_perfo_relrisk, 1:2, function(x) {
  paste0("$", sprintf(x, fmt = "%.1f"), "$")
})

cat(
  knitr::kable(
    tab_print,
    booktabs = TRUE,
    format = "latex",
    escape = FALSE,
    linesep = "",
    align = "r",
  ),
  file = "../../Paper/tables/tab-relrisk_sim1.tex",
  append = FALSE
)

tab2_print <- apply(X = head(tbl_perfo_relperfo, 18), 1:2, FUN = function(x) {
  paste0("$", sprintf(x, fmt = "%.1f"), "$")
})

cat(
  knitr::kable(
    tab2_print,
    booktabs = TRUE,
    format = "latex",
    escape = FALSE,
    linesep = "",
    align = "r"
  ),
  file = "../../Paper/tables/tab-relperfo_sim1.tex",
  append = FALSE
)


#################################################################
# Part 2 - investigation of increasing sample size
# on the fraction of exceedances to sample size
#################################################################

# Reload, since results were overwritten to keep only n=2K before
simres_qlev <- readRDS("res-threshold-select1_qlev_FINAL_sampsize.rds")
tabs_counts_sampsize <- lapply(seq_len(nrow(grid)), function(j) {
  apply(simres_qlev[,, j], 1, function(x) {
    table(factor(x, 1:20), exclude = FALSE, useNA = NULL)
  })
})
# Transform array into a data frame (inefficiently...)
rss <- list()
di <- dim(tabs_counts_sampsize[[1]])
nel <- prod(di)
nels <- prod(di - c(1, 0))
meth_names <- colnames(tabs_counts_sampsize[[1]])
for (i in seq_along(tabs_counts_sampsize)) {
  if (grid$n[i] >= 3000) {
    co <- t(t(tabs_counts_sampsize[[i]]) / colSums(tabs_counts_sampsize[[i]]))
    rss$n <- c(rss$n, rep(grid$n[i], nel))
    rss$dist <- c(rss$dist, rep(grid$dist[i], nel))
    rss$perc <- c(rss$perc, c(co))
    rss$counts <- c(rss$counts, c(tabs_counts_sampsize[[i]]))
    rss$qlev <- c(rss$qlev, rep(80:99, length.out = nel))
    rss$method <- c(rss$method, rep(meth_names, each = di[1]))
  } else {
    co <- t(
      t(tabs_counts_sampsize[[i]][-di[1], ]) /
        colSums(tabs_counts_sampsize[[i]][-di[1], ])
    )
    rss$n <- c(rss$n, rep(grid$n[i], nels))
    rss$dist <- c(rss$dist, rep(grid$dist[i], nels))
    rss$perc <- c(rss$perc, c(co))
    rss$counts <- c(rss$counts, c(tabs_counts_sampsize[[i]][-di[1], ]))
    rss$qlev <- c(rss$qlev, rep(80:98, length.out = nels))
    rss$method <- c(rss$method, rep(meth_names, each = di[1] - 1))
  }
}


rss2 <- tibble::as_tibble(rss) |>
  dplyr::filter(method %in% nms) |>
  dplyr::mutate(
    qlev = factor(
      qlev,
      levels = 80:99,
      labels = c(80:98, 98)
    ),
    n = factor(n),
    method = factor(
      factor(
        method,
        levels = rename$names,
        labels = rename$acronym
      ),
      exclude = NULL
    )
  ) |> # sum over all distributions
  # dplyr::group_by(qlev, dist) |>
  # dplyr::summarize(tot = sum(counts))
  dplyr::count(qlev, n, method, wt = counts, name = "tot") |>
  group_by(method, n) |>
  mutate(perc = tot / sum(tot)) |>
  ungroup()


ggplot(
  data = rss2,
  mapping = aes(
    x = factor(qlev),
    y = factor(
      n,
      levels = c(1000, 2000, 3000, 4000),
      labels = c("1K", "2K", "3K", "4K")
    ),
    fill = perc
  )
) +
  geom_tile() +
  # geom_col(position = position_dodge())
  facet_wrap(~method, nrow = 10, ncol = 2, ) +
  labs(
    y = "n",
    fill = "percentage of selected thresholds",
    x = "quantile level (%)",
  ) +
  scale_fill_gradient(
    high = "black",
    low = "white",
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    labels = c("0", "0.25", "0.5", "0.75", "1")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom"
  )

ggsave(
  filename = "../../Paper/figures/SUPP-Fig-sampsize_sim1.pdf",
  width = 10,
  height = 8
)

#
# # Likelihood ratio test comparing different sample sizes?
# # Given the large sample sizes, this leads to statistically
# # significant differences, but perhaps not practically significant
# met <- unique(rss2$method)
# for (i in seq_along(met)) {
#   # rss2 <- rss |>
#   #   dplyr::filter(dist == 1) |>
#   #   dplyr::mutate(
#   #     qlev = factor(qlev, levels = 80:99, labels = c(80:98, 98)),
#   #     n = factor(n),
#   #     method = factor(method)
#   #   ) |>
#   #   dplyr::count(qlev, n, method, wt = counts, name = "tot")
#   ddat <- rss2 |> dplyr::filter(method == met[i])
#   v1 <- ddat |> dplyr::filter(n == 1000)
#   v2 <- ddat |> dplyr::filter(n == 2000)
#   v3 <- ddat |> dplyr::filter(n == 3000)
#   v4 <- ddat |> dplyr::filter(n == 4000)
#   v0 <- ddat |> dplyr::count(qlev, wt = tot)
#   lrt <- dmultinom(x = v1$tot, prob = v1$tot, log = TRUE) +
#     dmultinom(x = v2$tot, prob = v2$tot, log = TRUE) +
#     dmultinom(x = v3$tot, prob = v3$tot, log = TRUE) +
#     dmultinom(x = v4$tot, prob = v4$tot, log = TRUE) -
#     dmultinom(x = v1$tot, prob = v0$n, log = TRUE) -
#     dmultinom(x = v2$tot, prob = v0$n, log = TRUE) -
#     dmultinom(x = v3$tot, prob = v0$n, log = TRUE) -
#     dmultinom(x = v4$tot, prob = v0$n, log = TRUE)
#
#   print(paste0(
#     "Method ",
#     met[i],
#     ": ",
#     max(round(100 * abs((v1$tot / sum(v1$tot) - v4$tot / sum(v4$tot))), 0)),
#     " and p-value ",
#     round(pchisq(lrt, nrow(v0) * 3, lower.tail = FALSE), 3)
#   ))
# }

# Next fetch results for the non IID case
varList <- simsalapar::varlist(
  n.sim = list(type = "N", expr = quote(N), value = 1200),
  n = list(type = "frozen", value = 2000L),
  dist = list(type = "grid", value = 1:16),
  mlen = list(type = "frozen", value = 1000L),
  scenario = list(type = "grid", value = c("ar", "rounding")),
  p = list(type = "frozen", value = 0.5)
)
grid <- simsalapar::mkGrid(varList)
grid <- rbind(grid, data.frame(dist = 1:16, scenario = "iid"))

simres_qlev2 <- readRDS("res-threshold-select1_qlev_FINAL_scenarios.rds")
simres_risk2 <- readRDS("res-threshold-select1_retlev_FINAL_scenarios.rds")


# Merge two sources and copy dimension names
simres_qlev_s <- array(dim = c(25, 1200, 16 * 3))
simres_risk_s <- array(dim = c(21, 1200, 16 * 3))
simres_qlev_s[,, 1:32] <- simres_qlev2
simres_qlev_s[,, 33:48] <- simres_qlev[,, subgrid]
simres_risk_s[,, 1:32] <- simres_risk2
simres_risk_s[,, 33:48] <- simres_risk[-20, , ]
dimnames_qlev <- dimnames(simres_qlev2)
dimnames_risk <- dimnames(simres_risk2)
dimnames_qlev$combo <- dimnames_risk$combo <- apply(
  grid,
  1,
  paste,
  collapse = " "
)
dimnames(simres_qlev_s) <- dimnames_qlev
dimnames(simres_risk_s) <- dimnames_risk
truth <- apply(simres_risk_s["truth", , ], 2, median, na.rm = TRUE)
tab_res <- apply(simres_qlev_s, c(1, 3), function(x) {
  table(factor(x, 1:19), exclude = FALSE, useNA = NULL)
})
or_pos <- which(names_method == "or_retlev")
bma_pos <- which(names_method == "bma")
nsim <- dim(simres_risk_s)[2]
nscen <- dim(simres_risk_s)[3]
oracle <- array(dim = c(nsim, nscen))
rel_risk_s <- rel_risk <- array(
  NA,
  dim = c(1, 0, 0) + dim(simres_qlev_s) # add oracle
)

# Forgot to rescale in simulations
# so need to divide by some amount
scaling_round <- sapply(model_list, function(x) {
  100 / do.call(paste0("q", x$family), args = c(x$args, p = 0.90))
})
truth2 <- truth
truth2[grid$scenario == "rounding"] <- truth[grid$scenario == "rounding"] *
  scaling_round

for (i_sim in seq_len(nsim)) {
  for (j_scen in seq_len(nscen)) {
    if (isTRUE(!any(is.na(simres_risk_s[, i_sim, j_scen])))) {
      # probably does the same thing as length(wmin)  > 0
      true_risk <- truth2[j_scen]
      wmin <- which.min(abs(
        simres_risk_s[1:19, i_sim, j_scen] - true_risk
      ))
      if (length(wmin) > 0) {
        oracle[i_sim, j_scen] <- wmin
        rel_risk_s[, i_sim, j_scen] <- c(
          simres_risk_s[, i_sim, j_scen][simres_qlev_s[, i_sim, j_scen]],
          simres_risk_s["bma", i_sim, j_scen]
        ) /
          true_risk
        rel_risk_s[or_pos, i_sim, j_scen] <- simres_risk_s[
          oracle[i_sim, j_scen],
          i_sim,
          j_scen
        ] /
          true_risk
      }
    }
  }
}
# Percentage of failures
sum(is.na(oracle)) / length(oracle)

# Make plots similar to Simulation Study 2 for the quantiles
mind <- setdiff(c(1:18, 20), which(names_method == "cv"))
# remove cv = 9

plots_relbias_s <- list()
for (i in 1:16) {
  df <- data.frame(
    q = numeric(0),
    method = character(0),
    scenario = character(0)
  )
  for (sc in 1:3) {
    res <- t(rel_risk_s[mind, , 16 * (sc - 1) + i])
    df <- rbind(
      df,
      data.frame(
        q = c(res),
        method = rep(names_method[mind], each = nsim),
        scenario = grid$scenario[16 * (sc - 1) + i]
      )
    )
  }
  df <- df |>
    dplyr::mutate(
      method = factor(method, levels = rename$names, labels = rename$acronym),
      scenario = factor(scenario)
    )

  plots_relbias_s[[i]] <- ggplot(
    data = df,
    mapping = aes(
      x = q - 1,
      y = method,
      fill = scenario,
      group = scenario
    )
  ) +
    ggdist::stat_interval(
      point_interval = "median_qi",
      .width = c(0.5, 0.8, 0.95),
      alpha = 0.5
    ) +
    stat_summary(
      geom = "point",
      fun = median,
      na.rm = TRUE,
      size = 0.4,
      col = "white"
    ) +
    geom_vline(xintercept = 0, alpha = 0.5, col = "white") +
    scale_color_grey(end = 0.2, start = 0.7) +
    scale_fill_grey(end = 0.2, start = 0.7) +
    scale_y_discrete(limits = rev) +
    theme_classic() +
    labs(
      subtitle = paste0(
        "distribution (",
        letters[grid[i, "dist"]],
        "): ",
        model_list[[grid[i, "dist"]]]$fullname
      ),
      x = "bias of 0.999 quantile"
    ) +
    theme(
      legend.position = "none",
      plot.subtitle = element_text(hjust = 1)
    )
}

ggplot(
  data = df |>
    group_by(method, scenario) |>
    summarize(bias = median(q, na.rm = TRUE)),
  mapping = aes(x = bias, y = method, col = scenario)
) +
  geom_point()

ggplot(
  data = df,
  mapping = aes(
    x = q,
    y = method,
    col = scenario,
    fill = scenario
  )
) +
  ggridges::geom_density_ridges2(alpha = 0.5)


total_quant <- apply(tab_res, 1:2, function(wgt) {
  sum(wgt)
})

# Calculate the percentage for each quantile level
perc_quant <- total_quant / colSums(total_quant)

perc_quant_indiv <- array(dim = dim(tab_res))
for (i in seq_len(dim(tab_res)[3])) {
  perc_quant_indiv[,, i] <-
    t(t(tab_res[,, i]) / colSums(tab_res[,, i]))
}

pos <- t(apply(
  stringr::str_split(
    simplify = TRUE,
    string = dimnames_qlev[[3]],
    pattern = " "
  ),
  1,
  function(x) {
    x[x != ""]
  }
))

perc_indiv_tbl <- data.frame(
  method = factor(rep(colnames(perc_quant), each = 19)),
  percentile = factor(rep(80:98, length.out = length(perc_quant))),
  dist = pos[1, 1],
  scenario = pos[1, 2],
  perc = c(perc_quant_indiv[,, 1])
)

for (j in 2:dim(perc_quant_indiv)[3]) {
  perc_indiv_tbl <- rbind(
    perc_indiv_tbl,
    data.frame(
      method = factor(rep(colnames(perc_quant), each = 19)),
      percentile = factor(rep(80:98, length.out = length(perc_quant))),
      dist = pos[j, 1],
      scenario = pos[j, 2],
      perc = c(perc_quant_indiv[,, j])
    )
  )
}

nBMA <- prod(dim(weights_BMA))
# Add weights for BMA (computed separately)
perc_BMA_tbl <- data.frame(
  method = "bma",
  percentile = rep(80:98, length.out = nBMA),
  dist = rep(pos[, 1], each = nrow(weights_BMA)),
  scenario = rep(pos[, 2], each = nrow(weights_BMA)),
  perc = c(weights_BMA)
)
perc_indiv_tbl <- rbind(perc_indiv_tbl, perc_BMA_tbl)
perc_indiv_tbl <- perc_indiv_tbl |>
  dplyr::mutate(
    dist = factor(dist),
    percdist = forcats::fct_cross(percentile, dist)
  ) |>
  dplyr::filter(
    method != "cv",
    !stringr::str_detect(method, "_fs"),
    !stringr::str_detect(method, "_risk")
  )


ggplot(
  data = perc_indiv_tbl |>
    dplyr::filter(method %in% nms) |>
    dplyr::mutate(
      method = factor(
        method,
        levels = rename$names,
        labels = rename$acronym
      ),
      scenario = factor(scenario)
    ),
  mapping = aes(
    x = percdist,
    y = scenario,
    fill = perc
  )
) +
  geom_tile() +
  facet_wrap(nrow = 18, ncol = 2, ~method) +
  scale_y_discrete(limits = rev) +
  scale_x_discrete(
    labels = 80:98, #substring(levels(perc_indiv_tbl$percdist), 1, 2),
    breaks = levels(perc_indiv_tbl$percdist)[seq(1, length.out = 19, by = 16)],
  ) +
  scale_fill_gradient(
    low = "white",
    high = "black",
    breaks = seq(0, 1, by = 0.25),
    labels = c("0", "0.25", "0.5", "0.75", "1")
  ) +
  labs(
    y = "",
    x = "quantile level of threshold (%)",
    fill = "percentage"
  ) +
  theme_classic() +
  theme(
    legend.position = "inside",
    legend.direction = "horizontal",
    legend.position.inside = c(0.85, 0)
  )

ggsave(
  filename = "../../Paper/figures/SUPP-Fig-scenario_sim1.pdf",
  width = 10,
  height = 15
)
