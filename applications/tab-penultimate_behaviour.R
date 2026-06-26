setwd(this.path::here())
library(mev)
library(threshold)
library(longevity)
library(actuar)
library(ggplot2)
library(tinytable)
options(tinytable_tt_digits = 2)
options(tinytable_latex_placement = "ht!")
qlev <- seq(0.8, 0.99, by = 0.01)


model_list <- list(
  # Model 1 - gamma
  a = list(family = "gamma", args = list(shape = 2, scale = 1)),
  # Model 2 - log-normal
  b = list(family = "lnorm", args = list(meanlog = 0, sdlog = 1)),
  # Model 3
  c = list(family = "weibull", args = list(shape = 0.75)),
  # Model 4 - Weibull
  d = list(family = "weibull", args = list(shape = 1.25)),
  # Model 9
  i = list(family = "ft", args = list(df = 6)),
  # Model 10 - Frechet (1/2)
  j = list(family = "gev", args = list(loc = 1, scale = 0.5, shape = 0.5)),
  # Model 11 - Cauchy
  k = list(family = "ft", args = list(df = 1)),
  # Model 12 - log-gamma
  l = list(family = "lgamma", args = list(shapelog = 2, ratelog = 1)),
  # Model 13 - from "actuar" package
  m = list(family = "burr", args = list(shape1 = 1, shape2 = 2, scale = 1)),
  n = list(
    family = "gppiece",
    # Threshold/switch at the 0.9 quantile
    args = list(scale = 1, shape = c(-0.5, 0.25), thresh = c(0, 1.367536))
  ),
  # Model 15 NEW - extended generalized Pareto
  o = list(
    family = "egp",
    args = list(scale = 1, shape = -0.2, kappa = 0.25, model = "pt-power")
  ),
  # Model 16 NEW - extended generalized Pareto
  p = list(
    family = "egp",
    args = list(scale = 1, shape = 0.2, kappa = 0.1, model = "exptilt")
  )
)


# Compute the true value of the 0.999 quantile
quant_true <- sapply(model_list, function(specs) {
  args <- specs$args
  family <- paste0("q", specs$family)
  args$p <- 0.999
  do.call(what = family, args = args)
})

# Compute penultimate approximations
penult <- sapply(model_list, function(specs) {
  args <- specs$args
  args$family <- specs$family
  args$method <- "pot"
  args$qu <- qlev
  out <- do.call(smith.penult, args)
  c(loc = out$u, scale = out$scale, shape = out$shape)
})

loc_penult <- penult[1:length(qlev), ]
scale_penult <- penult[length(qlev) + 1:length(qlev), ]
shape_penult <- penult[2 * length(qlev) + 1:length(qlev), ]

# Compute tail quantile
quant_penult <- sapply(seq_along(model_list), function(i) {
  qgp(
    p = 1 - 1 / (1000 * (1 - qlev)),
    loc = loc_penult[, i],
    scale = scale_penult[, i],
    shape = shape_penult[, i]
  )
})


# Obtain approximation to shape and scale
# from "semi-infinite" sample size
# by drawing 1M observations
set.seed(2025)
nrep <- 10L
pars <- array(0, dim = c(length(model_list), length(qlev), 2L))
for (k in seq_along(model_list)) {
  specs <- model_list[[k]]
  # Get list of all thresholds quantiles from model
  u <- do.call(
    paste0("q", specs$family),
    args = c(list(p = qlev), specs$args)
  )
  parsj <- array(0, dim = c(length(qlev), 2))
  for (i in seq_along(qlev)) {
    for (j in seq_len(nrep)) {
      samp <- do.call(
        paste0("q", specs$family),
        args = c(list(p = qlev[i] + runif(1e6L) * (1 - qlev[i])), specs$args)
      )
      fitted <- fit.gpd(samp, threshold = u[i])
      parsj[i, ] <- parsj[i, ] + coef(fitted)
    }
  }
  pars[k, , ] <- parsj / nrep
}

# Obtain the approximation to the quantile level
quant_mleinf <- sapply(seq_along(model_list), function(i) {
  qgp(
    p = 1 - 1 / (1000 * (1 - qlev)),
    loc = loc_penult[, i],
    scale = pars[i, , 1],
    shape = pars[i, , 2]
  )
})

# Get limiting approximation
shape_limit <- c(
  a = 0,
  b = 0,
  c = 0,
  d = 0,
  #e = -0.25, f = 0, g = -0.15, h = 0.15,
  i = 1 / 6,
  j = 0.5,
  k = 1,
  l = 1,
  m = 0.5,
  n = 0.25,
  o = -0.25,
  p = 0.2
)

quant_limit <- sapply(seq_along(model_list), function(i) {
  qgp(
    p = 1 - 1 / (1000 * (1 - qlev)),
    loc = loc_penult[, i],
    scale = scale_penult[, i],
    shape = shape_limit[i]
  )
})

# Ratio of quantile estimates to true quantile
rq_mle <- t(t(quant_mleinf) / quant_true)
rq_penult <- t(t(quant_penult) / quant_true)
rq_limit <- t(t(quant_limit) / quant_true)


tab_shape <- data.frame(
  model = names(model_list),
  "penultimate_80%" = shape_penult[1, ],
  "penultimate_90%" = shape_penult[11, ],
  "penultimate_95%" = shape_penult[16, ],
  "penultimate_99%" = shape_penult[20, ],
  "mle_80%" = pars[, 1, 2],
  "mle_90%" = pars[, 11, 2],
  "mle_95%" = pars[, 16, 2],
  "mle_99%" = pars[, 20, 2],
  "limit_" = shape_limit
)
tab_quant <- data.frame(
  model = names(model_list),
  "penultimate_80%" = 100 * rq_penult[1, ],
  "penultimate_90%" = 100 * rq_penult[11, ],
  "penultimate_95%" = 100 * rq_penult[16, ],
  "penultimate_99%" = 100 * rq_penult[20, ],
  "mle_80%" = 100 * rq_mle[1, ],
  "mle_90%" = 100 * rq_mle[11, ],
  "mle_95%" = 100 * rq_mle[16, ],
  "mle_99%" = 100 * rq_mle[20, ],
  "limit_80%" = 100 * rq_limit[1, ],
  "limit_90%" = 100 * rq_limit[11, ],
  "limit_95%" = 100 * rq_limit[16, ],
  "limit_99%" = 100 * rq_limit[20, ],
  check.names = FALSE
)


save(
  pars,
  loc_penult,
  scale_penult,
  shape_penult,
  rq_mle,
  rq_penult,
  rq_limit,
  quant_mleinf,
  quant_penult,
  quant_limit,
  quant_true,
  model_list,
  tab,
  file = "penultimate_approximations_simu.RData"
)

df <- tidyr::pivot_longer(
  data = tab,
  names_sep = "_",
  cols = -"model",
  names_to = c("quantity", "approx", "qlev"),
  values_to = "value"
)

tab1 <- tt(
  tab_shape |>
    dplyr::select(model:limit_) |>
    dplyr::filter(model != "n")
) |>
  group_tt(j = "_") |>
  tt_format(
    digits = 2,
    num_fmt = "decimal",
    num_zero = FALSE,
    math = TRUE,
    escape = TRUE,
    output = "latex"
  )

save_tt(
  tab1,
  output = "../Paper/tables/tab_penult_shape.tex",
  overwrite = TRUE
)

tab2 <- tt(
  tab_quant |>
    dplyr::filter(model != "n")
) |>
  group_tt(j = "_") |>
  tt_format(
    digits = 1,
    num_fmt = "decimal",
    num_zero = TRUE,
    math = TRUE,
    escape = FALSE,
    output = "latex"
  )
save_tt(
  tab2,
  output = "../Paper/tables/tab_penult_quantratio.tex",
  overwrite = TRUE
)

# shapeinit <- as.numeric(shapes[1, -ncol(shapes)])
# df_labels <- data.frame(
#   shape = shapeinit,
#   dist = colnames(shapes)[-ncol(shapes)]
# ) |>
#   dplyr::arrange(shape) |>
#   dplyr::mutate(
#     qlev = rep(qlev[1:3], length.out = ncol(shapes) - 1),
#     textcol = ifelse(dist %in% c("m", "n", "o", "p"), "black", "white")
#   )
#
#
# ggplot(
#   data = shape_df,
#   mapping = aes(
#     x = qlev,
#     y = shape,
#     col = dist,
#     linetype = dist
#   )
# ) +
#   geom_point() +
#   geom_line() +
#   geom_label(
#     data = df_labels,
#     mapping = aes(
#       x = qlev,
#       y = shape,
#       col = dist,
#       linetype = dist,
#       fill = dist,
#       label = dist
#     ),
#     # position = position_dodge(width = 0.01),
#     fontface = 2,
#     text.colour = df_labels$textcol
#   ) +
#   labs(x = "quantile level") +
#   # directlabels::geom_dl(
#   #   aes(label = dist),
#   #   col = "black",
#   #   # method = "smart.grid"
#   #   method = list("angled.boxes")
#   # ) +
#   scale_color_viridis_d(option = "C") +
#   scale_fill_viridis_d(option = "C") +
#   theme_classic() +
#   theme(legend.position = "none")
# ggsave(
#   filename = "../Paper/figures/penultimate_shapes.pdf",
#   width = 8,
#   height = 4
# )
