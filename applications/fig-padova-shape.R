library(ggplot2) # grammar of graphics
theme_set(theme_classic())
library(patchwork) # combine plots
library(mev) # multivariate extreme value
# Change local for plots
Sys.setlocale("LC_TIME", "en_CA.utf8")

setwd(this.path::here())
figdir <- "../../Paper/figures/"
compile <- FALSE
dwidth <- 6
dheight <- 3.5

load("Padova_exceedances.RData")

# Illustration of the sensitivity of conclusions to the choice of threshold
rain <- sort(rain, decreasing = TRUE)
kmax <- sum(rain > min(u))
nexc <- 20:kmax
mle <- lmom <- matrix(nrow = length(nexc), ncol = 4L)
colnames(mle) <- colnames(lmom) <- c("loc", "scale", "shape", "se_shape")

# First maximum likelihood estimation
for (i in nexc) {
  mle_fit <- fit.gpd(xdat = rain, threshold = rain[i + 1])
  mle[i - nexc[1] + 1, ] <- c(
    rain[i],
    coef(mle_fit),
    mle_fit$std.err[2]
  )
}
for (i in nexc) {
  lmom_fit <- fit.gpd(
    xdat = rev(rain[1:i]),
    thresh = rain[i + 1],
    method = "pwm"
  )
  lmom[i - nexc[1] + 1, ] <- c(
    rain[i],
    coef(lmom_fit),
    lmom_fit$std.err[2]
  )
}

# Estimator does not work if there are ties in the log of consecutive order stats.
set.seed(2025)
shape_osz <- mev::shape.osz(
  xdat = rain + runif(length(rain), min = -0.005, max = 0.005),
  k = nexc
)
shape_hill <- shape.hill(xdat = rain, k = nexc)
shape_rbm <- shape.rbm(xdat = rain, k = nexc)


shape_df <- rbind(
  data.frame(
    estimator = "mle",
    k = nexc,
    shape = mle[, 3],
    lower = mle[, 3] + qnorm(0.025) * mle[, 4],
    upper = mle[, 3] + qnorm(0.975) * mle[, 4]
  ),
  data.frame(
    estimator = "lmom",
    k = nexc,
    shape = lmom[, 3],
    lower = lmom[, 3] + qnorm(0.025) * lmom[, 4],
    upper = lmom[, 3] + qnorm(0.975) * lmom[, 4]
  ),
  data.frame(
    estimator = "Hill",
    k = nexc,
    shape = shape_hill$shape,
    lower = with(shape_hill, shape + qnorm(0.025) * shape / sqrt(k)),
    upper = with(shape_hill, shape + qnorm(0.975) * shape / sqrt(k))
  ),
  data.frame(
    estimator = "osz",
    shape = shape_osz$shape,
    k = nexc,
    lower = NA,
    upper = NA
  )
)
cols <- c(MetBrewer::met.brewer(name = "Hiroshige", n = 3), "#000000")

g_shape <- ggplot(
  shape_df,
  mapping = aes(
    x = k,
    y = shape,
    ymin = lower,
    ymax = upper,
    fill = estimator,
    col = estimator,
    linetype = estimator
  )
) +
  geom_ribbon(alpha = 0.05) +
  geom_line() +
  geom_line(
    data = shape_df |> dplyr::filter(estimator == "osz"),
    mapping = aes(x = k, y = shape),
    col = "grey10",
    linetype = "longdash"
  ) +
  labs(x = "number of exceedances",
       y = "",
       subtitle = "shape") +
  scale_x_continuous(
    limits = c(20, 500),
    breaks = c(20, 100, 200, 300, 400, 500),
    expand = expansion()
  ) +
  scale_color_manual(values = cols) +
  scale_fill_manual(values = cols) +
  theme_classic() +
  theme(legend.position = "bottom")

# Quantiles estimates for 100 yr return level
n <- length(rain)
npy <- n / (2016 - 1878)
p <- 1 / (npy * 100)
quant_hill <- mev::qweissman(
  p = p,
  k = nexc,
  n = n,
  thresh = rain[nexc + 1],
  shape = shape_hill$shape,
  confint = "bbw3"
)
# quant_rbm <- mev::qweissman(
#   p = p,
#   k = nexc,
#   n = n,
#   thresh = rain[nexc + 1],
#   shape = shape_rbm$shape
# )
# quant_osz <- mev::qweissman(
#   p = p,
#   k = nexc,
#   n = n,
#   thresh = rain[nexc + 1],
#   shape = shape_osz$shape
# )

# Return levels via max-stability (sanity checks)
pexc <- sapply(mle[, 1], function(u) {
  mean(rain > u)
})

pt <- 1 - 1 / (100 * npy * pexc) # 0.368^(1 / (100 * npy * pexc))
quant_mle <- mev::qgp(
  p = pt,
  loc = mle[, 1],
  scale = mle[, 2],
  shape = mle[, 3]
)
# quant_lmom <- mev::qgp(
#   p = pt,
#   loc = mle[, 1],
#   scale = lmom[, 1],
#   shape = lmom[, 2]
# )
nt <- nrow(mle)
quant_mle <- matrix(nrow = nt, ncol = 3)
for (i in seq_len(nt)) {
  ui <- mle[i, 1]
  prof_gpd <- mev::gpd.pll(
    param = "quant",
    psi = seq(80, 200, length.out = 51) - ui,
    dat = rain[rain > ui] - ui,
    p = 1 - pt[i],
    plot = FALSE
  )
  quant_mle[i, ] <- confint(prof_gpd) + ui
}


quant_df <- rbind(
  data.frame(
    estimator = "mle",
    k = nexc,
    quant = quant_mle[, 1],
    lower = quant_mle[, 2],
    upper = quant_mle[, 3]
  ),
  data.frame(
    estimator = "Hill",
    k = nexc,
    quant = quant_hill[, 1],
    lower = quant_hill[, 2],
    upper = quant_hill[, 3]
  ),
  data.frame(
    estimator = c("osz", "lmom"),
    k = 25,
    quant = NA,
    lower = NA,
    upper = NA
  )
)


# Note the profile ignores the binomial contribution
# We could compare this with a Bayesian approach
library(revdbayes)
gp_prior <- set_prior(prior = "mdi", model = "gp")
th_seq <- sort(unique(mle[, 1]))
quant_bayes <- matrix(nrow = length(th_seq), ncol = 4)
for (i in seq_along(th_seq)) {
  gp_samp <- rpost(
    n = 1000,
    model = "bingp",
    prior = gp_prior,
    thresh = th_seq[i],
    data = rain,
    trans = "BC",
    rotate = TRUE
  )

  qbs <- mev::qgp(
    p = 1 - 1 / (100 * npy * gp_samp$bin_sim_vals),
    loc = th_seq[i],
    scale = gp_samp$sim_vals[, 1],
    shape = gp_samp$sim_vals[, 2]
  )

  quant_bayes[i, ] <- c(
    mean(qbs),
    quantile(qbs, c(0.5, 0.025, 0.975))
  )
}
g_quant <- ggplot(
  data = quant_df |> dplyr::filter(k <= 500),
  mapping = aes(
    x = k,
    y = quant,
    ymin = lower,
    ymax = upper,
    fill = estimator,
    col = estimator,
    linetype = estimator
  )
) +
  geom_ribbon(alpha = 0.05) +
  geom_line() +
  scale_color_manual(values = cols) +
  scale_fill_manual(values = cols) +
  labs(
    x = "number of exceedances",
    y = "",
    subtitle = "100 year return level (in mm)"
  ) +
  scale_x_continuous(
    limits = c(20, 500),
    breaks = c(20, 100, 200, 300, 400, 500),
    expand = expansion()
  ) +
  # scale_y_continuous(transform = "log") +
  theme_classic() +
  theme(legend.position = "bottom")
g_shape +
  g_quant +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
ggsave(
  filename = paste0(figdir, "padova-shape.pdf"),
  width = 10,
  height = 4
)

set.seed(2025)
n <- length(rain)
ecdff <- ecdf(rain)
B <- 1e4L
confint_weissman_hill <- matrix(nrow = nrow(quant_hill), ncol = 2)
for (i in seq_along(shape_hill$k)) {
  k <- shape_hill$k[i]
  xi <- shape_hill$shape[i]
  xi_samp <- rnorm(B, mean = xi, sd = xi / sqrt(k))
  os <- rbeta(B, shape1 = n - k + 1, shape2 = k)
  thresh_samp <- quantile(ecdff, os)
  confint_weissman_hill[i, ] <- quantile(
    mev::qweissman(
      p = p,
      k = rep(k, B),
      n = n,
      thresh = thresh_samp,
      shape = xi_samp
    ),
    c(0.025, 0.975)
  )
}


quant_df <- data.frame(
  k = rep(shape_hill$k, length.out = 2 * nrow(shape_hill)),
  quant = c(quant_hill, quant_mle[, 1]),
  lower = c(confint_weissman_hill[, 1], quant_mle[, 2]),
  upper = c(confint_weissman_hill[, 2], quant_mle[, 3]),
  estimator = rep(c("Hill", "MLE"), each = nrow(shape_hill))
)

save(list = ls(), file = "simulation_shapes.RData")

#
# pdf(file = "logretlev.pdf", width = 8, height = 4)
# par(mar = c(4.5, 4.5, 0.5, 0.5))
# matplot(
#   shape_hill$k,
#   cbind(quant_hill[, 1], confint_weissman_hill),
#   type = "l",
#   col = c("black", "grey", "grey"),
#   lty = c(1, 2, 2),
#   ylab = "100 year return level (log)",
#   xlab = "number of exceedances",
#   bty = "l"
# )
#
# matplot(
#   shape_hill$k,
#   cbind(quant_hill),
#   type = "l",
#   col = c("black", "red", "red"),
#   lty = c(1, 2, 2),
#   ylab = "100 year return level (log)",
#   xlab = "number of exceedances",
#   bty = "l",
#   add = TRUE
# )
# matplot(
#   shape_hill$k,
#   log(quant_mle),
#   type = "l",
#   lwd = 2,
#   col = c("black", "grey", "grey"),
#   lty = c(1, 2, 2),
#   add = TRUE
# )
# dev.off()
