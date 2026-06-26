setwd(this.path::here())
figdir <- "../../Paper/figures/"
compile <- FALSE
library(ggplot2) # grammar of graphics
library(patchwork) # combine plots
library(xts) # irregular time series
library(lubridate) # date manipulation
library(evgam) # extreme value regression
library(mev) # multivariate extreme value
library(evmix) # splicing models for extreme values
library(threshr) # threshold selection via Bayesian cross-validation
library(threshold)
# Change local for plots
theme_set(theme_classic())
Sys.setlocale("LC_TIME", "en_CA.utf8")
load("Padova_exceedances.RData")

dwidth <- 10
dheight <- 4

nmax <- sum(rain > u[1])
# Mean residual life plot
mrl <- mev::tstab.mrl(xdat = rain, kmax = nmax)
langousis <- mev::thselect.mrl(
  rain,
  thresh = u,
  plot = TRUE
)
g01 <- ggplot(
  data = data.frame(
    x = mrl$thresh,
    y = mrl$mrl,
    lower = mrl$mrl - mrl$sd * qt(0.95, df = mrl$nexc - 1) / sqrt(mrl$nexc),
    upper = mrl$mrl + mrl$sd * qt(0.95, df = mrl$nexc - 1) / sqrt(mrl$nexc)
  ),
  mapping = aes(
    x = x,
    y = y,
    ymin = lower,
    ymax = upper
  )
) +
  geom_errorbar(col = "grey90") +
  geom_point(cex = 0.5) +
  geom_line() +
  geom_abline(
    slope = langousis$slope,
    intercept = langousis$intercept,
    linetype = "dashed"
  ) +
  scale_x_continuous(expand = expansion(), limits = c(20, NA)) +
  labs(
    x = "quantile (in mm)",
    y = "",
    subtitle = "mean residual life"
  ) +
  theme_minimal()
# Parameter stability plots
tstab <- mev::tstab.gpd(
  xdat = rain,
  thresh = u,
  method = "wald",
  plot = FALSE
)
tstab_df <- data.frame(
  y = tstab$mle[, 'shape'],
  lower = tstab$lower[, 'shape'],
  upper = tstab$upper[, 'shape'],
  q = qlev,
  u = u
)
# Wadsworth diagnostics
wdiag <- mev::thselect.wseq(
  xdat = rain,
  model = "nhpp",
  thresh = u,
  plot = NULL
)
tstab2_df <- data.frame(
  qlev = c(qlev, rev(qlev)),
  u = c(u, rev(u)),
  shape = c(
    wdiag$coef[, 'shape'],
    rev(wdiag$coef[, 'shape'])
  ),
  interv = c(
    qnorm(0.025) * sqrt(diag(wdiag$vcov)) + wdiag$coef[, 'shape'],
    rev(qnorm(0.975) * sqrt(diag(wdiag$vcov)) + wdiag$coef[, 'shape'])
  )
)

g02 <- ggplot() +
  geom_polygon(
    data = tstab2_df,
    mapping = aes(
      x = u,
      y = interv
    ),
    fill = "grey70",
    alpha = 0.25
  ) +
  geom_errorbar(
    data = tstab_df,
    mapping = aes(x = u, y = y, ymin = lower, ymax = upper),
    col = "grey50",
    size = 0.5
  ) +
  geom_point(
    data = tstab2_df,
    mapping = aes(x = u, y = shape),
    size = 0.5
  ) +
  scale_y_continuous(
    breaks = seq(-0.25, 0.5, by = 0.25),
    labels = c("-0.25", "0", "0.25", "0.5"),
    limits = c(-0.30, 0.55),
    expand = expansion(),
    oob = scales::squish
  ) +
  scale_x_continuous(
    sec.axis = sec_axis(
      transform = identity,
      breaks = rev(tstab$threshold)[c(1:4, 6, 10, 20, 40)],
      labels = rev(floor((1 - tstab_df$q) * length(rain)))[c(
        1:4,
        6,
        10,
        20,
        40
      )]
    )
  ) +
  labs(
    x = "quantile (in mm)",
    y = "",
    subtitle = "shape"
  ) +
  theme_minimal() +
  theme(axis.text.x.top = element_text(size = 8))


# Hill estimator
hill <- mev::shape.hill(xdat = rain, k = 20:500)
# Eyeballing
eyeball <- tea::eye(data = rain)
g03 <- ggplot(
  data = hill,
  mapping = aes(
    x = k,
    y = shape,
    ymin = shape + qnorm(0.025) * shape / sqrt(k),
    ymax = shape + qnorm(0.975) * shape / sqrt(k)
  )
) +
  geom_pointrange(col = "grey90", size = 1) +
  geom_point(cex = 0.5) +
  labs(
    x = expression("number of exceedances (log"[10] * ")"),
    y = "",
    subtitle = "shape"
  ) +
  scale_x_continuous(transform = "log10") +
  scale_y_continuous(
    breaks = seq(-0.25, 0.5, by = 0.25),
    labels = c("-0.25", "0", "0.25", "0.5"),
    limits = c(-0.30, 0.55),
    expand = expansion(),
    oob = scales::squish
  ) +
  theme_minimal()



g01 + g02 + g03
ggsave(
  file = paste0(figdir, "fig-padova_visualdiag.pdf"),
  width = dwidth,
  height = dheight
)


# Wadsworth white noise diagnostic
plot(wdiag, type = "wn")
# Northrop and Coleman diagnostic
NCdi <- mev::thselect.ncpgp(
  xdat = rain,
  thresh = u
)

# Extended generalized Pareto  - Papastathoupoulos and Tawn
fitted.extgp <- mev::tstab.egp(
  xdat = rain,
  thresh = u[-length(u)],
  param = "kappa",
  type = "profile",
  model = "gj-beta",
  plot = FALSE
)

fitted.extgp_exptilt1 <- tstab.egp(
  xdat = rain,
  thresh = u[-length(u)],
  param = "kappa",
  type = "profile",
  model = "exptilt",
  plot = TRUE
)


g11 <- ggplot(
  data = data.frame(
    x = qlev,
    y = c(NA, wdiag$whitenoise)
  ),
  mapping = aes(x = x, y = y)
) +
  geom_hline(
    yintercept = 0,
    color = "grey80"
  ) +
  geom_vline(
    linetype = 2,
    xintercept = qlev[which.min(abs(wdiag$thresh0 - wdiag$thresh))]
  ) +
  geom_point() +
  labs(
    y = "",
    subtitle = "white noise",
    x = "quantile level"
  )
g12 <- ggplot(
  data = data.frame(
    x = qlev[-length(qlev)],
    y = c(NCdi$pval)
  ),
  mapping = aes(x = x, y = y)
) +
  geom_hline(
    yintercept = 0.05,
    linetype = "dashed",
    alpha = 0.9
  ) +
  geom_point() +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    labels = c("0", "0.25", "0.5", "0.75", "1"),
    expand = expansion()
  ) +
  labs(x = "quantile level", y = "", subtitle = "p-value")

penult <- with(
  fitted.extgp,
  cbind(
    x = qlev[-length(qlev)],
    u = thresh,
    kappa
  )
)
g13 <- ggplot(
  data = penult,
  mapping = aes(
    x = x,
    y = estimate,
    ymin = pmax(0, lower),
    ymax = upper,
    col = factor(ifelse(lower > 1 | upper < 1, "black", "grey"))
  )
) +
  geom_hline(yintercept = 1, alpha = 0.5) +
  geom_pointrange(fatten = 2) +
  scale_color_grey(start = 0.6, end = 0) +
  scale_y_continuous(
    breaks = seq(0, 2, b = 0.5),
    labels = c("0", "0.5", "1", "1.5", "2")
  ) +
  labs(
    x = "quantile level",
    subtitle = expression(kappa),
    y = "",
    color = NULL
  ) +
  theme(legend.position = "none")


g11 + g12 + g13 & theme_classic() + theme(legend.position = "none")
ggsave(
  filename = paste0(
    figdir,
    "fig-tstabplots_penult.pdf"
  ),
  width = 10,
  height = 3
)


# Bayesian measures of surprise
remotes::install_github("lbelzile/threshold")
library(threshold)
set.seed(2025)
us <- seq(20, 55, by = 5L)
padova_surprise1 <- threshold::tstab.bayessurprise(
  xdat = rain,
  thresh = us,
  B = 100,
  nrep = 100,
  stat = "rlargest",
  os = 1L,
  type = "partial",
  plot = FALSE
)

padova_surprise2 <- tstab.bayessurprise(
  xdat = rain,
  thresh = us,
  B = 100,
  nrep = 100,
  stat = "reciplik",
  plot = FALSE
)

padova_surprise_res <- data.frame(
  pval = c(padova_surprise1$pval, padova_surprise2$pval),
  th = c(
    rep(padova_surprise1$thresh, padova_surprise1$nrep),
    rep(padova_surprise2$thresh, padova_surprise2$nrep)
  ),
  stat = factor(c(
    rep(
      "order stat.",
      length(padova_surprise1$pval)
    ),
    rep(
      "recip. lik.",
      length(padova_surprise2$pval)
    )
  ))
)


g21 <- ggplot(
  data = padova_surprise_res,
  mapping = aes(
    y = pval,
    x = th,
    group = interaction(th, stat),
    color = stat
  )
) +
  geom_hline(yintercept = 0.5, linetype = 2) +
  # ggdist::stat_gradientinterval() +
  # ggdist::geom_slabinterval() +
  geom_boxplot(alpha = 0.2, outlier.shape = NA) +
  scale_y_continuous(
    limits = c(0, 1),
    expand = c(0, 0),
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    labels = paste(c(0, 0.25, 0.5, 0.75, 1))
  ) +
  scale_x_continuous(
    breaks = seq(20, 55, by = 5L),
    labels = seq(20, 55, by = 5L)
  ) +
  labs(
    x = "threshold (in mm)",
    y = "",
    subtitle = "Bayesian p-value",
    color = "statistic"
  ) +
  ggplot2::scale_color_grey(start = 0.7, end = 0.3) +
  theme_classic() +
  theme(legend.position = "bottom")


# Threshold Bayesian model averaging with cross-validation

npy <- length(rain) / (2016 - 1878)
ith <- threshr::ithresh(
  data = rain,
  u_vec = u,
  n_v = 3,
  npy = npy
)
pred <- predict(
  object = ith,
  which_v = 1,
  which_u = "all",
  type = "d"
)

# Get approximate posterior weights
weights <- exp(t(t(ith$pred_perf) - colMeans(ith$pred_perf, na.rm = TRUE)))
# Rescale so that weights sum to 1
weights <- t(t(weights) / colSums(weights, na.rm = TRUE))
matplot(
  x = round(ecdf(rain)(ith$u_vec), 3),
  y = weights,
  type = "l",
  lty = 1:3,
  col = 1
)
colnames(weights) <- paste0("w", 3:1)

g22 <- ggplot(
  data = data.frame(
    x = round(ecdf(rain)(ith$u_vec), 3),
    weights
  ) |>
    tidyr::pivot_longer(
      cols = -1,
      names_prefix = "w",
      values_to = "weights",
      names_to = "os"
    ),
  mapping = aes(
    x = x,
    y = weights,
    col = os,
    shape = os
  )
) +
  geom_point() +
  geom_line() +
  scale_color_grey() +
  scale_x_continuous(
    breaks = seq(0.8, 1, by = 0.05),
    labels = c("0.8", "0.85", "0.9", "0.95", "1")
  ) +
  scale_y_continuous(
    limits = c(0, 0.05),
    expand = expansion(),
    breaks = seq(0, 0.05, by = 0.01),
    labels = c("0", "0.01", "0.02", "0.03", "0.04", "0.05")
  ) +
  labs(
    x = "quantile level",
    y = "",
    subtitle = "weights",
    col = "validation",
    shape = "validation"
  ) +
  theme_classic() +
  theme(legend.position = "bottom")

#
# par(mfrow = c(1, 2), bty = "l")
# plot(ith, bty = "l", top_scale = FALSE)
# plot(
#   pred,
#   ylim = c(0, 0.02),
#   yaxs = "i",
#   bty = "n",
#   xlab = "daily cumulated rainfall (in mm)"
# )
# dev.off()

data(padova, package = "mev")
dates <- attr(padova, "date")
sub <- dates > ymd("1878-01-01") & month(dates) %in% 7:9
padova_ts <- padova[sub]
sum(rain > 25)
# Suveges and Davison (2010)
us <- 10:55
extind <- exdex::choose_uk(data = padova_ts, u = us, k = 1:3)
nd <- length(extind$imt$p)
ext_df <- data.frame(
  pval = c(extind$imt$p),
  threshold = rep(us, length.out = nd),
  gap = factor(
    rep(extind$imt$k, each = nd / 3)
  )
)
g23 <- ggplot(
  ext_df,
  mapping = aes(
    x = threshold,
    y = pval,
    group = gap,
    color = gap,
    linetype = gap
  )
) +
  geom_hline(yintercept = 0.05, alpha = 0.1, linetype = 2) +
  geom_line() +
  theme_classic() +
  ggplot2::scale_color_grey() +
  scale_y_continuous(
    limits = c(0, 1),
    expand = c(0, 0),
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    labels = paste(c(0, 0.25, 0.5, 0.75, 1))
  ) +
  theme(legend.position = "bottom") +
  labs(
    x = "threshold (in mm)",
    y = "",
    subtitle = "p-value"
  )

g21 + g22 + g23
ggsave(
  paste0(figdir, "fig-surprise-infomat.pdf"),
  width = dwidth,
  height = dheight
)
dev.off()


# Mixture and splicing models

# Model of Frigessi, Haug and Rue (2002)

# We call the library because the function is not robust to ::
fm <- evmix::fdwm(
  x = rain[rain > 2] - 2,
  method = "Nelder-Mead"
)
x_fhr <- seq(0, max(rain), length.out = 1001)
ddwm <- with(
  fm,
  evmix::ddwm(
    x = x_fhr,
    wshape = wshape,
    wscale = wscale,
    cmu = cmu,
    ctau = ctau,
    sigmau = sigmau,
    xi = xi
  )
)

g31 <- ggplot() +
  geom_histogram(
    bins = 50,
    data = data.frame(x = rain[rain > 2] - 2),
    mapping = aes(x = x, y = after_stat(density)),
    alpha = 0.5
  ) +
  geom_line(
    data = data.frame(
      x = x_fhr + 2,
      y_weibull = dweibull(x_fhr, scale = fm$wscale, shape = fm$wshape),
      y_gp = mev::dgp(x_fhr, scale = fm$sigmau, shape = fm$xi),
      y_dynmix = ddwm
    ) |>
      tidyr::pivot_longer(
        cols = -1,
        names_to = "dist",
        values_to = "density",
        names_prefix = "y_"
      ) |>
      dplyr::mutate(
        dist = factor(
          dist,
          levels = c("dynmix", "gp", "weibull"),
          labels = c("dynamic mixture", "gen. Pareto", "Weibull")
        )
      ),
    mapping = aes(x = x, y = density, col = dist),
  ) +
  scale_y_continuous(
    limits = c(0, 0.2),
    labels = scales::label_number(drop0trailing = TRUE),
    expand = expansion()
  ) +
  scale_x_continuous(limits = c(0, 75), expand = expansion()) +
  MetBrewer::scale_color_met_d("Hiroshige") +
  theme_classic() +
  labs(
    x = "rainfall (in mm)",
    y = "",
    subtitle = "density",
    color = "distribution"
  ) +
  theme(legend.position = "inside", legend.position.inside = c(0.8, 0.8))

g32 <- ggplot(
  data = data.frame(
    x = x_fhr + 2,
    y = pt(q = (x_fhr - fm$cmu) / fm$ctau, df = 1)
  ),
  mapping = aes(x = x, y = y)
) +
  geom_line() +
  scale_y_continuous(
    limits = c(0, 1),
    labels = scales::label_number(drop0trailing = TRUE),
    expand = expansion()
  ) +
  scale_x_continuous(
    limits = c(0, 100),
    expand = expansion()
  ) +
  labs(
    x = "rainfall (in mm)",
    subtitle = "Probability of generalized Pareto component",
    y = "distribution function"
  ) +
  theme_classic()

# Mixture of gamma, with different parametrizations
# 1) Gamma CDF as the probability of exceedance parameters
mixtgamma <- fgammagpd(
  x = rain,
  useq = u,
  fixedu = TRUE,
  method = "Nelder-Mead",
)
evmix::qplot(mixtgamma)
plot(
  x = u,
  y = 2 * (mixtgamma$nllhuseq - max(mixtgamma$nllhuseq)),
  type = "l"
)
# Fit these models manually to check if
# it's not a convergence issue
nll <- numeric(length(u))
for (i in seq_along(u)) {
  # gamma component (mixture with truncated gamma)
  gamma_start <- MASS::fitdistr(x = rain[rain < u[i]], densfun = "gamma")
  gpd <- mev::fit.gpd(xdat = rain, threshold = u[i])
  opt <- optim(
    par = c(
      log(gamma_start$estimate[1]),
      -log(gamma_start$estimate[2]),
      log(coef(gpd)[1]),
      coef(gpd)[2]
    ),
    fn = function(pars) {
      -sum(dgammagpd(
        x = rain,
        gshape = exp(pars[1]),
        gscale = exp(pars[2]),
        u = u[i],
        phiu = TRUE,
        sigmau = exp(pars[3]),
        xi = pars[4],
        log = TRUE
      ))
    },
    method = "Nelder"
  )
  nll[i] <- opt$value
}
mixtgammagpd <- fgammagpd(
  x = rain,
  phiu = TRUE,
  useq = u,
  fixedu = TRUE,
  method = "Nelder-Mead"
)
# With continuity constraint
mixtgammacon <- fgammagpdcon(
  x = rain,
  phiu = TRUE,
  useq = u,
  fixedu = TRUE,
  method = "Nelder-Mead"
)
# With continuity constraint
mixtweibullcon <- fweibullgpdcon(
  x = rain,
  phiu = TRUE,
  useq = u,
  fixedu = TRUE,
  method = "Nelder-Mead"
)
mixtweibull <- fweibullgpd(
  x = rain,
  phiu = TRUE,
  useq = u,
  fixedu = TRUE,
  method = "Nelder-Mead"
)
# # Plot deviance against u
# plot(
#   x = u,
#   y = -(nll - min(nll)),
#   ylab = "scaled deviance",
#   xlab = "threshold",
#   type = "l",
#   bty = "l"
# )
# with(
#   mixtgammacon,
#   lines(
#     x = useq,
#     y = -(nllhuseq - min(nllhuseq)),
#     lty = 2
#   )
# )
# with(
#   mixtweibull,
#   lines(
#     x = useq,
#     y = -(nllhuseq - min(nllhuseq)),
#     col = "grey"
#   )
# )
# with(
#   mixtweibullcon,
#   lines(
#     x = useq,
#     y = -(nllhuseq - min(nllhuseq)),
#     col = "grey",
#     lty = 2
#   )
# )

g32 <- ggplot(
  data = data.frame(
    threshold = u,
    weibull_discontinuous = -mixtweibull$nllhuseq + min(mixtweibull$nllhuseq),
    weibull_continuous = -mixtweibullcon$nllhuseq +
      min(mixtweibullcon$nllhuseq),
    gamma_discontinuous = -mixtgamma$nllhuseq + min(mixtgamma$nllhuseq),
    gamma_continuous = -mixtgammacon$nllhuseq + min(mixtgammacon$nllhuseq)
  ) |>
    tidyr::pivot_longer(
      cols = -1,
      names_to = c("distribution", "constraint"),
      names_sep = "_",
      values_to = "profile"
    ),
  mapping = aes(
    x = threshold,
    y = profile,
    linetype = constraint,
    color = distribution
  )
) +
  geom_line() +
  scale_colour_grey(end = "0.6") +
  scale_y_continuous(
    limits = c(NA, 0),
    expand = expansion(),
    labels = scales::label_number(drop0trailing = TRUE)
  ) +
  labs(
    y = "",
    subtitle = "profile log-likelihood",
    x = "threshold (in mm)"
  ) +
  theme_classic() +
  theme(legend.position = "right")


# Murphy, Varty and Tawn (2024)
set.seed(2025)
vmetric <- mev::thselect.vmetric(
  xdat = rain,
  thresh = u,
  B = 1000,
  uq = TRUE
)

varty <- mev::thselect.vmetric(
  xdat = rain,
  thresh = u,
  B = 1000,
  type = "exp",
  uq = TRUE
)


thid <- which(vmetric$thresh %in% vmetric$thresh0)
tdat <- sort(vmetric$xdat[vmetric$xdat > vmetric$thresh0]) - vmetric$thresh0
np <- nrow(vmetric$tolerance)
xp <- qgp(
  p = ppoints(np),
  loc = 0,
  scale = vmetric$scale[thid],
  shape = vmetric$shape[thid]
)
obs_quant_sim <- vmetric$tolerance
theo_quant_sim <-
  apply(
    apply(
      matrix(
        rgp(
          n = 1000 * np,
          scale = vmetric$scale[thid],
          shape = vmetric$shape[thid]
        ),
        ncol = np
      ),
      1,
      sort
    ),
    1,
    quantile,
    probs = c(0.025, 0.975)
  )

n <- length(tdat)
above_sim_int <- obs_quant_sim[, 1] > theo_quant_sim[2, ]
below_sim_int <- obs_quant_sim[, 2] < theo_quant_sim[1, ]
point_colours <- rep(1, np) #black
point_colours[above_sim_int] <- 2 #red
point_colours[below_sim_int] <- 4 #blue
lims <- c(
  0,
  pmax(tdat[n], obs_quant_sim[np, 2], theo_quant_sim[2, np])
)
g33 <- ggplot() +
  geom_polygon(
    data = data.frame(
      x = c(xp, rev(xp)),
      y = c(theo_quant_sim[1, ], rev(theo_quant_sim[2, ]))
    ),
    mapping = aes(x = x, y = y),
    fill = "grey90"
  ) +
  geom_segment(
    data = data.frame(
      x = xp,
      y0 = obs_quant_sim[, 1],
      y1 = obs_quant_sim[, 2],
      col = factor(point_colours)
    ),
    mapping = aes(x = x, y = y0, yend = y1, col = col),
    linewidth = 0.5
  ) +
  scale_color_grey() +
  labs(
    y = "",
    subtitle = 'sample quantiles',
    x = 'theoretical quantiles'
  ) +
  scale_x_continuous(
    limits = c(0, xp[np] + 0.1),
    expand = expansion(add = c(0, 1))
  ) +
  scale_y_continuous(limits = lims, expand = expansion(add = c(0, 1))) +
  theme_classic() +
  theme(legend.position = "none")


g31 + g32 + plot_layout(widths = c(1, 1.5))
ggsave(
  filename = paste0(
    figdir,
    "Fig-mixtures.pdf"
  ),
  width = dwidth,
  height = dheight
)
g31 + (g32 + theme(legend.position = "bottom", )) + g33
ggsave(
  filename = paste0(
    figdir,
    "fig-mixtures-vmetric.pdf"
  ),
  width = dwidth,
  height = dheight
)

# Fit for the tail is good, but bulk is bad
evmix::qplot(mixtgamma, upperfocus = TRUE)
evmix::pplot(mixtgamma, upperfocus = FALSE)
useq <- length(u):10
obre_pval <- numeric(length(useq))
for (i in seq_along(useq)) {
  set.seed(2025)
  robfit <- fit.gpd(
    xdat = rain,
    threshold = useq[i],
    method = "obre"
  )
  we <- robfit$weights
  nlo <- sum(we < 1)
  stat <- sum(rev(we)[1:nlo])
  B <- 225L
  bootstat <- numeric(B)
  for (b in seq_len(B)) {
    bootdat <- rgp(
      n = robfit$nat,
      loc = 0,
      scale = coef(robfit)[1],
      shape = coef(robfit)[2]
    )
    robfit_boot <- try(
      fit.gpd(
        xdat = bootdat,
        threshold = 0,
        method = "obre"
      ),
      silent = TRUE
    )
    if (inherits(robfit_boot, "try-error")) {
      bootstat[b] <- NA
    } else {
      bootstat[b] <- sum(rev(robfit_boot$weights)[nlo])
    }
  }
  obre_pval[i] <- mean(na.omit(bootstat) > stat)
}
plot(u[useq], obre_pval)

# EGP of Huet, Sabourin et Naveau
th <- quantile(rain, 0.5)
fit_pegpd <- fit.egp(xdat = rain, thresh = th, model = "pt-power")
pars <- coef(fit_pegpd)
hsn.thresh <- function(pars) {
  sigma <- pars['scale']
  xi <- pars['shape']
  kappa <- pars['kappa']
  fb <- 4 * xi^2 + 3 * (kappa * xi + kappa + xi) - 1
  fc <- (2 * xi^2 + 3 * xi + 1)
  fa <- kappa^2 + 2 * xi^2 + 3 * xi * kappa
  sigma / xi * (((fb - sqrt(fb^2 - 4 * fa * fc)) / (2 * fa))^(-xi) - 1)
}
# This does not work with th = 0 - the radical is negative for the root
hsn.thresh(pars) + th

xg <- seq(0, 60, length.out = 1001)
plot(
  x = xg,
  y = mev::degp(
    x = xg,
    model = "pt-power",
    scale = pars['scale'],
    shape = pars['shape'],
    kappa = pars['kappa']
  ),
  ylab = "density",
  type = "l"
)
abline(v = hsn.thresh(pars))
