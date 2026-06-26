setwd(this.path::here())
library(patchwork)
library(ggplot2)
library(mev)

dwidth <- 10
dheight <- 4
# GPD fitting (theory)

# the question being asked here is: what shape parameter are we estimating if we fit a GPD to
# data from distribution F, conditional on exceeding some quantile u of F
# We do this by minimizing an approximation to the KL divergence between the GPD and the
# conditional distribution above u, based on F

cols <- MetBrewer::met.brewer(name = "Hiroshige", n = 4)
# Penultimate approximation for standard normal

# generate fit for very large normal sample

fit.norm <- function(
  p,
  N = 10e6,
  x = seq(from = 1e-6, to = 6, length = 1000)
) {
  # y is asymptotically standard exponential sample
  u <- qnorm(p)
  a <- log(10)
  y <- sort((qnorm(1 - (1 - p) * runif(N)) - u) * u / a)
  y.fit <- quantile(y, c(1:1e6) / 1e6)
  fit <- mev::fit.gpd(
    a * y.fit,
    threshold = 0,
    start = list(scale = a * mean(y), shape = -0.05)
  )
  print(c(max(y), -coef(fit)['scale'] / coef(fit)['shape'] / a))
  fit.e <- mean(y) * a
  # make elements for plot
  fx <- a / u * dnorm(u + a * x / u) / (1 - pnorm(u)) # true conditional density
  fexp <- a * 10^(-x) # exp(-x*a)*a # asymptotic exponential density
  fexp.fit <- dexp(x, rate = a / fit.e) # fitted exponential density
  fgpd <- mev::dgp(
    x,
    scale = coef(fit)['scale'] / a,
    shape = coef(fit)['shape']
  ) # fitted GP density
  penult <- mev::smith.penult(
    family = "norm",
    u = u,
    method = "pot"
  )
  fpenult <- mev::dgp(
    x,
    scale = penult$scale,
    shape = penult$shape
  )
  q <- 1 - 10^(-x)
  qtrue <- u * (qnorm(1 - (1 - p) * (1 - q)) - u) / a
  qgp <- mev::qgp(
    q,
    scale = coef(fit)['scale'] / a,
    shape = coef(fit)['shape']
  )
  qpenult <- mev::qgp(
    q,
    scale = penult$scale,
    shape = penult$shape
  )
  list(
    gpd = coef(fit),
    penult = c(penult$scale, penult$shape),
    exp = fit.e,
    y = y,
    p = p,
    u = u,
    a = a,
    df = data.frame(x, fx, fexp, fexp.fit, fgpd, fpenult),
    df1 = data.frame(x, qtrue, qgp, qpenult)
  )
}

set.seed(2025)
fit8 <- fit.norm(0.80)
fit9 <- fit.norm(0.90)
fit95 <- fit.norm(0.95)
fit99 <- fit.norm(0.99)

fit <- fit9
panel1 <- ggplot(fit$df, aes(x = x, y = fx)) +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(size = 10),
    legend.position = "none",
    panel.background = element_rect(
      fill = "white",
      colour = "white",
      linewidth = 0.5,
      linetype = "blank"
    )
  ) +
  labs(x = expression(y), y = "", subtitle = "density") +
  ylim(0, 4) +
  annotate(
    geom = "line",
    x = fit$df$x,
    y = fit$df$fexp,
    col = "grey"
  ) +
  annotate(
    geom = "line",
    x = fit$df$x[fit$df$fpenult > 0],
    y = fit$df$fpenult[fit$df$fpenult > 0],
    col = cols[3]
  ) +
  annotate(geom = "line", x = fit$df$x, y = fit$df$fx) +
  annotate(
    geom = "line",
    x = fit$df$x,
    y = fit$df$fexp.fit,
    col = cols[2]
  ) +
  annotate(
    geom = "line",
    x = fit$df$x[fit$df$fgpd > 0],
    y = fit$df$fgpd[fit$df$fgpd > 0],
    col = cols[1]
  ) +
  annotate(
    geom = "point",
    x = -fit$gpd[1] / (fit$a * fit$gpd[2]),
    y = 0,
    col = cols[1]
  )

fit <- fit95
panel2 <- ggplot(fit$df, aes(x = x, y = fx)) +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(size = 10),
    legend.position = "none",
    panel.background = element_rect(
      fill = "white",
      colour = "white",
      linewidth = 0.5,
      linetype = "blank"
    )
  ) +
  labs(x = expression(y), y = "", subtitle = "density") +
  ylim(0, 4) +
  annotate(
    geom = "line",
    x = fit$df$x,
    y = fit$df$fexp,
    col = cols[3]
  ) +
  annotate(
    geom = "line",
    x = fit$df$x,
    y = fit$df$fx
  ) +
  annotate(
    geom = "line",
    x = fit$df$x,
    y = fit$df$fexp.fit,
    col = cols[2]
  ) +
  annotate(
    geom = "line",
    x = fit$df$x[fit$df$fpenult > 0],
    y = fit$df$fpenult[fit$df$fpenult > 0],
    col = cols[3]
  ) +
  annotate(
    geom = "line",
    x = fit$df$x[fit$df$fgpd > 0],
    y = fit$df$fgpd[fit$df$fgpd > 0],
    col = cols[1]
  ) +
  annotate(
    geom = "point",
    x = -fit$gpd[1] / (fit$a * fit$gpd[2]),
    y = 0,
    col = cols[1]
  )

fit <- fit99
panel3 <- ggplot(fit$df, aes(x = x, y = fx)) +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(size = 10),
    legend.position = "none",
    panel.background = element_rect(
      fill = "white",
      colour = "white",
      linewidth = 0.5,
      linetype = "blank"
    )
  ) +
  labs(x = expression(y), y = "", subtitle = "density") +
  ylim(0, 4) +
  annotate(
    geom = "line",
    x = fit$df$x,
    y = fit$df$fexp,
    col = cols[3]
  ) +
  annotate(
    geom = "line",
    x = fit$df$x,
    y = fit$df$fx
  ) +
  annotate(
    geom = "line",
    x = fit$df$x,
    y = fit$df$fexp.fit,
    col = cols[2]
  ) +
  annotate(
    geom = "line",
    x = fit$df$x[fit$df$fpenult > 0],
    y = fit$df$fpenult[fit$df$fpenult > 0],
    col = cols[3]
  ) +
  annotate(
    geom = "line",
    x = fit$df$x[fit$df$fgpd > 0],
    y = fit$df$fgpd[fit$df$fgpd > 0],
    col = cols[1]
  ) +
  annotate(
    geom = "point",
    x = -fit$gpd[1] / (fit$a * fit$gpd[2]),
    y = 0,
    col = cols[1]
  )


fit <- fit9
panel4 <- ggplot(fit$df1, aes(x = x, y = x)) +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(size = 10),
    legend.position = "none",
    panel.background = element_rect(
      fill = "white",
      colour = "white",
      linewidth = 0.5,
      linetype = "blank"
    )
  ) +
  labs(x = expression(y), y = "", subtitle = "quantile") +
  annotate(
    geom = "segment",
    x = 0,
    xend = 6,
    y = 0,
    yend = 6,
    col = "grey"
  ) +
  # annotate(
  #   geom = "segment",
  #   x = 0,
  #   xend = 6,
  #   y = 0,
  #   yend = fit$exp * 6,
  #   col = cols[2],
  #   linetype = "dashed"
  # ) +
  annotate(
    geom = "line",
    x = fit$df1$x,
    y = fit$df1$qtrue
  ) +
  annotate(
    geom = "line",
    x = fit$df1$x,
    y = fit$df1$qpenult,
    col = cols[3]
  ) +
  annotate(
    geom = "line",
    x = fit$df1$x,
    y = fit$df1$qgp,
    col = cols[1],
    linetype = "dashed"
  ) +
  scale_x_continuous(
    breaks = seq(0, 6, 1),
    limits = c(0, 6),
    expand = expansion()
  ) +
  scale_y_continuous(
    breaks = seq(0, 6, 1),
    limits = c(0, 6),
    expand = expansion()
  ) +
  labs(caption = "threshold at 0.90 quantile")

fit <- fit95
panel5 <- ggplot(fit$df1, aes(x = x, y = x)) +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(size = 10),
    legend.position = "none",
    panel.background = element_rect(
      fill = "white",
      colour = "white",
      linewidth = 0.5,
      linetype = "blank"
    )
  ) +
  labs(x = expression(y), y = "", subtitle = "quantile") +
  annotate(
    geom = "segment",
    x = 0,
    xend = 6,
    y = 0,
    yend = 6,
    col = "grey"
  ) +
  # annotate(
  #   geom = "segment",
  #   x = 0,
  #   xend = 6,
  #   y = 0,
  #   yend = fit$exp * 6,
  #   col = cols[2],
  #   linetype = "dashed"
  # ) +
  annotate(
    geom = "line",
    x = fit$df1$x,
    y = fit$df1$qtrue
  ) +
  annotate(
    geom = "line",
    x = fit$df1$x,
    y = fit$df1$qpenult,
    col = cols[3]
  ) +
  annotate(
    geom = "line",
    x = fit$df1$x,
    y = fit$df1$qgp,
    col = cols[1],
    linetype = "dashed"
  ) +
  scale_x_continuous(
    breaks = seq(0, 6, 1),
    limits = c(0, 6),
    expand = expansion()
  ) +
  scale_y_continuous(
    breaks = seq(0, 6, 1),
    limits = c(0, 6),
    expand = expansion()
  ) +
  labs(caption = "threshold at 0.95 quantile")

fit <- fit99
panel6 <- ggplot(fit$df1, aes(x = x, y = x)) +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(size = 10),
    legend.position = "none",
    panel.background = element_rect(
      fill = "white",
      colour = "white",
      linewidth = 0.5,
      linetype = "blank"
    )
  ) +
  labs(x = expression(y), y = "", subtitle = "quantile") +
  annotate(
    geom = "segment",
    x = 0,
    xend = 6,
    y = 0,
    yend = 6,
    col = "grey"
  ) +
  # annotate(
  #   geom = "segment",
  #   x = 0,
  #   xend = 6,
  #   y = 0,
  #   yend = fit$exp * 6,
  #   col = cols[2],
  #   linetype = "dashed"
  # ) +
  annotate(
    geom = "line",
    x = fit$df1$x,
    y = fit$df1$qtrue
  ) +
  annotate(
    geom = "line",
    x = fit$df1$x,
    y = fit$df1$qpenult,
    col = cols[3]
  ) +
  annotate(
    geom = "line",
    x = fit$df1$x,
    y = fit$df1$qgp,
    linetype = "dashed",
    col = cols[1]
  ) +
  scale_x_continuous(
    breaks = seq(0, 6, 1),
    limits = c(0, 6),
    expand = expansion()
  ) +
  scale_y_continuous(
    breaks = seq(0, 6, 1),
    limits = c(0, 6),
    expand = expansion()
  ) +
  labs(caption = "threshold at 0.99 quantile")
  (panel4 + panel5 + panel6)
ggsave(
  filename = "../../Paper/figures/Fig-penultimate_normal.pdf",
  width = dwidth,
  height = dheight
)
blue
