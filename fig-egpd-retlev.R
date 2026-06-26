setwd(this.path::here())
figdir <- "../../Paper/figures/"
Sys.setlocale("LC_TIME", "en_CA.utf8")
load("Padova_exceedances.RData")
library(mev)
library(ggplot2)
library(patchwork)

fitted.extgp1 <- tstab.egp(
  xdat = rain,
  thresh = u[-length(u)],
  param = "kappa",
  type = "profile",
  model = "gj-beta",
  plot = FALSE
)

fitted.extgp2 <- tstab.egp(
  xdat = rain,
  thresh = u[-length(u)],
  param = "kappa",
  type = "profile",
  model = "pt-power",
  plot = FALSE
)

# Tests for exponential tilting

# source("EGPD-AD.R")
#
us <- u[-length(u)]
retlevs <- array(dim = c(length(us), 3, 3L))
# 291 years worth of data
nobs <- length(rain) / 291
p <- 1 / (100 * nobs)
psi <- c(
  seq(75, 100, by = 0.5),
  seq(101, 130, by = 1),
  seq(132, 190, by = 2)
)
df_retlev <- list()
for (i in seq_along(us)) {
  gp_ret <- mev::gpd.pll(
    psi = psi,
    param = "retlev",
    p = p,
    thresh = us[i],
    dat = rain,
    plot = FALSE
  )
  gp_conf <- confint(gp_ret)
  retlevs[i, , 1] <- gp_conf
  egp1_ret <- egp.pll(
    psi = psi,
    param = "retlev",
    p = p,
    thresh = us[i],
    xdat = rain,
    model = "gj-beta",
    plot = FALSE
  )
  egp1_conf <- confint(egp1_ret)
  retlevs[i, , 2] <- egp1_conf
  egp2_ret <- egp.pll(
    psi = psi,
    param = "retlev",
    p = p,
    thresh = us[i],
    xdat = rain,
    model = "pt-power",
    plot = FALSE
  )
  egp2_conf <- confint(egp2_ret)
  retlevs[i, , 3] <- egp2_conf
  df_retlev <- rbind(
    df_retlev,
    data.frame(
      row.names = NULL,
      qthresh = qlev[i],
      thresh = us[i],
      model = "GPD",
      quant = gp_ret$psi,
      density = dnorm(gp_ret$r)
    ),
    data.frame(
      row.names = NULL,
      qthresh = qlev[i],
      thresh = us[i],
      model = "EGPD (GJ beta)",
      quant = egp1_ret$psi,
      density = dnorm(egp1_ret$r)
    ),
    data.frame(
      row.names = NULL,
      qthresh = qlev[i],
      thresh = us[i],
      model = "EGPD (PT power)",
      quant = egp2_ret$psi,
      density = dnorm(egp2_ret$r)
    )
  )
}

# cols <- viridis::viridis(n = 3, end = 0.8)
g_egp_dens <- ggplot(
  data = df_retlev |>
    dplyr::filter(qthresh %in% seq(0.8, 0.99, by = 0.005)[c(21, 31, 39)]),
  mapping = aes(
    x = quant,
    color = factor(model),
    #fill = factor(model),
    y = density,
    group = factor(model)
  )
) +
  geom_line() +
  facet_wrap(facets = ~qthresh) +
  labs(
    color = "model",
    subtitle = "density",
    y = "",
    x = "rainfall (in mm)"
  ) +
  MetBrewer::scale_color_met_d(name = "Hiroshige") +
  #scale_color_manual(values = cols) +
  scale_y_continuous(limits = c(0, NA), expand = expansion()) +
  theme(legend.position = "bottom")

confints_df <- data.frame(
  qlev = c(qlev[-length(qlev)], qlev[-length(qlev)]),
  model = rep(c("GP", "EGP (GJ beta)"), each = length(qlev) - 1),
  retlev = c(retlevs[, 1, 1], retlevs[, 1, 2]),
  lower = c(retlevs[, 2, 1], retlevs[, 2, 2]),
  upper = c(retlevs[, 3, 1], retlevs[, 3, 2])
)

g_confint <- ggplot(
  data = confints_df #,
  # mapping = aes(x = qlev,
  #               y = retlev,
  #               col = model,
  #               shape = model,
  #               fill = model,
  #               ymin = lower,
  #               ymax = upper)
) +
  geom_point(
    mapping = aes(
      x = qlev,
      y = retlev,
      col = model
    )
  ) +
  geom_point(
    mapping = aes(
      x = qlev,
      y = lower,
      col = model
    ),
    alpha = 0.7
  ) +
  geom_point(
    mapping = aes(
      x = qlev,
      y = upper,
      col = model
    ),
    alpha = 0.7
  ) +
  # scale_color_manual(values = cols[c(1, 3)]) +
  MetBrewer::scale_color_met_d(name = "Hiroshige") +
  # scale_fill_grey() +
  scale_x_continuous(
    limits = c(0.8, 0.99),
    breaks = seq(0.8, 0.98, by = 0.02),
    expand = expansion(add = 0.002)
  ) +
  labs(
    x = "quantile level",
    y = "",
    subtitle = "100 year return level (in mm)") +
  theme_classic() +
  theme(legend.position = "none")

g_confint / g_egp_dens + theme_classic() + theme(legend.position = "bottom")


ggsave(
  file = paste0(figdir, "fig-retlev_EGP.pdf"),
  width = 10,
  height = 6
)
