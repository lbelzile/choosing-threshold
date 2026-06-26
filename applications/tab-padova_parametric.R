setwd(this.path::here())
library(mev)
library(knitr)
options(knitr.kable.NA = '')


tabdir <- "../../Paper/tables/"
load("Padova_exceedances.RData")
#  Compute different threshold selection methods
tr <- numeric(13)
tr[1] <- thselect.alrs(xdat = rain, thresh = u)$thresh0
# tr[2] <- thselect.cv(xdat = rain, lazy = TRUE, thresh = u)$thresh0
tr[2] <- thselect.goks(xdat = rain, thresh = u)$thresh0
tr[3] <- thselect.egp(
  xdat = rain,
  thresh = u,
  model = "gj-beta",
  type = "lrt"
)$thresh0
tr[4] <- thselect.ksmd(xdat = rain, thresh = u)$thresh0
tr[5] <- thselect.mrl(xdat = rain, thresh = u)$thresh0
tr[6] <- thselect.ncpgp(xdat = rain, thresh = u)$thresh0
# tr[7] <- thselect.pickands(xdat = rain, thresh = u)$thresh0
tr[7] <- thselect.vmetric(
  xdat = rain,
  thresh = u,
  type = "tails",
  pp = ppoints(250) * (1 - 10 / length(rain) - 0.9) + 0.9
)$thresh0
SD <- thselect.sdinfo(xdat = rain, thresh = u)
SD_reject <- which(SD$pval < 0.05)
tr[8] <- ifelse(length(SD_reject) == 0L, u[1L], u[max(SD_reject) + 1L])

tr[9] <- thselect.vmetric(
  xdat = rain,
  thresh = u,
  B = 999,
  type = "exp"
)$thresh0
tr[10] <- thselect.vmetric(
  xdat = rain,
  thresh = u,
  B = 999,
  type = "qq"
)$thresh0
tr[11] <- thselect.wseq(xdat = rain, thresh = u)$thresh0

thompson <- tea::TH(rain, thresholds = u)
# Post-process Thompson (2009) method
th_reject <- which(thompson[, "p.values"] < 0.05)
tr[12] <- ifelse(
  length(th_reject) == 0L,
  u[1L],
  u[max(th_reject) + 1L]
)
NCA <- threshr::ithresh(rain, u_vec = u)
plot(NCA)
tr[13] <- thselect.cbm(rain, u, B = 1000)$thresh0
tr[14] <- summary(NCA)[3]
# Compute return level
n <- length(rain)
npy <- n / (2016 - 1878)
retlev_post <- NCA$sim_vals[, 2] /
  NCA$sim_vals[, 3] *
  ((NCA$sim_vals[, 1] * 100 * npy)^NCA$sim_vals[, 3] - 1)
retlevs_bayes <- u +
  tapply(
    retlev_post,
    factor(NCA$sim_vals[, 4]),
    FUN = mean
  )
weight_NCA <- exp(NCA$pred_perf) / sum(exp(NCA$pred_perf))
shape_NCA <- tapply(
  NCA$sim_vals[, 3],
  factor(NCA$sim_vals[, 4]),
  FUN = mean
)
weight_NCA <- exp(NCA$pred_perf) / sum(exp(NCA$pred_perf))


# Compute shape parameter
mles <- sapply(u, function(ui) {
  fit <- fit.gpd(xdat = rain, threshold = ui)
  c(pexc = nobs(fit) / length(rain), loc = ui, coef(fit))
})


mles_df <- as.data.frame(t(mles))
w <- sapply(tr[-length(tr)], function(ui) {
  which(u %in% ui)
})
retlev <- with(
  mles_df,
  qgp(p = 1 - 1 / (100 * npy * pexc), loc = u, scale = scale, shape = shape)
)


parametric <- data.frame(
  method = c(
    "\\cite{SilvaLomba.FragaAlves:2020}", # 1
    "\\cite{Gonzalo.Olmo:2004}", #2
    #"\\cite{Castillo.Padilla:2016}", # 2
    "\\cite{Gamet.Jalbert:2022} (beta EGP model)", # 3
    "\\cite{Kiran.Srinivas:2021}", # 4
    "\\cite{Langousis:2016}", # 5
    "\\cite{Northrop.Coleman:2014}", # 6
    #"\\cite{Pickands:1975}", # 7
    "\\cite{Collings:2025}", # 7
    "\\cite{Suveges.Davison:2010}", # 8
    "\\cite{Varty.Tawn:2021}", #9
    "\\cite{Murphy.Tawn.Varty:2024}", # 10
    "\\cite{Wadsworth:2016}", # 11
    "\\cite{Thompson:2009}", # 12
    "\\cite{Caers.Beirlant.Maes:1999}",
    "\\cite{Northrop.Attalides.Jonathan:2017}" # 13
  ),
  threshold = c(tr[-length(tr)], NA),
  qlev = c(qlev[w] * 100, NA),
  nobs = as.integer(
    length(rain) * c(mles[1, w], sum(mles[1, ] * c(weight_NCA)))
  ),
  shape = c(mles[4, w], sum(c(weight_NCA) * shape_NCA)),
  retlev = c(retlev[w], sum(c(weight_NCA) * retlevs_bayes))
)
# Order by year
years <- sapply(
  stringr::str_extract_all(parametric$method, pattern = "[:digit:]"),
  function(x) {
    paste0(x[1:4], collapse = "")
  }
)
dir.create(tabdir, showWarnings = FALSE)
cat(
  knitr::kable(
    x = parametric[order(years), ],
    digits = c(0, 2, 1, 1, 2, 1),
    booktabs = TRUE,
    format = "latex",
    col.names = c(
      "method",
      "$u$",
      "level (\\%)",
      "$n_u$",
      "shape",
      "return level"
    ),
    row.names = FALSE,
    linesep = "",
    align = 'lccrcc',
    escape = FALSE
  ),
  file = paste0(tabdir, "tab-padova-parametric.tex"),
  append = FALSE
)
