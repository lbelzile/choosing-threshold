setwd(this.path::here())

library(mev)
library(lubridate)
library(knitr)
options(knitr.kable.NA = '')
source("../simulation/simulation1_new.R")
source("../simulation/simulation2_new.R")

## Dataset 1: Nidd river flow
data("nidd", package = "mev")

## Dataset 2: Fort Collins precipitation
data("FCwx", package = "extRemes")
date_FC <- lubridate::ymd(with(FCwx, paste0(Year, "-", Mn, "-", Dy)))
FCwx$yday <- lubridate::yday(date_FC)

plot(
  Prec ~ yday,
  data = FCwx,
  subset = Prec > 1 & Snow == 0,
  xlab = "day of year",
  ylab = "daily cumulated rainfall",
  col = ifelse(FCwx$yday < 91 | FCwx$yday >= 305, 1, 2)
)
plot(
  Snow ~ yday,
  data = FCwx,
  xlab = "day of year",
  ylab = "daily cumulated snow",
  col = ifelse(FCwx$yday < 120 | FCwx$yday >= 260, 1, 2)
)
fortcollins <- FCwx |>
  dplyr::filter(
    Prec > 1,
    Snow == 0,
    yday > lubridate::yday(lubridate::ymd("2025-04-01")),
    yday < lubridate::yday(lubridate::ymd("2025-11-01"))
  ) |>
  dplyr::select(Prec) |>
  unlist()

## Dataset 3: Danish fire insurance claims
data("danish", package = "evir")

## Dataset 4: North Sea significant wave height
data(ns, package = "threshr")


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

methods_par = c(
  "\\cite{Davison.Smith:1990}", #1
  "\\cite{Langousis:2016}", # 2
  "\\cite{Thompson:2009}", # 3
  "\\cite{Suveges.Davison:2010}", # 4
  "\\cite{Gamet.Jalbert:2022} (beta EGP model)", # 5
  "\\cite{Northrop.Coleman:2014}", # 6
  "\\cite{Northrop.Attalides.Jonathan:2017}", # 7
  "\\cite{Bader.Yan.Zhang:2018}", # 8
  "\\cite{Castillo.Padilla:2016}", # 9
  "\\cite{Wadsworth:2016}", # 10
  "\\cite{Varty.Tawn:2021}", # 11
  "\\cite{Murphy.Tawn.Varty:2024}", # 12
  "\\cite{SilvaLomba.FragaAlves:2020}", # 13
  "\\cite{Kiran.Srinivas:2021}", # 14
  "\\cite{Pickands:1975}", # 15
  "\\cite{Caers.Beirlant.Maes:1999}" # 16
)


years_spar <- sapply(
  stringr::str_extract_all(methods_spar, pattern = "[:digit:]"),
  function(x) {
    paste0(x[1:4], collapse = "")
  }
)

years_par <- sapply(
  stringr::str_extract_all(methods_par, pattern = "[:digit:]"),
  function(x) {
    paste0(x[1:4], collapse = "")
  }
)


nexc <- function(x, thresh) {
  sapply(thresh, function(th) {
    sum(x > th)
  })
}
wqu <- function(thresh0, thresh) {
  sapply(thresh0, function(th0) {
    w <- which(thresh %in% th0)
    if (length(w) == 0) {
      w <- NA
    }
    w
  })
}

# if (!"data_illustration.RData" %in% list.files()) {
# Get fixed thresholds, fit models
nidd_u <- sort(nidd, decreasing = TRUE)[seq(21, 154, by = 10)]
nidd_nexc <- nexc(nidd, thresh = nidd_u)
nidd_thresh <- threshold_select(nidd, thresh = nidd_u, tmax = 90)
nidd_spar_thresh <- semiparametric_threshold_select(data = nidd, p = NA)

fortcollins_u <- quantile(fortcollins, seq(0.8, 0.99, by = 0.01))
fortcollins_nexc <- nexc(
  fortcollins,
  thresh = fortcollins_u
)
fortcollins_thresh <- threshold_select(fortcollins, thresh = fortcollins_u)
fortcollins_spar_thresh <- semiparametric_threshold_select(
  data = fortcollins,
  p = NA,
  nmax = length(fortcollins),
  tmax = 300
)

danish_u <- quantile(danish, seq(0.8, 0.99, by = 0.01))
danish_nexc <- nexc(danish, thresh = danish_u)
danish_thresh <- threshold_select(
  data = danish,
  thresh = danish_u
)
danish_spar_thresh <- semiparametric_threshold_select(
  data = danish,
  p = NA,
  nmax = length(danish)
)

waveheight_u <- quantile(ns, seq(0.5, 0.9, by = 0.05))
waveheight_nexc <- nexc(ns, thresh = waveheight_u)
waveheight_thresh <- threshold_select(
  data = ns,
  thresh = waveheight_u
)

# Save for time being to reconstruct plots latter
save(
  danish_u,
  danish_nexc,
  danish_spar_thresh,
  danish_thresh,
  fortcollins_u,
  fortcollins_nexc,
  fortcollins_spar_thresh,
  fortcollins_thresh,
  nidd_u,
  nidd_nexc,
  nidd_spar_thresh,
  nidd_thresh,
  waveheight_u,
  waveheight_nexc,
  waveheight_thresh,
  file = "data_illustration.RData"
)
# }
# TODO remove the heavy-tailed cases for the CV method

# Load saved results
load("data_illustration.RData")

# library(ggplot2) # grammar of graphics
# theme_set(theme_classic())
# library(patchwork) # combine plots
#
# figdir <- "../../Paper/figures/"
# compile <- FALSE
# dwidth <- 6
# dheight <- 3.5
#
#
# nexc_fc <- nexc(fortcollins, fortcollins_u)
# ggplot(
#   data = data.frame(
#     x = c(
#       nexc_fc[as.integer(wqu(fortcollins_thresh$select, fortcollins_u))],
#       fortcollins_spar_thresh$k0
#     ),
#     y = 0,
#     label = c(names(fortcollins_thresh$select), paste0("R", 1:20))
#   ),
# ) +
#   geom_vline(xintercept = nexc_fc, alpha = 0.1) +
#   geom_point(mapping = aes(x = x, y = y)) +
#   ggrepel::geom_label_repel(
#     max.overlaps = 20,
#     direction = "y",
#     point.padding = 2,
#     box.padding = 1,
#     nudge_y = 20,
#     mapping = aes(x = x, y = y, label = label),
#     min.segment.length = 0.1
#   ) +
#   labs(x = "number of exceedances") +
#   scale_x_continuous(limits = c(1, max(nexc_fc)), transform = "sqrt") +
#   theme(
#     axis.line.y = element_blank(),
#     axis.text.y = element_blank(),
#     axis.ticks.y = element_blank(),
#     axis.title.y = element_blank(),
#     legend.position = "none"
#   )

# Check some models for which the method did not converge
wad_th_nidd <- mev::thselect.wseq(
  xdat = nidd,
  thresh = quantile(nidd, probs = c(0.25, 0.5, 0.75))
)
wad_th_danish <- mev::thselect.wseq(
  xdat = danish,
  thresh = quantile(danish, probs = seq(0.8, 0.96, by = 0.02))
)

egp_th_nidd <- thselect.egp(xdat = nidd, thresh = nidd_u)


nidd_ind <- pmin(length(nidd_u), nidd_thresh$index)
danish_ind <- pmin(length(danish_u), danish_thresh$index)
fc_ind <- pmin(length(fortcollins_u), fortcollins_thresh$index)
wh_ind <- pmin(length(waveheight_u), waveheight_thresh$index)

df_nexc <- data.frame(
  method = c(methods_spar[order(years_spar)], methods_par[order(years_par)]),
  nidd = c(
    nidd_spar_thresh$k0[order(years_spar)],
    nidd_nexc[nidd_ind][order(years_par)]
  ),
  danish = c(
    danish_spar_thresh$k0[order(years_spar)],
    danish_nexc[danish_ind][order(years_par)]
  ),
  fc = c(
    fortcollins_spar_thresh$k0[order(years_spar)],
    fortcollins_nexc[fc_ind][order(years_par)]
  ),
  waveheight = c(
    rep(NA, length(nidd_spar_thresh$k0))[order(years_spar)],
    waveheight_nexc[wh_ind][order(years_par)]
  )
)

df_nexc$nidd[29] <- sum(wad_th_nidd$xdat > wad_th_nidd$thresh0)
df_nexc$danish[29] <- sum(wad_th_danish$xdat > wad_th_danish$thresh0)
df_nexc$nidd[35] <- sum(egp_th_nidd$thresh0 > nidd)
cat(
  knitr::kable(
    df_nexc,
    digits = 0,
    row.names = FALSE,
    col.names = c("method", "Nidd", "Danish", "Fort Collins", "North Sea"),
    format = "latex",
    booktabs = TRUE,
    align = "lrrrr",
    escape = FALSE,
    linesep = ""
  ),
  file = "../../Paper/tables/tab-data_illustrations.tex",
  append = FALSE
)


par(mfrow = c(2, 2), mar = c(4, 4, 1, 1))

mev::tstab.gpd(xdat = nidd, thresh = nidd_u, which = "shape")
mev::tstab.gpd(xdat = danish, thresh = danish_u, which = "shape")
mev::tstab.gpd(xdat = fortcollins, thresh = fortcollins_u, which = "shape")
mev::tstab.gpd(xdat = ns, thresh = waveheight_u, which = "shape")
