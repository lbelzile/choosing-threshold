library(knitr)
library(mev) # multivariate extreme value

options(knitr.kable.NA = '')
# Change local for plots
Sys.setlocale("LC_TIME", "en_CA.utf8")

setwd(this.path::here())
tabdir <- "../../Paper/tables/"


load("Padova_exceedances.RData")

# Illustration of the sensitivity of conclusions to the choice of threshold
rain <- sort(rain, decreasing = TRUE)
kmax <- sum(rain > min(u))
nexc <- 20:kmax

m1 <- tea::dAMSE(rain)
m2 <- tea::DK(rain)
m2$threshold <- rain[m2$k0 + 1]
m3 <- tea::GH(rain)
set.seed(2025)
m4 <- tea::danielsson(rain, B = 1e3L)
set.seed(2025)
m5 <- tea::hall(rain, B = 1e4L)
set.seed(2025)
m6 <- tea::gomes(rain, B = 1e4L)
m7 <- tea::RT(rain, kmin = 10)
m8 <- tea::PS(rain)
m9 <- tea::HW(rain)
set.seed(2025)
m10 <- tea::Himp(rain, B = 1e4L)
# m11 <- mev::thselect.cv(xdat = rain, thresh = u, method = "wcv")
m12 <- mev::thselect.bab(xdat = rain, test = TRUE, kmin = 10)
m13 <- mev::thselect.expgqt(xdat = rain, kmin = 10, kmax = 500)
m14 <- mev::thselect.gbw(xdat = rain, kmax = 500)
m15 <- mev::thselect.rbm(xdat = rain)
m16 <- tea::eye(data = rain)
m17a <- tea::mindist(data = rain, method = "mad")
m17b <- tea::mindist(data = rain, method = "ks")
m18 <- mev::thselect.samsee(rain)
m19 <- mev::thselect.mdps(rain)
m20 <- mev::thselect.pec(rain)
semipar <- rbind(
  t(sapply(
    X = list(m1, m2, m3, m4, m5, m6, m8, m9, m10, m16, m17a, m17b),
    FUN = function(x) {
      c(x$threshold, x$k0, 1 / x$tail.index)
    }
  )),
  c(m7$threshold[1], m7$k0[1], 1 / m7$tail.index[1]),
  c(m7$threshold[2], m7$k0[2], 1 / m7$tail.index[2]),
  # c(m11$thresh0, m11$nexc[m11$cindex], m11$shape[m11$cindex]),
  t(sapply(
    X = list(m12, m13, m14, m15, m18, m19, m20),
    FUN = function(x) {
      c(x$thresh0, x$k0, x$shape)
    }
  ))
)
colnames(semipar) <- c("thresh", "nexc", "shape")
semipar <- as.data.frame(semipar)
semipar$method = c(
  "\\cite{Caeiro.Gomes:2016} (AMSE)", # 1
  "\\cite{Drees.Kaufmann:1998}", # 2
  "\\cite{Guillou.Hall:2001}", # 3
  "\\cite{Danielsson:2001}", # 4
  "\\cite{Hall:1990}", # 5
  "\\cite{Gomes.Figueiredo.Neves:2012}", # 6
  "\\cite{Reiss.Thomas:2007} ($l_1$)", # 7
  "\\cite{Reiss.Thomas:2007} ($l_2$)", # 7
  "\\cite{Gomes:2013} (sample paths)", # 8
  "\\cite{Hall.Welsh:1985}", # 9
  "\\cite{Caeiro.Gomes:2014}", # 10
  "\\cite{Danielsson:2019} (eye-balling)", # 16
  "\\cite{Danielsson:2019} (MAD)", # 17a
  "\\cite{Danielsson:2019} (KS)", # 17b
  # "\\cite{Castillo.Padilla:2016}", # 11
  "\\cite{Bladt:2020}", # 12
  "\\cite{Beirlant.Vynckier.Teugels:1996b}", # 13
  "\\cite{Goegebeur.Beirlant.deWet:2008}", # 14
  "\\cite{Wager:2014}", # 15
  "\\cite{Schneider:2021} (SAMSEE)", # 18
  "\\cite{Clauset.Shalizi.Newman:2009}", # 19
  "\\cite{Dupuis.Victoria-Feser:2003} (non-robust)" # 20
)
# Return levels via Weissman estimator
# There are 3312 observations for the years 1878-2016
ny <- length(rain) / (2016 - 1878)
qu <- rep(NA, nrow(semipar))
p <- 1 / (ny * 100)
sub <- semipar$nexc / length(rain) > p
qu[sub] <- mev::qweissman(
  p = 1 / (ny * 100),
  k = semipar$nexc[sub],
  thresh = semipar$thresh[sub],
  shape = semipar$shape[sub],
  n = length(rain)
)
semipar$retlev <- qu
# Exponential regression model has a separate scale param
erm <- shape.erm(xdat = rain, k = m13$k0, method = "bdgm")
qgp(
  p = 1 - 1 / (ny * 100 / (m13$k0 / length(rain))),
  scale = erm$scale,
  shape = erm$shape
) +
  m13$thresh0
semipar$retlev[13]


# Order by year
years <- sapply(
  stringr::str_extract_all(semipar$method, pattern = "[:digit:]"),
  function(x) {
    paste0(x[1:4], collapse = "")
  }
)
dir.create(tabdir)
cat(
  kable(
    x = semipar[order(years), c(4, 1:3, 5)],
    digits = c(0, 1, 0, 2, 1),
    booktabs = TRUE,
    format = "latex",
    col.names = c("method", "$u$", "$n_u$", "shape", "return level"),
    row.names = FALSE,
    linesep = "",
    align = 'lcrcc',
    escape = FALSE
  ),
  file = paste0(tabdir, "tab-padova-semiparametric.tex"),
  append = FALSE
)
