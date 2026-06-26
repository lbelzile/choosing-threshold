setwd(this.path::here())
figdir <- "../../Paper/figures/"
compile <- FALSE
dwidth <- 6
dheight <- 3.5
library(ggplot2) # grammar of graphics
theme_set(theme_classic())
library(patchwork) # combine plots
library(xts) # irregular time series
library(lubridate) # date manipulation
library(evgam) # extreme value regression
library(mev) # multivariate extreme value
library(tikzDevice)
options(
  tikzLatexPackages = c(
    "\\usepackage{tikz}\n",
    "\\usepackage[active,tightpage,psfixbb]{preview}\n",
    "\\usepackage{amsmath}",
    "\\PreviewEnvironment{pgfpicture}\n",
    "\\setlength\\PreviewBorder{0pt}\n",
    "%\\usepackage{fourier}\n"
  )
)
# Change local for plots
Sys.setlocale("LC_TIME", "en_CA.utf8")

# Padova data is not widely available
load("../../Paper/data/padova.rda")
dates <- attr(padova, "date")
padova_xts <- as.xts(padova, frequency = "day", order.by = dates)

# Create a data frame for ggplot
padova_df <- data.frame(
  rain = as.numeric(padova), # strip attributes
  date = dates,
  yday = yday(dates),
  ydayf = factor(yday(dates)),
  day = yday(dates) / (365 + leap_year(dates)),
  time = scale(as.numeric(dates))
)

# Compute proportion of rainfall (non-zero values)
# as a function of the day of the year

start <- yday(lubridate::ymd("2018-07-01"))
end <- yday(lubridate::ymd("2018-09-30"))
ch_inst <- lubridate::ymd("1878-07-01")

padova <- padova_df |>
  dplyr::filter(
    date > ch_inst,
    month(date) %in% 7:9
    # yday(date) >= start,
    # yday(date) <= end
  )

g1 <- ggplot(
  data = padova |>
    dplyr::group_by(yday) |>
    dplyr::summarize(rain = mean(rain > 0)),
  mapping = aes(x = yday, y = rain)
) +
  geom_point() +
  geom_smooth(
    method = "gam",
    formula = y ~ s(x),
    col = "gray"
  ) +
  scale_x_continuous(
    breaks = yday(lubridate::ymd(c(
      "2022-07-01",
      "2022-08-01",
      "2022-09-01"
    ))),
    labels = c("July 1st", "August 1st", "September 1st")
    # labels = ~ format(as.Date(paste("2022", pmax(., 1)), format="%Y %j"), format = "%b-%d"),
    # n.breaks = 12,
  ) +
  # scale_x_date(breaks = "1 month", date_labels = "%b") +
  labs(x = "time of year", y = "", subtitle = "proportion of rainfall days")


padova <- padova |>
  dplyr::filter(rain > 0)

# Quantile regression and trend detection
tau <- 0.9
quant_reg <- evgam::evgam(
  formula = rain ~ s(time) + s(day),
  family = "ald",
  ald.args = list(tau = tau),
  removeData = FALSE,
  data = padova,
)

# Check smooths and significance
# Given the sample size, we expect non-zero effects
# Some evidence of a trend
plot(quant_reg)
summary(quant_reg)


# Predicted 90%
preds <- predict(
  object = quant_reg,
  newdata = data.frame(
    time = seq(
      from = min(padova$time),
      to = max(padova$time),
      length.out = 100
    ),
    day = 0.65
  ),
  type = "response",
  se.fit = TRUE
)
xdate <- seq(
  from = min(padova$date),
  to = max(padova$date),
  length.out = 100
)

g2 <- ggplot() +
  geom_point(
    data = padova |> dplyr::filter(rain >= 20),
    mapping = aes(y = rain, x = date)
  ) +
  geom_ribbon(
    data = data.frame(
      x = xdate,
      ymin = preds$fitted$location +
        qnorm(0.025) * preds$se.fit$location,
      ymax = preds$fitted$location +
        qnorm(0.975) * preds$se.fit$location
    ),
    mapping = aes(
      x = x,
      ymin = ymin,
      ymax = ymax
    ),
    alpha = 0.1
  ) +
  geom_line(
    data = data.frame(
      x = xdate,
      y = preds$fitted$location
    ),
    mapping = aes(x = x, y = y),
    colour = "grey"
  ) +
  labs(
    subtitle = "cumulated daily rainfall (in mm)",
    y = ""
  )

# What is the difference in estimated 90% of the rainfall distribution over the 100+ years
diff(range(preds$fitted["location"]))

#' Distribution function of the asymmetric Laplace distribution
#'
#' @param q vector of quantiles
#' @inheritParams dald
#' @param lower.tail logical; if \code{TRUE}, returns the survival probability
#' @param log.p logical; if \code{TRUE}, returns the log probability
#' @return vector of distribution function evaluated at \code{q}
pald <- function(
  q,
  location,
  scale,
  tau,
  lower.tail = TRUE,
  log.p = FALSE
) {
  yc <- (q - location) / scale
  prob <- ifelse(
    yc < 0,
    tau * exp((1 - tau) * yc),
    1 - (1 - tau) * exp(-tau * yc)
  )
  if (!lower.tail) {
    prob <- 1 - prob
  }
  if (log.p) {
    return(log(prob))
  } else {
    return(prob)
  }
}


g1 + g2
ggsave(
  file = paste0(figdir,"padova_seasonality.pdf"),
  width = 10,
  height = 4
)

rain <- padova$rain
qlev <- seq(0.8, 0.995, by = 0.005)
u <- quantile(rain, qlev)
nat <- sapply(u, function(th) {
  sum(rain > th)
})

save(rain, u, qlev, file = "Padova_exceedances.RData")
