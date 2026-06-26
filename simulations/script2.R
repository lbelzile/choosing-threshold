setwd(this.path::here())
library(simsalapar)
library(mev) # get last version from Github
library(threshold) #idem
library(tea)
library(actuar) # Burr and loggamma distributions
library(longevity) # piecewise generalized Pareto
source("simulation2.R")


# Number of simulation replications
ncores <- 75L
block <- 4L

# Number of simulation replications
Nsim <- ncores * block
#Set list of variables for the simulation study
varList <- simsalapar::varlist(
  n.sim = list(type = "N", expr = quote(N), value = Nsim),
  n = list(type = "grid", value = c(1000L, 2000L, 3000L, 4000L)),
  dist = list(type = "grid", value = 1:16),
  nmax = list(type = "frozen", value = NA),
  scenario = list(type = "frozen", value = "iid"),
  p = list(type = "frozen", value = 0.999)
)
for (i in seq(0, 1200 - Nsim, by = Nsim)) {
  result <- doForeach(
    vList = varList,
    cluster = NULL,
    doAL = FALSE,
    cores = ncores,
    check = FALSE,
    block.size = block,
    sfile = paste0("res-threshold-select2-final-sampsize_", i, ".rds"),
    keepSeed = FALSE,
    seed = 20251028 + i + 1:Nsim,
    doOne = simulation_workhorse2
  )
  print(Sys.time())
}


varList2 <- simsalapar::varlist(
  n.sim = list(type = "N", expr = quote(N), value = Nsim),
  n = list(type = "grid", value = c(2000L)),
  dist = list(type = "grid", value = 1:16),
  nmax = list(type = "frozen", value = 1000L),
  scenario = list(type = "grid", value = c("iid", "ar", "rounding")),
  p = list(type = "frozen", value = 0.999)
)

for (i in seq(from = 0, to = 1200 - Nsim, by = Nsim)) {
  result <- doForeach(
    vList = varList2,
    cluster = NULL,
    doAL = FALSE,
    cores = ncores,
    check = FALSE,
    block.size = block,
    sfile = paste0("res-threshold-select2-final-scenarios_", i, ".rds"),
    keepSeed = FALSE,
    seed = 20251028 + i + 1:Nsim,
    doOne = simulation_workhorse2
  )
  print(Sys.time())
}
