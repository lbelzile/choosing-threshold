# setwd(this.path::here())
library(simsalapar)
library(mev) # get last version from Github 2.1
library(actuar) # Burr and loggamma distributions
library(threshold) # folded Student, etc.
library(longevity) # piecewise generalized Pareto
source("simulation1.R")

# Number of simulation replications
# Nsim <- 1000L
ncores <- 75L
block <- 4L
Nsim <- ncores * block
#Set list of variables for the simulation study
varList <- simsalapar::varlist(
  n.sim = list(type = "N", expr = quote(N), value = Nsim),
  n = list(type = "frozen", value = 2000L),
  dist = list(type = "grid", value = 1:16),
  mlen = list(type = "frozen", value = 1000L),
  scenario = list(type = "grid", value = c("ar", "rounding")),
  p = list(type = "frozen", value = 0.5)
)

for (i in seq(from = 0, to = 1200 - Nsim, by = Nsim)) {
  start <- Sys.time()
  result <- doForeach(
    vList = varList,
    cluster = NULL,
    doAL = FALSE,
    cores = ncores,
    check = FALSE,
    block.size = block,
    sfile = paste0("res-threshold-select1_final_scenarios_", i, ".rds"),
    keepSeed = FALSE,
    seed = 2025205 + i + 1:Nsim,
    doOne = simulation_workhorse
  )
  print(Sys.time())
}


varList2 <- simsalapar::varlist(
  n.sim = list(type = "N", expr = quote(N), value = Nsim),
  n = list(type = "grid", value = c(1000L, 2000L, 3000L, 4000L)),
  dist = list(type = "grid", value = 1:16),
  mlen = list(type = "frozen", value = 1000L),
  scenario = list(type = "frozen", value = "iid"),
  p = list(type = "frozen", value = 0.5)
)

for (i in seq(from = 0, to = 1200 - Nsim, by = Nsim)) {
  result <- doForeach(
    vList = varList2,
    cluster = NULL,
    doAL = FALSE,
    cores = ncores,
    check = FALSE,
    block.size = block,
    sfile = paste0("res-threshold-select1_final_sampsize_", i, ".rds"),
    keepSeed = FALSE,
    seed = 2025205 + i + 1:Nsim,
    doOne = simulation_workhorse
  )
  print(Sys.time())
}
