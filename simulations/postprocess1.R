library(simsalapar)
setwd(this.path::here())
path <- "~/Documents/LACED"
# TODO set directory to simulation results
simres <- list.files(path = path, pattern = ".rds")
results <- list()
sim1a <- stringr::str_detect(
  string = simres,
  pattern = "res-threshold-select1_final_scenarios"
)
for (file in simres[sim1a]) {
  results <- c(results, readRDS(file = paste0(path, "/", file)))
}
ncores <- 75L
block <- 4L
Nsim <- 1200L
nsim <- 300L
nrep <- 4L
Nsim <- ncores * block
varList <- simsalapar::varlist(
  n.sim = list(type = "N", expr = quote(N), value = Nsim),
  n = list(type = "frozen", value = 2000L),
  dist = list(type = "grid", value = 1:16),
  mlen = list(type = "frozen", value = 1000L),
  scenario = list(type = "grid", value = c("ar", "rounding")),
  p = list(type = "frozen", value = 0.5)
)

# TODO beyond sample size n=3000, we get another 0.99 quantile for simulation 1
# so the length extends to 22 (rather than 21). So need to figure out which are
# the simulation scenarios with n >= 3000, and then pad appropriately the others.

grid <- mkGrid(varList)
# If 'repFirst' in 'simsalapar' (TRUE by default)
# each combo is run n.sim replications in order
# The result of the simulation is a list, which isn't compatible with
# 'simsalapar' options so array2df and mkAL and getArray don't work...

# CAREFUL: the simulations on the cluster were run on n=75 cores by blocks of 4,
# so repFirst=TRUE means that we must pool every grid observations as below

mmethod <- which.max(sapply(results, function(x) {
  length(x$value$qlev)
}))
# Create array to store results
results_sim1a_risk <- results_sim1a_retlev <- array(
  dim = c(level = 21, nsim = nsim * nrep, combo = nrow(grid))
)

names_qlev <- results[[1]]$value$results[, 1]
dimnames(results_sim1a_risk) <-
  dimnames(results_sim1a_retlev) <- list(
    method = names_qlev,
    nsim = seq_len(nsim * nrep),
    combo = apply(grid, 1, function(x) {
      paste0(x, collapse = " ")
    })
  )

# Container, with only the average weight
weights_BMA_scenarios <- array(dim = c(level = 19, combo = nrow(grid)))
weights_BMA_s <- sapply(results, function(x) {
  x$value$weights
})


for (i in seq_len(nrow(grid))) {
  # Compute indices corresponding to grid scenario
  ind_i <- c(
    sapply(1:nrep, function(x) {
      seq(
        from = 1 + (i - 1) * nsim + nrow(grid) * nsim * (x - 1),
        by = 1L,
        length.out = nsim
      )
    })
  )
  weights_BMA_scenarios[, i] <- rowMeans(weights_BMA_s[, ind_i])
  # Extract results of each simulation
  for (j in seq_along(ind_i)) {
    if (!is.null(results[[ind_i[j]]]$value$results)) {
      results_sim1a_risk[, j, i] <- results[[ind_i[j]]]$value$results[, 2]
      results_sim1a_retlev[, j, i] <- results[[ind_i[j]]]$value$results[, 3]
    }
  }
}

# This results contains the estimated quantile levels
# and the generalized Pareto estimates for each threshold in the grid
saveRDS(
  object = results_sim1a_risk,
  file = "../simulation/res-threshold-select1_risk_FINAL_scenarios.rds",
  version = 2
)
saveRDS(
  object = results_sim1a_retlev,
  file = "../simulation/res-threshold-select1_retlev_FINAL_scenarios.rds",
  version = 2
)

# Alone, the above is useless because what matters it the selected threshold
# for each threshold selection method. For storage purposes, rather than
# keep track of the value, I saved the indices or quantile levels
# so we can get results by matching risks estimates

# Create array to store results
results_sim1a_qlev <- array(
  dim = c(
    method = length(results[[mmethod]]$value$qlev),
    nsim = nsim * nrep,
    combo = nrow(grid)
  )
)
names_method <- names(results[[mmethod]]$value$qlev)

dimnames(results_sim1a_qlev) <- list(
  method = names_method,
  nsim = seq_len(nsim * nrep),
  combo = apply(grid, 1, function(x) {
    paste0(x, collapse = " ")
  })
)

timing_sim1a <- array(
  dim = c(level = 18, nsim = nsim * nrep, combo = nrow(grid))
)
dimnames(timing_sim1a) <- list(
  method = names_qlev[seq_len(nrow(timing_sim1a))],
  nsim = seq_len(nsim * nrep),
  combo = apply(grid, 1, function(x) {
    paste0(x, collapse = " ")
  })
)
for (i in seq_len(nrow(grid))) {
  # Compute indices corresponding to grid scenario
  ind_i <- c(
    sapply(1:nrep, function(x) {
      seq(
        from = 1 + (i - 1) * nsim + nrow(grid) * nsim * (x - 1),
        by = 1L,
        length.out = nsim
      )
    })
  )
  # Extract results of each simulation
  for (j in seq_along(ind_i)) {
    if (!is.null(results[[ind_i[j]]]$value$qlev)) {
      # The length of the simulation results vary from 7 to 17
      nq <- names(results[[ind_i[j]]]$value$qlev)
      results_sim1a_qlev[match(nq, names_method), j, i] <- pmin(
        results[[ind_i[j]]]$value$qlev,
        19 # number of thresholds
      )
      timing_sim1a[, j, i] <- results[[ind_i[j]]]$value$timing
    }
  }
}

# Check results
test <- apply(results_sim1a_qlev, c(1, 3), function(x) {
  table(factor(x, 1:19), exclude = FALSE, useNA = NULL)
})
# Percentage of completed results
colSums(apply(test, 1:2, sum) / dim(test)[3]) / (nsim * nrep)

# The '20' correspond to tests which are based on rejection
# at all thresholds, so keep the largest threshold
saveRDS(
  results_sim1a_qlev,
  file = "../simulation/res-threshold-select1_qlev_FINAL_scenarios.rds",
  version = 2
)


results <- list()
sim1b <- stringr::str_detect(
  string = simres,
  pattern = "res-threshold-select1_final_sampsize"
)
for (file in simres[sim1b]) {
  results <- c(results, readRDS(file = paste0(path, "/", file)))
}

varList2 <- simsalapar::varlist(
  n.sim = list(type = "N", expr = quote(N), value = Nsim),
  n = list(type = "grid", value = c(1000L, 2000L, 3000L, 4000L)),
  dist = list(type = "grid", value = 1:16),
  mlen = list(type = "frozen", value = 1000L),
  scenario = list(type = "frozen", value = "iid"),
  p = list(type = "frozen", value = 0.5)
)

# TODO beyond sample size n=3000, we get another 0.99 quantile for simulation 1
# so the length extends to 22 (rather than 21). So need to figure out which are
# the simulation scenarios with n >= 3000, and then pad appropriately the others.

grid <- mkGrid(varList2)
# If 'repFirst' in 'simsalapar' (TRUE by default)
# each combo is run n.sim replications in order
# The result of the simulation is a list, which isn't compatible with
# 'simsalapar' options so array2df and mkAL and getArray don't work...

# CAREFUL: the simulations on the cluster were run on n=75 cores by blocks of 4,
# so repFirst=TRUE means that we must pool every grid observations as below

mmethod <- which.max(sapply(results, function(x) {
  length(x$value$qlev)
}))
# Create array to store results
results_sim1b_risk <- results_sim1b_retlev <- array(
  dim = c(level = 22, nsim = nsim * nrep, combo = nrow(grid))
)

names_qlev <- paste0(c(seq(0.8, 0.99, by = 0.01), "truth", "bma"))
dimnames(results_sim1b_risk) <-
  dimnames(results_sim1b_retlev) <- list(
    method = names_qlev,
    nsim = seq_len(nsim * nrep),
    combo = apply(grid, 1, function(x) {
      paste0(x, collapse = " ")
    })
  )
weights_BMA_s <- sapply(results, FUN = function(x) {
  x$value$weights[1:19]
})
weights_BMA_sampsize <- array(dim = c(level = 19, combo = nrow(grid)))

for (i in seq_len(nrow(grid))) {
  inds <- 1:22
  if (grid$n[i] < 3000) {
    inds <- c(1:19, 21:22)
  }
  # Compute indices corresponding to grid scenario
  ind_i <- c(
    sapply(1:nrep, function(x) {
      seq(
        from = 1 + (i - 1) * nsim + nrow(grid) * nsim * (x - 1),
        by = 1L,
        length.out = nsim
      )
    })
  )
  weights_BMA_sampsize[, i] <- rowMeans(weights_BMA_s[, ind_i])
  # Extract results of each simulation
  for (j in seq_along(ind_i)) {
    if (!is.null(results[[ind_i[j]]]$value$results)) {
      results_sim1b_risk[inds, j, i] <- results[[ind_i[j]]]$value$results[, 2]
      results_sim1b_retlev[inds, j, i] <- results[[ind_i[j]]]$value$results[, 3]
    }
  }
}
weights_BMA <- cbind(
  weights_BMA_scenarios,
  weights_BMA_sampsize[, grid$n == 2000]
)

# This results contains the estimated quantile levels
# and the generalized Pareto estimates for each threshold in the grid
saveRDS(
  object = results_sim1b_risk,
  file = "../simulation/res-threshold-select1_risk_FINAL_sampsize.rds",
  version = 2
)
saveRDS(
  object = results_sim1b_retlev,
  file = "../simulation/res-threshold-select1_retlev_FINAL_sampsize.rds",
  version = 2
)
save(weights_BMA, file = "../simulation/weightsBMA.RData", version = 2)
# Alone, the above is useless because what matters it the selected threshold
# for each threshold selection method. For storage purposes, rather than
# keep track of the value, I saved the indices or quantile levels
# so we can get results by matching risks estimates

# Create array to store results
results_sim1b_qlev <- array(
  dim = c(
    method = length(results[[mmethod]]$value$qlev),
    nsim = nsim * nrep,
    combo = nrow(grid)
  )
)
names_method <- names(results[[mmethod]]$value$qlev)

dimnames(results_sim1b_qlev) <- list(
  method = names_method,
  nsim = seq_len(nsim * nrep),
  combo = apply(grid, 1, function(x) {
    paste0(x, collapse = " ")
  })
)

timing_sim1b <- array(
  dim = c(level = 18, nsim = nsim * nrep, combo = nrow(grid))
)
dimnames(timing_sim1b) <- list(
  method = names_qlev[seq_len(nrow(timing_sim1b))],
  nsim = seq_len(nsim * nrep),
  combo = apply(grid, 1, function(x) {
    paste0(x, collapse = " ")
  })
)
for (i in seq_len(nrow(grid))) {
  # Compute indices corresponding to grid scenario
  ind_i <- c(
    sapply(1:nrep, function(x) {
      seq(
        from = 1 + (i - 1) * nsim + nrow(grid) * nsim * (x - 1),
        by = 1L,
        length.out = nsim
      )
    })
  )
  # Extract results of each simulation
  for (j in seq_along(ind_i)) {
    if (!is.null(results[[ind_i[j]]]$value$qlev)) {
      # The length of the simulation results vary from 7 to 17
      nq <- names(results[[ind_i[j]]]$value$qlev)
      results_sim1b_qlev[match(nq, names_method), j, i] <- pmin(
        results[[ind_i[j]]]$value$qlev,
        19 # number of thresholds
      )
      timing_sim1b[, j, i] <- results[[ind_i[j]]]$value$timing
    }
  }
}

# Check results
test <- apply(results_sim1b_qlev, c(1, 3), function(x) {
  table(factor(x, 1:19), exclude = FALSE, useNA = NULL)
})
# Percentage of completed results
colSums(apply(test, 1:2, sum) / dim(test)[3]) / (nsim * nrep)

# The '20' correspond to tests which are based on rejection
# at all thresholds, so keep the largest threshold
saveRDS(
  results_sim1b_qlev,
  file = "../simulation/res-threshold-select1_qlev_FINAL_sampsize.rds",
  version = 2
)
