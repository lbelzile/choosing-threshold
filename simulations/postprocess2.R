library(simsalapar)


# Number of simulation replications
ncores <- 75L
block <- 4L
nsim <- ncores * block
nrep <- 4L
Nsim <- nsim * nrep


setwd("~/Documents/LACED")
simres <- list.files(pattern = "res-threshold-select2-final-sampsize_LACED30")
simres15 <- list.files(pattern = "res-threshold-select2-final-sampsize_d15")
results_sampsize <- list()
for (file in simres) {
  results_sampsize <- c(results_sampsize, readRDS(file))
}
results_sampsize15 <- list()
for (file in simres15) {
  results_sampsize15 <- c(results_sampsize15, readRDS(file))
}
# Check for processing time indicating failures
plot(
  sapply(results_sampsize, function(x) {
    x$time
  }),
  ylab = "timing",
  xlab = "simulation index"
)
fail_sampsize <- which(sapply(results_sampsize, function(x) {
  !is.null(x$error)
}))


simres <- list.files(pattern = "res-threshold-select2-final-scenarios_new")
results_scenarios <- list()
for (file in simres) {
  results_scenarios <- c(results_scenarios, readRDS(file))
}

# Check for processing time indicating failures
plot(
  sapply(results_scenarios, function(x) {
    x$time
  }),
  ylab = "timing",
  xlab = "simulation index"
)
# Check errors
fail_scenarios <- which(sapply(results_scenarios, function(x) {
  !is.null(x$error)
}))


#Set list of variables for the simulation study

varList <- simsalapar::varlist(
  n.sim = list(type = "N", expr = quote(N), value = Nsim),
  n = list(type = "grid", value = c(1000L, 2000L, 3000L, 4000L)),
  dist = list(type = "grid", value = 1:16),
  nmax = list(type = "frozen", value = NA),
  scenario = list(type = "frozen", value = "iid"),
  p = list(type = "frozen", value = 0.999)
)
grid <- mkGrid(varList)

varList2 <- simsalapar::varlist(
  n.sim = list(type = "N", expr = quote(N), value = Nsim),
  n = list(type = "frozen", value = c(2000L)),
  dist = list(type = "grid", value = 1:16),
  nmax = list(type = "frozen", value = 1000L),
  scenario = list(type = "grid", value = c("iid", "ar", "rounding")),
  p = list(type = "frozen", value = 0.999)
)

grid2 <- mkGrid(varList2)

# Obtain the value and recalculate quantiles? (at multiple levels)
results_sampsize2 <- lapply(results_sampsize, function(x) {
  x$value
})

results_scenarios2 <- lapply(results_scenarios, function(x) {
  x$value
})

grid$failure <- 0
ii <- 0
for (i in seq_len(nrow(grid))) {
  ind_i <- c(
    sapply(1:nrep, function(x) {
      seq(
        from = 1 + (i - 1) * nsim + nrow(grid) * nsim * (x - 1),
        by = 1L,
        length.out = nsim
      )
    })
  )
  if (grid$dist[i] == 15) {
    ii <- ii + 1
    ind_j <- c(
      sapply(1:nrep, function(x) {
        seq(
          from = 1 + (ii - 1) * nsim + 4 * nsim * (x - 1),
          by = 1L,
          length.out = nsim
        )
      })
    )
    for (k in seq_along(ind_i)) {
      results_sampsize[[ind_i[k]]] <- results_sampsize15[[ind_j[k]]]
    }
  }
  grid[i, ]$failure <- mean(ind_i %in% fail_sampsize)
}
grid2$failure <- 0
for (i in seq_len(nrow(grid2))) {
  ind_i <- c(
    sapply(1:nrep, function(x) {
      seq(
        from = 1 + (i - 1) * nsim + nrow(grid2) * nsim * (x - 1),
        by = 1L,
        length.out = nsim
      )
    })
  )
  grid2[i, ]$failure <- mean(ind_i %in% fail_scenarios)
}

# Obtain the value and recalculate quantiles? (at multiple levels)
results_sampsize2 <- lapply(results_sampsize, function(x) {
  x$value
})

# Allowing for only 1K largest, or not
results_candidate <- list()
i0 <- 0
for (i in seq_len(nrow(grid))[grid$n == 2000L]) {
  ind_i <- c(
    sapply(1:nrep, function(x) {
      seq(
        from = 1 + (i - 1) * nsim + nrow(grid) * nsim * (x - 1),
        by = 1L,
        length.out = nsim
      )
    })
  )

  for (j in ind_i) {
    i0 <- i0 + 1
    results_candidate[[i0]] <- results_sampsize2[[j]]
  }
}


for (i in seq_len(nrow(grid2))[grid2$scenario == "iid"]) {
  ind_i <- c(
    sapply(1:nrep, function(x) {
      seq(
        from = 1 + (i - 1) * nsim + nrow(grid2) * nsim * (x - 1),
        by = 1L,
        length.out = nsim
      )
    })
  )
  for (j in ind_i) {
    i0 <- i0 + 1
    results_candidate[[i0]] <- results_scenarios2[[j]]
  }
}
grid3 <- as.data.frame(rbind(
  cbind(dist = grid[grid$n == 2000, ]$dist, nmax = "all"),
  cbind(dist = grid2[grid2$scenario == "iid", ]$dist, nmax = "restricted")
))

# Save results and export them
setwd(this.path::here())

saveRDS(
  results_sampsize2,
  file = "../simulation/res-threshold-select2_FINAL_sampsize.rds",
  version = 2
)

saveRDS(
  results_scenarios2,
  file = "../simulation/res-threshold-select2_FINAL_scenarios.rds",
  version = 2
)

saveRDS(
  results_candidate,
  file = "../simulation/res-threshold-select2_FINAL_candidate.rds",
  version = 2
)
