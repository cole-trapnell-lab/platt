# Skips the file where the pinned edgeR and limma are not installed.
skip_if_not_installed("edgeR")
skip_if(inherits(try(edger_check_versions(), silent = TRUE), "try-error"), "edgeR 4.4.2 and limma 3.62.2 not installed")

# Genes far from the learned curve. Everything is compared with calculations on the log scale that do
# not share code with the module.

log_grid <- log(EDGER_CONSTANTS$embryo_dispersion_grid)
distances <- c(5, 10, 20, 30)
spreads <- c(0.1, 0.2)

# log of the probability of (a, b) under N(0, 1), by numerical integration relative to the end that is
# closer to zero: phi(a) * integral of exp(-a t - t^2 / 2) over t from 0 to b - a.
log_interval <- function(a, b) {
  if (b <= 0) {
    return(log_interval(-b, -a))
  }
  if (a < 0) {
    return(log(integrate(dnorm, max(a, -12), min(b, 12), rel.tol = 1e-11)$value))
  }
  width <- min(b - a, 40 / max(a, 1))
  scaled <- integrate(function(t) exp(-a * t - t^2 / 2), 0, width, rel.tol = 1e-11)$value
  dnorm(a, log = TRUE) + log(scaled)
}

log_probabilities <- function(mean, sd) {
  edges <- c(-Inf, (log_grid[-1] + log_grid[-length(log_grid)]) / 2, Inf)
  vapply(seq_along(log_grid), function(k) log_interval((edges[k] - mean) / sd, (edges[k + 1] - mean) / sd), numeric(1))
}

log_sum <- function(x) max(x) + log(sum(exp(x - max(x))))

# The curve lies near one end of the grid, the gene's likelihood `distance` spreads away from it.
place_gene <- function(distance, spread, side) {
  curve <- if (side == "above") log(0.002) else log(5)
  peak <- curve + (if (side == "above") 1 else -1) * distance * spread
  list(curve = curve, log_likelihood = -(log_grid - peak)^2 / (2 * 0.3^2))
}

one_set <- function(curve, spread) c(m0 = curve, m1 = 0, m2 = 0, log_tau = log(spread))

test_that("grid probabilities are right far from the mean, on both sides", {
  for (spread in spreads) {
    for (mean in c(log(0.002), log(0.1), log(5))) {
      result <- edger_normal_on_grid(mean, spread, log_grid)$probability[1, ]
      expected <- log_probabilities(mean, spread)
      # Below 1e-300 a number is stored with fewer digits, or as zero.
      stored <- expected > log(1e-300)
      expect_equal(log(result[stored]), expected[stored], tolerance = 1e-9)
      expect_equal(sum(result), 1)
    }
  }
})

test_that("one set: posterior and gradient are right 5 to 30 spreads from the curve", {
  for (side in c("above", "below")) {
    for (spread in spreads) {
      for (distance in distances) {
        gene <- place_gene(distance, spread, side)
        likelihood <- list(edger_scale_likelihood(matrix(gene$log_likelihood, 1)))
        posterior <- edger_dispersion_posterior(likelihood, 0, log_grid, one_set(gene$curve, spread))[1, ]
        log_joint <- log_probabilities(gene$curve, spread) + gene$log_likelihood
        expect_equal(sum(posterior), 1)
        expect_equal(posterior, exp(log_joint - log_sum(log_joint)), tolerance = 1e-7)

        at <- function(prior_parameters) edger_log_marginal_likelihood(likelihood, 0, log_grid, prior_parameters)
        prior_parameters <- one_set(gene$curve, spread)
        expect_equal(at(prior_parameters)$value, log_sum(log_joint - max(gene$log_likelihood)), tolerance = 1e-8)
        by_difference <- vapply(c(1, 4), function(k) {
          step <- replace(numeric(4), k, 1e-5)
          (at(prior_parameters + step)$value - at(prior_parameters - step)$value) / 2e-5
        }, numeric(1))
        expect_equal(at(prior_parameters)$gradient[c(1, 4)], by_difference, tolerance = 1e-5)
      }
    }
  }
})

test_that("two sets: posterior and gradient are right 5 to 30 spreads from the curve", {
  shift <- 0.4
  for (side in c("above", "below")) {
    for (spread in spreads) {
      for (distance in distances) {
        gene <- place_gene(distance, spread, side)
        second <- -(log_grid - log(0.1))^2 / (2 * 0.8^2)
        likelihoods <- list(edger_scale_likelihood(matrix(gene$log_likelihood, 1)),
                            edger_scale_likelihood(matrix(second, 1)))
        prior_parameters <- c(one_set(gene$curve, spread), log_tau_collection = log(spread), shift_1 = shift)
        posterior <- edger_dispersion_posterior(likelihoods, 0, log_grid, prior_parameters)[1, ]

        # Brute force: sum over the general level u, for both sets.
        log_level <- log_probabilities(gene$curve, spread)
        log_first <- t(vapply(log_grid, log_probabilities, numeric(length(log_grid)), sd = spread))
        log_second <- t(vapply(log_grid + shift, log_probabilities, numeric(length(log_grid)), sd = spread))
        evidence_second <- apply(sweep(log_second, 2, second - max(second), `+`), 1, log_sum)
        log_joint <- vapply(seq_along(log_grid), function(x) {
          log_sum(log_level + log_first[, x] + evidence_second) + gene$log_likelihood[x] - max(gene$log_likelihood)
        }, numeric(1))
        expect_equal(sum(posterior), 1)
        expect_equal(posterior, exp(log_joint - log_sum(log_joint)), tolerance = 1e-7)

        at <- function(prior_parameters) edger_log_marginal_likelihood(likelihoods, 0, log_grid, prior_parameters)
        expect_equal(at(prior_parameters)$value, log_sum(log_joint), tolerance = 1e-8)
        by_difference <- vapply(c(1, 4, 5, 6), function(k) {
          step <- replace(numeric(6), k, 1e-5)
          (at(prior_parameters + step)$value - at(prior_parameters - step)$value) / 2e-5
        }, numeric(1))
        expect_equal(at(prior_parameters)$gradient[c(1, 4, 5, 6)], by_difference, tolerance = 1e-5)
      }
    }
  }
})

test_that("a gene without any mass stops with a clear message", {
  gene <- place_gene(85, 0.1, "above")
  narrow <- list(edger_scale_likelihood(matrix(-(log_grid - log_grid[31])^2 / (2 * 0.02^2), 1)))
  expect_error(edger_dispersion_posterior(narrow, 0, log_grid, one_set(gene$curve, 0.1)), "has no mass for 1 genes")
})
