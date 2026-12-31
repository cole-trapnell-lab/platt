# Skips the file where the pinned edgeR and limma are not installed.
skip_if_not_installed("edgeR")
skip_if(inherits(try(edger_check_versions(), silent = TRUE), "try-error"), "edgeR 4.4.2 and limma 3.62.2 not installed")

# edger_test(): the same numbers as calling edgeR directly with the documented design, and the cases it declines.

sim_pb <- function(seed = 1, G = 400, batch = rep(c("a", "b", "c"), each = 6), pert = rep(c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE), 3)) {
  set.seed(seed)
  J <- length(batch); lib <- round(stats::runif(J, 2e4, 8e4))
  prop <- stats::rgamma(G, 0.5, 1); prop <- prop / sum(prop)
  bf <- matrix(exp(stats::rnorm(G * length(unique(batch)), 0, 0.3)), G)[, match(batch, unique(batch))]
  eff <- rep(1, G); eff[1:30] <- 3
  mu <- prop * bf * outer(eff, as.numeric(pert), `^`) * rep(lib, each = G)
  Y <- matrix(stats::rnbinom(G * J, mu = mu, size = 10), G, dimnames = list(paste0("g", seq_len(G)), paste0("E", seq_len(J))))
  list(Y = Y, lib = lib, pert = pert, batch = batch)
}

test_that("edger_test matches edgeR's glmQLFit / glmQLFTest with and without a batch term", {
  skip_if_not_installed("edgeR")
  x <- sim_pb(); x$Y[5, ] <- 0
  k <- rowSums(x$Y) > 0
  for (use_batch in c(FALSE, TRUE)) {
    D <- if (use_batch) stats::model.matrix(~ factor(x$batch) + x$pert) else stats::model.matrix(~ x$pert)
    fit <- edgeR::glmQLFit(edgeR::DGEList(x$Y[k, ], lib.size = x$lib), D, robust = TRUE, legacy = FALSE)
    tt <- edgeR::glmQLFTest(fit, coef = ncol(D))$table
    d <- edger_test(x$Y, x$lib, x$pert, if (use_batch) x$batch else NULL)
    expect_identical(d$id, rownames(x$Y))
    expect_identical(d$status[5], "no UMIs")
    expect_equal(d$p_value[k], unname(tt$PValue))
    expect_equal(d$log2fc[k], unname(tt$logFC))
    expect_true(all(d$status[k] == "tested"))
  }
  expect_lt(stats::median(edger_test(x$Y, x$lib, x$pert, x$batch)$p_value[1:30], na.rm = TRUE), 1e-3)
})

test_that("edger_test drops aliased batch columns and declines when the perturbation is aliased with batch", {
  skip_if_not_installed("edgeR")
  # batch d holds only controls; its column is estimable, so nothing is dropped
  x <- sim_pb(batch = c(rep("a", 6), rep("d", 4)), pert = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, rep(FALSE, 4)))
  d <- edger_test(x$Y, x$lib, x$pert, x$batch)
  expect_identical(attr(d, "design"), c("(Intercept)", "ebd", "armTRUE"))
  # perturbed embryos alone in their batch: not tested
  x <- sim_pb(batch = c(rep("a", 3), rep("b", 5)), pert = c(TRUE, TRUE, TRUE, rep(FALSE, 5)))
  d <- edger_test(x$Y, x$lib, x$pert, x$batch)
  expect_true(all(d$status == "perturbation aliased with batch"))
  expect_true(all(is.na(d$p_value)))
})
