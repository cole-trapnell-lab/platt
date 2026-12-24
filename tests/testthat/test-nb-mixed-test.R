# nb_mixed_test(): shape, edge cases and outlier-embryo handling on synthetic cells drawn from the model it assumes
# (shot + cell-to-cell + embryo-to-embryo variation). These check behaviour, not calibration.

sim_nb_mixed <- function(seed = 1, G = 300, n_ctrl = 8, n_pert = 5, fold = 4, n_changed = 20) {
  set.seed(seed)
  emb <- c(paste0("c", seq_len(n_ctrl)), paste0("p", seq_len(n_pert)))
  ncell <- sample(3:30, length(emb), replace = TRUE)
  cell_emb <- rep(emb, ncell)
  pert <- startsWith(cell_emb, "p")
  s <- exp(rnorm(length(cell_emb), 0, 0.5))
  mu <- exp(rnorm(G, log(0.5), 1.2))
  eff <- rep(1, G); eff[seq_len(n_changed)] <- fold
  eta <- matrix(rgamma(G * length(emb), shape = 1 / 0.05, rate = 1 / 0.05), G, dimnames = list(NULL, emb))
  m <- mu * eta[, cell_emb] * ifelse(matrix(pert, G, length(cell_emb), byrow = TRUE), eff, 1)
  lam <- m * matrix(s, G, length(cell_emb), byrow = TRUE) * matrix(rgamma(G * length(cell_emb), 1 / 0.3, 1 / 0.3), G)
  Y <- Matrix::Matrix(matrix(rpois(length(lam), lam), G), sparse = TRUE)
  rownames(Y) <- paste0("g", seq_len(G))
  list(Y = Y, s = s, emb = cell_emb, pert = pert, changed = seq_len(n_changed))
}

test_that("nb_mixed_test returns one row per gene with valid p-values and finds large changes", {
  x <- sim_nb_mixed()
  d <- nb_mixed_test(x$Y, x$s, x$emb, x$pert)
  expect_equal(nrow(d), nrow(x$Y))
  expect_identical(d$id, rownames(x$Y))
  tested <- d$status == "tested"
  expect_true(all(d$p_value[tested] >= 0 & d$p_value[tested] <= 1))
  expect_true(all(d$p_value[tested] >= d$p_value_unflagged[tested]))
  expect_true(all(d$phi_cell[tested] >= 0 & d$phi_embryo[tested] >= 0))
  expect_equal(attr(d, "groups")$embryos, c(8, 5))
  # a 4-fold change in 5 vs 8 embryos: most are found, and their fold changes point up
  expect_gte(sum(d$p_value[x$changed] < 0.01, na.rm = TRUE), 15)
  expect_gt(stats::median(d$log2fc[x$changed], na.rm = TRUE), 1)
  expect_lt(stats::median(d$p_value[x$changed]), stats::median(d$p_value[-x$changed]))
})

test_that("genes without UMIs are returned untested", {
  x <- sim_nb_mixed()
  x$Y[5, ] <- 0
  x$Y <- Matrix::drop0(x$Y)
  d <- nb_mixed_test(x$Y, x$s, x$emb, x$pert)
  expect_identical(d$status[5], "no UMIs")
  expect_true(is.na(d$p_value[5]))
})

test_that("fewer than 2 embryos in a group returns every gene untested", {
  x <- sim_nb_mixed(n_pert = 1)
  d <- nb_mixed_test(x$Y, x$s, x$emb, x$pert)
  expect_true(all(d$status == "fewer than 2 embryos in a group"))
  expect_true(all(is.na(d$p_value)))
})

test_that("an embryo with both perturbed and control cells is an error", {
  x <- sim_nb_mixed()
  x$pert[which(x$emb == "c1")[1]] <- TRUE
  expect_error(nb_mixed_test(x$Y, x$s, x$emb, x$pert), "both perturbed and control")
})

test_that("a group with no UMIs gets a finite p-value and an infinite fold change", {
  x <- sim_nb_mixed()
  x$Y[7, x$pert] <- 0
  x$Y <- Matrix::drop0(x$Y)
  d <- nb_mixed_test(x$Y, x$s, x$emb, x$pert)
  expect_identical(d$status[7], "tested")
  expect_true(is.finite(d$p_value[7]) && d$p_value[7] <= 1)
  expect_identical(d$log2fc[7], -Inf)
})

test_that("a change carried by one perturbed embryo is flagged and its p-value raised", {
  x <- sim_nb_mixed()
  g <- 250
  x$Y[g, ] <- 0
  one <- which(x$emb == "p1")
  x$Y[g, one] <- 20
  ctrl <- which(!x$pert)
  x$Y[g, ctrl[seq(1, length(ctrl), by = 10)]] <- 1
  x$Y <- Matrix::drop0(x$Y)
  d <- nb_mixed_test(x$Y, x$s, x$emb, x$pert)
  expect_gt(d$outlier_flag[g], 0L)
  expect_gt(d$p_value[g], d$p_value_unflagged[g])
})

# ---- nb_mixed_batch_test()

sim_nb_batch <- function(seed, G, batch, pert, cells, sdb, lfc, phi_c = 0.3, phi_e = 0.05) {
  # NB cells (phi_c), gamma embryo effects (phi_e), per-gene batch factors with log-sd sdb; batch and pert per embryo
  set.seed(seed)
  J <- length(batch); n <- stats::rpois(J, cells) + 2; e <- rep(seq_len(J), n); s <- stats::rgamma(sum(n), 8, 8)
  mu <- exp(stats::rnorm(G, -2.5, 1.6)); ub <- unique(batch); Gb <- matrix(exp(stats::rnorm(G * length(ub), 0, sdb)), G)
  M <- mu * Gb[, match(batch, ub)] * matrix(stats::rgamma(G * J, 1 / phi_e, 1 / phi_e), G) * exp(outer(lfc, as.numeric(pert)) * log(2))
  Y <- matrix(stats::rnbinom(G * sum(n), mu = M[, e] * rep(s, each = G), size = 1 / phi_c), G)
  rownames(Y) <- paste0("g", seq_len(G))
  list(Y = methods::as(Y, "CsparseMatrix"), s = s, emb = paste0("E", e), pert = pert[e], batch = batch[e])
}

test_that("with one collection batch, nb_mixed_batch_test equals nb_mixed_test", {
  for (cfg in list(c(8, 30), c(30, 8), c(2, 12))) {
    x <- sim_nb_batch(1, 1500, rep("a", sum(cfg)), rep(c(TRUE, FALSE), cfg), 12, 0, c(rep(1, 100), rep(0, 1400)))
    a <- nb_mixed_test(x$Y, x$s, x$emb, x$pert)
    b <- nb_mixed_batch_test(x$Y, x$s, x$emb, x$pert, x$batch)
    expect_identical(b$id, a$id)
    expect_identical(b$status, a$status)
    k <- a$status == "tested"
    for (v in c("p_value", "p_value_unflagged", "log2fc", "phi_cell", "phi_embryo"))
      expect_equal(b[[v]][k], a[[v]][k], tolerance = 1e-8, info = paste(v, paste(cfg, collapse = " vs ")))
    expect_identical(b$outlier_flag[k], a$outlier_flag[k])
    expect_identical(b$umi_ctrl, a$umi_ctrl)
  }
})

test_that("nb_mixed_batch_test uses only batches holding both groups to test, and says why a gene is untested", {
  # perturbed embryos in batches a and b; controls in a, b and five control-only batches
  b_emb <- c(rep("a", 4), rep("b", 4), rep("a", 6), rep("b", 3), rep(letters[3:7], each = 6))
  p_emb <- c(rep(TRUE, 8), rep(FALSE, length(b_emb) - 8))
  x <- sim_nb_batch(2, 600, b_emb, p_emb, 15, 0.5, c(rep(2, 40), rep(0, 560)))
  d <- nb_mixed_batch_test(x$Y, x$s, x$emb, x$pert, x$batch)
  expect_equal(nrow(d), nrow(x$Y))
  g <- attr(d, "groups")
  expect_equal(g$embryos, c(9, 8)); expect_equal(g$shared_batches, c(2, 2))
  k <- d$status == "tested"
  expect_true(all(d$p_value[k] >= 0 & d$p_value[k] <= 1))
  expect_true(all(d$p_value[k] >= d$p_value_unflagged[k]))
  expect_lt(stats::median(d$p_value[1:40], na.rm = TRUE), stats::median(d$p_value[41:600], na.rm = TRUE))
  # a gene whose UMIs all sit in control-only batches is not tested
  sh <- x$batch %in% c("a", "b")
  x$Y[7, sh] <- 0; x$Y[7, which(!sh)[1:3]] <- 5; x$Y <- Matrix::drop0(x$Y)
  d2 <- nb_mixed_batch_test(x$Y, x$s, x$emb, x$pert, x$batch)
  expect_identical(d2$status[7], "no shared batch UMIs")
  expect_true(is.na(d2$p_value[7]) && is.na(d2$log2fc[7]))
})

test_that("nb_mixed_batch_test needs 2 embryos per group in shared batches and one batch per embryo", {
  # the perturbed embryos' batch holds a single control embryo
  b_emb <- c(rep("a", 4), "a", rep("b", 6)); p_emb <- c(rep(TRUE, 4), rep(FALSE, 7))
  x <- sim_nb_batch(3, 200, b_emb, p_emb, 10, 0.3, rep(0, 200))
  d <- nb_mixed_batch_test(x$Y, x$s, x$emb, x$pert, x$batch)
  expect_true(all(d$status == "fewer than 2 embryos of a group in shared batches"))
  expect_true(all(is.na(d$p_value)))
  bad <- x$batch; bad[1] <- "z"
  expect_error(nb_mixed_batch_test(x$Y, x$s, x$emb, x$pert, bad), "spans two groups or batches")
})
