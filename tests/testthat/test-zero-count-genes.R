# Genes with no counts in exactly one group: scored from the count likelihood (contrast_helper /
# zero_count_scores) and priced on the control splits' own zero-count genes; tail tables matched on embryos
# (train_efdr_model / annotate_empirical_fdr_model).

zc_fixture <- function(n = 400, seed = 1) {
  set.seed(seed)
  ids <- paste0("g", seq_len(n))
  umis_2 <- round(exp(runif(n, log(30), log(3000))))         # control
  b <- rnorm(n, 0, 0.3)                                       # centred effect
  umis_1 <- rpois(n, umis_2 * 0.25 * exp(b))                  # knockout: a quarter of the cells
  list(ids = ids, umis_1 = umis_1, umis_2 = umis_2, b = b)
}

test_that("zero_count_scores: the likelihood-ratio z, its sign and the dispersion floor", {
  g <- ashr::ash(rnorm(500, 0, 0.5), rep(0.3, 500), method = "fdr", mixcompdist = "uniform", mode = 0)$fitted_g
  # five genes: knockout empty (two), control empty, both counted, both empty; offset from cells (too few genes)
  u1 <- c(0, 0, 40, 10, 0); u2 <- c(40, 400, 0, 30, 0)
  se <- c(0.2, 0.05, 0.2, 0.3, 0.3)
  r <- zero_count_scores(effect = c(-2, -3, 2, 0.1, 0), centre = 0, umis_1 = u1, umis_2 = u2, cells_1 = 100, cells_2 = 300,
                         se_1 = ifelse(u1 == 0, Inf, se), se_2 = ifelse(u2 == 0, Inf, se), g = g)
  expect_equal(r$scored, c(TRUE, TRUE, TRUE, FALSE, FALSE))
  E <- c(40 / 3, 400 / 3, 40 * 3)
  expect_equal(r$expected_umis[1:3], E)
  phi <- pmax(se[1:3]^2 * c(40, 400, 40), 1)                  # 1.6, 1 (floored from 1.0), 1.6
  expect_equal(abs(r$z[1:3]), sqrt(2 * c(40, 400, 40) * log1p(E / c(40, 400, 40)) / phi))
  expect_true(all(r$z[1:2] < 0) && r$z[3] > 0)                # negative when state 1 is the empty one
  expect_true(all(is.na(r$z[4:5])) && all(is.na(r$lfsr[4:5])))
  # more UMIs expected where none were seen: more evidence, lower lfsr
  expect_lt(r$lfsr[2], r$lfsr[1])
  # a failed ashr fit (no prior): z still given, no lfsr
  r0 <- zero_count_scores(effect = c(-2, 0.1), umis_1 = c(0, 10), umis_2 = c(40, 30), cells_1 = 100, cells_2 = 300,
                          se_1 = c(Inf, 0.3), se_2 = c(0.2, 0.3), g = NULL)
  expect_false(any(r0$scored)); expect_true(is.finite(r0$z[1]))
})

test_that("zero_count_scores reads the exposure ratio off the well-counted genes", {
  f <- zc_fixture()
  g <- ashr::ash(f$b, rep(0.2, length(f$b)), method = "fdr", mixcompdist = "uniform", mode = 0)$fitted_g
  u1 <- c(0, f$umis_1); u2 <- c(200, f$umis_2); b <- c(-3, log(f$umis_1 / f$umis_2) - log(0.25))
  r <- zero_count_scores(effect = b, centre = 0, umis_1 = u1, umis_2 = u2, cells_1 = 1000, cells_2 = 1000,
                         se_1 = c(Inf, rep(0.1, length(f$b))), se_2 = rep(0.1, length(b)), g = g)
  # the fit says the knockout carries a quarter of the control's UMIs at no effect (not the 1:1 cells ratio)
  expect_equal(r$expected_umis[1], 200 * 0.25, tolerance = 1e-8)
})

test_that(".unimix_posterior with a normal likelihood reproduces ashr", {
  set.seed(4)
  b <- c(rnorm(1500, 0, 0.3), rnorm(150, -2, 1)); s <- runif(1650, 0.2, 0.8)
  a <- ashr::ash(b, s, method = "fdr", mixcompdist = "uniform", mode = 0)
  q <- .unimix_posterior(a$fitted_g, function(x, ix) -0.5 * (outer(b[ix], x, "-") / s[ix])^2, length(b))
  expect_lt(max(abs(q$lfsr - a$result$lfsr)), 1e-3)
  expect_lt(max(abs(q$pm - a$result$PosteriorMean)), 1e-2)
})

test_that("contrast_helper rescores only genes with one empty group, and only their lfsr", {
  f <- zc_fixture(); n <- length(f$ids)
  f$umis_1[1:20] <- 0                                         # knockout empty
  disp <- stats::setNames(rep(1.3, n), f$ids)
  PEM <- cbind(ko = log(pmax(f$umis_1, 0) / 250), ctrl = log(f$umis_2 / 1000))
  PSEM <- cbind(ko = sqrt(1.3 / f$umis_1), ctrl = sqrt(1.3 / f$umis_2))
  PEM[f$umis_1 == 0, "ko"] <- log(1e-3) - 20; PSEM[f$umis_1 == 0, "ko"] <- Inf
  rownames(PEM) <- rownames(PSEM) <- f$ids
  counts <- cbind(ko = f$umis_1, ctrl = f$umis_2); rownames(counts) <- f$ids
  run <- function(...) contrast_helper("ko", "ctrl", PEM, PSEM, n = 40, cv_threshold = 100,
                                       ash.control = list(mode = c(-10, 10)), disp = disp, ...)
  # UMIs without cells change only the centring (on genes counted in both groups); with cells the zero-count
  # genes are rescored as well, at that same centre
  old <- run(counts = counts); new <- run(counts = counts, cells = c(ko = 250, ctrl = 1000))
  zero <- f$umis_1 == 0
  expect_true(all(c("zero_count_z", "zero_count_expected_umis") %in% names(new)))
  expect_false("zero_count_z" %in% names(old))
  expect_equal(new$p_value[!zero], old$p_value[!zero])
  expect_equal(new$shrunken_lfc, old$shrunken_lfc)
  expect_equal(new$raw_lfc_se, old$raw_lfc_se)
  expect_true(all(is.finite(new$zero_count_z[zero]) & new$zero_count_z[zero] < 0))
  expect_true(all(is.na(new$zero_count_z[!zero])))
  # the half-count SE gives every zero-count gene about the same lfsr; the count likelihood follows the UMIs expected
  e <- new$zero_count_expected_umis[zero]
  expect_lt(new$p_value[zero][which.max(e)], new$p_value[zero][which.min(e)])
})

test_that("default split sizes fill the embryo knots", {
  expect_equal(.efdr_default_split_sizes(105), c(3L, 5L, 8L, 12L, 16L, 24L, 42L))
  expect_equal(.efdr_default_split_sizes(16), c(3L, 4L, 5L, 6L, 8L))
  expect_equal(.efdr_default_split_sizes(12), c(3L, 4L, 5L, 6L))
  expect_equal(.efdr_default_split_sizes(8), c(3L, 4L))
})

efdr_null_fixture <- function(seed = 5) {
  set.seed(seed)
  k <- c(3, 8, 24)
  do.call(rbind, lapply(k, function(e) {
    n <- 8000
    data.frame(cell_group = sample(paste0("ct", 1:20), n, TRUE), log_mean_expression = runif(n, -6, 0),
               n_pert_cells = round(e * 30 * runif(n, 0.5, 1.5)), n_ctrl_cells = 4000, n_pert_pb = e,
               z = rnorm(n) * (1 + 3 / e),                     # fewer embryos relabelled: a wider null
               zero_count_z = ifelse(runif(n) < 0.1, -abs(rnorm(n)) * (1 + 3 / e), NA_real_), tested = TRUE)
  }))
}

test_that("train_efdr_model trains a table per embryo knot and keeps the zero-count null", {
  m <- train_efdr_model(efdr_null_fixture())
  expect_equal(m$by_embryos$knots, c(2, 3, 4, 6, 8, 12, 16, 24, 32))   # 2..32 reach 3, 8 or 24 within 1.5-fold
  expect_equal(nrow(m$zero_count_null), sum(is.finite(efdr_null_fixture()$zero_count_z)))
  expect_true(all(m$zero_count_null$thin_empty))               # the relabelled (thinner) group is the empty one
  # the 3-embryo table is wider than the 24-embryo one
  q3 <- m$by_embryos$models[[match(3, m$by_embryos$knots)]]$surf$dn
  q24 <- m$by_embryos$models[[match(24, m$by_embryos$knots)]]$surf$dn
  expect_gt(stats::median(q3[, ncol(q3)]), stats::median(q24[, ncol(q24)]))
  m0 <- train_efdr_model(efdr_null_fixture(), by_embryos = FALSE)
  expect_null(m0$by_embryos)
  expect_equal(m0$surf, m$surf)                                # the pooled table is unchanged
})

test_that(".efdr_zero_count_tail counts exceedances within direction and embryo knot", {
  O <- data.frame(z = c(1:300, 1:300 * 2), thin_empty = rep(c(TRUE, FALSE), each = 300), n_pert_pb = 8)
  p <- .efdr_zero_count_tail(O, z = c(250, 250, 1000), thin_empty = c(TRUE, FALSE, TRUE), emb = c(8, 9, 7))
  expect_equal(p, c((1 + 51) / 301, (1 + 176) / 301, 1 / 301))
  expect_true(is.na(.efdr_zero_count_tail(O, 5, TRUE, NA)))
  expect_true(all(is.na(.efdr_zero_count_tail(O[1:100, ], 5, TRUE, 8))))   # fewer than 200 null genes
})

test_that("annotate_empirical_fdr_model prices zero-count genes on the zero-count null", {
  nul <- efdr_null_fixture()
  m <- train_efdr_model(nul)
  set.seed(9)
  n <- 600
  deg <- tibble::tibble(gene_short_name = paste0("g", 1:n), id = paste0("g", 1:n), cell_group = "ct1",
                        log_mean_expression = runif(n, -6, 0), perturb_to_ctrl_shrunken_lfc = rnorm(n),
                        perturb_to_ctrl_shrunken_lfc_se = 1, perturb_to_ctrl_p_value = runif(n),
                        zero_count_z = ifelse(seq_len(n) <= 50, -seq(0.5, 8, length.out = 50), NA_real_))
  supp <- data.frame(cell_group = "ct1", n_pert_pb = 8, n_ctrl_pb = 80, n_pert_cells = 240, n_ctrl_cells = 4000)
  out <- suppressMessages(annotate_empirical_fdr_model(m, deg, support = supp, arm_cells = supp, gates = character(0)))
  zc <- seq_len(n) <= 50
  expect_equal(out$p_tail[zc], .efdr_zero_count_tail(m$zero_count_null, abs(deg$zero_count_z[zc]), rep(TRUE, 50), rep(8, 50)))
  expect_equal(out$p_tail[!zc], .efdr_tail_by_embryos(m$by_embryos, rep(8, n - 50), deg$log_mean_expression[!zc],
                                                      rep(log10(241), n - 50), abs(deg$perturb_to_ctrl_shrunken_lfc[!zc]),
                                                      ifelse(deg$perturb_to_ctrl_shrunken_lfc[!zc] < 0, "dn", "up")))
  st <- attr(out, "efdr_stats")
  expect_equal(st$n_tail_zero_count, 50L); expect_equal(st$n_tail_by_embryos, n)
  # a model from before (no embryo tables, no zero-count null) still annotates, from the pooled table
  old <- m; old$by_embryos <- NULL; old$zero_count_null <- NULL
  o2 <- suppressMessages(annotate_empirical_fdr_model(old, deg, support = supp, arm_cells = supp, gates = character(0)))
  expect_equal(o2$p_tail, vapply(seq_len(n), function(i) .efdr_tail_2d(m$surf[[ifelse(deg$perturb_to_ctrl_shrunken_lfc[i] < 0, "dn", "up")]],
    m$taus, m$egrid, m$pegrid, deg$log_mean_expression[i], log10(241), abs(deg$perturb_to_ctrl_shrunken_lfc[i])), 0))
})
