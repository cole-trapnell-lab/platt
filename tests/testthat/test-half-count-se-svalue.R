# Production's within-cell-type DEG test: the half-count standard error for genes over cv_threshold
# (contrast_helper with `disp`), and ashr's s-value on the ashr side of empirical_fdr.

hc_fixture <- function() {
  set.seed(1)
  ids <- paste0("g", 1:200)
  PEM <- cbind(ko = rnorm(200, -5, 1), ctrl = rnorm(200, -5, 1))
  PSEM <- cbind(ko = runif(200, 0.1, 0.3), ctrl = runif(200, 0.1, 0.3))
  rownames(PEM) <- rownames(PSEM) <- ids
  PEM[1, "ko"] <- log(1e-3) - 20; PSEM[1, "ko"] <- Inf      # g1: no counts in the knockout
  PEM[2, "ko"] <- -12; PSEM[2, "ko"] <- 400                 # g2: over cv_threshold, both sides finite
  list(PEM = PEM, PSEM = PSEM, disp = stats::setNames(rep(1.2, 200), ids))
}
run_hc <- function(f, ...) contrast_helper("ko", "ctrl", f$PEM, f$PSEM, n = 20, cv_threshold = 100,
                                           ash.control = list(mode = c(-10, 10)), ...)

test_that("an empty side is scored as half a count when the dispersion is given", {
  f <- hc_fixture()
  new <- run_hc(f, disp = f$disp)
  expect_equal(unname(new$raw_lfc_se[1]), sqrt(f$PSEM[1, "ctrl"]^2 + f$disp[["g1"]] / 0.5))
  # over cv_threshold with both sides finite: the two standard errors add in quadrature
  expect_equal(unname(new$raw_lfc_se[2]), sqrt(f$PSEM[2, "ko"]^2 + f$PSEM[2, "ctrl"]^2))
})

test_that("without the dispersion the previous smaller-SE rule is kept", {
  f <- hc_fixture()
  old <- run_hc(f)
  expect_equal(unname(old$raw_lfc_se[1]), f$PSEM[1, "ctrl"][[1]])
  expect_equal(unname(old$raw_lfc_se[2]), min(f$PSEM[2, ]))
  # a gene with no fitted dispersion also keeps the previous rule
  part <- run_hc(f, disp = f$disp[-1])
  expect_equal(unname(part$raw_lfc_se[1]), f$PSEM[1, "ctrl"][[1]])
})

test_that("the half-count SE changes only genes over cv_threshold, never the effect", {
  f <- hc_fixture()
  new <- run_hc(f, disp = f$disp); old <- run_hc(f)
  expect_equal(new$raw_lfc, old$raw_lfc)
  expect_equal(new$raw_lfc_se[-(1:2)], old$raw_lfc_se[-(1:2)])
  expect_equal(new$log_mean_expression, old$log_mean_expression)
})

test_that(".efdr_svalue is ashr's s-value and keeps NA", {
  set.seed(2)
  x <- c(runif(300)^4, 1, 0)
  expect_equal(.efdr_svalue(x), ashr:::qval.from.lfdr(x))
  s <- .efdr_svalue(x)
  expect_equal(s[order(x)], cumsum(sort(x)) / seq_along(x))   # mean lfsr of every gene called up to this one
  expect_true(all(s <= stats::p.adjust(x, "BH") + 1e-12))       # never stricter than BH on the same values
  y <- c(0.01, NA, 0.2, 0.03)
  expect_equal(.efdr_svalue(y), c(0.01, NA, 0.08, 0.02))
})

test_that("the previous rule (fdr_rule = 'both') takes the s-value on the ashr side", {
  # tail stubbed far below every |z|, so every p_tail sits at the table's floor (1 - top quantile)
  taus <- c(0.5, 0.9, 0.999); egrid <- c(-6, -3, 0); pegrid <- c(0, 1, 2, 3)
  Q <- matrix(-1e6, nrow = length(egrid) * length(pegrid), ncol = length(taus))
  model <- list(surf = list(dn = Q, up = Q), taus = taus, egrid = egrid, pegrid = pegrid)
  set.seed(3)
  n <- 400
  lfsr <- c(runif(40, 0, 0.02), runif(n - 40))
  deg <- data.frame(id = paste0("g", seq_len(n)), gene_short_name = paste0("g", seq_len(n)), cell_group = "CT",
                    log_mean_expression = -3, perturb_to_ctrl_p_value = lfsr, z = -6, stringsAsFactors = FALSE)
  arm_cells <- data.frame(cell_group = "CT", n_ctrl_cells = 900, n_pert_cells = 300)
  out <- suppressMessages(annotate_empirical_fdr_model(model, deg, arm_cells = arm_cells, fdr_rule = "both"))
  expect_equal(out$p_tail, rep(1 - max(taus), n))
  expect_equal(out$empirical_fdr, pmax(.efdr_svalue(lfsr), stats::p.adjust(out$p_tail, "BH")))
  expect_equal(out$empirical_p, pmax(lfsr, out$p_tail))                         # per-test empirical_p unchanged
  expect_gt(sum(out$empirical_fdr <= 0.05), sum(stats::p.adjust(lfsr, "BH") <= 0.05))
})

test_that("gated genes are not tests: they enter neither the s-value nor BH's count", {
  # tail table: |z| >= 3 sits at the floor (0.001), |z| <= 1 gets the table's top p (0.75)
  taus <- c(0.5, 0.9, 0.999); egrid <- c(-6, -3, 0); pegrid <- c(0, 1, 2, 3)
  Q <- matrix(rep(c(1, 2, 3), each = length(egrid) * length(pegrid)), ncol = length(taus))
  model <- list(surf = list(dn = Q, up = Q), taus = taus, egrid = egrid, pegrid = pegrid)
  set.seed(4)
  n_t <- 300; n_g <- 700
  tested <- data.frame(id = paste0("t", seq_len(n_t)), gene_short_name = paste0("t", seq_len(n_t)), cell_group = "CT",
                       log_mean_expression = -3, perturb_to_ctrl_p_value = c(runif(30, 0, 0.02), runif(n_t - 30)),
                       z = -6, n_emb_ctrl = 5, n_emb_pert = 5, stringsAsFactors = FALSE)
  # gated (seen in one embryo per arm): small lfsr and a large tail p, so either would move the tested genes' FDR if counted
  gated <- data.frame(id = paste0("g", seq_len(n_g)), gene_short_name = paste0("g", seq_len(n_g)), cell_group = "CT",
                      log_mean_expression = -3, perturb_to_ctrl_p_value = runif(n_g, 0, 0.01),
                      z = -0.5, n_emb_ctrl = 1, n_emb_pert = 1, stringsAsFactors = FALSE)
  arm_cells <- data.frame(cell_group = "CT", n_ctrl_cells = 900, n_pert_cells = 300)
  both <- suppressMessages(annotate_empirical_fdr_model(model, rbind(tested, gated), arm_cells = arm_cells, min_replicate_embryos = 2L,
                                                        fdr_rule = "both"))
  alone <- suppressMessages(annotate_empirical_fdr_model(model, tested, arm_cells = arm_cells, min_replicate_embryos = 2L,
                                                         fdr_rule = "both"))
  g <- both$gene_short_name %in% gated$gene_short_name
  expect_true(all(grepl("not_replicated", both$gate_reason[g])))
  expect_true(all(is.na(both$gate_reason[!g])))
  expect_equal(both$empirical_fdr[g], rep(1, n_g))
  expect_equal(both$empirical_fdr[!g], alone$empirical_fdr)
  expect_equal(alone$empirical_fdr, pmax(.efdr_svalue(alone$p_ashr), stats::p.adjust(alone$p_tail, "BH")))
  # counting the gated genes would have changed the tested genes' FDR (the s-value side here)
  all_rows <- pmax(.efdr_svalue(both$p_ashr), stats::p.adjust(both$p_tail, "BH"))[!g]
  expect_false(isTRUE(all.equal(all_rows, alone$empirical_fdr)))
})

test_that("the default rule ('tail') is BH of the tail p alone; no statistic or no tail p is not callable", {
  # |z| >= 3 sits at the floor (0.001), |z| <= 1 gets the table's top p (0.75)
  taus <- c(0.5, 0.9, 0.999); egrid <- c(-6, -3, 0); pegrid <- c(0, 1, 2, 3)
  Q <- matrix(rep(c(1, 2, 3), each = length(egrid) * length(pegrid)), ncol = length(taus))
  model <- list(surf = list(dn = Q, up = Q), taus = taus, egrid = egrid, pegrid = pegrid)
  n <- 100
  deg <- data.frame(id = paste0("g", seq_len(n)), gene_short_name = paste0("g", seq_len(n)), cell_group = "CT",
                    log_mean_expression = -3,
                    perturb_to_ctrl_shrunken_lfc = c(rep(-6, 20), rep(-0.5, n - 20)),
                    perturb_to_ctrl_shrunken_lfc_se = c(1, 0, rep(1, n - 2)),   # g2: no positive SD
                    perturb_to_ctrl_p_value = 0.9,                               # ashr would never call
                    stringsAsFactors = FALSE)
  arm_cells <- data.frame(cell_group = "CT", n_ctrl_cells = 900, n_pert_cells = 300)
  out <- suppressMessages(annotate_empirical_fdr_model(model, deg, arm_cells = arm_cells))
  expect_equal(out$statistic_undefined, c(FALSE, TRUE, rep(FALSE, n - 2)))
  p <- ifelse(out$statistic_undefined, 1, out$p_tail)
  expect_equal(out$empirical_p, p)
  expect_equal(out$empirical_fdr, stats::p.adjust(p, "BH"))
  expect_equal(sum(out$empirical_fdr <= 0.05), 19)                 # every |z| = 6 gene but g2, despite ashr's p
  expect_equal(attr(out, "efdr_stats")$fdr_rule, "tail")
  # no tail table: nothing is callable under the default rule
  none <- suppressMessages(annotate_empirical_fdr_model(list(surf = NULL, taus = taus), deg, arm_cells = arm_cells))
  expect_true(all(none$empirical_p == 1))
})
