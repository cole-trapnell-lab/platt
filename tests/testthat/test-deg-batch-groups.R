# deg_batch_groups(): knockout embryos in a collection batch with no controls are compared with controls of the
# same timepoint in another batch, or stay out of the comparison when there are none.

# rows of (batch, hpf, knockout embryos, control embryos) -> one row per embryo
layout <- function(...) {
  d <- do.call(rbind, lapply(list(...), function(r) {
    ko <- rep(c(TRUE, FALSE), c(r[[3]], r[[4]]))
    if (!length(ko)) return(NULL)
    data.frame(batch = r[[1]], time = r[[2]], ko = ko)
  }))
  d$embryo <- paste0("e", seq_len(nrow(d)))
  d
}
groups_of <- function(d, ...) deg_batch_groups(d$embryo, d$batch, d$time, d$ko, ...)
label <- function(g, d, b, t, ko) unique(unname(g$group[d$embryo[d$batch == b & d$time == t & d$ko == ko]]))

test_that("a contrast with controls in every knockout batch keeps its batches", {
  d <- layout(list("1", 24, 8, 8), list("2", 48, 8, 7), list("3", 72, 0, 8))
  g <- groups_of(d)
  expect_identical(unname(g$group), d$batch)
  expect_identical(names(g$group), d$embryo)
  expect_identical(nrow(g$uncovered), 0L)
  expect_identical(g$n_perturbed, 16L)
})

test_that("controls in batches without the knockout: only the same-timepoint ones are used (GENE2 sox10)", {
  d <- layout(list("1", 24, 8, 0), list("4", 24, 0, 8), list("8", 24, 0, 8), list("5", 36, 0, 8), list("2", 48, 8, 7),
              list("5", 48, 0, 8), list("3", 72, 8, 8), list("7", 96, 0, 8), list("4", 48, 0, 3))
  g <- groups_of(d)
  expect_identical(label(g, d, "1", 24, TRUE), "24_across_batches")
  expect_identical(label(g, d, "4", 24, FALSE), "24_across_batches")
  expect_identical(label(g, d, "8", 24, FALSE), "24_across_batches")
  expect_identical(label(g, d, "4", 48, FALSE), "4")                 # the same batch's other timepoint is left alone
  same <- d$time != 24
  expect_identical(unname(g$group[d$embryo[same]]), d$batch[same])   # 48 and 72 hpf stay within batch
  expect_identical(g$uncovered, data.frame(time = "24", batch = "1", n_perturbed = 8L, compared = TRUE,
                                           control_batch = "4/8", n_controls = 16L))
})

test_that("controls only in a batch holding the knockout: each age is compared with its own (CHEM14 DMH1)", {
  d <- layout(list("1", 15, 0, 8), list("3", 15, 8, 0), list("1", 18, 8, 8), list("2", 24, 8, 8))
  g <- groups_of(d)
  expect_identical(label(g, d, "3", 15, TRUE), "15_across_batches")
  expect_identical(label(g, d, "1", 15, FALSE), "15_across_batches")
  expect_identical(unname(g$group[d$embryo[d$time != 15]]), d$batch[d$time != 15])   # 18 hpf stays in batch 1
  expect_identical(g$uncovered$control_batch, "1"); expect_identical(g$uncovered$n_controls, 8L)
})

test_that("a batch lends controls only if its other knockout embryos keep enough", {
  # batch 1's 18 hpf knockouts have only the 15 hpf controls: taking those would leave them with none
  d <- layout(list("1", 15, 0, 8), list("3", 15, 8, 0), list("1", 18, 8, 0))
  g <- groups_of(d)
  expect_false(g$uncovered$compared); expect_identical(unname(g$group), d$batch)
  expect_true(groups_of(rbind(d, transform(layout(list("1", 18, 0, 2)), embryo = c("x1", "x2"))))$uncovered$compared)
  # two uncovered timepoints cannot take a batch's last controls between them
  d <- layout(list("1", 15, 0, 4), list("1", 24, 0, 4), list("1", 18, 8, 0), list("3", 15, 8, 0), list("3", 24, 8, 0))
  g <- groups_of(d)
  expect_identical(g$uncovered$compared, c(TRUE, FALSE))
  expect_identical(label(g, d, "1", 24, FALSE), "1")
  # a smaller batch that can spare its controls is used before a larger one that cannot
  d <- layout(list("1", 15, 0, 8), list("1", 18, 8, 0), list("2", 15, 0, 4), list("2", 18, 8, 8), list("3", 15, 8, 0))
  expect_identical(groups_of(d)$uncovered$control_batch, "2")
})

test_that("knockout embryos of that age already in the lending batch are compared with the same controls", {
  d <- layout(list("1", 15, 4, 8), list("3", 15, 8, 0), list("1", 18, 8, 8))
  g <- groups_of(d)
  expect_identical(label(g, d, "1", 15, TRUE), "15_across_batches")
  expect_identical(label(g, d, "1", 15, FALSE), "15_across_batches")
  expect_identical(g$uncovered$n_perturbed, 8L)                      # only the uncovered ones are counted
})

test_that("no controls of that age: the embryos stay out, whatever other controls exist (GENE1 gata3)", {
  d <- layout(list("1", 24, 8, 8), list("2", 48, 8, 8), list("7", 72, 0, 8), list("4", 96, 8, 0))
  g <- groups_of(d)
  expect_identical(unname(g$group), d$batch)
  expect_identical(g$uncovered, data.frame(time = "96", batch = "4", n_perturbed = 8L, compared = FALSE,
                                           control_batch = NA_character_, n_controls = 0L))
})

test_that("fewer than min_controls controls do not make a comparison", {
  d <- layout(list("1", 24, 8, 0), list("4", 24, 0, 1), list("2", 48, 8, 8))
  expect_false(groups_of(d)$uncovered$compared)
  expect_identical(unname(groups_of(d)$group), d$batch)
  expect_true(groups_of(d, min_controls = 1L)$uncovered$compared)
})

test_that("each uncovered timepoint is handled on its own, in order of age", {
  d <- layout(list("9", 96, 4, 0), list("9", 24, 4, 0), list("4", 24, 0, 8), list("2", 48, 8, 8))
  g <- groups_of(d)
  expect_identical(g$uncovered$time, c("24", "96"))
  expect_identical(g$uncovered$compared, c(TRUE, FALSE))
  expect_identical(label(g, d, "9", 96, TRUE), "9")
})

test_that("no batch shared at all still gives a comparison at the shared timepoint", {
  d <- layout(list("1", 24, 6, 0), list("2", 24, 0, 6), list("2", 48, 0, 6))
  g <- groups_of(d)
  expect_identical(label(g, d, "1", 24, TRUE), label(g, d, "2", 24, FALSE))
  expect_identical(label(g, d, "2", 48, FALSE), "2")
})

test_that("cells or embryos, and any type of timepoint or batch, give the same groups", {
  d <- layout(list(1, 15, 0, 8), list(3, 15, 8, 0), list(1, 18, 8, 8))
  g <- groups_of(d)
  cells <- d[rep(seq_len(nrow(d)), each = 3), ]
  expect_identical(groups_of(cells), g)
  expect_identical(deg_batch_groups(d$embryo, factor(d$batch), factor(d$time), d$ko), g)
  expect_identical(deg_batch_groups(d$embryo, d$batch, sprintf("%.1f", d$time), d$ko), g)
})

test_that("a missing timepoint is never matched, and bad input stops", {
  d <- layout(list("1", NA, 4, 0), list("2", NA, 0, 4), list("3", 24, 4, 4))
  expect_false(groups_of(d)$uncovered$compared)
  d <- layout(list("1", 24, 4, 4))
  expect_error(deg_batch_groups(d$embryo, NA, d$time, d$ko), "same length")
  bad <- d; bad$batch[1] <- NA
  expect_error(groups_of(bad), "no batch")
  bad <- rbind(d, transform(d[1, ], batch = "2"))
  expect_error(groups_of(bad), "several batches")
})

test_that("the batch-term fit compares the moved embryos: the effect is recovered only with the groups", {
  skip_if_not_installed("monocle3")
  set.seed(1)
  # the knockout's only effect is at 24 hpf, where its batch has no controls
  d <- layout(list("1", 24, 8, 0), list("4", 24, 0, 8), list("2", 48, 8, 8))
  ng <- 60; sf <- runif(nrow(d), 40, 80); base <- exp(runif(ng, -2, 0))
  mu <- outer(base, sf)
  mu[1:10, d$ko & d$time == 24] <- mu[1:10, d$ko & d$time == 24] * 4
  Y <- matrix(rpois(length(mu), mu), ng, dimnames = list(paste0("g", 1:ng), d$embryo))
  g <- groups_of(d)
  cds <- suppressWarnings(monocle3::new_cell_data_set(methods::as(Y, "CsparseMatrix"),
    cell_metadata = data.frame(perturbation = ifelse(d$ko, "KO", "Control"), own = d$batch,
                               grouped = unname(g$group[d$embryo]), row.names = d$embryo),
    gene_metadata = data.frame(id = rownames(Y), gene_short_name = rownames(Y), row.names = rownames(Y))))
  SummarizedExperiment::colData(cds)$Size_Factor <- sf
  lfc <- function(col) {
    cf <- platt:::closed_form_batch_coefficients(cds, term = "perturbation", batch_col = col)
    stats::median((cf$coefficients[, "KO"] - cf$coefficients[, "Control"])[1:10])
  }
  expect_lt(abs(lfc("own")), 0.15)          # 48 hpf alone: no effect
  expect_gt(lfc("grouped"), 0.6)            # 24 hpf counted too
})
