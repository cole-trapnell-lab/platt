# Skips the file where the pinned edgeR and limma are not installed.
skip_if_not_installed("edgeR")
skip_if(inherits(try(edger_check_versions(), silent = TRUE), "try-error"), "edgeR 4.4.2 and limma 3.62.2 not installed")

test_that("embryo totals are the sums over cells", {
  data <- simulate_cells(n_genes = 20)
  inputs <- edger_prepare_inputs(data$counts, data$metadata)
  second <- data$metadata$embryo == "embryo_02"
  expect_equal(inputs$embryo_counts[, "embryo_02"], rowSums(as.matrix(data$counts)[, second]))
  s <- data$metadata$total_umis[second]
  expect_equal(inputs$embryos$total_umis[2], sum(s))
  expect_equal(inputs$embryos$inverse_effective_cells[2], sum(s^2) / sum(s)^2)
  expect_equal(inputs$embryos$in_shared_collection, inputs$embryos$collection %in% c("a", "b"))
})

test_that("the order of the cells does not matter", {
  data <- simulate_cells(n_genes = 20)
  shuffled <- sample(ncol(data$counts))
  first <- edger_prepare_inputs(data$counts, data$metadata)
  second <- edger_prepare_inputs(data$counts[, shuffled], data$metadata[shuffled, ])
  expect_equal(first$embryos, second$embryos)
  expect_equal(first$embryo_counts, second$embryo_counts)
})

test_that("wrong input stops with a clear message", {
  data <- simulate_cells(n_genes = 10)
  check <- function(change) {
    changed <- change(data)
    edger_check_inputs(changed$counts, changed$metadata)
  }
  expect_error(check(function(d) { d$counts <- as.matrix(d$counts); d }), "dgCMatrix")
  expect_error(check(function(d) { rownames(d$counts)[2] <- "gene_001"; d }), "duplicated gene ids")
  expect_error(check(function(d) { rownames(d$counts) <- NULL; d }), "gene id")
  expect_error(check(function(d) { d$counts@x[1] <- 0.5; d }), "whole numbers")
  expect_error(check(function(d) { d$counts@x[1] <- -1; d }), "zero or larger")
  expect_error(check(function(d) { d$metadata$collection <- NULL; d }), "lacks the columns: collection")
  expect_error(check(function(d) { d$metadata <- d$metadata[-1, ]; d }), "same order")
  expect_error(check(function(d) { d$metadata$embryo[1] <- NA; d }), "missing values")
  expect_error(check(function(d) { d$metadata$group[1] <- "wildtype"; d }), "wildtype")
  expect_error(check(function(d) { d$metadata$total_umis[1] <- 0; d }), "larger than zero")
  expect_error(check(function(d) { d$metadata$total_umis[1] <- Inf; d }), "finite")
  expect_error(check(function(d) { d$metadata <- as.list(d$metadata); d }), "must be a data frame")
  expect_error(check(function(d) { d$counts <- d$counts[0, ]; d }), "empty: 0 genes")
  expect_error(check(function(d) { d$counts <- d$counts[, 0]; d$metadata <- d$metadata[0, ]; d }), "x 0 cells")
  expect_error(check(function(d) { d$metadata$total_umis[] <- 1; d }), "over all genes")
  expect_error(check(function(d) { d$metadata$group[1] <- "control"; d }), "both knockout and control")
  expect_error(check(function(d) { d$metadata$collection[1] <- "b"; d }), "more than one collection")
})

test_that("the dispersion of a total accepts one value or one per gene, for B and for C", {
  embryos <- data.frame(inverse_effective_cells = c(0.1, 0.5))
  by_hand <- function(b, c) t(mapply(function(b, c) b + c * c(0.1, 0.5), b, c))
  expect_equal(edger_total_dispersion(c(1, 2, 3), 4, embryos), by_hand(c(1, 2, 3), 4))
  expect_equal(edger_total_dispersion(1, c(4, 5, 6), embryos), by_hand(1, c(4, 5, 6)))
  expect_equal(edger_total_dispersion(c(1, 2), c(4, 5), embryos), by_hand(c(1, 2), c(4, 5)))
  expect_error(edger_total_dispersion(c(1, 2), c(4, 5, 6), embryos), "one per gene")
})

test_that("supplied genes are checked", {
  original <- edger_resolve_settings("edger", edger_settings())
  improved <- edger_resolve_settings("edger_improved", edger_settings())
  expect_error(edger_check_supplied_genes(NULL, "g1", original), "need supplied_genes")
  expect_error(edger_check_supplied_genes("g2", "g1", original), "not rows of counts")
  expect_error(edger_check_supplied_genes("g1", "g1", improved), "do not use it")
})

test_that("comparisons that cannot be tested are recognized", {
  embryos <- data.frame(collection = c("a", "a", "b", "b"), is_knockout = c(TRUE, TRUE, FALSE, FALSE),
                        in_shared_collection = FALSE)
  expect_match(edger_reason_not_testable(embryos, TRUE), "no collection holds both")
  expect_true(is.na(edger_reason_not_testable(embryos, FALSE)))
  expect_match(edger_reason_not_testable(embryos[1:2, ], TRUE), "one of the groups")
  one_each <- data.frame(collection = "a", is_knockout = c(TRUE, FALSE), in_shared_collection = TRUE)
  expect_match(edger_reason_not_testable(one_each, TRUE), "too few embryos")
})

test_that("all embryos are used if the shared collection has one embryo per group", {
  embryos <- data.frame(collection = c("a", "a", "b", "b", "b"), is_knockout = c(TRUE, FALSE, FALSE, FALSE, FALSE),
                        in_shared_collection = c(TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_true(all(edger_select_test_embryos(embryos)))
  embryos <- rbind(embryos, embryos[1, ])
  expect_equal(edger_select_test_embryos(embryos), embryos$in_shared_collection)
})
