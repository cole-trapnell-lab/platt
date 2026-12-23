# The thinned null: each cell type's depth in a contrast (efdr_depth), its bin (efdr_depth_bin), the cells a
# thinned copy keeps (.efdr_thin_keep), tables trained one depth bin at a time (train_efdr_model_by_depth),
# and pricing each cell type with its own bin's tables (annotate_empirical_fdr_model(depth = )).

test_that("efdr_depth: cells per knockout embryo over cells per in-collection control embryo", {
  # knockout embryos k1, k2 (collection A; k2 holds no cells of type T); controls c1, c2 in A, c3 in B
  cells <- data.frame(embryo_ID = c("k1", "k1", "k2", "c1", "c1", "c1", "c1", "c2", "c2", "c3", "c3", "c3"),
                      cell_type = c("T",  "T",  "U",  "T",  "T",  "T",  "T",  "T",  "U",  "T",  "V",  "V"))
  coll <- c(k1 = "A", k2 = "A", c1 = "A", c2 = "A", c3 = "B")
  d <- efdr_depth(cells, c("k1", "k2"), c("c1", "c2", "c3"), coll)
  expect_equal(d$cell_group, c("T", "U"))                     # V has cells only outside the knockout's collections
  expect_equal(d$depth, c((2 / 2) / (5 / 2), (1 / 2) / (1 / 2)))
  expect_equal(d$n_ctrl_embryos_in_collection, c(2L, 2L))
  # a knockout embryo with no cells left still counts
  d3 <- efdr_depth(cells, c("k1", "k2", "k3"), c("c1", "c2", "c3"), c(coll, k3 = "A"))
  expect_equal(d3$depth[d3$cell_group == "T"], (2 / 3) / (5 / 2))
  # a cell type with knockout cells but none in the in-collection controls has no depth
  d4 <- efdr_depth(rbind(cells, data.frame(embryo_ID = "k1", cell_type = "W")), c("k1", "k2"), c("c1", "c2", "c3"), coll)
  expect_true(is.na(d4$depth[d4$cell_group == "W"]))
  expect_error(efdr_depth(cells, c("k1", "k2"), c("c1", "c2", "c3"), unname(coll)), "named by embryo")
  expect_error(efdr_depth(cells, c("k1", "k9"), c("c1", "c2", "c3"), coll), "no collection")
})

test_that("efdr_depth_bin cuts log2 depth halfway between the thinning levels; missing reads full depth", {
  expect_equal(efdr_depth_bin(c(1.3, 1, 0.75, 0.6, 0.5, 0.3, 0.2, 0.1, 0.05, 0, NA)),
               c("1", "1", "1", "1/2", "1/2", "1/4", "1/4", "1/8", "1/16 or less", "1/16 or less", "1"))
})

test_that(".efdr_thin_keep thins knockout cells only, per embryo x cell type, and level 1 draws nothing", {
  emb <- rep(c(paste0("k", 1:40), paste0("c", 1:40)), each = 200)
  ct <- rep(rep(c("T", "U"), each = 100), 80)
  ko <- paste0("k", 1:40)
  set.seed(1); a <- stats::runif(1)
  set.seed(1); expect_true(all(.efdr_thin_keep(emb, ct, ko, 1, "none", seed = 99))); expect_equal(stats::runif(1), a)
  even <- .efdr_thin_keep(emb, ct, ko, 1/4, "even", seed = 3)
  expect_true(all(even[!emb %in% ko]))
  expect_lt(abs(mean(even[emb %in% ko]) - 1/4), 0.02)
  expect_identical(even, .efdr_thin_keep(emb, ct, ko, 1/4, "even", seed = 3))   # reproducible from its seed
  uneven <- .efdr_thin_keep(emb, ct, ko, 1/4, "uneven", seed = 3)
  share <- tapply(uneven[emb %in% ko], paste(emb, ct)[emb %in% ko], mean)
  expect_lt(abs(mean(share) - 1/4), 0.08)                     # 80 shares from Beta(1/2, 3/2): sd 0.25
  expect_gt(stats::sd(share), 3 * stats::sd(tapply(even[emb %in% ko], paste(emb, ct)[emb %in% ko], mean)))
})

thinned_null_fixture <- function(seed = 7) {
  set.seed(seed)
  do.call(rbind, lapply(c(1, 1/4), function(lev) do.call(rbind, lapply(c(3, 8, 24), function(e) {
    n <- 6000
    data.frame(cell_group = sample(paste0("ct", 1:20), n, TRUE), log_mean_expression = runif(n, -6, 0),
               n_pert_cells = round(lev * e * 30 * runif(n, 0.5, 1.5)), n_ctrl_cells = 4000, n_pert_pb = e,
               z = rnorm(n) * (1 + 3 / e) * (if (lev < 1) 1.5 else 1),     # thinned copies: a wider null
               zero_count_z = ifelse(runif(n) < 0.1, -abs(rnorm(n)) * (1 + 3 / e), NA_real_), tested = TRUE,
               depth = lev * exp(rnorm(n, 0, 0.05)), thin_copy = if (lev < 1) 2L else 1L, thin_level = lev,
               thin_shape = if (lev < 1) "even" else "none", stringsAsFactors = FALSE)
  }))))
}

test_that("train_efdr_model_by_depth trains the bins with enough null genes; the rest read the next toward full depth", {
  nul <- thinned_null_fixture()
  expect_error(train_efdr_model(nul), "train_efdr_model_by_depth")
  m <- suppressMessages(train_efdr_model_by_depth(nul, min_tested = 5000))
  bd <- m$by_depth
  expect_equal(sort(names(bd$models)), c("1", "1/4"))
  expect_equal(unname(bd$reads), c("1/4", "1/4", "1/4", "1", "1"))
  expect_equal(unname(bd$n_tested), c(0L, 0L, 18000L, 0L, 18000L))
  # each bin's model is train_efdr_model on that bin's rows
  x <- nul[efdr_depth_bin(nul$depth) == "1/4", ]; attr(x, "efdr_depth_bin") <- "1/4"
  expect_equal(bd$models[["1/4"]]$by_embryos, train_efdr_model(x)$by_embryos)
  # the zero-count null comes from the copies as drawn, shared by every bin
  expect_equal(nrow(m$zero_count_null), sum(is.finite(nul$zero_count_z) & nul$thin_level == 1))
  expect_identical(bd$models[["1/4"]]$zero_count_null, m$zero_count_null)
  expect_error(train_efdr_model_by_depth(nul[, setdiff(names(nul), "depth")]), "thin_copies")
})

test_that("annotate_empirical_fdr_model prices each cell type with its depth bin's tables, in the table's order", {
  m <- suppressMessages(train_efdr_model_by_depth(thinned_null_fixture(), min_tested = 5000))
  set.seed(11)
  n <- 800
  deg <- tibble::tibble(gene_short_name = paste0("g", 1:n), id = paste0("g", 1:n),
                        cell_group = rep(c("ctA", "ctB", "ctC", "ctD"), length.out = n),
                        log_mean_expression = runif(n, -6, 0), perturb_to_ctrl_shrunken_lfc = rnorm(n) * 3,
                        perturb_to_ctrl_shrunken_lfc_se = 1, perturb_to_ctrl_p_value = runif(n))
  supp <- data.frame(cell_group = c("ctA", "ctB", "ctC", "ctD"), n_pert_pb = 8, n_ctrl_pb = 80,
                     n_pert_cells = c(240, 60, 12, 240), n_ctrl_cells = 4000)
  depth <- data.frame(cell_group = c("ctA", "ctB", "ctC"), depth = c(0.9, 0.26, 0.05))   # ctD: none -> full depth
  out <- suppressMessages(annotate_empirical_fdr_model(m, deg, support = supp, arm_cells = supp,
                                                       gates = character(0), depth = depth))
  expect_equal(out$id, deg$id)
  expect_equal(out$efdr_depth_bin, c(ctA = "1", ctB = "1/4", ctC = "1/16 or less", ctD = "1")[deg$cell_group],
               ignore_attr = TRUE)
  for (b in c("1", "1/4")) {
    rows <- out$efdr_depth_bin == b
    one <- suppressMessages(annotate_empirical_fdr_model(m$by_depth$models[[b]], deg[rows, ], support = supp,
                                                         arm_cells = supp, gates = character(0)))
    expect_equal(out$p_tail[rows], one$p_tail)
    expect_equal(out$empirical_fdr[rows], one$empirical_fdr)
  }
  st <- attr(out, "efdr_stats")
  expect_equal(st$n_calls, n)
  expect_equal(st$depth_bin_cell_types, "1/16 or less=1; 1/4=1; 1=2")
  expect_equal(st$depth_bin_tables, "1/16 or less=1/4; 1/4=1/4; 1=1")
  # a model by depth needs depth; depth with any other model is an error
  expect_error(suppressMessages(annotate_empirical_fdr_model(m, deg, support = supp, arm_cells = supp,
                                                             gates = character(0))), "pass depth")
  expect_error(suppressMessages(annotate_empirical_fdr_model(m$by_depth$models[["1"]], deg, support = supp,
                                                             arm_cells = supp, gates = character(0), depth = depth)),
               "no tables by depth")
})

test_that("controls_lack_expression stops a whole test whose controls-empty share exceeds every null test", {
  # the null's largest share of tested genes counted in the fake and absent from the controls (zero_count_z > 0)
  nul <- data.frame(split_rep = rep(1:2, each = 10), log_ratio = 0, thin_copy = 1L, cell_group = "ct1",
                    zero_count_z = c(rep(2, 2), rep(NA, 8), rep(2, 5), rep(-2, 2), rep(NA, 3)),
                    tested = c(rep(TRUE, 10), rep(TRUE, 8), FALSE, FALSE))
  expect_equal(.efdr_controls_empty_max(nul, nul$tested), 5 / 8)        # draw 2: 5 of its 8 tested genes
  expect_null(.efdr_controls_empty_max(nul[, setdiff(names(nul), "zero_count_z")], nul$tested))
  # recorded over every copy, as drawn or thinned, and shared by every bin
  tn <- thinned_null_fixture()
  tn$zero_count_z[tn$cell_group == "ct1" & tn$thin_level < 1] <- 3   # one thinned test: all knockout-only
  m <- suppressMessages(train_efdr_model_by_depth(tn, min_tested = 5000))
  expect_equal(m$controls_empty_max, 1)
  for (b in names(m$by_depth$models)) expect_equal(m$by_depth$models[[b]]$controls_empty_max, 1)
  # annotation: ctA's tested genes are 60% knockout-only, above a maximum of 0.5; ctB's 10%
  m$controls_empty_max <- 0.5
  for (b in names(m$by_depth$models)) m$by_depth$models[[b]]$controls_empty_max <- 0.5
  set.seed(5); n <- 400
  deg <- tibble::tibble(gene_short_name = paste0("g", 1:n), id = paste0("g", 1:n),
                        cell_group = rep(c("ctA", "ctB"), each = n / 2), log_mean_expression = runif(n, -6, 0),
                        perturb_to_ctrl_shrunken_lfc = rnorm(n) * 3, perturb_to_ctrl_shrunken_lfc_se = 1,
                        perturb_to_ctrl_p_value = runif(n),
                        zero_count_z = c(ifelse(seq_len(n / 2) <= 0.6 * n / 2, 8, NA), ifelse(seq_len(n / 2) <= 0.1 * n / 2, 8, NA)))
  supp <- data.frame(cell_group = c("ctA", "ctB"), n_pert_pb = 8, n_ctrl_pb = 80, n_pert_cells = 240, n_ctrl_cells = 4000)
  depth <- data.frame(cell_group = c("ctA", "ctB"), depth = 0.9)
  on  <- suppressMessages(annotate_empirical_fdr_model(m, deg, support = supp, arm_cells = supp, depth = depth,
                                                       gates = "controls_lack_expression"))
  off <- suppressMessages(annotate_empirical_fdr_model(m, deg, support = supp, arm_cells = supp, depth = depth,
                                                       gates = character(0)))
  a <- on$cell_group == "ctA"
  expect_true(any(off$empirical_fdr[a] <= 0.05))                        # ctA had calls
  expect_true(all(on$gate_reason[a] == "controls_lack_expression"))
  expect_true(all(on$empirical_p[a] == 1) && all(on$empirical_fdr[a] == 1))
  expect_equal(on$empirical_fdr[!a], off$empirical_fdr[!a])               # ctB untouched
  expect_true(all(is.na(on$gate_reason[!a])))
  expect_equal(attr(on, "efdr_stats")$n_gate_controls_lack_expression, n / 2)
  # a model without the maximum never fires the gate
  m$controls_empty_max <- NULL
  for (b in names(m$by_depth$models)) m$by_depth$models[[b]]$controls_empty_max <- NULL
  none <- suppressMessages(annotate_empirical_fdr_model(m, deg, support = supp, arm_cells = supp, depth = depth,
                                                        gates = "controls_lack_expression"))
  expect_equal(none$empirical_fdr, off$empirical_fdr)
})

test_that("build_empirical_null(fit_splits): its pieces, in split order, are the whole null", {
  skip_on_cran()
  skip_if_not_installed("monocle3")
  skip_if_not_installed("hooke")
  # 18 control embryos in three collections at two timepoints, 30 cells of each of two cell types per embryo
  set.seed(7)
  emb <- data.frame(embryo_ID = sprintf("e%02d", 1:18), collection_batch = rep(c("c1", "c2", "c3"), each = 6),
                    timepoint = rep(c("24", "48"), 9), stringsAsFactors = FALSE)
  cells <- emb[rep(seq_len(nrow(emb)), each = 60), ]
  cells$cell_type <- rep(rep(c("A", "B"), each = 30), nrow(emb))
  cells$perturbation <- "ctrl-inj"
  ng <- 40
  Y <- matrix(stats::rpois(ng * nrow(cells), exp(stats::runif(ng, -1, 2))), ng, nrow(cells),
              dimnames = list(paste0("g", seq_len(ng)), paste0("cell", seq_len(nrow(cells)))))
  rownames(cells) <- colnames(Y)
  cds <- suppressWarnings(monocle3::new_cell_data_set(methods::as(Y, "CsparseMatrix"), cell_metadata = cells,
    gene_metadata = data.frame(id = rownames(Y), gene_short_name = rownames(Y), row.names = rownames(Y))))
  args <- list(cds, sample_group = "embryo_ID", cell_group = "cell_type", control_ids = "ctrl-inj",
               n_cell_types = 0L, nperm = 50L, batch_col = "collection_batch", null_draws = "collection_matched",
               collection_sets = list(c("c1", "c2"), "c3"), n_draws = 3L, thin_copies = 1L, verbose = FALSE)
  whole <- suppressMessages(suppressWarnings(do.call(build_empirical_null, args)))
  p13 <- suppressMessages(suppressWarnings(do.call(build_empirical_null, c(args, list(fit_splits = c(3, 1))))))
  p2 <- suppressMessages(suppressWarnings(do.call(build_empirical_null, c(args, list(fit_splits = 2)))))
  expect_gt(nrow(whole), 0)
  expect_null(attr(whole, "fit_splits"))
  expect_identical(attr(p13, "fit_splits"), c(1L, 3L))
  expect_setequal(unique(p13$split_rep), c(1L, 3L))
  # every piece carries the whole null's draws
  expect_identical(attr(p2, "null_draws"), attr(whole, "null_draws"))
  g <- dplyr::bind_rows(p13, p2)
  g <- g[order(g$split_rep, g$thin_copy, method = "radix"), , drop = FALSE]
  # the same rows, column by column, to the last bit
  cols <- function(d) stats::setNames(lapply(names(d), function(n) d[[n]]), names(d))
  expect_identical(cols(g), cols(whole))
  expect_error(do.call(build_empirical_null, c(args, list(fit_splits = 4))), "between 1 and 3")
})

test_that("empirical_null_subset: a null built from it is the null built from the whole cds", {
  skip_on_cran()
  skip_if_not_installed("monocle3")
  skip_if_not_installed("hooke")
  # 18 control embryos in three collections at two timepoints plus 4 knockout embryos, 30 cells of each of two cell
  # types per embryo; 60 genes, of which the null takes 20
  set.seed(11)
  emb <- data.frame(embryo_ID = sprintf("e%02d", 1:22), collection_batch = c(rep(c("c1", "c2", "c3"), each = 6), rep("c1", 4)),
                    timepoint = rep(c("24", "48"), 11), perturbation = c(rep("ctrl-inj", 18), rep("ko", 4)),
                    stringsAsFactors = FALSE)
  cells <- emb[rep(seq_len(nrow(emb)), each = 60), ]
  cells$cell_type <- rep(rep(c("A", "B"), each = 30), nrow(emb))
  ng <- 60
  Y <- matrix(stats::rpois(ng * nrow(cells), exp(stats::runif(ng, -1, 2))), ng, nrow(cells),
              dimnames = list(paste0("g", seq_len(ng)), paste0("cell", seq_len(nrow(cells)))))
  rownames(cells) <- colnames(Y)
  cds <- suppressWarnings(monocle3::new_cell_data_set(methods::as(Y, "CsparseMatrix"), cell_metadata = cells,
    gene_metadata = data.frame(id = rownames(Y), gene_short_name = rownames(Y), row.names = rownames(Y))))
  sub <- empirical_null_subset(cds, control_ids = "ctrl-inj", gene_subsample = 20L, seed = 5L)
  expect_identical(colnames(sub), colnames(cds)[cells$perturbation == "ctrl-inj"])
  expect_identical(rownames(sub), .efdr_null_genes(cds[, cells$perturbation == "ctrl-inj"], 20L, 5L))
  expect_error(empirical_null_subset(cds), "needs gene_subsample")
  args <- list(sample_group = "embryo_ID", cell_group = "cell_type", control_ids = "ctrl-inj", gene_subsample = 20L,
               seed = 5L, n_cell_types = 0L, nperm = 50L, batch_col = "collection_batch",
               null_draws = "collection_matched", collection_col = "collection_batch",
               collection_sets = list(c("c1", "c2"), "c3"), n_draws = 2L, thin_copies = 1L, verbose = FALSE)
  whole <- suppressMessages(suppressWarnings(do.call(build_empirical_null, c(list(cds), args))))
  from_sub <- suppressMessages(suppressWarnings(do.call(build_empirical_null, c(list(sub), args))))
  expect_gt(nrow(whole), 0)
  cols <- function(d) stats::setNames(lapply(names(d), function(n) d[[n]]), names(d))
  expect_identical(cols(from_sub), cols(whole))
  expect_identical(attr(from_sub, "null_draws"), attr(whole, "null_draws"))
})

test_that("empirical_null_subset copies a BPCells count matrix into memory, values unchanged", {
  skip_on_cran()
  skip_if_not_installed("monocle3")
  skip_if_not_installed("BPCells")
  set.seed(3)
  cells <- data.frame(embryo_ID = rep(sprintf("e%d", 1:6), each = 10), perturbation = rep(c("ctrl-inj", "ko"), c(40, 20)),
                      cell_type = "A", row.names = paste0("cell", 1:60), stringsAsFactors = FALSE)
  Y <- methods::as(matrix(stats::rpois(30 * 60, 2), 30, 60, dimnames = list(paste0("g", 1:30), rownames(cells))),
                   "CsparseMatrix")
  cds <- suppressWarnings(monocle3::new_cell_data_set(Y, cell_metadata = cells,
    gene_metadata = data.frame(id = rownames(Y), gene_short_name = rownames(Y), row.names = rownames(Y))))
  bp_dir <- file.path(withr::local_tempdir(), "counts")                  # BPCells writes a new directory
  SummarizedExperiment::assay(cds, "counts", withDimnames = FALSE) <-
    BPCells::write_matrix_dir(methods::as(Y, "dgCMatrix"), bp_dir)
  sub <- empirical_null_subset(cds, control_ids = "ctrl-inj", gene_subsample = 10L, seed = 1L)
  x <- SummarizedExperiment::assay(sub, "counts", withDimnames = FALSE)
  expect_s4_class(x, "IterableMatrix")
  unlink(bp_dir, recursive = TRUE)                                      # held in memory: the directory is not read
  expect_identical(unname(as.matrix(methods::as(x, "dgCMatrix"))),
                   unname(as.matrix(Y[rownames(sub), colnames(sub)])))
  expect_length(SingleCellExperiment::reducedDims(sub), 0L)
})
