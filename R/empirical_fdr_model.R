# Empirical-FDR model for the control-sampling artifact.
#
# In control-heavy perturbation designs the deep control arm detects lowly
# expressed genes the shallow perturbation arm misses, producing an excess of
# low-expression, on-in-control (down) DEG calls that are sampling artifacts,
# not biology. This module estimates a per-experiment empirical null for the
# standardized DEG statistic z = raw_lfc / raw_lfc_se (the unshrunken effect over its embryo-based
# standard error; z = shrunken_lfc / shrunken_lfc_se before 0.3.0, still available as
# statistic = "shrunken") by control-split permutation, learns the null tail as a function of (expression, direction,
# sampling log-ratio), and assigns a per-gene empirical FDR to real DEG calls.
#
# Built ONCE PER EXPERIMENT on a cheap stratified subsample, across a small grid
# of control:perturbation log-ratios bracketing the experiment's perturbations.
#
# @importFrom dplyr filter mutate group_by ungroup summarise transmute select
#   arrange if_else n cur_group across all_of bind_rows
# @importFrom purrr map map_dfr set_names
# @importFrom tidyr replace_na
# @importFrom rlang .data
# @importFrom magrittr %>%
NULL

.EFDR_BREAKS <- c(-Inf, seq(-8, 0.5, 0.5), Inf)   # retained for back-compat / bin midpoints
# The null tail is a rare, upper-tail phenomenon (the lower quantiles are a flat,
# shot-noise-dominated bulk), so the tau grid is concentrated above 0.9 with a
# couple of low anchors for interpolation.
.EFDR_TAUS   <- c(0.5, 0.75, 0.85, 0.9, 0.93, 0.95, 0.96, 0.97, 0.98, 0.99, 0.995, 0.999)
                                      # densified around the demotion boundary (~0.95-0.98) so the
                                      # tail p interpolates finely where the call/demote decision sits
.EFDR_EGRID  <- seq(-9, 1, 0.25)      # expression grid the tail surface is evaluated on
.EFDR_PEGRID <- seq(0, 100, 10)       # %embryos grid (legacy detection axis; unused by the arm-matched surface)
.EFDR_LCGRID <- seq(0, 3.6, 0.15)     # log10(thin-arm cell count + 1) grid the tail is conditioned on
                                      # (~1 cell -> ~4000 cells); the arm-size axis that decides
                                      # whether a large |z| is a real depletion (deep arm) or a
                                      # thin-arm sampling artifact.

# --- The empirical-null policy (one set of baked constants; not pipeline-configurable) ---
.EFDR_C_FULL <- 10    # cells an embryo must carry to count as ONE full perturbation replicate;
                      # below this it contributes fractionally (cells / c_full). Drives the
                      # cell-count-aware degrees-of-freedom of the within-state contrast.
.EFDR_MIN_PB <- 2L    # a cell type needs at least this many perturbation embryos to have a
                      # valid two-group contrast; below it, calls are gated (empirical_p = 1).
.EFDR_MIN_ARM_UMI <- 1  # a (gene, cell type) needs >= this many total UMIs in AT LEAST ONE arm
                      # to be callable; with both arms empty the gene is absent from the cell
                      # type and its |z| is shrinkage noise (gated). Tests max(K_ctrl, K_pert),
                      # so a well-counted control arm + empty perturbation arm (real complete
                      # depletion) is KEPT -- only genuinely-absent genes are gated.
.EFDR_MIN_SRC_DET <- 0.02  # a LOSS (down call) needs the CONTROL (source) arm to detect the gene in
                      # at least this fraction of its cells to be callable. A depletion presupposes a
                      # robustly-expressed baseline; a "loss" of a gene detected in <2% of control
                      # cells is trend-dispersion shrinkage noise (huge |z| on near-zero counts) the
                      # control-split null cannot reach at moderate arm sizes. Data-derived, not an
                      # a-priori expression floor: real depletions sit at >=12% control detection,
                      # Amy's confirmed 'too low' down-artifacts all at <=1.1%, with a clean ~10x gap;
                      # 2% sits in that gap. DIRECTIONAL (control arm, down only) -- NOT applied to up
                      # calls, because real GAINS can be sparse (phox2a is a real up-call at 0.7%
                      # perturbation detection), so no analogous gap exists on the up side.
                      # OFF by default; see .EFDR_DEFAULT_GATES.
# --- Is the thinner arm powered to see THIS gene? (per call, both directions) -----------------
# A reduced-or-absent signal in the thinner arm is only callable if that arm held enough cells to
# have detected the gene in the first place. If a gene is detected in a fraction p of cells, an arm
# of n cells is expected to show it in n*p of them; at n*p = .EFDR_MIN_EXPECTED the Poisson chance
# of seeing none is exp(-3) ~ 5%, so below that "we saw none" is not distinguishable from "we did
# not sample it". The test is therefore expected detections >= .EFDR_MIN_EXPECTED, where
#
#     expected = min(n_ctrl_cells, n_pert_cells) * max(det_ctrl, det_pert)
#
# p is read as the MAX of the two arms' detection rates: whichever arm carries the gene supplies
# the rate (that arm is well sampled, so the rate is well estimated), and the thinner arm supplies
# only its cell COUNT, which is exact. Taking the max rather than the other arm's rate is what
# keeps a gain from a zero baseline testable -- the reference arm's rate would be 0 there.
#
# This REPLACES a flat per-experiment cell floor K = ceil(3 / p75(det_ctrl)). That floor asked only
# "how many cells are in this arm", so it discarded every gene in a small cell type regardless of
# expression, while waving through trace genes in large ones. It also inherited two underivable
# constants: the .75 percentile, and the notion of a single reference "well-detected" gene standing
# in for all of them. The per-call form keeps only .EFDR_MIN_EXPECTED, the one constant with a
# derivation. The K machinery is retained below solely so the old policy stays reproducible via
# `gates` for back-comparison.
.EFDR_MIN_EXPECTED  <- 3     # expected detections needed in the thinner arm (Poisson P(0)=0.05)
.EFDR_DET_PCTL      <- 0.75  # legacy: percentile locating the retired flat cell floor K
.EFDR_MIN_ARM_CELLS <- 25L   # legacy: fallback for K if the detection distribution is degenerate

# Every uncallability gate that exists, in the order it is applied. Every one pins empirical_p
# to 1. Which SUBSET runs is chosen by `gates` (see annotate_empirical_fdr_model); the default
# is .EFDR_DEFAULT_GATES below. Names are the stable public identifiers -- the config, the CLI
# and the diagnostics table all use these strings.
.EFDR_GATES <- c("not_replicated",         # detected in <min_replicate_embryos embryos in BOTH arms
                 "too_few_embryos",        # <2 perturbation embryos: no valid two-group contrast
                 "not_detected_anywhere",  # ~0 UMI in BOTH arms: any |z| is shrinkage noise
                 "gain_from_zero",         # UP call whose CONTROL arm has ~0 UMI
                 "gain_no_counts",         # UP call whose PERTURBATION (gaining) arm has ~0 UMI
                 "loss_from_trace",        # DOWN call detected in <MIN_SRC_DET of control cells
                 "too_few_cells",          # thinner arm not powered to see THIS gene (expected < 3)
                 "no_shared_batch_umis",   # batch-term fit: no UMIs in the batches holding both arms
                 "controls_lack_expression", # whole test: more knockout-only genes than any null test had
                 "flat_cell_floor")        # legacy: thinner arm below the per-experiment floor K

# The gates applied unless a caller says otherwise -- three rules.
#
#   too_few_embryos  <2 perturbation embryos: no two-group contrast exists.
#   not_replicated   the gene was seen in <min_replicate_embryos distinct embryos in BOTH arms,
#                    i.e. it was never observed more than once anywhere.
#   too_few_cells    the thinner arm was not powered to see this gene (see .EFDR_MIN_EXPECTED).
#   no_shared_batch_umis  only with a collection batch term in the DEG fit (the table carries
#                    n_shared_batches, umi_pert_shared, umi_ctrl_shared): no batch holds both arms, or
#                    the gene has no UMIs in those that do, so the fit has no information about it.
#                    Never fires on a table without those columns. Not applied to the null.
#   controls_lack_expression  a whole cell type test: a larger share of its tested genes have counts in the
#                    knockout and none in the controls than in any test of the null (any fake knockout, cell
#                    type, thinned copy, number of cells or embryos; model$controls_empty_max). The knockout's
#                    cells of this type then express what the controls' cells of the same type never show, so
#                    the test does not compare like with like. Needs zero_count_z in the table; never fires
#                    with a model trained before the maximum was recorded. Not applied to the null.
#
# The previous policy's other five gates are off by default, each subsumed:
#   not_detected_anywhere  a gene in >=2 embryos of either arm necessarily has counts somewhere.
#   gain_from_zero         an absolute "control arm has 0 UMI" rule that could not tell one stray
#                          cell from sixteen, so it removed real ectopic activation on low-depth
#                          runs; the expected-detections test answers that question directly.
#   gain_no_counts         measured to remove ZERO otherwise-significant calls in all six test
#                          experiments once too_few_cells applies everywhere (it fires on up to
#                          10% of calls but never on one that would have survived).
#   flat_cell_floor        the retired per-experiment cell floor K; see .EFDR_MIN_EXPECTED above.
#   loss_from_trace        a flat 2% control-detection floor. Removed calls well replicated across
#                          20+ embryos purely for being lowly expressed, and 64-82% of what it
#                          uniquely removed is caught by expected detections on a derived quantity.
#
# All five remain selectable, so the previous policy is reproducible for back-comparison:
#   gates = c("too_few_embryos", "not_detected_anywhere", "gain_from_zero", "gain_no_counts",
#             "loss_from_trace", "flat_cell_floor")
.EFDR_DEFAULT_GATES <- c("too_few_embryos", "not_replicated", "too_few_cells", "no_shared_batch_umis",
                         "controls_lack_expression")

.EFDR_MIN_REP_EMB <- 2L

# --- Tail tables matched on embryos, and the null for zero-count genes ---
# The null |z| of a control split depends on how many embryos were relabelled, not only on how many cells
# they hold: with 3 embryos a single odd one moves a whole cell type, with 40 it does not. A table pooled
# over every split size is therefore too strict for a contrast with many embryos and too lenient for one
# with few. The tail table is trained once per embryo knot, on the null genes whose relabelled group has
# within `.EFDR_EMBRYO_BAND`-fold of that many embryos in the cell type; a contrast reads the table of the
# nearest knot (log scale) to the embryos in its thinner group. A knot with fewer than `.EFDR_MIN_KNOT_ROWS`
# null genes gets no table.
.EFDR_EMBRYO_KNOTS  <- c(2, 3, 4, 6, 8, 12, 16, 24, 32, 42)
.EFDR_EMBRYO_BAND   <- 1.5
.EFDR_MIN_KNOT_ROWS <- 5000L
# Control-split sizes (embryos relabelled) the null is built from when none are given: enough sizes to fill
# the embryo knots, up to half the control embryos. A control group so small that half of it is 8 embryos
# or fewer gets 4 and 6 as well, since so few sizes fit.
.EFDR_SPLIT_SIZES   <- c(3L, 5L, 8L, 12L, 16L, 24L, 42L)
.efdr_default_split_sizes <- function(n_ctrl) {
  half <- floor(n_ctrl / 2)
  sizes <- if (half <= 8L) sort(c(.EFDR_SPLIT_SIZES, 4L, 6L)) else .EFDR_SPLIT_SIZES
  sizes <- sizes[sizes <= half]
  if (!length(sizes)) sizes <- max(1L, as.integer(half))
  sizes
}
# A gene with no counts in exactly one group is scored from the count likelihood (zero_count_scores in
# deg.R), and its null is the control splits' own zero-count genes: the share of them, with the same group
# empty (the thinner or the thicker one) and a like number of embryos, whose likelihood-ratio z is at least
# as large. A direction needs `.EFDR_MIN_ZERO_COUNT_NULL` such null genes at a knot for the knot to be used.
.EFDR_MIN_ZERO_COUNT_NULL <- 200L

# --- Tail curve below the tables' floor ---
# A table reads tail p off quantiles up to 0.999, so every |z| past its top quantile got p = 0.001, and BH
# over a cell type's genes then needs p far below that for a single call. Each embryo-matched table is
# continued past its top quantile by a generalised Pareto tail: p = 0.1 * S(|z|), S the GPD survival
# function above the 0.9 quantile u of a window widened until it holds `.EFDR_CURVE_MIN_N` null draws, with
# scale from that window's mean excess and the shape xi pooled per direction over the whole null (held in
# [0, 0.9], so the tail never ends at a finite |z|). Everything at or above the table's floor is unchanged.
.EFDR_CURVE_TAU_U <- 0.9
.EFDR_CURVE_MIN_N <- 3000L

# --- Thinned copies of each fake knockout, and tables by depth ---
# A knockout that depletes a cell type leaves its embryos with fewer cells of that type than the controls
# hold, and the null spread of a contrast at that depth is not the one fake knockouts with all their cells
# show. With `thin_copies` (build_empirical_null), each fake knockout is also fitted in thinned copies, in
# which each of its embryos keeps each of its cells of each cell type with probability f: f = level ("even"),
# or f ~ Beta(2 level, 2 (1 - level)) ("uneven": the same mean, but most embryos keep little and a few keep
# most). The levels and shapes are crossed, and the k copies of draw d take combinations k d - k to k d - 1,
# modulo their number, so the combinations rotate evenly over the draws.
.EFDR_THIN_LEVELS <- c(1/2, 1/4, 1/8, 1/16)
.EFDR_THIN_SHAPES <- c("even", "uneven")
# A cell type's depth in a contrast is its cells per knockout embryo over its cells per control embryo in the
# knockout's collections, every embryo counted whether or not it holds cells of the type (efdr_depth()). One
# set of tail tables is trained per depth bin, on every null copy whose cell type falls in it, and a contrast
# reads each cell type's genes off its own bin's tables (BH stays within cell type). Bins are cut on log2
# depth halfway between the thinning levels. A bin with fewer than `.EFDR_DEPTH_MIN_TESTED` tested null genes
# reads the tables of the next bin toward full depth; the full-depth bin is always trained.
.EFDR_DEPTH_BINS       <- c("1/16 or less", "1/8", "1/4", "1/2", "1")
.EFDR_DEPTH_BREAKS     <- c(-Inf, -3.5, -2.5, -1.5, -0.5, Inf)
.EFDR_DEPTH_MIN_TESTED <- 20000L

#' Depth of each cell type in a knockout contrast
#'
#' A cell type's depth is its cells per knockout embryo over its cells per control embryo, counting only the
#' control embryos in the knockout's collections. Every embryo of a group counts, whether or not it holds
#' cells of the type, so a knockout that loses a cell type outright in some embryos reads as shallower.
#'
#' @param cells A data.frame with one row per cell of the contrast (knockout and control embryos), carrying
#'   `sample_group` and `cell_group`.
#' @param ko_embryos,ctrl_embryos The embryos of each group, including any left with no cells.
#' @param embryo_collection A character vector naming each embryo's collection, named by embryo; it must
#'   cover every knockout embryo and every control embryo.
#' @param sample_group,cell_group Columns of `cells`.
#' @return A data.frame, one row per cell type with cells in either group: `cell_group`, `n_ko_cells`,
#'   `n_ctrl_cells_in_collection`, `n_ko_embryos`, `n_ctrl_embryos_in_collection` and `depth` (NA when no
#'   control embryo in the knockout's collections holds cells of the type).
#' @export
efdr_depth <- function(cells, ko_embryos, ctrl_embryos, embryo_collection,
                       sample_group = "embryo_ID", cell_group = "cell_type") {
  ko_embryos <- unique(as.character(ko_embryos)); ctrl_embryos <- unique(as.character(ctrl_embryos))
  if (is.null(names(embryo_collection))) stop("efdr_depth: embryo_collection must be named by embryo")
  if (!all(c(ko_embryos, ctrl_embryos) %in% names(embryo_collection)) ||
      anyNA(embryo_collection[c(ko_embryos, ctrl_embryos)]))
    stop("efdr_depth: embryo_collection has no collection for some knockout or control embryos")
  kc <- unique(as.character(embryo_collection[ko_embryos]))
  ce <- ctrl_embryos[as.character(embryo_collection[ctrl_embryos]) %in% kc]
  emb <- as.character(cells[[sample_group]]); ct <- as.character(cells[[cell_group]])
  nk <- table(ct[emb %in% ko_embryos]); nc <- table(ct[emb %in% ce])
  cg <- sort(union(names(nk), names(nc)))
  nk <- as.integer(nk[cg]); nk[is.na(nk)] <- 0L
  nc <- as.integer(nc[cg]); nc[is.na(nc)] <- 0L
  data.frame(cell_group = cg, n_ko_cells = nk, n_ctrl_cells_in_collection = nc,
             n_ko_embryos = length(ko_embryos), n_ctrl_embryos_in_collection = length(ce),
             depth = ifelse(nc > 0, (nk / length(ko_embryos)) / (nc / length(ce)), NA_real_),
             stringsAsFactors = FALSE)
}

#' The depth bin whose tail tables price a cell type
#'
#' @param depth Numeric depths (see [efdr_depth()]).
#' @return Character bins, from "1/16 or less" to "1" (full depth); a missing depth reads as full depth.
#' @export
efdr_depth_bin <- function(depth) {
  b <- as.character(cut(log2(pmax(depth, 1e-9)), .EFDR_DEPTH_BREAKS, .EFDR_DEPTH_BINS))
  b[is.na(b)] <- "1"
  b
}

# Which cells a thinned copy keeps: each knockout embryo x cell type keeps each of its cells with probability
# f (see .EFDR_THIN_LEVELS); control cells are all kept. Seeds the RNG with `seed`; level 1 keeps every cell
# and draws nothing.
.efdr_thin_keep <- function(embryo, cell_group, ko_embryos, level, shape, seed) {
  n <- length(embryo); if (level >= 1) return(rep(TRUE, n))
  stopifnot(shape %in% .EFDR_THIN_SHAPES)
  set.seed(seed)
  key <- paste(as.character(embryo), as.character(cell_group), sep = "\r")
  ko <- as.character(embryo) %in% ko_embryos
  uk <- unique(key[ko])
  fk <- if (shape == "even") rep(level, length(uk)) else stats::rbeta(length(uk), 2 * level, 2 * (1 - level))
  fv <- fk[match(key, uk)]
  u <- stats::runif(n)
  !ko | (u < fv)
}

# The genes a null is fitted on: every gene, or with gene_subsample an expression-spanning subset of the control
# cells' genes, in order of total counts over a seeded sample of 2000 cells.
.efdr_null_genes <- function(cds, gene_subsample, seed) {
  keep_genes <- rownames(cds)
  if (!is.null(gene_subsample) && gene_subsample < nrow(cds)) {
    set.seed(seed)
    tot <- Matrix::rowSums(monocle3::exprs(cds)[, sample(ncol(cds), min(2000L, ncol(cds)))])
    keep_genes <- rownames(cds)[order(tot)][unique(round(seq(1, nrow(cds), length.out = gene_subsample)))]
  }
  keep_genes
}

#' The control cells and genes an empirical null is fitted on, held in memory
#'
#' [build_empirical_null()] fits every fake knockout on the control cells of `cds`, and with `gene_subsample` on an
#' expression-spanning subset of their genes. This returns that part of `cds`: the control cells, the null's genes in
#' the order the null takes them, and each assay that is a BPCells matrix copied into memory in its own storage
#' order; reduced dimensions are dropped. Given to [build_empirical_null()] in place of `cds`, with the same
#' arguments, it gives the same null. Made once and saved (`saveRDS()`), it spares each piece of a null built in
#' pieces (`fit_splits`) from loading the full count matrix, and each fit from rereading it.
#'
#' @inheritParams build_empirical_null
#' @param gene_subsample The null's gene count, as given to [build_empirical_null()]. Required: without it the null
#'   is fitted on every gene and there is nothing to cut.
#' @return A cell_data_set: the control cells of `cds` and the null's genes.
#' @export
empirical_null_subset <- function(cds, control_ids = c("ctrl-inj"), perturbation_col = "perturbation",
                                  gene_subsample, seed = 42L) {
  stopifnot(methods::is(cds, "cell_data_set"))
  if (missing(gene_subsample) || is.null(gene_subsample))
    stop("empirical_null_subset: needs gene_subsample; without it the null is fitted on every gene")
  cd <- SummarizedExperiment::colData(cds)
  cds <- cds[, as.character(cd[[perturbation_col]]) %in% control_ids]
  cds <- cds[.efdr_null_genes(cds, gene_subsample, seed), ]
  for (a in SummarizedExperiment::assayNames(cds)) {
    x <- SummarizedExperiment::assay(cds, a, withDimnames = FALSE)
    if (methods::is(x, "IterableMatrix"))
      SummarizedExperiment::assay(cds, a, withDimnames = FALSE) <- BPCells::write_matrix_memory(x, compress = FALSE)
  }
  SingleCellExperiment::reducedDims(cds) <- list()
  cds
}

#' Build a control-split empirical null for the DEG artifact.
#'
#' Relabels control samples as a pseudo-perturbation at several split sizes, runs
#' the standard within-state DEG contrast on a stratified subsample of cell types
#' (and, optionally, genes), and returns the pooled null gene-tests tagged with
#' their sampling log-ratio. Training data for [train_efdr_model()].
#'
#' @param cds A cell_data_set containing the experiment's control cells.
#' @param sample_group,cell_group colData columns for replicate and cell type.
#' @param control_ids,perturbation_col control values and perturbation column.
#' @param n_perturb_grid Sizes of the pseudo-perturbation (control samples
#'   relabelled). If NULL, 3, 5, 8, 12, 16, 24 and 42 embryos, as many as are at most half the
#'   control embryos (plus 4 and 6 when half the controls is 8 embryos or fewer): the sizes
#'   that fill the embryo knots the tail tables are matched on (see [train_efdr_model()]).
#'   The three sizes used before were `unique(pmax(3, round(c(0.03, 0.08, 0.40) * n_ctrl)))`.
#' @param gates,min_replicate_embryos The uncallability gates the real contrasts will be scored
#'   with (see [annotate_empirical_fdr_model()]). They decide which null genes are tests
#'   (`tested`); only tested zero-count null genes enter the zero-count null. The legacy
#'   `flat_cell_floor` gate is not applied to the null.
#' @param n_cell_types,min_cells_per_type Stratified cell-type panel controls. `n_cell_types = NULL` (or
#'   0) uses every cell type with at least `min_cells_per_type` cells.
#' @param gene_subsample Optional cap on genes fit per cell type (expression-spanning).
#' @param n_reps Random control splits drawn at each split size. Split `r` of size `N` is drawn with
#'   seed `seed + N + 1000 * (r - 1)`, so `n_reps = 1` reproduces the single-split null exactly and
#'   every further split adds new draws. More splits let the tail table see many divisions of the
#'   control embryos rather than one.
#' @param batch_col Optional colData column holding each embryo's collection batch. When given, every
#'   control split is fitted with the batch term (see `compare_genes_within_state_graph()`), as the real
#'   contrasts are. `NULL` (default): no batch term.
#' @param null_draws How the fake knockouts are drawn. "random" (default): `n_reps` random draws of each
#'   size in `n_perturb_grid` from all control embryos. "collection_matched": `n_draws` draws, each copying
#'   the collection set of a real knockout chosen at random from `collection_sets`, and taking half the
#'   control embryos of each of those collections, balanced by `time_col` (a collection-timepoint with one
#'   control embryo gives it with probability one half). Needs `collection_col` and `collection_sets`.
#'   Draw `i` (counting draws that came out empty and were redrawn) uses seed `seed + 5000 + i`.
#' @param collection_col For "collection_matched": colData column naming each embryo's collection
#'   (default `batch_col`). Separate from `batch_col` so the draws can be matched without a batch term in
#'   the fit.
#' @param collection_sets For "collection_matched": a list with one element per real knockout, each the
#'   collection batches holding that knockout's embryos.
#' @param time_col For "collection_matched": colData column the half-draws are balanced on (`NULL`: not
#'   balanced).
#' @param n_draws For "collection_matched": number of fake knockouts.
#' @param statistic The DEG statistic z the null is built on, and so the one every contrast scored against
#'   it uses (recorded as the attribute `statistic`, carried by [train_efdr_model()] into the model).
#'   "unshrunken" (default): the unshrunken effect over its standard error, `raw_lfc / raw_lfc_se` (with a
#'   collection batch term, the embryo-based standard error; see `closed_form_batch_coefficients()`).
#'   "shrunken": ashr's posterior mean over its posterior SD, the statistic before 0.3.0.
#' @param thin_copies Thinned copies of each fake knockout, fitted besides the fake knockout as drawn (see
#'   `.EFDR_THIN_LEVELS`): in each, every fake-knockout embryo keeps each of its cells of each cell type with
#'   a probability set by the copy's thinning level and shape, the 8 combinations rotating over the draws.
#'   Copy `c` of split `s` (c = 2 for the first thinned copy) thins with seed `seed + 1000 * s + c`. Each
#'   null gene then carries its cell type's depth in its copy (see [efdr_depth()]), and the null is trained
#'   with [train_efdr_model_by_depth()]. Needs `collection_col`. 0 (default): no thinned copies, the null as
#'   before.
#' @param fit_splits Which splits (fake knockouts) to fit, by index, so one null can be built in pieces run
#'   side by side. The splits, the genes and the cell types are chosen exactly as for the whole null, and every
#'   split is seeded by its own index, so a split's rows are the same whether it is fitted alone or with the
#'   rest; the rows of all the pieces, in split order, are the whole null. `NULL` (default): every split.
#' @param nperm,cores,max_simultaneous_genes,seed,write_dir,verbose Pass-through / control.
#' @return A tibble with one row per null gene test: cell_group, log_mean_expression, z,
#'   zero_count_z (the likelihood-ratio z of a gene with no counts in one group, else NA),
#'   tested, n_pert_pb, n_pert_cells, n_ctrl_cells, log_ratio, split_rep. With "collection_matched", the
#'   attribute `null_draws` records each draw (split_rep, the knockout set copied, its collections, the
#'   embryos drawn, the seed). With `thin_copies`, also `depth` (the cell type's depth in this copy),
#'   `thin_copy` (1 = as drawn), `thin_level` (1 = as drawn) and `thin_shape` ("none" = as drawn), and the
#'   attribute `thin_copies`.
#' @export
build_empirical_null <- function(cds,
                                 sample_group = "embryo_ID",
                                 cell_group = "cell_type",
                                 control_ids = c("ctrl-inj"),
                                 perturbation_col = "perturbation",
                                 n_perturb_grid = NULL,
                                 n_cell_types = 80L,
                                 min_cells_per_type = 100L,
                                 gene_subsample = NULL,
                                 n_reps = 1L,
                                 gates = .EFDR_DEFAULT_GATES,
                                 min_replicate_embryos = .EFDR_MIN_REP_EMB,
                                 nperm = 10000L,
                                 cores = 1L,
                                 seed = 42L,
                                 max_simultaneous_genes = 2000L,
                                 write_dir = tempfile("efdr_null_"),
                                 verbose = TRUE,
                                 batch_col = NULL,
                                 null_draws = c("random", "collection_matched"),
                                 collection_col = batch_col,
                                 collection_sets = NULL,
                                 time_col = "timepoint",
                                 n_draws = 70L,
                                 statistic = c("unshrunken", "shrunken"),
                                 thin_copies = 0L,
                                 fit_splits = NULL) {
  stopifnot(methods::is(cds, "cell_data_set"))
  null_draws <- match.arg(null_draws)
  statistic <- match.arg(statistic)
  thin_copies <- as.integer(thin_copies)
  if (length(thin_copies) != 1L || is.na(thin_copies) || thin_copies < 0L)
    stop("build_empirical_null: thin_copies must be one whole number >= 0")
  cd <- SummarizedExperiment::colData(cds)
  cds <- cds[, as.character(cd[[perturbation_col]]) %in% control_ids]
  cd <- SummarizedExperiment::colData(cds)
  embs <- unique(as.character(cd[[sample_group]]))
  n_ctrl <- length(embs)
  if (!is.null(batch_col) && !batch_col %in% colnames(cd))
    stop("build_empirical_null: batch_col '", batch_col, "' is not in colData")
  draws <- NULL
  if (null_draws == "collection_matched") {
    if (is.null(collection_col) || !collection_col %in% colnames(cd))
      stop("build_empirical_null: null_draws = \"collection_matched\" needs collection_col (a colData column)")
    draws <- .efdr_collection_matched_draws(cd, sample_group = sample_group, batch_col = collection_col,
                                            time_col = time_col, collection_sets = collection_sets,
                                            n_draws = n_draws, seed = seed)
    if (verbose) message(sprintf("[efdr null] %d collection-matched draws; %s-%s embryos each; collections per draw %s",
                                 nrow(draws), min(lengths(draws$embryos)), max(lengths(draws$embryos)),
                                 paste(names(table(lengths(draws$collections))), table(lengths(draws$collections)),
                                       sep = ":", collapse = " ")))
  }

  # Thinned copies: each embryo's collection, for the depth of every cell type in every copy.
  emb_coll <- NULL
  if (thin_copies > 0L) {
    if (is.null(collection_col) || !collection_col %in% colnames(cd))
      stop("build_empirical_null: thin_copies needs collection_col (a colData column), for each cell type's depth")
    ec <- unique(data.frame(e = as.character(cd[[sample_group]]), b = as.character(cd[[collection_col]]),
                            stringsAsFactors = FALSE))
    if (anyNA(ec$b)) stop("build_empirical_null: control embryo(s) with no '", collection_col, "'")
    if (anyDuplicated(ec$e)) stop("build_empirical_null: a control embryo spans several collections")
    emb_coll <- stats::setNames(ec$b, ec$e)
  }
  thin_combos <- expand.grid(level = .EFDR_THIN_LEVELS, shape = .EFDR_THIN_SHAPES, stringsAsFactors = FALSE)

  if (is.null(n_perturb_grid)) n_perturb_grid <- .efdr_default_split_sizes(n_ctrl)
  n_perturb_grid <- n_perturb_grid[n_perturb_grid > 0 & n_perturb_grid < n_ctrl]

  # abundance-stratified cell-type panel
  ok <- tibble::tibble(cell_group = as.character(cd[[cell_group]])) %>%
    dplyr::count(.data$cell_group, name = "n") %>%
    dplyr::filter(.data$n >= min_cells_per_type) %>%
    dplyr::arrange(.data$n) %>%
    dplyr::pull(.data$cell_group)
  if (!is.null(n_cell_types) && n_cell_types > 0 && length(ok) > n_cell_types)
    ok <- ok[unique(round(seq(1, length(ok), length.out = n_cell_types)))]

  keep_genes <- .efdr_null_genes(cds, gene_subsample, seed)

  dir.create(write_dir, recursive = TRUE, showWarnings = FALSE)
  splits <- if (is.null(draws)) expand.grid(N = n_perturb_grid, rep = seq_len(max(1L, as.integer(n_reps))))
            else data.frame(N = lengths(draws$embryos), rep = draws$split_rep)
  if (is.null(fit_splits)) fit_splits <- seq_len(nrow(splits))
  fit_splits <- sort(unique(as.integer(fit_splits)))
  if (anyNA(fit_splits) || any(fit_splits < 1L | fit_splits > nrow(splits)))
    stop(sprintf("build_empirical_null: fit_splits must be split indices between 1 and %d", nrow(splits)))
  out <- purrr::map_dfr(fit_splits, function(si) {
    N <- splits$N[si]; r <- splits$rep[si]
    if (is.null(draws)) {
      set.seed(seed + N + 1000L * (r - 1L))
      null_pert <- sample(embs, N)
    } else {
      null_pert <- draws$embryos[[si]]
    }
    # The fake knockout as drawn, then its thinned copies (none unless thin_copies > 0).
    copies <- data.frame(level = 1, shape = "none", stringsAsFactors = FALSE)
    if (thin_copies > 0L)
      copies <- rbind(copies, thin_combos[((thin_copies * si - thin_copies):(thin_copies * si - 1L)) %%
                                            nrow(thin_combos) + 1L, , drop = FALSE])
    purrr::map_dfr(seq_len(nrow(copies)), function(ci) {
      lev <- copies$level[ci]; shp <- copies$shape[ci]
      sub <- cds[keep_genes, ]
      SummarizedExperiment::colData(sub)[[perturbation_col]] <-
        dplyr::if_else(as.character(SummarizedExperiment::colData(sub)[[sample_group]]) %in% null_pert,
                       "NULLPERT", "ctrl-inj")
      scd <- SummarizedExperiment::colData(sub)
      # Thinning is drawn over every control cell, before the cell types are restricted, so a copy's cells do
      # not depend on which cell types the null fits.
      keep <- .efdr_thin_keep(scd[[sample_group]], scd[[cell_group]], null_pert, lev, shp, seed = seed + 1000L * si + ci) &
        as.character(scd[[cell_group]]) %in% ok
      sub <- sub[, keep]
      dep <- if (thin_copies > 0L)
        efdr_depth(as.data.frame(SummarizedExperiment::colData(sub)[, c(sample_group, cell_group)]), null_pert,
                   setdiff(embs, null_pert), emb_coll, sample_group = sample_group, cell_group = cell_group)
      ccs <- hooke::new_cell_count_set(sub, sample_group = sample_group, cell_group = cell_group)
      wd <- file.path(write_dir, if (thin_copies > 0L) sprintf("N%d_r%d_c%d", N, r, ci) else sprintf("N%d_r%d", N, r))
      dir.create(wd, showWarnings = FALSE)
      if (verbose) message(sprintf("[efdr null] N=%d split %d%s  log2ratio=%.2f  cts=%d genes=%d",
                                   N, r, if (thin_copies > 0L) sprintf(" copy %d (%s)", ci,
                                     if (lev >= 1) "as drawn" else sprintf("%s %g", shp, lev)) else "",
                                   log2(N / (n_ctrl - N)), length(ok), length(keep_genes)))
      compare_genes_within_state_graph(ccs, perturbation_col = perturbation_col,
        control_ids = "ctrl-inj", perturbations = "NULLPERT",
        nuisance_model_formula_str = "0", cell_groups = ok, cores = cores,
        write_dir = wd, max_simultaneous_genes = max_simultaneous_genes,
        filter_mode = "by_background_count", detection_min_samples = 1,
        background_bottom_frac = 0.25, background_quantile_p = 0.99,
        background_count_floor = 2, nperm = nperm, batch_col = batch_col)
      # Per-pseudo-group detection for THIS split: pct_emb = ctrl-inj (losing) arm,
      # pct_emb_pert = NULLPERT (gaining) arm. The up-null is conditioned on the
      # gaining-arm detection so the few-cell blip distribution is captured; the
      # down-null on the losing (control) arm, as before.
      det <- efdr_detection_rate(sub, sample_group = sample_group, cell_group = cell_group,
                                 control_ids = "ctrl-inj", perturbation_col = perturbation_col)
      # Per-cell-type embryo support: n_pert_pb still drives the <2-embryo gate.
      supp <- efdr_perturbation_support(sub, sample_group = sample_group, cell_group = cell_group,
                                        control_ids = "ctrl-inj", perturbation_col = perturbation_col)
      # Per-(gene, cell_type) pseudo-arm UMI counts -> K_eff (retained as a diagnostic).
      null_counts <- .efdr_arm_counts(sub, sample_group = sample_group, cell_group = cell_group,
                                      control_ids = "ctrl-inj", perturbation_col = perturbation_col)
      # Per-(cell_type) pseudo-arm CELL counts -- the arm-size axis the tail is conditioned on.
      # The pseudo-KO ("NULLPERT") arm is the thinner arm here (a minority split of controls),
      # so its cell count spans the thin regime the artifacts live in.
      .cg <- as.character(SummarizedExperiment::colData(sub)[[cell_group]])
      .pc <- as.character(SummarizedExperiment::colData(sub)[[perturbation_col]])
      arm_cells <- data.frame(
        cell_group   = names(tapply(.pc == "NULLPERT", .cg, sum)),
        n_pert_cells = as.integer(tapply(.pc == "NULLPERT", .cg, sum)),
        n_ctrl_cells = as.integer(tapply(.pc == "ctrl-inj", .cg, sum)),
        stringsAsFactors = FALSE, row.names = NULL)
      nd <- .read_null_dir(wd, counts = null_counts, statistic = statistic) %>%
        dplyr::left_join(det, by = c("gene_short_name", "cell_group")) %>%
        dplyr::left_join(supp[, c("cell_group", "n_pert_pb")], by = "cell_group") %>%
        dplyr::left_join(arm_cells, by = "cell_group") %>%
        dplyr::mutate(log_ratio = log2(N / (n_ctrl - N)), split_rep = r)
      # Which null genes are tests: the gates a real contrast is scored with, on this split's own counts.
      # A gated gene can never be called, so it must not stand in the zero-count null either.
      hit <- .efdr_gate_hits(nd, min_replicate_embryos = min_replicate_embryos)$hits
      hit <- hit[intersect(as.character(gates), names(hit))]
      nd$tested <- !Reduce(`|`, lapply(hit, function(h) h %in% TRUE), rep(FALSE, nrow(nd)))
      nd <- nd[, setdiff(names(nd), c("K_ctrl", "K_pert", "n_expr_ctrl", "n_expr_pert", "n_emb_ctrl", "n_emb_pert")),
               drop = FALSE]
      if (thin_copies > 0L) {
        nd$depth <- dep$depth[match(nd$cell_group, dep$cell_group)]
        nd$thin_copy <- ci; nd$thin_level <- lev; nd$thin_shape <- shp
      }
      nd
    })
  })
  if (!is.null(draws)) attr(out, "null_draws") <- draws
  attr(out, "statistic") <- statistic
  if (thin_copies > 0L) attr(out, "thin_copies") <- thin_copies
  if (length(fit_splits) < nrow(splits)) attr(out, "fit_splits") <- fit_splits
  out
}

# Fake knockouts shaped like the real ones (build_empirical_null, null_draws = "collection_matched"). Each
# draw copies the collection set of a real knockout chosen at random and takes half the control embryos of
# each of its collections, per timepoint; a collection-timepoint with one control embryo gives it with
# probability one half. A draw with no embryos is redrawn. Returns a data.frame with list columns:
# split_rep, knockout (index into collection_sets), collections, embryos, seed.
.efdr_collection_matched_draws <- function(cd, sample_group, batch_col, time_col = "timepoint",
                                           collection_sets, n_draws = 70L, seed = 42L) {
  if (is.null(collection_sets) || !length(collection_sets))
    stop("collection-matched null: collection_sets (each real knockout's collection batches) is required")
  collection_sets <- lapply(collection_sets, function(x) unique(as.character(x[!is.na(x)])))
  if (any(lengths(collection_sets) == 0)) stop("collection-matched null: a knockout has no collection batch")
  if (!is.null(time_col) && !time_col %in% colnames(cd))
    stop("collection-matched null: time_col '", time_col, "' is not in colData")
  e <- unique(data.frame(e = as.character(cd[[sample_group]]), b = as.character(cd[[batch_col]]),
                         t = if (is.null(time_col)) "all" else as.character(cd[[time_col]]),
                         stringsAsFactors = FALSE))
  if (anyNA(e$b)) stop("collection-matched null: control embryo(s) with no '", batch_col, "'")
  if (anyDuplicated(e$e)) stop("collection-matched null: a control embryo spans several collections or timepoints")
  usable <- vapply(collection_sets, function(s) any(s %in% e$b), logical(1))
  if (!any(usable)) stop("collection-matched null: no knockout shares a collection with the control embryos")
  res <- list(); tries <- 0L
  while (length(res) < n_draws) {
    tries <- tries + 1L
    if (tries > 100L * n_draws) stop("collection-matched null: too many empty draws")
    s <- seed + 5000L + tries; set.seed(s)
    k <- sample(length(collection_sets), 1)
    bs <- collection_sets[[k]]
    pick <- unlist(lapply(bs, function(b) {
      eb <- e[e$b == b, , drop = FALSE]
      unlist(lapply(split(eb$e, eb$t), function(x)
        if (length(x) >= 2) sample(x, length(x) %/% 2) else if (stats::runif(1) < 0.5) x else character(0)))
    }))
    if (!length(pick)) next
    res[[length(res) + 1L]] <- list(knockout = k, collections = sort(bs), embryos = sort(pick), seed = s)
  }
  data.frame(split_rep = seq_along(res), knockout = vapply(res, function(x) as.integer(x$knockout), 0L),
             collections = I(lapply(res, `[[`, "collections")), embryos = I(lapply(res, `[[`, "embryos")),
             seed = vapply(res, function(x) as.numeric(x$seed), 0))
}

# Effective count backing a within-state contrast: the harmonic combination of the per-arm
# total UMI counts, K_eff = 1/(1/K_ctrl + 1/K_pert), the reciprocal of the Poisson log-ratio
# variance (a near-empty arm drives K_eff -> ~0; a well-counted contrast gives K_eff in the
# hundreds). RETAINED AS A DIAGNOSTIC ONLY: the count-calibrated t that once scored z against
# a K_eff-calibrated t-distribution has been REMOVED in favour of the arm-matched tail (which
# conditions on the thin-arm CELL count) plus the directional detection/absence gates. K_eff
# is still computed and stored on the null/DEG so a demotion can be inspected against the arm
# counts, but it no longer drives any p-value. `kappa` guards the K = 0 singularity.
.efdr_keff <- function(K_ctrl, K_pert, kappa = 1) {
  1 / (1 / (K_ctrl + kappa) + 1 / (K_pert + kappa))
}

# Per-(gene, cell_type, arm) total UMI counts from a cds, as a long table
# (id, gene_short_name, cell_group, K_ctrl, K_pert). One grouped sum of the count matrix over
# the cell_type x arm indicator -- the cheap one-off during a load we already do. Feeds the
# count-calibrated t (K_eff = .efdr_keff(K_ctrl, K_pert)).
#
# KEYED ON `id` (= cds rownames = the DEG's unique feature id), NOT gene_short_name: multi-copy
# families (histones etc.) share a gene_short_name across many Ensembl ids, so a gene_short_name
# key is one-to-many and a downstream join on it silently duplicates DEG rows. `id` is unique.
.efdr_arm_counts <- function(cds, sample_group = "embryo_ID", cell_group = "cell_type",
                             control_ids = c("ctrl-inj"), perturbation_col = "perturbation",
                             block_cells = 50000L) {
  cd <- SummarizedExperiment::colData(cds)
  ct <- as.character(cd[[cell_group]])
  arm <- ifelse(as.character(cd[[perturbation_col]]) %in% control_ids, "ctrl", "pert")
  grp <- factor(paste(ct, arm, sep = "\r"))
  smp <- as.character(cd[[sample_group]])
  # Accumulated over blocks of whole embryos (up to `block_cells` cells; an embryo larger than that
  # is a block alone), so only one block of the count matrix is materialized at a time: about half
  # the peak of materializing all cells at once, on GENE5 and GAP16 contrasts. Every value is a sum
  # of integer counts or of 0/1 detections, so the sums are exact in any order and the table is
  # identical to the all-at-once version's.
  embs <- unique(smp)
  emb_i <- match(smp, embs)
  n_emb_cells <- tabulate(emb_i, length(embs))
  blk_of_emb <- integer(length(embs)); b <- 1L; filled <- 0L
  for (e in seq_along(embs)) {
    if (filled > 0L && filled + n_emb_cells[e] > block_cells) { b <- b + 1L; filled <- 0L }
    blk_of_emb[e] <- b; filled <- filled + n_emb_cells[e]
  }
  X <- monocle3::exprs(cds)
  ng <- nrow(X); nl <- nlevels(grp)
  S <- matrix(0, ng, nl, dimnames = list(rownames(X), NULL))     # genes x (cell_type|arm) raw UMI totals
  # cells expressing the gene per (gene, cell_type|arm) -- binarized matmul, same grouping. Feeds
  # the per-arm DETECTION (expressing cells / arm cells) used by the down-call source-detection gate.
  D <- matrix(0, ng, nl, dimnames = list(rownames(X), NULL))
  # Distinct EMBRYOS detecting the gene per (gene, cell_type|arm) -- the replicate-level count the
  # `not_replicated` gate needs. Accumulated one embryo at a time and kept sparse: the direct
  # route (grouping by cell_type|arm|embryo in one matmul) is genes x ~C*2*E, which densifies to
  # GBs on a full run. Per embryo the product is genes x (cell_type|arm), binarised to "this embryo
  # saw it" and summed, so the accumulator never leaves the size of D.
  Nemb <- matrix(0L, ng, nl)                             # genes x (cell_type|arm), dense int
  for (bb in seq_len(max(blk_of_emb))) {
    cols <- which(blk_of_emb[emb_i] == bb)
    # Materialize the block: a lazy BPCells matrix's `>` comparison doesn't reliably survive a
    # subsequent matmul + as.matrix() (silently comes out NA), the same class of problem
    # efdr_detection_rate()'s .rate() helper already coerces around above. Doing it once per block
    # also avoids materializing the block twice (once for S, once for D).
    # drop0: a materialized BPCells matrix can carry EXPLICIT ZEROS in its sparsity pattern
    # (4.65% of stored entries in GENE8's contrast_cds; 0% in SGSeq2's). The binarisation below
    # sets every STORED entry to 1, so without dropping them a stored zero counts as a cell
    # expressing the gene -- inflating n_expr_* and hence det_ctrl, which drives the
    # low-source-detection gate, and n_emb_*. Symptom in a decorated table: K_ctrl < n_expr_ctrl,
    # arithmetically impossible, in 19.6% of rows of GENE8 gata5 as shipped.
    M <- Matrix::drop0(methods::as(X[, cols, drop = FALSE], "dgCMatrix"))
    g <- grp[cols]
    ind <- Matrix::sparseMatrix(i = seq_along(cols), j = as.integer(g), x = 1, dims = c(length(cols), nl))
    S <- S + as.matrix(M %*% ind)
    Db <- M; Db@x[] <- 1; rm(M)                          # binarise (stored entries are always > 0 for counts)
    D <- D + as.matrix(Db %*% ind)
    s_b <- smp[cols]
    for (s in unique(s_b)) {
      k <- which(s_b == s)
      Gs <- Matrix::sparseMatrix(i = seq_along(k), j = as.integer(g[k]), x = 1, dims = c(length(k), nl))
      Xs <- methods::as(Db[, k, drop = FALSE] %*% Gs, "TsparseMatrix")
      # +1 only on the (gene, arm) entries this embryo touched: O(nnz) per embryo rather than a
      # whole-matrix add, which is what makes ~500 embryos affordable.
      ij <- cbind(Xs@i + 1L, Xs@j + 1L)
      Nemb[ij] <- Nemb[ij] + 1L
    }
    rm(Db); invisible(gc(verbose = FALSE))
  }
  ids <- rownames(cds)
  gsym <- SummarizedExperiment::rowData(cds)$gene_short_name
  if (is.null(gsym)) gsym <- ids
  key <- strsplit(levels(grp), "\r", fixed = TRUE)
  ct_lev <- vapply(key, `[`, "", 1); arm_lev <- vapply(key, `[`, "", 2)
  # Build (id, cell_type) x {K_ctrl, K_pert, n_expr_ctrl, n_expr_pert} per cell type (no long/pivot).
  res <- lapply(unique(ct_lev), function(ctype) {
    jc <- which(ct_lev == ctype & arm_lev == "ctrl")
    jp <- which(ct_lev == ctype & arm_lev == "pert")
    data.frame(id = ids, gene_short_name = gsym, cell_group = ctype,
               K_ctrl = if (length(jc)) S[, jc] else 0,
               K_pert = if (length(jp)) S[, jp] else 0,
               n_expr_ctrl = if (length(jc)) D[, jc] else 0,
               n_expr_pert = if (length(jp)) D[, jp] else 0,
               n_emb_ctrl = if (length(jc)) Nemb[, jc] else 0,
               n_emb_pert = if (length(jp)) Nemb[, jp] else 0, stringsAsFactors = FALSE)
  })
  do.call(rbind, res)
}

# Join per-(gene, cell) arm counts onto a table `x` on the unique feature id when both carry
# it, else fall back to gene_short_name (deduplicating the counts by summing so the fallback
# can never be one-to-many). Shared by the null build and the real-DEG annotation so K_eff is
# computed the same way on both sides.
.efdr_join_counts <- function(x, counts) {
  has_det <- all(c("n_expr_ctrl", "n_expr_pert") %in% names(counts))
  has_emb <- all(c("n_emb_ctrl", "n_emb_pert") %in% names(counts))
  if ("id" %in% names(x) && "id" %in% names(counts)) {
    cols <- c("id", "cell_group", "K_ctrl", "K_pert",
              if (has_det) c("n_expr_ctrl", "n_expr_pert"),
              if (has_emb) c("n_emb_ctrl", "n_emb_pert"))
    dplyr::left_join(x, counts[, cols], by = c("id", "cell_group"))
  } else {
    # gene_short_name fallback: UMI and cell counts SUM across a symbol's ids, but embryo counts
    # cannot -- the same embryo can detect two ids of one symbol, so summing double-counts the
    # replicate. max() is the honest bound available without the per-embryo detail (it is the
    # count for the single best-detected id, so it never overstates the number of distinct embryos).
    cnt <- counts %>%
      dplyr::group_by(.data$gene_short_name, .data$cell_group) %>%
      dplyr::summarise(K_ctrl = sum(.data$K_ctrl), K_pert = sum(.data$K_pert),
                       n_expr_ctrl = if (has_det) sum(.data$n_expr_ctrl) else NA_real_,
                       n_expr_pert = if (has_det) sum(.data$n_expr_pert) else NA_real_,
                       n_emb_ctrl  = if (has_emb) max(.data$n_emb_ctrl)  else NA_real_,
                       n_emb_pert  = if (has_emb) max(.data$n_emb_pert)  else NA_real_,
                       .groups = "drop")
    dplyr::left_join(x, cnt, by = c("gene_short_name", "cell_group"))
  }
}

# The DEG table columns a statistic is formed from: the effect, then its standard error.
.efdr_statistic_cols <- function(statistic) {
  switch(statistic,
         unshrunken = c("perturb_to_ctrl_raw_lfc", "perturb_to_ctrl_raw_lfc_se"),
         shrunken   = c("perturb_to_ctrl_shrunken_lfc", "perturb_to_ctrl_shrunken_lfc_se"),
         stop("unknown statistic '", statistic, "'"))
}

.read_null_dir <- function(wd, counts = NULL, statistic = c("unshrunken", "shrunken")) {
  statistic <- match.arg(statistic)
  files <- list.files(wd, "_within_node_degs.csv$", full.names = TRUE)
  if (!length(files)) return(tibble::tibble())
  d <- purrr::map_dfr(files, ~ suppressMessages(readr::read_csv(.x, show_col_types = FALSE)))
  # A gene enters the tail tables with a finite z. A gene with no counts in one group (finite zero_count_z)
  # is kept for the zero-count null even without a z: that null is about its likelihood-ratio z, which it
  # still has.
  zc <- if ("zero_count_z" %in% names(d)) suppressWarnings(as.numeric(d$zero_count_z)) else rep(NA_real_, nrow(d))
  cols <- .efdr_statistic_cols(statistic)
  if (!all(cols %in% names(d))) stop("efdr null: the DEG tables lack ", paste(setdiff(cols, names(d)), collapse = ", "))
  est <- d[[cols[1]]]; se <- d[[cols[2]]]
  ok_z <- is.finite(est) & se > 0 & is.finite(d$log_mean_expression)
  ok_z[is.na(ok_z)] <- FALSE
  keep <- ok_z | is.finite(zc)
  d <- d[keep, , drop = FALSE]; ok_z <- ok_z[keep]; d$zero_count_z <- zc[keep]
  d$z <- ifelse(ok_z, est[keep] / se[keep], NA_real_)
  # Per-(gene, cell_type) effective count, so the count-calibrated t is calibrated against the
  # same quantity the real DEG is scored on.
  if (!is.null(counts)) {
    d <- .efdr_join_counts(d, counts)                   # id-keyed (falls back to summed symbol)
    d$K_eff <- .efdr_keff(d$K_ctrl, d$K_pert)
  } else {
    d$K_eff <- NA_real_
  }
  out <- tibble::tibble(gene_short_name = d$gene_short_name, cell_group = d$cell_group,
                        log_mean_expression = d$log_mean_expression, z = d$z, K_eff = d$K_eff,
                        # likelihood-ratio z of a gene with no counts in one group (contrast_helper); NA otherwise
                        zero_count_z = d$zero_count_z)
  # the per-arm counts the gates read (dropped again once build_empirical_null has applied them)
  for (col in c("K_ctrl", "K_pert", "n_expr_ctrl", "n_expr_pert", "n_emb_ctrl", "n_emb_pert"))
    out[[col]] <- if (col %in% names(d)) d[[col]] else NA_real_
  dplyr::filter(out, is.finite(.data$z) | is.finite(.data$zero_count_z))
}

# Which rows each uncallability gate stops, and the quantities the gates are computed from. One definition
# for the real contrasts (annotate_empirical_fdr_model) and for the null (build_empirical_null). `d` needs
# z, K_ctrl, K_pert, n_expr_ctrl, n_expr_pert, n_emb_ctrl, n_emb_pert, n_ctrl_cells, n_pert_cells and
# n_pert_pb; a missing (NA) input leaves its gate open. The legacy flat_cell_floor gate is not here: it
# needs a constant located from the whole table.
.efdr_gate_hits <- function(d, min_pseudobulks = .EFDR_MIN_PB, min_replicate_embryos = .EFDR_MIN_REP_EMB) {
  thin_arm_cells <- pmin(d$n_ctrl_cells, d$n_pert_cells)
  max_emb_det <- pmax(d$n_emb_ctrl, d$n_emb_pert, na.rm = TRUE)
  det_ctrl <- d$n_expr_ctrl / d$n_ctrl_cells
  det_pert <- d$n_expr_pert / d$n_pert_cells
  max_det <- pmax(det_ctrl, det_pert, na.rm = TRUE)
  expected_detections <- thin_arm_cells * max_det
  list(
    values = list(max_emb_det = max_emb_det, det_ctrl = det_ctrl, det_pert = det_pert, max_det = max_det,
                  expected_detections = expected_detections),
    hits = list(
      not_replicated        = is.finite(max_emb_det) & max_emb_det < min_replicate_embryos,
      too_few_embryos       = is.finite(d$n_pert_pb) & d$n_pert_pb < min_pseudobulks,
      not_detected_anywhere = is.finite(d$K_ctrl) & is.finite(d$K_pert) &
                              pmax(d$K_ctrl, d$K_pert) < .EFDR_MIN_ARM_UMI,
      gain_from_zero        = (d$z > 0) & is.finite(d$K_ctrl) & (d$K_ctrl < .EFDR_MIN_ARM_UMI),
      gain_no_counts        = (d$z > 0) & is.finite(d$K_pert) & (d$K_pert < .EFDR_MIN_ARM_UMI),
      loss_from_trace       = (d$z < 0) & is.finite(det_ctrl) & (det_ctrl < .EFDR_MIN_SRC_DET),
      too_few_cells         = is.finite(expected_detections) & expected_detections < .EFDR_MIN_EXPECTED))
}

#' Per-(gene, cell-type) control detection rate (%embryos with detectable expression).
#'
#' The empirical null's second covariate. A gene carried by few embryos has
#' between-embryo variance the mean-dispersion trend under-prices (the DESeq-style
#' shrinkage used in the DEG fit), which inflates |z|; %embryos is a scale-free,
#' per-experiment proxy for that dispersion excess. Computed from control cells
#' only (the null is control-split), so the same table applies to the null draws
#' and to the real DEG table.
#'
#' @param cds cell_data_set (control cells are selected internally).
#' @param sample_group,cell_group,control_ids,perturbation_col colData columns/values.
#' @return tibble(gene_short_name, cell_group, pct_emb) with pct_emb in [0, 100].
#' @export
efdr_detection_rate <- function(cds,
                                sample_group = "embryo_ID",
                                cell_group = "cell_type",
                                control_ids = c("ctrl-inj"),
                                perturbation_col = "perturbation") {
  # Per-(gene, cell) detection breadth (% of embryos with >=1 cell detecting), computed
  # SEPARATELY for the control and perturbation arms. The two are used direction-specifically
  # downstream: control detection conditions the DOWN null (on-in-control artifact), perturbation
  # detection conditions the UP null (off-in-control, few-perturbation-cell blip artifact). They
  # are never used together, avoiding colinearity between the two (highly correlated) metrics.
  .rate <- function(cds_sub, col_name) {
    cd <- SummarizedExperiment::colData(cds_sub)
    M <- monocle3::exprs(cds_sub)
    gsym <- SummarizedExperiment::rowData(cds_sub)$gene_short_name
    if (is.null(gsym)) gsym <- rownames(cds_sub)
    ct <- as.character(cd[[cell_group]]); emb <- as.character(cd[[sample_group]])
    out <- purrr::map_dfr(unique(ct), function(g) {
      idx <- which(ct == g); if (length(idx) < 2L) return(NULL)
      e <- factor(emb[idx])
      B <- methods::as(M[, idx, drop = FALSE], "dgCMatrix"); B@x[] <- 1  # binarise detection (BPCells -> sparse)
      E <- Matrix::sparseMatrix(i = seq_along(e), j = as.integer(e), x = 1,
                                dims = c(length(e), nlevels(e)))
      detc <- as.matrix(B %*% E)
      tibble::tibble(gene_short_name = gsym, cell_group = g,
                     rate = 100 * Matrix::rowMeans(detc > 0))
    })
    if (is.null(out) || nrow(out) == 0) {
      return(tibble::tibble(gene_short_name = character(), cell_group = character()) %>%
               dplyr::mutate(!!col_name := numeric()))
    }
    out %>%
      dplyr::group_by(.data$gene_short_name, .data$cell_group) %>%
      dplyr::summarise(rate = max(.data$rate), .groups = "drop") %>%
      dplyr::rename(!!col_name := "rate")
  }
  cd0 <- SummarizedExperiment::colData(cds)
  is_ctrl <- as.character(cd0[[perturbation_col]]) %in% control_ids
  ctrl <- .rate(cds[, is_ctrl, drop = FALSE], "pct_emb")                 # control detection (kept name for back-compat)
  pert <- .rate(cds[, !is_ctrl, drop = FALSE], "pct_emb_pert")           # perturbation detection
  dplyr::full_join(ctrl, pert, by = c("gene_short_name", "cell_group")) %>%
    dplyr::mutate(pct_emb = ifelse(is.na(.data$pct_emb), 0, .data$pct_emb),
                  pct_emb_pert = ifelse(is.na(.data$pct_emb_pert), 0, .data$pct_emb_pert))
}

#' Per-cell-type perturbation-arm replicate support.
#'
#' Counts, per cell type, the number of **perturbation** embryos (pseudobulks)
#' contributing at least `min_cells` cells to the within-state contrast. This is
#' the replicate count the pseudobulk GLM actually has on the perturbation side,
#' and it is the honest degrees-of-freedom for the contrast: when a cell type is
#' depleted in the perturbation, the deep control arm supplies a small standard
#' error as if the contrast were well-powered, inflating |z| and manufacturing
#' spurious (predominantly down) calls. [annotate_empirical_fdr_model()] uses this
#' to floor the ordinary p by a t-distribution with `n_pert_pb - 1` df, and to
#' gate cell types with <2 perturbation pseudobulks (no valid two-group contrast).
#'
#' @param cds contrast cell_data_set.
#' @param sample_group,cell_group,control_ids,perturbation_col colData columns/values.
#' @param min_cells Minimum cells for an embryo to count as a replicate. Default 1:
#'   the replicate unit is the embryo (an embryo either has the cell type or not);
#'   cells-per-embryo feeds the per-pseudobulk variance, not the replicate count, and
#'   a higher bar would wrongly drop cell types that are present across many embryos
#'   but sparse per embryo (common in shallow captures). Matches the within-state DEG,
#'   which fits on any embryo with cells (`min_cells_per_pseudobulk = NULL`).
#' @return tibble(cell_group, n_pert_pb, n_ctrl_pb, n_eff_pb, n_pert_cells, n_ctrl_cells).
#' @export
efdr_perturbation_support <- function(cds,
                                      sample_group = "embryo_ID",
                                      cell_group = "cell_type",
                                      control_ids = c("ctrl-inj"),
                                      perturbation_col = "perturbation") {
  cd <- SummarizedExperiment::colData(cds)
  efdr_support_from_coldata(
    data.frame(emb  = as.character(cd[[sample_group]]),
               pert = as.character(cd[[perturbation_col]]),
               ct   = as.character(cd[[cell_group]]),
               stringsAsFactors = FALSE),
    sample_group = "emb", cell_group = "ct",
    control_ids = control_ids, perturbation_col = "pert")
}

#' Per-cell-type perturbation-arm support, from a plain coldata table.
#'
#' The single source of truth for every support quantity the empirical-FDR model needs,
#' computed from a (embryo, perturbation, cell_type) table so it can be driven from either a
#' cell_data_set's colData ([efdr_perturbation_support()]) or a lightweight coldata TSV (the
#' mcclintock efdr stage) without duplicating the definitions across repos:
#'   - n_pert_pb   : perturbation embryos with the cell type (the gate's replicate count).
#'   - n_ctrl_pb   : control embryos with the cell type.
#'   - n_eff_pb    : cell-weighted effective perturbation replicates, sum min(1, cells/C_FULL)
#'                   -- an embryo is a full replicate only once it carries `.EFDR_C_FULL`
#'                   cells; drives the degrees-of-freedom correction.
#'   - n_pert_cells / n_ctrl_cells : total cells per arm, feeding the theoretical SE floor.
#' @param coldata data.frame/table with embryo, perturbation and cell-type columns.
#' @param sample_group,cell_group,control_ids,perturbation_col column names / control labels.
#' @export
efdr_support_from_coldata <- function(coldata,
                                      sample_group = "embryo_ID",
                                      cell_group = "cell_type",
                                      control_ids = c("ctrl-inj"),
                                      perturbation_col = "perturbation") {
  df <- tibble::tibble(ct = as.character(coldata[[cell_group]]),
                       emb = as.character(coldata[[sample_group]]),
                       is_ctrl = as.character(coldata[[perturbation_col]]) %in% control_ids)
  df %>%
    dplyr::count(.data$ct, .data$emb, .data$is_ctrl, name = "n") %>%
    dplyr::group_by(.data$ct) %>%
    dplyr::summarise(
      n_pert_pb    = dplyr::n_distinct(.data$emb[!.data$is_ctrl]),
      n_ctrl_pb    = dplyr::n_distinct(.data$emb[.data$is_ctrl]),
      n_eff_pb     = sum(pmin(1, .data$n[!.data$is_ctrl] / .EFDR_C_FULL)),
      n_pert_cells = sum(.data$n[!.data$is_ctrl]),
      n_ctrl_cells = sum(.data$n[.data$is_ctrl]),
      .groups = "drop") %>%
    dplyr::rename(cell_group = "ct")
}

#' Train the empirical-FDR null model from control-split null draws.
#'
#' Models the null upper tail of |z| as a LOCAL-EMPIRICAL surface over **expression
#' and the thin-arm cell count**, per direction. Each grid cell's tail quantiles are
#' estimated from the null draws in a local window around it (widened adaptively until
#' `min_n` draws are in; still-empty cells filled from the nearest evaluated cell;
#' quantiles made monotone in tau by cummax). The two axes:
#'   - **expression**: the dispersion mis-pricing that inflates |z| worsens as
#'     expression -> 0, so the tail stays heavy in the sparse extreme-low region
#'     rather than drooping back toward zero.
#'   - **thin-arm cell count**: a thin arm hits exact/near-zero counts which, times
#'     the trend-dispersion-shrunk SE, manufactures large |z| under no real effect.
#'     This is the axis that separates a real depletion (huge |z|, deep arm) from a
#'     thin-arm sampling artifact -- the previous %embryos/log-ratio surface could
#'     not, because it never conditioned on the actual arm size.
#' A local-empirical estimate is used rather than a global shape-constrained smooth
#' (an earlier scam `bs="mpd"` surface), which under-fit the low-expression/thin-arm
#' corner by borrowing from lighter, better-sampled neighbours.
#' Draws are POOLED across the sampling grid: the grid exists only to span the
#' arm-size axis, which is then read directly off `n_pert_cells`. Direction is kept
#' separate. The thin arm in a control-split null is always the pseudo-KO
#' ("NULLPERT") minority arm, so its cell count (`n_pert_cells`) is the covariate;
#' `dn` = the gene is lower in that thin arm (z<0), `up` = higher.
#'
#' @param null Output of [build_empirical_null()] (gene_short_name, cell_group,
#'   log_mean_expression, z, n_pert_cells). When it has `tested`, every tail table is trained on the
#'   tested genes only (those no applied gate stops), and when it has `zero_count_z`, only on genes with
#'   counts in both groups: the genes a real contrast reads the tables for. Genes with no counts in one
#'   group are scored against the zero-count null instead (see Value).
#' @param detection Unused (kept for back-compat with callers).
#' @param taus Quantile levels (tail-concentrated) the surface is evaluated at.
#' @param egrid,lcgrid Expression and log10(thin-arm cells + 1) grids evaluated on.
#' @param we,wc Half-widths of the local window (expression, log10-cells) the tail
#'   quantiles are estimated over; widened adaptively until `min_n` draws are in.
#' @param min_n Minimum null draws required in a window before its quantiles are used.
#' @param by_embryos Also train one table per embryo knot (`.EFDR_EMBRYO_KNOTS`), each on the null
#'   genes whose relabelled group has within `.EFDR_EMBRYO_BAND`-fold of that many embryos in the
#'   cell type (`n_pert_pb`); a knot with fewer than `.EFDR_MIN_KNOT_ROWS` such genes, or without both
#'   directions, gets none. A contrast reads the table of the nearest knot to the embryos in its
#'   thinner group (see [annotate_empirical_fdr_model()]). Needs `n_pert_pb` in `null`.
#' @param tail_curve Continue each embryo-matched table below its 0.001 floor with a generalised Pareto
#'   tail (see `.EFDR_CURVE_TAU_U`); stored as `curve` on each knot's model.
#' @return An `efdr_model`: per-direction 2-D tail surfaces on (egrid x lcgrid) pooled over every
#'   split (`surf`); `statistic`, the DEG statistic the null was built on (its `statistic` attribute; a null
#'   without one predates the choice and was built on the shrunken statistic); plus, when the null carries what they need, `by_embryos` (`knots` and one
#'   model per knot, each with its tail `curve`) and `zero_count_null` (the tested null genes with no
#'   counts in one group: `z` = their likelihood-ratio z, `thin_empty` = whether the empty group is the
#'   thinner one by cells, `n_pert_pb`).
#' @export
train_efdr_model <- function(null, detection = NULL, taus = .EFDR_TAUS,
                             egrid = .EFDR_EGRID, lcgrid = .EFDR_LCGRID,
                             we = 0.75, wc = 0.4, min_n = 40L, max_we = 2.5,
                             by_embryos = TRUE, tail_curve = TRUE) {
  # A null with thinned copies pools fake knockouts of every depth; one table over all of them prices no depth
  # right. train_efdr_model_by_depth() trains it one depth bin at a time (and marks each bin's rows).
  if ("thin_level" %in% names(null) && any(null$thin_level < 1, na.rm = TRUE) &&
      is.null(attr(null, "efdr_depth_bin")))
    stop("train_efdr_model: this null has thinned copies; train it with train_efdr_model_by_depth()")
  # A gene an applied gate stops (`tested` FALSE) is never scored in a real contrast, so it must not shape the
  # tail tables a real contrast is read against; gated genes carry far heavier |z| tails than tested ones.
  # A null without `tested` (built before the gates were recorded on it) trains on every row, as before.
  tested <- if ("tested" %in% names(null)) null$tested %in% TRUE else rep(TRUE, nrow(null))
  # A gene with no counts in one group is priced by the zero-count null (below), not by these tables, so it
  # is left out of them too. A null without `zero_count_z` keeps every row, as before.
  zero <- if ("zero_count_z" %in% names(null)) is.finite(null$zero_count_z) else rep(FALSE, nrow(null))
  nt <- null[tested & !zero, , drop = FALSE]
  model <- .efdr_train_surface(nt, taus = taus, egrid = egrid, lcgrid = lcgrid,
                               we = we, wc = wc, min_n = min_n, max_we = max_we)
  model$statistic <- if (is.null(attr(null, "statistic"))) "shrunken" else attr(null, "statistic")
  if (by_embryos && "n_pert_pb" %in% names(null)) {
    zt <- nt[is.finite(nt$z), , drop = FALSE]              # the rows the tail tables are trained on
    np <- zt$n_pert_pb
    xi <- if (tail_curve) .efdr_curve_shape(nt) else NULL   # tail shape, pooled over the whole null
    knots <- list()
    for (k in .EFDR_EMBRYO_KNOTS) {
      sub <- zt[!is.na(np) & np >= k / .EFDR_EMBRYO_BAND & np <= k * .EFDR_EMBRYO_BAND, , drop = FALSE]
      if (nrow(sub) < .EFDR_MIN_KNOT_ROWS) next
      m <- .efdr_train_surface(sub, taus = taus, egrid = egrid, lcgrid = lcgrid,
                               we = we, wc = wc, min_n = min_n, max_we = max_we)
      if (is.null(m$surf$dn) || is.null(m$surf$up)) next
      if (tail_curve) m$curve <- .efdr_curve_windows(m, sub, xi, we = we, wc = wc, max_we = max_we)
      knots[[as.character(k)]] <- m
    }
    if (length(knots)) model$by_embryos <- list(knots = as.numeric(names(knots)), models = unname(knots))
  }
  zc <- .efdr_zero_count_null(null, tested)
  if (!is.null(zc)) model$zero_count_null <- zc
  ce <- .efdr_controls_empty_max(null, tested)
  if (!is.null(ce)) model$controls_empty_max <- ce
  model
}

# The largest share, over the null's tests (one fake knockout's cell type, in one copy), of tested genes with
# counts in the fake knockout and none in the controls (zero_count_z > 0). The controls_lack_expression gate
# stops a real test whose share is larger. NULL when the null lacks the columns or has no test.
.efdr_controls_empty_max <- function(null, tested) {
  if (!all(c("zero_count_z", "cell_group") %in% names(null)) || !any(tested)) return(NULL)
  key <- intersect(c("split_rep", "log_ratio", "thin_copy", "cell_group"), names(null))
  ce <- tested & is.finite(null$zero_count_z) & null$zero_count_z > 0
  g <- dplyr::group_indices(dplyr::group_by(as.data.frame(null)[, key, drop = FALSE], dplyr::across(dplyr::all_of(key))))
  n <- tabulate(g[tested], nbins = max(g)); k <- tabulate(g[ce], nbins = max(g))
  if (!any(n > 0)) return(NULL)
  max(k[n > 0] / n[n > 0])
}

# The zero-count null: the tested null genes with no counts in one group (see train_efdr_model). NULL when the
# null lacks the columns or has none.
.efdr_zero_count_null <- function(null, tested) {
  if (!all(c("zero_count_z", "n_pert_pb", "n_ctrl_cells", "n_pert_cells") %in% names(null))) return(NULL)
  keep <- tested & is.finite(null$zero_count_z)
  if (!any(keep)) return(NULL)
  thin_is_ko <- null$n_pert_cells[keep] <= null$n_ctrl_cells[keep]
  zz <- null$zero_count_z[keep]
  data.frame(z = abs(zz),
             thin_empty = (zz < 0 & thin_is_ko) | (zz > 0 & !thin_is_ko),
             n_pert_pb = null$n_pert_pb[keep])
}

#' Train the empirical-FDR null model one depth bin at a time
#'
#' For a null built with thinned copies (`build_empirical_null(thin_copies = )`). Each null gene falls in the
#' depth bin of its cell type in its copy (see [efdr_depth_bin()]); one model is trained per bin with
#' [train_efdr_model()], on every copy, as drawn or thinned, that falls in it. A bin with fewer than
#' `min_tested` tested null genes reads the tables of the next bin toward full depth; the full-depth bin
#' ("1") is always trained. The zero-count null is taken from the copies as drawn only, and shared by every
#' bin. [annotate_empirical_fdr_model()] then prices each cell type of a contrast with the model of its depth
#' bin.
#'
#' @param null Output of [build_empirical_null()] with `thin_copies` > 0 (columns `depth` and `thin_level`).
#' @param min_tested Tested null genes a bin needs to be trained on its own.
#' @param ... Passed to [train_efdr_model()].
#' @return An `efdr_model` with `statistic`, `zero_count_null`, `thin_copies`, and `by_depth`: `bins` (the
#'   depth bins, deepest depletion first), `models` (one trained model per bin that had enough null genes,
#'   named by bin), `reads` (for every bin, the bin whose model prices it), `n_tested` (tested null genes per
#'   bin) and `min_tested`.
#' @export
train_efdr_model_by_depth <- function(null, min_tested = .EFDR_DEPTH_MIN_TESTED, ...) {
  if (!all(c("depth", "thin_level") %in% names(null)))
    stop("train_efdr_model_by_depth: the null has no depth / thin_level; build it with thin_copies > 0")
  stat <- if (is.null(attr(null, "statistic"))) "shrunken" else attr(null, "statistic")
  bins <- .EFDR_DEPTH_BINS
  bin <- efdr_depth_bin(null$depth)
  tested <- if ("tested" %in% names(null)) null$tested %in% TRUE else rep(TRUE, nrow(null))
  n_tested <- vapply(bins, function(b) sum(tested & bin == b), 0L)
  models <- list()
  for (b in bins) {
    if (n_tested[[b]] < min_tested && b != "1") next
    x <- null[bin == b, , drop = FALSE]
    attr(x, "statistic") <- stat; attr(x, "efdr_depth_bin") <- b
    models[[b]] <- train_efdr_model(x, ...)
  }
  reads <- stats::setNames(rep(NA_character_, length(bins)), bins)
  for (i in rev(seq_along(bins)))
    reads[[i]] <- if (!is.null(models[[bins[i]]])) bins[i] else reads[[min(length(bins), i + 1L)]]
  zc <- .efdr_zero_count_null(null[null$thin_level >= 1, , drop = FALSE], tested[null$thin_level >= 1])
  for (b in names(models)) models[[b]]$zero_count_null <- zc
  # The controls-empty maximum is taken over every copy, as drawn or thinned, and shared by every bin.
  ce <- .efdr_controls_empty_max(null, tested)
  for (b in names(models)) models[[b]]$controls_empty_max <- ce
  message(sprintf("[efdr] tables by depth: %s", paste(sprintf("%s: %d tested null genes%s", bins, n_tested,
    ifelse(reads == bins, "", sprintf(" (reads %s)", reads))), collapse = "; ")))
  structure(list(statistic = stat, zero_count_null = zc, controls_empty_max = ce, thin_copies = attr(null, "thin_copies"),
                 by_depth = list(bins = bins, models = models, reads = reads, n_tested = n_tested,
                                 min_tested = min_tested)),
            class = "efdr_model")
}

# The pooled tail surface train_efdr_model has always fitted (one per direction).
.efdr_train_surface <- function(null, taus = .EFDR_TAUS, egrid = .EFDR_EGRID, lcgrid = .EFDR_LCGRID,
                                we = 0.75, wc = 0.4, min_n = 40L, max_we = 2.5) {
  if (!"n_pert_cells" %in% names(null))
    stop("efdr: null lacks `n_pert_cells` (arm cell count). Rebuild with the current ",
         "build_empirical_null(), which records per-cell-type pseudo-arm cell counts.",
         call. = FALSE)
  null <- null %>%
    dplyr::filter(is.finite(.data$log_mean_expression), is.finite(.data$z),
                  is.finite(.data$n_pert_cells), .data$n_pert_cells > 0) %>%
    dplyr::mutate(dir = dplyr::if_else(.data$z < 0, "dn", "up"), a = abs(.data$z),
                  lc = log10(.data$n_pert_cells + 1))          # thin-arm size axis
  GR <- expand.grid(eb = egrid, pe = lcgrid)          # eb varies fastest; `pe` slot holds log-cells
  # aspect ratio to make grid-space "distance" comparable across the two axes when NN-filling.
  asp <- diff(range(egrid)) / max(diff(range(lcgrid)), 1e-6)
  surf <- list()
  for (d in c("dn", "up")) {
    sub <- null %>% dplyr::filter(.data$dir == d)
    if (nrow(sub) < 8L * min_n) { surf[[d]] <- NULL; next }   # too sparse -> caller defers to ashr
    e <- sub$log_mean_expression; l <- sub$lc; a <- sub$a
    ord <- order(e); e <- e[ord]; l <- l[ord]; a <- a[ord]    # sort by expr for fast window slicing
    # LOCAL EMPIRICAL tail on the grid (a kNN baked to a lookup). The scam monotone-smooth
    # under-fit the (low-expression, thin-arm) corner where the artifacts live -- borrowing
    # from lighter neighbours -- so estimate each grid cell from its own local window instead.
    Q <- matrix(NA_real_, nrow(GR), length(taus))
    for (r in seq_len(nrow(GR))) {
      eb <- GR$eb[r]; pe <- GR$pe[r]; ww <- we; wl <- wc; keep <- integer(0)
      repeat {
        lo <- findInterval(eb - ww, e) + 1L; hi <- findInterval(eb + ww, e)
        if (hi >= lo) { j <- lo:hi; keep <- j[abs(l[j] - pe) <= wl] }
        if (length(keep) >= min_n || ww >= max_we) break
        ww <- ww * 1.5; wl <- wl * 1.5
      }
      if (length(keep) >= 30L) Q[r, ] <- stats::quantile(a[keep], taus, names = FALSE)
    }
    # fill any still-empty grid cell from the nearest evaluated cell (grid-space NN), so the
    # extreme corners are covered rather than left to caller-side extrapolation.
    miss <- which(is.na(Q[, 1])); have <- which(!is.na(Q[, 1]))
    if (length(miss) && length(have)) for (m in miss) {
      dd <- (GR$eb[have] - GR$eb[m])^2 + ((GR$pe[have] - GR$pe[m]) * asp)^2
      Q[m, ] <- Q[have[which.min(dd)], ]
    }
    Q <- t(apply(Q, 1, cummax))                        # monotone in tau within each grid cell
    surf[[d]] <- Q
  }
  structure(list(surf = surf, taus = taus, egrid = egrid, pegrid = lcgrid),
            class = "efdr_model")
}

# Null rows as the tail tables see them: direction, |z| and log10(thin-arm cells + 1).
.efdr_null_dir <- function(null) {
  ok <- is.finite(null$log_mean_expression) & is.finite(null$z) & is.finite(null$n_pert_cells) & null$n_pert_cells > 0
  data.frame(e = null$log_mean_expression[ok], dir = ifelse(null$z[ok] < 0, "dn", "up"),
             a = abs(null$z[ok]), lc = log10(null$n_pert_cells[ok] + 1))
}

# Maximum-likelihood generalised Pareto fit (threshold 0) to positive excesses `x`; returns the shape.
# The negative log-likelihood, start values (scale = mean(x), shape = 0) and optimiser (BFGS) are those of
# evd::fpot, which the evaluation used.
.efdr_gpd_shape <- function(x) {
  eps <- .Machine$double.eps^0.3
  nll <- function(par) {
    sc <- par[1]; sh <- par[2]
    if (sc <= 0) return(1e6)
    y <- x / sc
    if (abs(sh) <= eps) return(-sum(log(1 / sc) - y))
    w <- 1 + sh * y
    if (any(w <= 0)) return(1e6)
    -sum(log(1 / sc) - (1 / sh + 1) * log(w))
  }
  stats::optim(c(mean(x), 0), nll, method = "BFGS")$par[2]
}

# Tail shape xi per direction, pooled over the null: non-overlapping blocks (expression 0.5 wide x log10
# cells 0.3 wide) with at least `min_block` draws; each block's excesses over its own 0.9 quantile divided by
# their mean, pooled, GPD fitted by maximum likelihood, xi held in [0, 0.9]; 0 when under 200 excesses.
.efdr_curve_shape <- function(null, tau_u = .EFDR_CURVE_TAU_U, min_block = 100L) {
  n <- .efdr_null_dir(null)
  blk <- paste(floor(n$e / 0.5), floor(n$lc / 0.3))
  vapply(c(dn = "dn", up = "up"), function(d) {
    s <- n$dir == d
    x <- unlist(lapply(split(n$a[s], blk[s]), function(aa) {
      if (length(aa) < min_block) return(NULL)
      u <- stats::quantile(aa, tau_u, names = FALSE); ex <- aa[aa > u] - u
      if (length(ex) < 5 || mean(ex) <= 0) return(NULL)
      ex / mean(ex)
    }))
    if (length(x) < 200) return(0)
    min(max(.efdr_gpd_shape(x), 0), 0.9)
  }, numeric(1))
}

# The tail curve of one embryo-matched table `m`, trained on its own null rows `null`: per direction and grid
# cell, the 0.9 quantile u and GPD scale sigma of a window around the cell (the table's window rule, widened
# 1.25-fold at a time until it holds `.EFDR_CURVE_MIN_N` draws or reaches 4 x max_we). A window with fewer
# than 30 draws gets no curve (sigma NA).
.efdr_curve_windows <- function(m, null, xi, we = 0.75, wc = 0.4, max_we = 2.5,
                                tau_u = .EFDR_CURVE_TAU_U, min_n = .EFDR_CURVE_MIN_N) {
  n <- .efdr_null_dir(null)
  GR <- expand.grid(eb = m$egrid, pe = m$pegrid)
  out <- list(xi = xi, mass = 1 - tau_u)
  for (d in c("dn", "up")) {
    s <- n[n$dir == d, , drop = FALSE]; s <- s[order(s$e), , drop = FALSE]
    e <- s$e; l <- s$lc; a <- s$a
    U <- matrix(NA_real_, nrow(GR), 2, dimnames = list(NULL, c("u", "sigma")))
    for (r in seq_len(nrow(GR))) {
      eb <- GR$eb[r]; pe <- GR$pe[r]; ww <- we; wl <- wc; keep <- integer(0)
      repeat {
        lo <- findInterval(eb - ww, e) + 1L; hi <- findInterval(eb + ww, e)
        if (hi >= lo) { j <- lo:hi; keep <- j[abs(l[j] - pe) <= wl] }
        if (length(keep) >= min_n || ww >= 4 * max_we) break
        ww <- ww * 1.25; wl <- wl * 1.25
      }
      if (length(keep) < 30L) next
      aa <- a[keep]; u <- stats::quantile(aa, tau_u, names = FALSE); ex <- aa[aa > u] - u
      U[r, ] <- c(u, if (length(ex)) mean(ex) * (1 - xi[[d]]) else NA_real_)
    }
    out[[d]] <- U
  }
  out
}

# Tail p past a table's top quantile from its curve `cv` (direction `d`): min(0.001, 0.1 * S(|z|)), S the GPD
# survival function above u. `ri` grid rows, `a` |z|, `qn` the table's top quantile there. Rows the curve
# cannot price (no scale, or |z| not past both the top quantile and u) keep the table's floor.
.efdr_curve_p <- function(cv, d, ri, a, qn, floor_p) {
  u <- cv[[d]][ri, "u"]; sg <- cv[[d]][ri, "sigma"]; xi <- cv$xi[[d]]
  S <- if (xi > 1e-8) (1 + xi * pmax(a - u, 0) / sg)^(-1 / xi) else exp(-pmax(a - u, 0) / sg)
  p <- pmin(floor_p, cv$mass * S)
  p[!is.finite(sg) | sg <= 0 | a <= qn | a <= u] <- floor_p
  p
}

# right-tail probability of |z| = `a` at (expression `e`, arm-size `pe`) against a
# 2-D tail surface. NA where the surface is absent (too-sparse stratum) or pe is
# missing -> caller defers to the ordinary test. With a tail curve `cv` (and its direction `d`), a |z| past
# the top quantile is priced by the curve instead of the table's floor (see .efdr_curve_p).
.efdr_tail_2d <- function(Q, taus, egrid, pegrid, e, pe, a, cv = NULL, d = NULL) {
  if (is.null(Q)) return(rep(NA_real_, length(a)))
  ne <- length(egrid); nt <- length(taus)
  ie <- pmin(pmax(findInterval(e, egrid), 1L), ne)
  ip <- pmin(pmax(findInterval(pe, pegrid), 1L), length(pegrid))
  ri <- (ip - 1L) * ne + ie                            # row in GR (eb fastest)
  p <- vapply(seq_along(a), function(k) {
    if (is.na(ri[k]) || is.na(a[k])) return(NA_real_)
    qi <- Q[ri[k], ]; ak <- a[k]
    if (ak <= qi[1])  return(1 - taus[1] * 0.5)
    if (ak >= qi[nt]) return(1 - taus[nt])
    j <- max(which(qi <= ak))
    1 - (taus[j] + (ak - qi[j]) / (qi[j + 1] - qi[j]) * (taus[j + 1] - taus[j]))
  }, numeric(1))
  if (!is.null(cv) && !is.null(cv[[d]])) {
    f <- which(!is.na(p) & a > Q[cbind(ri, nt)])
    if (length(f)) p[f] <- .efdr_curve_p(cv, d, ri[f], a[f], Q[cbind(ri[f], nt)], 1 - taus[nt])
  }
  p
}

# Nearest knot (log scale) to each contrast's embryo count, among the knots that have a table. NA stays NA.
.efdr_nearest_knot <- function(knots, emb) {
  out <- rep(NA_real_, length(emb))
  ok <- which(!is.na(emb))
  if (length(ok) && length(knots))
    out[ok] <- knots[vapply(emb[ok], function(x) which.min(abs(log(knots) - log(max(x, 1)))), 1L)]
  out
}

# Tail p from the embryo-matched tables: each row reads the table of the nearest knot to `emb`, the
# embryos in its thinner group, continued past the table's top quantile by the knot's tail curve if it has one. `dir` is "dn"/"up" relative to the thinner group, `lc` log10(thin cells + 1).
.efdr_tail_by_embryos <- function(by_embryos, emb, e, lc, a, dir) {
  p <- rep(NA_real_, length(a))
  kn <- .efdr_nearest_knot(by_embryos$knots, emb)
  for (k in unique(stats::na.omit(kn))) {
    m <- by_embryos$models[[match(k, by_embryos$knots)]]
    for (d in c("dn", "up")) {
      ix <- which(kn == k & dir == d)
      if (length(ix)) p[ix] <- .efdr_tail_2d(m$surf[[d]], m$taus, m$egrid, m$pegrid, e[ix], lc[ix], a[ix],
                                             cv = m$curve, d = d)
    }
  }
  p
}

# Tail p for genes with no counts in one group: among the tested null genes with no counts in one group,
# the same group empty (the thinner one by cells, or not) and a like number of embryos (the nearest knot
# with at least .EFDR_MIN_ZERO_COUNT_NULL of them), the share whose likelihood-ratio z is at least as
# large, counted as (1 + exceedances) / (1 + null genes). NA where no knot has enough.
.efdr_zero_count_tail <- function(zero_count_null, z, thin_empty, emb, min_n = .EFDR_MIN_ZERO_COUNT_NULL) {
  p <- rep(NA_real_, length(z))
  O <- zero_count_null
  for (d in c(TRUE, FALSE)) {
    Od <- O[O$thin_empty == d & is.finite(O$z) & !is.na(O$n_pert_pb), , drop = FALSE]
    in_band <- function(k) Od$n_pert_pb >= k / .EFDR_EMBRYO_BAND & Od$n_pert_pb <= k * .EFDR_EMBRYO_BAND
    kn <- .EFDR_EMBRYO_KNOTS[vapply(.EFDR_EMBRYO_KNOTS, function(k) sum(in_band(k)) >= min_n, TRUE)]
    ix <- which(thin_empty == d & is.finite(z) & !is.na(emb))
    if (!length(kn) || !length(ix)) next
    kk <- .efdr_nearest_knot(kn, emb[ix])
    for (k in unique(kk)) {
      zz <- sort(Od$z[in_band(k)])
      j <- ix[kk == k]
      p[j] <- (1 + length(zz) - findInterval(z[j] - 1e-9, zz)) / (1 + length(zz))
    }
  }
  p
}

#' ashr's s-value from local false sign rates
#'
#' For each gene, the mean lfsr of all genes with an lfsr no larger than its own: the estimated false sign
#' rate among the genes called at that lfsr (Stephens 2017, Biostatistics; ashr's `qval.from.lfdr`). It is
#' the ashr side of `empirical_fdr`. Benjamini-Hochberg on lfsr, which it replaces, treated each gene's
#' local rate as a p-value and adjusted it again for the number of genes, which passed almost nothing.
#' `NA` stays `NA`.
#'
#' @param lfsr Numeric vector of local false sign rates.
#' @return Numeric vector of s-values, same length and order.
#' @keywords internal
.efdr_svalue <- function(lfsr) {
  out <- rep(NA_real_, length(lfsr))
  ok <- which(!is.na(lfsr))
  o <- ok[order(lfsr[ok])]
  out[o] <- cumsum(lfsr[o]) / seq_along(o)
  out
}

#' Apply a multiple-testing adjustment to the tested genes only.
#'
#' Gated genes are not tests: they can never be called, so they must not enter BH's count or the s-value.
#' `adjust` is applied to `x[tested]`; untested entries get 1.
#'
#' @param x Numeric vector (lfsr or p-values) for one cell type.
#' @param tested Logical vector, same length: TRUE for genes no applied gate stopped.
#' @param adjust Function mapping a numeric vector to adjusted values of the same length.
#' @return Numeric vector, same length and order as `x`.
#' @keywords internal
.efdr_over_tested <- function(x, tested, adjust) {
  out <- rep(1, length(x))
  if (any(tested)) out[tested] <- adjust(x[tested])
  out
}

#' Annotate a DEG table with per-gene empirical p and FDR.
#'
#' @param model An `efdr_model` from [train_efdr_model()].
#' @param deg_tbl DEG table with `gene_short_name`, `cell_group`,
#'   `log_mean_expression`, and either `z` or the columns `statistic` is formed from
#'   (`perturb_to_ctrl_raw_lfc` + `perturb_to_ctrl_raw_lfc_se`, or `perturb_to_ctrl_shrunken_lfc` +
#'   `perturb_to_ctrl_shrunken_lfc_se`).
#' @param arm_cells Per-cell-type arm CELL counts (data.frame with `cell_group`,
#'   `n_ctrl_cells`, `n_pert_cells`). Supplies the arm-size covariate the tail is
#'   conditioned on. Genes in cell types with no match fall back to ashr only.
#' @param counts Per-(gene, cell_type) arm UMI totals (`id`/`gene_short_name`,
#'   `cell_group`, `K_ctrl`, `K_pert`) for the gene-absent and control-absent gates.
#' @param support Per-cell-type embryo counts (`cell_group`, `n_pert_pb`) for the
#'   <2-pseudobulk gate.
#' @param detection Deprecated / unused (the %embryos covariate is retired).
#' @param log_ratio Deprecated / ignored (the tail is conditioned on the actual
#'   per-cell-type arm cell count, not a single global sampling ratio).
#' @param gates Character vector of the uncallability gates to APPLY, from
#'   `.EFDR_GATES`. Defaults to `.EFDR_DEFAULT_GATES` = `too_few_embryos`,
#'   `not_replicated`, `too_few_cells`, `no_shared_batch_umis` (fires only on a table from a fit
#'   with a collection batch term, which carries `n_shared_batches`, `umi_pert_shared` and
#'   `umi_ctrl_shared`) and `controls_lack_expression` (stops a whole cell type test whose share of tested
#'   genes counted in the knockout and absent from the controls exceeds every test of the null,
#'   `model$controls_empty_max`; needs `zero_count_z`). The previous policy's other five gates
#'   (`not_detected_anywhere`, `gain_from_zero`, `gain_no_counts`,
#'   `loss_from_trace`, and `flat_cell_floor`, the retired per-experiment cell
#'   floor K) are off by default because each is subsumed; pass them explicitly
#'   to reproduce that policy for back-comparison. Gates not listed are still
#'   computed and counted in the `efdr_stats` attribute -- they just stop pinning
#'   `empirical_p` to 1, so those calls fall back to the two statistical floors
#'   (`max(p_ashr, p_tail)`). Unknown names error rather than silently no-op.
#' @param min_replicate_embryos Distinct embryos that must detect the gene in at
#'   least one arm for the `not_replicated` gate to pass it (default
#'   `.EFDR_MIN_REP_EMB` = 2). Needs `counts` to carry `n_emb_ctrl` / `n_emb_pert`
#'   (produced by `.efdr_arm_counts`); without them nothing is gated on this axis.
#' @param group_col Column the FDR is computed within (default `cell_group`).
#' @param fdr_rule How `empirical_p` and `empirical_fdr` are formed. `"tail"` (default): the tail p alone,
#'   Benjamini-Hochberg within `group_col` over the tested genes; a gene with no defined statistic
#'   (non-finite z, or standard error not positive) or no tail p is not callable (p = 1).
#' @param statistic The DEG statistic z the tail tables price: "unshrunken" (`raw_lfc / raw_lfc_se`) or
#'   "shrunken" (`shrunken_lfc / shrunken_lfc_se`). `NULL` (default): the one the model's null was built on
#'   (`model$statistic`; a model without it is "shrunken"). Naming a different one is an error, since the
#'   tables would price a statistic they were not trained on. `"both"`: the
#'   previous rule, which also required ashr's s-value (see Details).
#' @param depth For a model trained by depth ([train_efdr_model_by_depth()]), required: each cell type's
#'   depth in this contrast, a data.frame with `cell_group` and `depth` (see [efdr_depth()]). Each cell type's
#'   genes are priced with the model of its depth bin; a cell type with no depth reads full depth. Every
#'   `group_col` group must fall in one bin, so BH within it is unchanged. Given with any other model, an
#'   error.
#' @return `deg_tbl` with added `empirical_p`, `empirical_fdr` and `statistic_undefined`; with `depth`, also
#'   `efdr_depth` and `efdr_depth_bin`, and the `efdr_stats` counts summed over the bins with
#'   `depth_bin_cell_types` (cell types priced per bin) and `depth_bin_tables` (the bin whose tables priced
#'   them).
#' @section Tail p, by embryos and for zero-count genes: When the model has embryo-matched tables
#'   (`by_embryos`, see [train_efdr_model()]), a gene's tail p is read from the table of the nearest
#'   embryo knot to the embryos in its contrast's thinner group (`n_pert_pb` or `n_ctrl_pb` from
#'   `support`; without them, the most embryos detecting any gene of the cell type in that group); the
#'   pooled table is used where that count is missing. A gene the DEG test scored from the count
#'   likelihood (a finite `zero_count_z`: no counts in exactly one group) takes its tail p from the
#'   model's `zero_count_null` instead, where one is available for its knot and direction. A knot's table
#'   that carries a tail `curve` prices a |z| past its top quantile from that curve rather than at the
#'   table's 0.001 floor; the zero-count null is never extended.
#' @details The tail null is conditioned on **expression x thin-arm cell count**
#'   (not %embryos / global ratio), so a real depletion (huge |z|, deep arm) is
#'   kept while a thin-arm sampling artifact of the same |z| is demoted. Each call
#'   is matched on `min(n_ctrl_cells, n_pert_cells)` (the thinner arm) and the sign
#'   of the effect **in that thin arm**, which generalizes to perturbation-heavy
#'   designs (where the control arm is the thin one). Under the default `fdr_rule = "tail"`,
#'   `empirical_p = p_tail` and `empirical_fdr = BH(p_tail)` within `group_col`. Under `fdr_rule = "both"`,
#'   `empirical_p = max(p_ashr, p_tail)`: the empirical step may only *demote* a call ashr made, and
#'   `empirical_fdr = max(s-value(p_ashr), BH(p_tail))` within `group_col`: ashr's s-value (the mean lfsr of
#'   every gene with an lfsr no larger, the estimated false sign rate among the genes called at that lfsr;
#'   see `.efdr_svalue()`) on the ashr side, Benjamini-Hochberg on the tail side. Both are taken over the
#'   tested genes only: a gene stopped by an applied gate is not a test, so it does not enter the s-value or
#'   BH's count, and gets 1.
#' @export
annotate_empirical_fdr_model <- function(model, deg_tbl, log_ratio = NULL, detection = NULL,
                                         support = NULL, counts = NULL, arm_cells = NULL,
                                         min_pseudobulks = .EFDR_MIN_PB,
                                         gates = .EFDR_DEFAULT_GATES,
                                         min_replicate_embryos = .EFDR_MIN_REP_EMB,
                                         group_col = "cell_group", fdr_rule = c("tail", "both"),
                                         statistic = NULL, depth = NULL) {
  if (!is.null(model$by_depth))
    return(.efdr_annotate_by_depth(model, deg_tbl, depth, log_ratio = log_ratio, detection = detection,
                                   support = support, counts = counts, arm_cells = arm_cells,
                                   min_pseudobulks = min_pseudobulks, gates = gates,
                                   min_replicate_embryos = min_replicate_embryos, group_col = group_col,
                                   fdr_rule = fdr_rule, statistic = statistic))
  if (!is.null(depth))
    stop("annotate_empirical_fdr_model: depth given, but the model has no tables by depth ",
         "(train_efdr_model_by_depth)")
  fdr_rule <- match.arg(fdr_rule)
  model_statistic <- if (is.null(model$statistic)) "shrunken" else model$statistic
  if (is.null(statistic)) statistic <- model_statistic
  statistic <- match.arg(statistic, c("unshrunken", "shrunken"))
  if (statistic != model_statistic)
    stop("annotate_empirical_fdr_model: statistic '", statistic, "' but the model's null was built on '",
         model_statistic, "'")
  stat_cols <- .efdr_statistic_cols(statistic)
  if (!"z" %in% names(deg_tbl) && !all(stat_cols %in% names(deg_tbl)))
    stop("annotate_empirical_fdr_model: the DEG table has no z and lacks ",
         paste(setdiff(stat_cols, names(deg_tbl)), collapse = ", "))
  gates <- setdiff(as.character(gates), c("", NA_character_))
  if (length(bad <- setdiff(gates, .EFDR_GATES)))
    stop("unknown gate(s): ", paste(bad, collapse = ", "),
         ". Valid: ", paste(.EFDR_GATES, collapse = ", "))
  # Gates are always COMPUTED (the diagnostics report membership either way); `on()` decides
  # whether a gate is APPLIED to empirical_p.
  on <- function(g) g %in% gates
  message(sprintf("[efdr] gates applied: %s (min_replicate_embryos=%d)",
                  paste(gates, collapse = ", "), as.integer(min_replicate_embryos)))
  # (Re)join the per-cell-type inputs, dropping any stale copies first so re-decoration
  # of an already-decorated table doesn't collide into `.x`/`.y` and silently NA a covariate.
  if (!is.null(support)) {                                # n_pert_pb -> <2-embryo gate; both -> embryo knot
    sc <- intersect(c("n_pert_pb", "n_ctrl_pb"), names(support))
    deg_tbl <- deg_tbl[, setdiff(names(deg_tbl), sc), drop = FALSE]
    deg_tbl <- dplyr::left_join(deg_tbl, support[, c("cell_group", sc)], by = "cell_group")
  }
  if (!is.null(counts)) {                                 # per-(gene, cell_type) UMI totals -> gates
    # Also drop n_expr_ctrl/n_expr_pert (the per-arm detection counts .efdr_join_counts adds
    # when `counts` carries them): re-decorating an already-arm-matched-decorated table
    # otherwise collides into n_expr_ctrl.x/.y (dplyr's duplicate-column suffixing), and
    # det_ctrl's later reference to the plain column name silently resolves to nothing.
    deg_tbl <- deg_tbl[, setdiff(names(deg_tbl), c("K_ctrl", "K_pert", "n_expr_ctrl", "n_expr_pert",
                                                   "n_emb_ctrl", "n_emb_pert")), drop = FALSE]
    deg_tbl <- .efdr_join_counts(deg_tbl, counts)         # id-keyed (falls back to summed symbol)
  }
  if (!is.null(arm_cells)) {                              # per-cell-type arm CELL counts -> tail axis
    deg_tbl <- deg_tbl[, setdiff(names(deg_tbl), c("n_ctrl_cells", "n_pert_cells")), drop = FALSE]
    deg_tbl <- dplyr::left_join(deg_tbl, arm_cells[, c("cell_group", "n_ctrl_cells", "n_pert_cells")],
                                by = "cell_group")
  }
  for (col in c("n_pert_pb", "n_ctrl_pb", "K_ctrl", "K_pert", "n_ctrl_cells", "n_pert_cells",
                "n_expr_ctrl", "n_expr_pert", "n_emb_ctrl", "n_emb_pert", "zero_count_z"))
    if (!col %in% names(deg_tbl)) deg_tbl[[col]] <- NA_real_

  out <- deg_tbl %>%
    dplyr::mutate(
      # From the statistic's columns whenever the table has them, so a table decorated before (whose z may
      # be another statistic's) is priced on the model's statistic; a bare z only when they are absent.
      z = if (all(stat_cols %in% names(.))) .data[[stat_cols[1]]] / .data[[stat_cols[2]]]
          else .data$z,
      # no finite statistic (or no positive standard error): nothing to price, so never callable
      statistic_undefined = !is.finite(.data$z) |
        (if (stat_cols[2] %in% names(.)) !(.data[[stat_cols[2]]] > 0) %in% TRUE else FALSE),
      .a = abs(.data$z),
      # thin arm = the smaller of the two arms; its cell count is the tail covariate.
      thin_arm_cells = pmin(.data$n_ctrl_cells, .data$n_pert_cells),
      .thin_is_ko = is.finite(.data$n_pert_cells) & is.finite(.data$n_ctrl_cells) &
                    .data$n_pert_cells <= .data$n_ctrl_cells,
      # direction RELATIVE TO THE THIN ARM (matches the null's convention, whose thin arm is the
      # pseudo-KO): dn = gene lower in the thin arm. For a control-heavy design thin=KO so this is
      # sign(z); for a perturbation-heavy design thin=control and it flips -- which is exactly the
      # generalization (the artifact becomes apparent GAINS when the control arm is the thin one).
      .dir = dplyr::if_else((.data$.thin_is_ko & .data$z < 0) |
                            (!.data$.thin_is_ko & .data$z > 0), "dn", "up"),
      # p_ashr: ordinary shrunken significance (demote-only baseline; empirical can only demote).
      p_ashr = if ("perturb_to_ctrl_p_value" %in% names(.)) .data$perturb_to_ctrl_p_value
               else 2 * (1 - stats::pnorm(.data$.a)))

  # empirical tail, conditioned on (expression x thin-arm cell count), per thin-arm direction.
  emp_tail <- rep(NA_real_, nrow(out))
  for (d in c("dn", "up")) {
    idx <- which(out$.dir == d & is.finite(out$thin_arm_cells) & out$thin_arm_cells > 0)
    if (!length(idx)) next
    e  <- out$log_mean_expression[idx]
    lc <- log10(out$thin_arm_cells[idx] + 1)             # arm-size axis (matches training)
    emp_tail[idx] <- .efdr_tail_2d(model$surf[[d]], model$taus, model$egrid, model$pegrid, e, lc, out$.a[idx])
  }
  # Embryos in the thinner group: which embryo-matched table, and which part of the zero-count null,
  # prices the gene. From the support table; without it, the most embryos detecting any gene of the cell
  # type in that group.
  grp_max <- function(x) { x[!is.finite(x)] <- NA; m <- stats::ave(x, out[[group_col]], FUN = function(v) if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE)); m }
  emb_pert <- dplyr::coalesce(as.numeric(out$n_pert_pb), grp_max(as.numeric(out$n_emb_pert)))
  emb_ctrl <- dplyr::coalesce(as.numeric(out$n_ctrl_pb), grp_max(as.numeric(out$n_emb_ctrl)))
  emb_thin <- ifelse(out$.thin_is_ko, emb_pert, emb_ctrl)
  n_by_embryos <- 0L; n_zero_count_tail <- 0L
  if (!is.null(model$by_embryos)) {
    idx <- which(is.finite(out$thin_arm_cells) & out$thin_arm_cells > 0 & !is.na(emb_thin))
    if (length(idx)) {
      pe <- .efdr_tail_by_embryos(model$by_embryos, emb_thin[idx], out$log_mean_expression[idx],
                                  log10(out$thin_arm_cells[idx] + 1), out$.a[idx], out$.dir[idx])
      use <- !is.na(pe)
      emp_tail[idx[use]] <- pe[use]
      n_by_embryos <- sum(use)
    }
  }
  # A gene with no counts in one group was scored from the count likelihood; its tail p comes from the
  # control splits' own zero-count genes, on the same likelihood-ratio z.
  if (!is.null(model$zero_count_null)) {
    zc <- as.numeric(out$zero_count_z)
    idx <- which(is.finite(zc))
    if (length(idx)) {
      thin_empty <- (zc[idx] < 0 & out$.thin_is_ko[idx]) | (zc[idx] > 0 & !out$.thin_is_ko[idx])
      p0 <- .efdr_zero_count_tail(model$zero_count_null, abs(zc[idx]), thin_empty, emb_thin[idx])
      use <- !is.na(p0)
      emp_tail[idx[use]] <- p0[use]
      n_zero_count_tail <- sum(use)
    }
  }
  out$p_tail <- pmin(pmax(emp_tail, 0), 1)               # thin-arm sampling-artifact floor
  # empirical_p. The default rule ("tail") is the tail p alone: the null already prices the shrunken
  # statistic, so ashr's own p adds nothing but lost calls; a gene with no tail p or no defined statistic
  # gets 1. The previous rule ("both") is the max of the two demote-only floors, ashr (ordinary
  # significance) and tail, a missing tail dropping out of the max.
  out$empirical_p <- if (fdr_rule == "tail")
    ifelse(out$statistic_undefined | is.na(out$p_tail), 1, out$p_tail)
  else pmax(out$p_ashr, dplyr::coalesce(out$p_tail, 0))

  # REPLICABILITY (not_replicated): the gene must have been seen in at least
  # `min_replicate_embryos` distinct embryos of AT LEAST ONE arm. At ~500 UMI/cell most genes
  # are absent from any given cell, so catching the same gene in two separate specimens of one
  # arm and none of the other is not a coincidence the sampling produces easily -- which is
  # exactly what the arm-matched null prices, and why this is a better instrument than the
  # absolute zero-UMI rules it replaces. Direction-agnostic and arm-agnostic on purpose: it
  # asks "is this gene really measured in this cell type at all", not "which way did it move".
  # NA counts (no `counts` input) -> not gated, matching every other count-driven gate.
  gh <- .efdr_gate_hits(out, min_pseudobulks = min_pseudobulks, min_replicate_embryos = min_replicate_embryos)
  out$max_emb_det <- gh$values$max_emb_det
  # WHY a call was pinned, recorded alongside WHETHER it was. Until now a gated
  # call and a tested-and-clearly-null call were both empirical_p == 1 in the
  # published table, so "we could not call this gene here" and "we tested this
  # gene here and it was null" were literally the same number. Only aggregate
  # counts survived, in the efdr_stats attribute.
  #
  # This records the reason and changes nothing else: empirical_p, empirical_fdr
  # and every gate's behaviour are untouched, and a gate that is off records
  # nothing. NA means the row was not gated.
  #
  # Several gates can fire on one row, so reasons accumulate in evaluation order,
  # ";"-separated. Note that expected_detections already tells you about the
  # count-driven gates; it is the others -- not_replicated above all -- that are
  # otherwise invisible, because a row can pass every count test and still be
  # pinned.
  out$gate_reason <- NA_character_
  note_gate <- function(reason, hit, label) {
    hit <- hit & !is.na(hit)
    ifelse(hit, ifelse(is.na(reason), label, paste(reason, label, sep = ";")), reason)
  }

  not_replicated_gate <- gh$hits$not_replicated
  if (on("not_replicated")) out$empirical_p[not_replicated_gate] <- 1
  if (on("not_replicated")) out$gate_reason <- note_gate(out$gate_reason, not_replicated_gate, "not_replicated")
  # Gate 1 (<2 perturbation embryos): no valid two-group contrast; calls uncallable.
  gate <- gh$hits$too_few_embryos
  if (on("too_few_embryos")) out$empirical_p[gate] <- 1
  if (on("too_few_embryos")) out$gate_reason <- note_gate(out$gate_reason, gate, "too_few_embryos")
  # Gate 2 (gene absent from the cell type): ~zero UMIs in BOTH arms -> not expressed here at all;
  # any |z| is pure shrinkage noise no floor can price. Gate only when the LARGER arm is empty
  # (max(K)), so a deep control arm with an empty perturbation arm = genuine COMPLETE DEPLETION is
  # KEPT. Not an expression floor: "the gene has no counts in either arm of this cell type".
  absent_gate <- gh$hits$not_detected_anywhere
  if (on("not_detected_anywhere")) out$empirical_p[absent_gate] <- 1
  if (on("not_detected_anywhere")) out$gate_reason <- note_gate(out$gate_reason, absent_gate, "not_detected_anywhere")
  # Gate 3 (control-absent UP-call): the mirror of the gene-absent gate for gains. An UP call
  # (higher in perturbation) whose CONTROL arm carries ~zero UMIs is an "increase" over a baseline
  # we never detected -- uncallable, and the control-split null cannot price it (control-vs-control
  # is 0 in both arms). A DOWN call with an empty perturbation arm is the opposite case (a real
  # depletion) and is NOT gated. Directional on the control (reference) arm.
  up_absent_gate <- gh$hits$gain_from_zero
  if (on("gain_from_zero")) out$empirical_p[up_absent_gate] <- 1
  if (on("gain_from_zero")) out$gate_reason <- note_gate(out$gate_reason, up_absent_gate, "gain_from_zero")
  # Gate 3c (empty-gaining-arm UP-call): an UP call (higher in perturbation) whose PERTURBATION
  # (gaining) arm carries ~zero UMIs cannot be a real gain -- the gene is absent from the very arm
  # it is called up in, so the shrunken-LFC sign is noise (a near-zero control arm plus size-factor
  # shrinkage can emit z>0 with K_pert=0). This is the true up-mirror of the low-source-detection
  # LOSS gate on the GAINING side, and the counterpart of the gene-absent gate: gate 2 keeps a gene
  # present in EITHER arm (max(K)), which lets a K_pert=0 up-call survive on its control counts, so
  # this gate closes that hole on the up side. Deliberately a ZERO-count floor, not the 2% detection
  # floor used for losses: real GAINS can be sparse (phox2a is real at 0.7% perturbation detection,
  # K_pert>0), so only a truly empty gaining arm is gated. Directional on the perturbation arm.
  up_empty_gain_gate <- gh$hits$gain_no_counts
  if (on("gain_no_counts")) out$empirical_p[up_empty_gain_gate] <- 1
  if (on("gain_no_counts")) out$gate_reason <- note_gate(out$gate_reason, up_empty_gain_gate, "gain_no_counts")
  # Gate 3b (low source-detection LOSS): a DOWN call whose CONTROL (source) arm detects the gene in
  # fewer than MIN_SRC_DET of its cells has no robustly-expressed baseline to lose -- its large |z|
  # is trend-dispersion shrinkage noise the control-split null cannot reach at moderate arm sizes
  # (the residual the count-t used to catch). Directional and DOWN-ONLY: real gains can be sparse
  # (a real up-call can sit below this in the perturbation arm), so no symmetric up gate. Data-derived
  # floor sitting in the ~10x gap between real depletions (>=12% control detection) and the confirmed
  # low-expression artifacts (<=1.1%). NA detection -> not gated (no data to judge).
  out$det_ctrl <- gh$values$det_ctrl
  low_src_det_gate <- gh$hits$loss_from_trace
  if (on("loss_from_trace")) out$empirical_p[low_src_det_gate] <- 1
  if (on("loss_from_trace")) out$gate_reason <- note_gate(out$gate_reason, low_src_det_gate, "loss_from_trace")
  # too_few_cells (BOTH directions): was the thinner arm powered to see THIS gene? Expected
  # detections = (cells in the thinner arm) x (the better-estimated of the two arms' detection
  # rates); below .EFDR_MIN_EXPECTED, "we saw none / fewer" cannot be told from "we did not sample
  # it" (derivation at the constant). A complete absence in the thin arm is a real depletion only
  # if that arm could have detected the gene -- brd1b in a cell type depleted to 8 perturbation
  # cells, none expressing, is a too-few-cells call, not a loss. Being per call, it keeps a
  # well-detected gene callable in a small cell type and gates a trace gene even in a large one;
  # the flat floor it replaces could do neither. Symmetric on purpose: it also covers thin-arm
  # GAINS, which the control-split null structurally cannot generate. NA counts -> not gated.
  out$det_pert  <- gh$values$det_pert
  out$max_det   <- gh$values$max_det
  out$expected_detections <- gh$values$expected_detections
  underpowered_gate <- gh$hits$too_few_cells
  if (on("too_few_cells")) out$empirical_p[underpowered_gate] <- 1
  if (on("too_few_cells")) out$gate_reason <- note_gate(out$gate_reason, underpowered_gate, "too_few_cells")
  # no_shared_batch_umis: with a collection batch term the effect is estimated within the batches holding
  # both arms; a gene with no UMIs there (or every gene, when no batch holds both) carried no information
  # into the fit, which gave it the fit without the batch term. Only a batch-term fit fills these columns
  # (a table from a fit without one may carry them empty, NA, and is never gated here).
  no_shared_gate <- rep(FALSE, nrow(out))
  if (all(c("n_shared_batches", "umi_pert_shared", "umi_ctrl_shared") %in% names(out)))
    no_shared_gate <- !is.na(out$n_shared_batches) &
      (out$n_shared_batches == 0 | (out$umi_pert_shared + out$umi_ctrl_shared) %in% 0)
  if (on("no_shared_batch_umis")) out$empirical_p[no_shared_gate] <- 1
  if (on("no_shared_batch_umis")) out$gate_reason <- note_gate(out$gate_reason, no_shared_gate, "no_shared_batch_umis")
  # controls_lack_expression: a whole cell type test whose tested genes (those the gates above left) are more
  # often counted in the knockout and absent from the controls than in any test of the null
  # (model$controls_empty_max). Every tested gene of that test is stopped, so BH within the cell type has
  # nothing to call there; other cell types are untouched.
  ctrl_empty_gate <- rep(FALSE, nrow(out))
  if (!is.null(model$controls_empty_max) && "zero_count_z" %in% names(out) && nrow(out)) {
    t0 <- is.na(out$gate_reason)
    zc_all <- suppressWarnings(as.numeric(out$zero_count_z))
    ce <- t0 & is.finite(zc_all) & zc_all > 0
    g <- as.character(out[[group_col]])
    share <- tapply(ce, g, sum) / pmax(tapply(t0, g, sum), 1)
    ctrl_empty_gate <- t0 & (share[g] > model$controls_empty_max) %in% TRUE
  }
  if (on("controls_lack_expression")) out$empirical_p[ctrl_empty_gate] <- 1
  if (on("controls_lack_expression"))
    out$gate_reason <- note_gate(out$gate_reason, ctrl_empty_gate, "controls_lack_expression")

  # flat_cell_floor: the RETIRED per-experiment cell floor, off by default. Kept so the previous
  # policy is reproducible via `gates` for back-comparison. K is located from the p75 of control
  # detection, which is why it varied 24-58 across experiments and tracked cell-type size
  # composition as much as capture depth.
  min_arm_cells <- NA_integer_; .p_det <- NA_real_
  if (on("flat_cell_floor")) {
    .p_det <- suppressWarnings(stats::quantile(
      out$det_ctrl[is.finite(out$det_ctrl) & out$det_ctrl > 0], .EFDR_DET_PCTL, names = FALSE))
    min_arm_cells <- if (is.finite(.p_det) && .p_det > 0)
      as.integer(ceiling(.EFDR_MIN_EXPECTED / .p_det)) else .EFDR_MIN_ARM_CELLS
    message(sprintf("[efdr] legacy flat cell floor K=%d (p%.0f control detection = %.3f)",
                    min_arm_cells, 100 * .EFDR_DET_PCTL, .p_det))
    flat_floor_gate <- is.finite(out$thin_arm_cells) & out$thin_arm_cells < min_arm_cells
    out$empirical_p[flat_floor_gate] <- 1
    out$gate_reason <- note_gate(out$gate_reason, flat_floor_gate, "flat_cell_floor")
  }

  # empirical_fdr: an FDR for EACH floor within the cell group, then the max -- NOT
  # BH(empirical_p) (the per-gene max compresses the p-distribution so BH crushes real hits).
  # The ashr floor is a local false sign rate, so its FDR is ashr's s-value (.efdr_svalue); the
  # tail floor is a p-value, so it is BH-adjusted. The gene must clear both.
  # Only TESTED genes enter either: a gene stopped by an applied gate (gate_reason set) can never be
  # called, so it is not a test. It is left out of the s-value and out of BH's count, and gets fdr 1.
  # A missing tail -> 0 (non-constraining), matching the empirical_p max().
  # Under the default rule ("tail") the FDR is BH of the tail p alone over the tested genes (a gene with
  # no tail p or no defined statistic enters with p = 1); the s-value is not taken.
  out$.tested <- is.na(out$gate_reason)
  out$.p_rule <- ifelse(out$statistic_undefined | is.na(out$p_tail), 1, out$p_tail)
  out <- out %>%
    dplyr::group_by(dplyr::across(all_of(group_col))) %>%
    dplyr::mutate(
      .q_ashr = if (fdr_rule == "both") .efdr_over_tested(pmax(.data$p_ashr, 0), .data$.tested, .efdr_svalue)
                else 0,
      .q_tail = if (fdr_rule == "both")
                  .efdr_over_tested(dplyr::coalesce(.data$p_tail, 0), .data$.tested, function(p) stats::p.adjust(p, "BH"))
                else .efdr_over_tested(.data$.p_rule, .data$.tested, function(p) stats::p.adjust(p, "BH")),
      empirical_fdr = pmax(.data$.q_ashr, .data$.q_tail)) %>%
    dplyr::ungroup()
  out$empirical_fdr[out$empirical_p >= 1] <- 1           # gated (uncallable) genes: fdr = 1 too
  out <- out %>%
    dplyr::select(-".dir", -".a", -".thin_is_ko", -".q_ashr", -".q_tail", -".tested", -".p_rule")  # keep p_ashr/p_tail/thin_arm_cells/K_*
  # Per-experiment efdr diagnostics (attached as an attribute so callers -- e.g. the mcclintock
  # decorator stage -- can persist them; the located min-arm K in particular is otherwise only in
  # the log). Counts are gate MEMBERSHIP (a call may satisfy more than one gate, so they need not sum).
  attr(out, "efdr_stats") <- data.frame(
    min_arm_cells_K       = as.integer(min_arm_cells),   # NA unless flat_cell_floor is on
    p_ctrl_detection      = round(as.numeric(.p_det), 4),
    det_pctl              = .EFDR_DET_PCTL,
    gates_applied         = paste(gates, collapse = ","),
    min_replicate_embryos = as.integer(min_replicate_embryos),
    n_calls               = nrow(out),
    n_ashr_sig            = sum(out$p_ashr < 0.05, na.rm = TRUE),
    n_retained            = sum(out$empirical_p < 0.05, na.rm = TRUE),
    n_retained_down       = sum(out$empirical_p < 0.05 & out$z < 0, na.rm = TRUE),
    n_retained_up         = sum(out$empirical_p < 0.05 & out$z > 0, na.rm = TRUE),
    n_gate_lt2_pseudobulk = sum(gate, na.rm = TRUE),
    n_gate_gene_absent    = sum(absent_gate, na.rm = TRUE),
    n_gate_up_ctrl_absent = sum(up_absent_gate, na.rm = TRUE),
    n_gate_up_empty_gain  = sum(up_empty_gain_gate, na.rm = TRUE),
    n_gate_low_ctrl_det   = sum(low_src_det_gate, na.rm = TRUE),
    n_gate_too_few_cells  = sum(underpowered_gate, na.rm = TRUE),
    n_gate_not_replicated = sum(not_replicated_gate, na.rm = TRUE),
    n_gate_no_shared_batch = sum(no_shared_gate, na.rm = TRUE),
    n_gate_controls_lack_expression = sum(ctrl_empty_gate, na.rm = TRUE),
    n_tail_by_embryos     = as.integer(n_by_embryos),
    n_tail_zero_count     = as.integer(n_zero_count_tail),
    n_tail_curve          = if (length(model$taus)) sum(out$p_tail < 1 - max(model$taus) - 1e-12, na.rm = TRUE) else 0L,
    n_statistic_undefined = sum(out$statistic_undefined, na.rm = TRUE),
    fdr_rule              = fdr_rule,
    statistic             = statistic,
    stringsAsFactors = FALSE)
  out
}

# annotate_empirical_fdr_model for a model trained by depth: each cell type's genes priced with the model of
# its depth bin, then put back in the table's order. The efdr_stats counts are summed over the bins.
.efdr_annotate_by_depth <- function(model, deg_tbl, depth, ..., gates = .EFDR_DEFAULT_GATES,
                                    group_col = "cell_group") {
  if (is.null(depth))
    stop("annotate_empirical_fdr_model: the model prices each cell type with the tables of its depth ",
         "(train_efdr_model_by_depth); pass depth, a data.frame of cell_group and depth (efdr_depth())")
  if (!all(c("cell_group", "depth") %in% names(depth)))
    stop("annotate_empirical_fdr_model: depth needs columns cell_group and depth")
  if (anyDuplicated(depth$cell_group)) stop("annotate_empirical_fdr_model: depth has a cell_group twice")
  if ("flat_cell_floor" %in% gates)
    stop("annotate_empirical_fdr_model: the legacy flat_cell_floor gate locates one floor over the whole ",
         "table, so it cannot be applied with tables by depth")
  bd <- model$by_depth
  dep <- depth$depth[match(as.character(deg_tbl$cell_group), as.character(depth$cell_group))]
  bin <- efdr_depth_bin(dep)
  if (group_col != "cell_group") {
    nb <- tapply(bin, as.character(deg_tbl[[group_col]]), function(x) length(unique(x)))
    if (any(nb > 1))
      stop("annotate_empirical_fdr_model: a '", group_col, "' group spans several depth bins, so BH within ",
           "it would mix tables")
  }
  deg_tbl$.efdr_row <- seq_len(nrow(deg_tbl))
  use <- if (nrow(deg_tbl)) intersect(bd$bins, unique(bin)) else "1"
  parts <- lapply(use, function(b) {
    m <- bd$models[[bd$reads[[b]]]]
    if (is.null(m)) stop("annotate_empirical_fdr_model: no model for depth bin '", b, "'")
    annotate_empirical_fdr_model(m, deg_tbl[bin == b, , drop = FALSE], ..., gates = gates, group_col = group_col)
  })
  out <- dplyr::bind_rows(parts)
  out <- out[order(out$.efdr_row), , drop = FALSE]
  out$.efdr_row <- NULL
  out$efdr_depth <- depth$depth[match(as.character(out$cell_group), as.character(depth$cell_group))]
  out$efdr_depth_bin <- efdr_depth_bin(out$efdr_depth)
  st <- lapply(parts, attr, "efdr_stats")
  S <- st[[1]]
  for (cn in grep("^n_", names(S), value = TRUE))
    S[[cn]] <- as.integer(sum(vapply(st, function(s) as.numeric(s[[cn]]), 0)))
  nct <- vapply(use, function(b) length(unique(as.character(deg_tbl$cell_group[bin == b]))), 0L)
  S$depth_bin_cell_types <- paste(sprintf("%s=%d", use, nct), collapse = "; ")
  S$depth_bin_tables <- paste(sprintf("%s=%s", use, bd$reads[use]), collapse = "; ")
  message(sprintf("[efdr] priced by depth: %s", S$depth_bin_cell_types))
  attr(out, "efdr_stats") <- S
  out
}
