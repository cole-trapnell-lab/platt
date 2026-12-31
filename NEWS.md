# platt 0.4.0

New `fit_edger()`: edgeR on the embryo totals of one cell type, knockout against
control, as one self-contained module (`R/deg_edger*.R`, described in
`dev/DEG_EDGER.md`). Nothing in the default DEG path calls it.

* Default: separate variability between embryos and between cells, each learned
  across the genes of the cell type, and a gene filter that keeps a gene only if
  a fourfold change could be detected.
* `edger_settings()` switches the parts: `embryo_dispersion`,
  `cell_dispersion`, `gene_filter`, `collection_effect`. With both kinds of
  variability off it is the original edgeR quasi-likelihood test.
* The returned fit holds the results, both variances, what was learned, the
  settings, checks, versions and checksums. `write_edger_fit()`,
  `read_edger_fit()`, `plot_edger_dispersions()`.
* **`edger_test()` is removed; `fit_edger()` replaces it.** The same numbers as
  before: `edger_settings(embryo_dispersion = FALSE, cell_dispersion = FALSE)`
  with the genes to test as `supplied_genes`, and `collection_effect = FALSE`
  for the test without batch.
* **`fit_edger()` stops unless edgeR is 4.4.2 and limma 3.62.2.** Other versions
  give different p-values. Its tests are skipped where these versions are not
  installed.

# platt 0.3.2

* New `deg_batch_groups()`: the collection-batch label to fit each embryo of a
  knockout-vs-control contrast with. Knockout embryos in a batch with no
  controls add nothing to the batch-term fit's effect; it puts them in a
  group of their own with control embryos of the same timepoint from other
  batches. All other embryos keep their batch. With fewer than two such
  controls to use, they stay out. It also returns what it did, for a warning.
  `compare_genes_within_state_graph()` is unchanged: give it a column of these
  labels as `batch_col`. Differences between the batches are then called as
  effects of the knockout, so McClintock uses the labels only when asked and
  otherwise the function only to warn.

# platt 0.3.1

Experimental within-cell-type DEG tests. Nothing in the default DEG path calls
them; McClintock runs them only when asked (`params.platt.experimental_tests`).
Each returns a p-value per gene for one perturbation in one cell type; BH within
the cell type is left to the caller.

* `nb_mixed_test()`: negative binomial mixed model on the cell type's cells
  (cell-level overdispersion within an embryo-level random effect, fit by
  moments; an outlier-embryo check).
* `nb_mixed_batch_test()`: the same with a collection batch term. Only batches
  holding both perturbed and control embryos test the perturbation; every embryo
  informs the dispersions. With one batch it equals `nb_mixed_test()`.
* `edger_test()`: edgeR quasi-likelihood test (`glmQLFit(robust = TRUE,
  legacy = FALSE)`) on embryo pseudobulks, design `~ perturbed` or
  `~ batch + perturbed`. edgeR moves to Suggests.

# platt 0.3.0

Changes to the knockout-vs-control DEG test (`compare_genes_within_state_graph()`,
`compare_gene_expression_within_node()`) and its empirical null. Shrunken fold
changes stay ashr's.

## Changes that alter results with default arguments

* Half-count standard error: a group with no counts for a gene is scored as
  half a count, `sqrt(disp / 0.5)`, added in quadrature to the other group's.
  The cell-state-graph contrasts keep the smaller-SE rule.
* Genes with no counts in exactly one group are scored from the count
  likelihood (`zero_count_scores()`). New columns `zero_count_z`,
  `zero_count_expected_umis`.
* `empirical_p` is the empirical null's tail p and `empirical_fdr` is BH of it
  within the cell type, over the tested genes only (gated genes get 1)
  (`annotate_empirical_fdr_model(fdr_rule = "tail")`). A gene with no defined
  statistic (non-finite z, or standard error not positive) or no tail p is not
  callable; new column `statistic_undefined`. `fdr_rule = "both"` keeps the
  previous rule, `max(s-value of lfsr, BH of the tail p)`.
* The statistic the empirical null prices is the unshrunken effect over its
  standard error, `raw_lfc / raw_lfc_se`, not ashr's shrunken effect over its
  posterior SD (`build_empirical_null(statistic = "unshrunken")`). The null
  records it (attribute `statistic`), `train_efdr_model()` carries it into the
  model (`model$statistic`), and `annotate_empirical_fdr_model()` uses the
  model's and stops if asked for another; a model without one was built on the
  shrunken statistic. `statistic = "shrunken"` keeps the previous one. ashr
  still supplies the shrunken fold changes and `lfsr`.
* `build_empirical_null()`: `n_reps` splits per size, `n_cell_types = 0` for
  every cell type, default split sizes 3–42 embryos. `train_efdr_model()` fits
  tail tables matched on embryos and a null for zero-count genes, which
  `annotate_empirical_fdr_model()` reads. The tail tables are trained on tested
  genes with counts in both groups (genes with no counts in one group are
  priced by the zero-count null), and each embryo-matched table is continued
  below its 0.001 floor by a generalised Pareto tail (`tail_curve = TRUE`).
* `contrast_helper()` centres a knockout contrast on the median effect of the
  genes with UMIs in both groups, within the same window. Before, genes with no
  UMIs in one group, which sit at that group's floor value, could set the
  median and shift every effect in the cell type. Contrasts given no UMIs (the
  cell-state-graph contrasts) centre as before.
* New default gate `controls_lack_expression`: a whole cell type test is
  stopped when a larger share of its tested genes have counts in the knockout
  and none in the controls than in any test of the null (any fake knockout,
  cell type, thinned copy, number of cells or embryos). `train_efdr_model()`
  and `train_efdr_model_by_depth()` record that maximum as
  `model$controls_empty_max`; a model trained before it was recorded never
  fires the gate. New `efdr_stats` count `n_gate_controls_lack_expression`.

## New options (off unless asked for)

* `batch_col` (`compare_genes_within_state_graph()`,
  `compare_gene_expression_within_node()`, `build_empirical_null()`): fit
  `~ 0 + perturbation + <batch>` in closed form
  (`closed_form_batch_coefficients()`). The effect is estimated within the
  collection batches holding both the perturbation and its controls; the
  zero-count likelihood reads only those batches' UMIs. The table gains
  `n_shared_batches`, `umi_pert_shared` and `umi_ctrl_shared`, and
  `n_pert_pb_shared` / `n_ctrl_pb_shared` (each group's embryos with cells of
  the type in the shared batches). Its standard error is embryo-based
  (`embryo_se = TRUE`): the leverage-corrected (HC3) sandwich variance of the
  effect over the embryo pseudobulks in the shared batches, as a ratio to the
  quasi-Poisson variance, moderated across the cell type's genes with
  `limma::fitFDist()` (`.embryo_se_ratio()`). A gene where that ratio is
  undefined (no counts in one shared batch, or a pseudobulk at leverage above
  0.99) takes the quasi-Poisson variance scaled by `max(1, s0)`, s0 the
  moderation's prior scale. `limma` is a new import.
* Gate `no_shared_batch_umis`, in `.EFDR_DEFAULT_GATES`: with a batch term, a
  gene with no UMIs in the shared batches (or every gene of a cell type with
  none) is untested. Never fires on a table from a fit without a batch term.
* `build_empirical_null(null_draws = "collection_matched", collection_sets = )`:
  each fake knockout copies the collection set of a real knockout chosen at
  random and takes half the control embryos of each of those collections,
  balanced by timepoint. The draws are returned as the `null_draws` attribute.
* Thinned null (`build_empirical_null(thin_copies = )`,
  `train_efdr_model_by_depth()`, `annotate_empirical_fdr_model(depth = )`):
  each fake knockout is also fitted in `thin_copies` copies in which its
  embryos keep 1/2, 1/4, 1/8 or 1/16 of their cells of each cell type, evenly
  or unevenly across embryos (Beta-distributed shares). Each null gene carries
  its cell type's depth in its copy: cells per knockout embryo over cells per
  control embryo in the knockout's collections (`efdr_depth()`). One set of
  tail tables is trained per depth bin (`efdr_depth_bin()`); a bin with fewer
  than 20,000 tested null genes reads the next bin toward full depth. The
  zero-count null comes from the copies as drawn. A knockout's cell types are
  each priced with their own bin's tables; BH stays within cell type. The DEG
  table gains `efdr_depth` and `efdr_depth_bin`. `train_efdr_model()` refuses a
  null with thinned copies. `thin_copies = 0` (default) builds the null as
  before.
* `build_empirical_null(fit_splits = )` fits only the given splits (fake
  knockouts), so a null can be built in pieces run side by side. Every split
  is seeded by its own index, so the pieces' rows, in split order, are the
  whole null. `NULL` (default): every split.
* `empirical_null_subset()` returns the part of a cds a null is fitted on: the
  control cells, the null's genes (`gene_subsample`) in the order the null
  takes them, and each BPCells assay copied into memory; reduced dimensions are
  dropped. Given to `build_empirical_null()` in place of the cds, with the same
  arguments, it gives the same null. Saved once (`saveRDS()`), it spares each
  piece of a null built in pieces from loading the full count matrix, and each
  fit from rereading it.

## Same results, lower memory

* The per-arm counts behind the count gates (`.efdr_arm_counts()`) are summed
  over blocks of whole embryos (`block_cells`, default 50,000 cells) instead of
  over every cell at once. The table is identical; the peak is about half
  (GENE5 pax2a contrast 7.6 GB instead of 14.9 GB; GAP16 8.2 GB instead of
  13.5 GB).

# platt 0.2.0

First versioned release since `0.1.0`. Before this, every build from that
point on reported `0.0.0.9000`. Covers everything merged to `develop` from
September 2025 to December 2026 (#19–#86).

Results computed with earlier code will not reproduce exactly on 0.2.0. The
code behind the Hooke paper revision is tagged `hooke-revision` (2718dba).

## Changes that alter results with default arguments

### Differential expression fits

* The knockout DEG fit (`compare_genes_within_state_graph()`,
  `compare_gene_expression_within_node()`) uses a closed-form quasi-Poisson
  fit when the model has no nuisance term (#80).
* Over-graph (wild-type) contrasts use a closed-form state fit (#78). They
  also gain:
  * count gates that label genes "Not measurable";
  * reverse contrasts that mirror the forward ones instead of being refitted.
* `contrast_helper()` combines several parents as their total, not as the sum
  of their logs (#76).
* `update_summary()` stops when the installed speedglm ignores the dispersion
  (#81). Install speedglm from `cole-trapnell-lab/speedglm`, as listed under
  `Remotes:`.
* Expression pattern labels (#86):
  * "Transiently downregulated" is now assigned to a dip that recovers.
  * "Decreasingly downregulated" now means a state is still falling.
  * Labels change only after the wild-type reference DEGs are rerun.

### Empirical FDR (new)

* `annotate_empirical_fdr()` and the empirical FDR model provide a self-null
  empirical FDR for low-expression genes (#28, #29, #32–#35).
* One gate policy applies to every experiment: per-call power, replication
  and embryo counts (#39).
* `gate_reason` tells a DEG that could not be called apart from a null one (#49).

### Abundance phenotype codes

* A0 is split into resolved null, undetermined and not assessed (#48).
* A3 Near-loss:
  * it is reachable and coloured as a loss, not as no change (#46);
  * its q-value cutoff is tunable (#44).
* "Powered" is decided with Hooke's `power_at_margin`, not observed power
  (#52, #53).
* Abundance codes are computed at the alpha Hooke measures power with (#59).
* Abundance direction is classified from exported constants (#54).
* Contrasts use only the stages that were sampled, and no call is made where
  no cells were recovered (#70).
* Impact-table rows:
  * cell types an experiment could not assess are kept as marked rows instead
    of being dropped (#50, #65);
  * fitness severity (F3/F0) and q-value ties in the abundance codes are fixed
    (#69).
* `dacts_when_abundant()` is exported and prefers a called timepoint (#47, #71).

### Kinetics and presence

* Wild-type abundance curves are read as the model's marginal over batch, and
  the peak time is interpolated (#60).
* `present_above_thresh` has one definition: at least 10% of the cell type's
  own peak (#62).
* DEG presence is recomputed on read: `refresh_deg_presence()`,
  `perturbation_timepoints()` (#64).

### Gene sets

* Identity gene sets are now built per cell type; before, every cell type got
  the same set because of a column-masking bug (#44).
* fgsea is seeded deterministically (#40).
* Genes the empirical FDR gates out are excluded from the preranked list (#35).

## Opt-in (default output unchanged)

* Hooke calling options are passed through, and narratives handle an untested
  contrast (#74).
* `fit_genotype_ccm(stratified_bootstrap = TRUE)` bootstraps within
  knockout × stage (#82, hooke#65).

## Narratives and LLM text

* Impact-table narratives:
  * grounding, citations and lineage context (#30, #31, #36, #37);
  * the cell type's own claims are cited (#73);
  * the abundance phenotype is reported in the no-gene summary (#38).
* AU, AN and undetermined or not-assessed abundance are described plainly
  rather than as phenotypes (#83, #84).
* Background inputs: `genetic_req_narrative.md` (#61), and KA′/KA″ notes are
  read from separate directories (#72).

## Other

* Plotting: glyph plots and ggplot scale isolation (#26, #27).
* Refactor and performance work (#19, #22, #24, #25).
* DvEG analysis removed (#27).
* `edge_allowlist`/`edge_denylist` cell types are validated before fitting (#42).
* NAMESPACE regenerated: 8 missing exports restored (#45).
* Tests: `get_all_parents()` (#51), abundance SE/df alias (#55, #57).
