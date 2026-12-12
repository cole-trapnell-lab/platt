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
