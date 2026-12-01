
# Reading the impact table

The **impact table** is Platt's per-cell-type summary of what a perturbation did. Each row is one cell type, and each row answers three separate questions:

| Axis | Question | Column | Codes |
|------|----------|--------|-------|
| **Abundance** | Are there more or fewer of these cells than in controls? | `abundance_code` | `A0`–`A3`, `AU`, `AN` |
| **Identity** | Are the cells that remain still transcriptionally *themselves*? | `identity_label` | `I0`–`I4` |
| **Fitness** | Are those cells healthy (dividing, surviving, unstressed)? | `fitness_label` | `F0`–`F4` |

The three axes are independent. A cell type can be present in normal numbers and still be misspecified (`A0` + `I4`), or be depleted while the cells that remain look entirely normal (`A2` + `I0` + `F0`). Reading one axis on its own misses most of the phenotype.

Every call is written as a short code followed by its meaning, such as `"A2 Depletion"` or `"I1 Maturation delay"`. The letter gives the axis, the number gives the category, and the words are there so the table can be read without a legend.

_This page explains what each column means and how the calls are made. To build a table, see [Phenotyping](https://cole-trapnell-lab.github.io/platt/phenotyping/)._

## Where each call comes from

The three axes come from two different measurements:

* **Abundance** comes from Hooke's differential-abundance test: the change in a cell type's abundance in perturbed embryos relative to controls, over the stages where that cell type is present. It counts cells and does not use gene expression.
* **Identity** and **fitness** both come from the cell type's **DEGs** (perturbed vs. control, see [Perturbation DEGs](https://cole-trapnell-lab.github.io/platt/perturbation_degs/)). Platt ranks the cell type's genes by their shrunken log fold change, down-weighting genes that the empirical-FDR step flags as likely artifacts. It then runs GSEA on that ranked list against two collections of gene sets:
    * for **identity**, the marker programs of the cell type itself and of its neighbours in the lineage graph (parents, descendants, and sibling fates);
    * for **fitness**, curated proliferation, apoptosis, stress and senescence modules.

This split matters for interpretation. A cell type with few or no cells left often has no usable DEGs, so its identity and fitness calls default to "nothing detected". That means *untested*, not *normal* (see [Caveats](#caveats-before-you-draw-conclusions)).

## Columns at a glance

### Core columns

Every impact table has these five columns, and they are all that `impact_to_phenos()` and `plot_phenotypes_from_impact()` require:

| Column | Type | What it holds |
|--------|------|---------------|
| `cell_type` | character | The cell state (a node name in your `cell_state_graph`). |
| `abundance_code` | character | The abundance call; see [Abundance](#abundance-abundance_code-and-abundance_severity). |
| `abundance_severity` | character | Size of the abundance change: `none`, `mild`, `moderate` or `severe`. |
| `identity_label` | character | The identity call; see [Identity](#identity-identity_label). |
| `fitness_label` | character | One or more fitness calls, joined with `"; "`; see [Fitness](#fitness-fitness_label). |

### Supporting columns

`summarize_impact_in_lineage_context()` also returns the evidence behind each call. You'll want these when a call surprises you:

| Column | What it holds | How to use it |
|--------|---------------|---------------|
| `abundance` | Same as `abundance_code`, or, when no abundance phenotype table was supplied, a plain-language fallback (`depleted`, `enriched`, `no_change`, `unknown (underpowered)`) computed from `dact_results`. | Use `abundance_code` when it is present. |
| `fitness_severity` | `none`, `mild`, `moderate` or `severe` for each fitness label, in the same order. | Tells you how strong each fitness call is. |
| `fitness_evidence` | The gene-set statistics behind each fitness label, e.g. `Apoptosis NES=2.31 q=0.004`. | Check which module fired and how strongly. |
| `identity_evidence` | Which marker programs drove the identity call, e.g. `Upregulated parent/progenitor sets: ...`. | Tells you *which* neighbouring state the cells look like. |
| `degs` | List-column: this cell type's significant DEGs (perturbed vs. control). | `tidyr::unnest()` it to see the genes behind the call. |
| `goi_line` | Readable list of the significant DEGs, regulators (`genes_of_interest`) first, with arrows for direction. | Quick read of the key genes. |
| `has_regulator_goi` | `TRUE` if any of your `genes_of_interest` is a significant DEG here. | Flags cell types where a key regulator moved. |
| `pathways` | List-column: GO over-representation results (`fgsea::fora()`) for this cell type's DEGs, filtered to `padj < 0.05`. | Which biological processes the DEGs are concentrated in. |
| `summary` | A plain-text block combining every field above for this cell type. | Paste-ready summary of one row. |
| `dact_grounding` | A cited literature expectation for this cell type, when `dact_expectations` was supplied; otherwise `""`. | Compare what was observed with what was expected. |
| `context` | This cell type's summary plus its parents' summaries. | Read a call in lineage context. |

When an `llm_fun` is supplied, four narrative columns (`llm_summary`, `lineage_context_summary`, `llm_disrupted_pathways`, `llm_other_dysregulated_genes`) are added as well. With the default `llm_fun = NULL` they are dropped.

Cell types that the experiment could not capture, because they were never present above the abundance threshold during the perturbation window, are **dropped from the table**. A cell type missing from the table was never assessed. Its absence does not mean it was unaffected.

## Abundance: `abundance_code` and `abundance_severity`

`abundance_code` is based on `change_when_present`, the log-scale change in the cell type's abundance (perturbed vs. control) over the stages when it is present, together with its q-value and standard error.

| Code | Meaning | Rule (defaults) | How to read it |
|------|---------|-----------------|----------------|
| `A1 Expansion` | More cells than in controls | change ≥ +0.5 and q < 0.05 | A significant gain of at least ~1.65-fold. |
| `A2 Depletion` | Fewer cells than in controls | change ≤ −0.5 and q < 0.05 | A significant loss of at least ~1.65-fold. |
| `A3 Near-loss` | Almost no cells left | change ≤ −2.0 and q < 0.05 | A loss of ~7.4-fold or more (≥ ~86% fewer cells). The most severe loss call. |
| `A0 No change` | **Confidently** unchanged | not significant, \|change\| < 0.5, **and** the test had the power to detect a 1.65-fold change | A real negative result: a change of that size would have been detected. |
| `AU Undetermined` | Can't tell | not significant, but the test lacked the power to rule out a 1.65-fold change, or the estimate itself was large | **Not** evidence of no change. Treat as missing data. |
| `AN Not assessed` | Not tested | no usable estimate, a degenerate fit, or no cells observed at the relevant stages | No information about this cell type. |
| `A4 Ectopic/extra state` | A state that should not be there | reserved; Platt does not currently assign it | Accepted by the plotting functions if you set it yourself. |

The most important distinction in this table is between `A0`, `AU` and `AN`. Only `A0` is a claim that nothing changed. `AU` and `AN` mean the data cannot answer the question. Never pool them as "unaffected".

`abundance_severity` grades the **size** of the change, not how harmful it is:

| Severity | Rule (defaults) |
|----------|-----------------|
| `none` | Not called (any of `A0`, `AU`, `AN`) |
| `mild` | \|change\| ≥ 0.5 and q < 0.05 (the same threshold as being called at all) |
| `moderate` | \|change\| ≥ 1.0 and q < 0.05 (~2.7-fold) |
| `severe` | \|change\| ≥ 2.0 and q < 0.01 (~7.4-fold) |

Severity is unsigned, so an expansion can be `severe`. Read the direction from `abundance_code` and the size from `abundance_severity`.

_Platt's `develop` branch exports `LOSS_ABUNDANCE_CODES` (`A2`, `A3`), `GAIN_ABUNDANCE_CODES` (`A1`, `A4`) and `NON_CALLED_ABUNDANCE_CODES` (`A0`, `AU`, `AN`), so your code can test for "lost", "gained" or "not called" without retyping the strings._

_On `develop_refactor`, the branch that currently provides `summarize_impact_in_lineage_context()`, abundance uses an older two-state scheme: every non-significant cell type is coded `A0 No change` (there is no `AU` or `AN`), and calls use q < 0.1 (q < 0.01 for `A3`). An `A0` from that branch is not a powered negative result._

## Identity: `identity_label`

Identity asks whether the cells that are present are expressing the right program. Platt runs GSEA with the cell type's DEG ranking against marker gene sets for the cell type itself and for its lineage neighbours, and asks *whose* program went up or down. A gene set counts when NES ≥ 1.5 (or ≤ −1.5 for a loss) and adjusted p ≤ 0.05.

| Code | Glyph | Meaning | What triggers it | How to read it |
|------|:-----:|---------|------------------|----------------|
| `I0 Identity intact` | | Program looks normal | None of the patterns below | The cells still look like themselves. Their own markers may even be up. |
| `I1 Maturation delay` | `<<` | Cells look younger than they should | **Parent / progenitor** marker sets are up | The cells are stuck in, or slow to leave, a progenitor-like state. |
| `I2 Precocious maturation` | `>>` | Cells look older than they should | **Descendant** marker sets are up | The cells are switching on later programs too early. |
| `I3 Program failure within identity` | `!!` | The cell type's own program is weakened | The cell type's **own** marker sets are down, and no `I1`/`I2`/`I4` pattern was found | The cells are in the right place in the lineage but are not fully executing their program (for example, effector or structural genes failing). |
| `I4 Fate switch / misspecification` | `<>` | Cells look like a different branch | **Sibling / alternative-fate** marker sets are up | The cells are adopting some or all of a neighbouring fate. |
| `I5 Identity fragmentation` | | Mixed or incoherent identity | reserved; Platt does not currently assign it | Accepted by the plotting functions if you set it yourself. |

Each cell type gets **one** identity label. If more than one of `I1`, `I2` and `I4` fires, the one with the strongest enrichment (highest NES) wins. `I3` is assigned only when none of those three fires. `identity_evidence` lists the gene sets behind the call, so for `I4` it tells you *which* alternative fate the cells resemble.

## Fitness: `fitness_label`

Fitness asks whether the cells are healthy. Platt runs GSEA with the cell type's DEG ranking against curated proliferation, apoptosis, stress and senescence modules. A module counts when |NES| ≥ 1.5 and adjusted p ≤ 0.05.

| Code | Meaning | What triggers it |
|------|---------|------------------|
| `F0 No significant phenotype` | No fitness signal | None of the modules below enriched |
| `F1 Proliferation increase` | More cycling | S-phase or G2/M modules up |
| `F1 Proliferation decrease` | Less cycling | S-phase or G2/M modules down |
| `F1 Proliferation reprogrammed (mixed S/G2M)` | Cell cycle altered but not simply up or down | One phase module up and the other down |
| `F2 Apoptosis activation` | Cells dying | Apoptosis module up |
| `F3 Stress/toxicity (...)` | Stress response | Any of the p53, ER stress (UPR_ER), oxidative stress, hypoxia or interferon modules up. The modules that fired are listed in the parentheses, strongest first. |
| `F4 Senescence/quiescence shift` | Exiting the cycle | Senescence module up **and** proliferation down |

Unlike identity, fitness labels **can co-occur**: `"F1 Proliferation decrease; F2 Apoptosis activation"` is a single cell type that is dividing less and dying more. `fitness_severity` gives one severity per label, in the same order (`moderate` for NES ≥ 1.5, `severe` for NES ≥ 2.0), and `fitness_evidence` gives the statistics behind each one.

## Reading a row

Reading a row means combining the axes. Some common combinations:

| Abundance | Identity | Fitness | A reasonable reading |
|-----------|----------|---------|----------------------|
| `A2`/`A3` | `I0` | `F2` | Cells are being made but dying: a survival defect. |
| `A2`/`A3` | `I0` | `F1` decrease | The progenitor pool is not expanding: a proliferation defect. |
| `A2`/`A3` | `I1` | any | Cells are failing to progress. Check whether the parent state is expanded (`A1`). |
| `A2` | `I4` | any | Cells are diverted to another fate. Check whether the sibling named in `identity_evidence` is expanded. |
| `A0` | `I3` | `F0` | The right number of cells, but they are not executing their program: a functional rather than a specification defect. |
| `A0` | `I0` | `F3` | Cells are present and specified but stressed. Possibly an early or non-autonomous effect. |
| `A3` | `I0`, empty evidence | `F0` or `NA` | Probably too few cells to test identity or fitness. Treat identity and fitness as **unknown**, not normal. |
| `AU` | anything | anything | The abundance question is open. Read identity and fitness on their own. |

These readings are hypotheses to check. They are not conclusions: each one points to a follow-up (the evidence columns, the DEGs, the parent or sibling rows, or a kinetics plot).

Three habits make the table much easier to read:

1. **Read down the lineage, not row by row.** A depleted cell type whose parent is also depleted may simply be inheriting that loss. `categorize_genetic_requirements()` (on the [Phenotyping](https://cole-trapnell-lab.github.io/platt/phenotyping/) page) separates *direct* from *indirect* losses, and the graph plot shows the pattern at a glance.
2. **Follow the identity evidence to its target.** An `I1` points at a parent, and an `I4` points at a sibling. Look up that cell type's row: an `I4` call together with an `A1` sibling is much stronger evidence of a fate switch than either call alone.
3. **Check whether the target gene is expressed there.** A phenotype in a cell type that expresses the perturbed gene is a candidate direct effect. One in a non-expressing cell type is more likely non-autonomous.

## Using the table in R

The impact table is an ordinary tibble, so standard `dplyr` works on it. A few patterns that come up often:

**Find every cell type with a phenotype on any axis**

```
called_abundance = c("A1 Expansion", "A2 Depletion", "A3 Near-loss", "A4 Ectopic/extra state")

affected = tbx16_impact_table_auto %>%
  filter(abundance_code %in% called_abundance |
         stringr::str_detect(identity_label, "^I[1-5]") %in% TRUE |
         stringr::str_detect(fitness_label,  "F[1-4]")  %in% TRUE) %>%
  select(cell_type, abundance_code, abundance_severity, identity_label, fitness_label)
```

**Separate losses from gains, and real negatives from open questions**

```
tbx16_impact_table_auto %>%
  mutate(abundance_call = case_when(
    abundance_code %in% c("A2 Depletion", "A3 Near-loss")           ~ "loss",
    abundance_code %in% c("A1 Expansion", "A4 Ectopic/extra state") ~ "gain",
    abundance_code == "A0 No change"                                ~ "unchanged",
    TRUE                                                            ~ "unknown"     # AU / AN
  )) %>%
  count(abundance_call)
```

**Split multi-label fitness calls into one row per label**

```
tbx16_impact_table_auto %>%
  select(cell_type, fitness_label, fitness_severity) %>%
  tidyr::separate_rows(fitness_label, fitness_severity, sep = "; ") %>%
  filter(fitness_label != "F0 No significant phenotype")
```

**See the evidence and genes behind one call**

```
row = tbx16_impact_table_auto %>% filter(cell_type == "fast-committed myocyte, pre-fusion")

row$identity_evidence      # which marker programs moved
row$fitness_evidence       # which fitness modules fired, with NES and q
row$degs[[1]]              # the DEGs themselves
row$pathways[[1]]          # enriched GO terms
cat(row$summary)           # everything above in one readable block
```

**Draw it on the lineage**

```
plot_phenotypes_from_impact(muscle_state_graph, tbx16_impact_table_auto, show_node_labels = TRUE)
```

On the graph, each node's **fill colour** shows its single most important phenotype, in this priority order:

| Node colour (legend label) | Assigned when |
|----------------------------|---------------|
| Severe phenotype | abundance is a loss (`A2`, `A3`) |
| Medium phenotype | otherwise, identity is not `I0` |
| Mild phenotype | otherwise, abundance is a gain (`A1`, `A4`) or any fitness call fired |
| No phenotype | none of the above |
| Not present (grey) | the cell type was not present above threshold |

The identity call is also drawn as a **glyph** on the node (`<<`, `>>`, `!!`, `<>`), so a depleted node that is *also* misspecified shows both. Fitness calls do not get their own mark on the static plot. Read them from the table, or from the tooltips with `interactive = TRUE`.

## Caveats before you draw conclusions

* **`I0` and `F0` with no evidence may mean "not tested".** Identity and fitness need DEGs. When a cell type has none (common for `A3` near-loss states, where few cells remain), identity defaults to `I0 Identity intact` with empty `identity_evidence`, and fitness may be `NA`. Check the `degs` list-column before calling such a cell type normal.
* **`AU` is not `A0`.** An undetermined cell type might have changed. It might be rare, or its abundance might vary too much between embryos to measure.
* **Severity measures size, not harm.** A `severe` expansion is as large a change as a `severe` depletion.
* **Missing rows were never assessed.** Cell types that were not present above threshold during the perturbation window are dropped from the table.
* **Identity calls are only as good as the lineage graph.** "Parent", "descendant" and "alternative fate" come from your `cell_state_graph`, so a missing or wrong edge changes which identity code fires.
* **Identity and fitness rankings depend on the empirical-FDR step.** If that step did not run, the DEG ranking falls back to the raw shrunken log fold change, which lets low-expression artifacts through. The per-cell-type phenotype tables record which ranking was used in a `deg_ranking` column (`efdr_weighted` or `unweighted_lfc`). See [Perturbation DEGs](https://cole-trapnell-lab.github.io/platt/perturbation_degs/).

_For the functions that build and plot the table, see [Phenotyping](https://cole-trapnell-lab.github.io/platt/phenotyping/) and the [`impact_to_phenos()`](reference/impact_to_phenos.md), [`plot_phenotypes_from_impact()`](reference/plot_phenotypes_from_impact.md) and [`summarize_impact_in_lineage_context()`](reference/summarize_impact_in_lineage_context.md) reference pages._
