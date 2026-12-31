# edgeR for pseudobulked single-cell counts

One call tests one cell type in one comparison (knockout against control embryos).

```r
library(platt)

fit <- fit_edger(
  counts = counts,                     # sparse genes x cells UMI matrix, with gene and cell ids
  metadata = metadata                  # per cell: cell, embryo, group, collection, total_umis
)
fit$results                            # one row per gene
summary(fit)                           # what was learned, why genes were not tested, checks
write_edger_fit(fit, "fit.rds")
```

`total_umis` is the cell's UMI total over **all** genes. `group` is "knockout" or "control".

The parts of the method can be switched off one by one:

```r
fit_edger(counts, metadata, edger_settings(cell_dispersion = FALSE))        # embryo variability only
fit_edger(counts, metadata, edger_settings(embryo_dispersion = FALSE, cell_dispersion = FALSE),
          supplied_genes = genes)                                            # original edgeR
```

## How a gene flows through the default settings

| Step | Quantity | File |
|---|---|---|
| 1 | Embryo totals: Y_i = sum of the gene's UMIs, S_i = sum of all UMIs s_ij, f_i = sum s_ij^2 / S_i^2 | `deg_edger_inputs.R` |
| 2 | C, variability between cells of one embryo, from single-cell counts | `deg_edger_cell_variance.R` |
| 3 | B, variability between embryos of one collection and group, from embryo totals | `deg_edger_embryo_variance.R` |
| 2, 3 | Learned curve and spread; noisy genes are pulled toward the curve | `deg_edger_learned_prior.R` |
| 4 | Fold change, likelihood ratio, degrees of freedom, p-value | `deg_edger_test.R` |
| 5 | Is there enough information to test the gene? | `deg_edger_gene_filter.R` |
| | Benjamini-Hochberg over the tested genes; the fit object | `deg_edger.R` |

Shared by steps 3 and 4: `deg_edger_embryo_means.R` (expected counts at a given dispersion).
Original edgeR: `deg_edger_quasi_likelihood.R`. Settings and all constants: `deg_edger_settings.R`.
Versions and checksums: `deg_edger_provenance.R`. Figures from a saved fit: `deg_edger_diagnostics.R`.

## Equations

Notation: gene g, embryo i, cell j; collection k(i); a_i = 1 for a knockout embryo; phi_ig = B_g + C_g f_i.
Each equation has one function. Its header gives the same formula with assumptions and failure behaviour.

| Equation | Function | File (`R/`) |
|---|---|---|
| **Variance of an embryo total**: Var(Y_ig) = mu_ig + mu_ig^2 (B_g + C_g f_i), with f_i = sum_j s_ij^2 / S_i^2 | `edger_total_dispersion()`; f_i in `edger_summarize_embryos()` | `deg_edger_inputs.R` |
| **Expected counts**: log mu_ig = log S_i + gamma_g,k(i) + beta_g a_i, at the maximum of the likelihood | `edger_fit_embryo_means()` | `deg_edger_embryo_means.R` |
| **Adjusted likelihood of C**: single-cell negative binomial with mean s_ij Y_ig / S_i, minus 1/2 sum_i log K_ig | `edger_cell_log_likelihood()` | `deg_edger_cell_variance.R` |
| **Adjusted likelihood of B**: max over gamma, beta of the embryo likelihood, minus 1/2 log det(X'WX) | `edger_adjusted_profile_log_likelihood()` | `deg_edger_embryo_variance.R` |
| **Learned curve** (a median): m0 + m1 z_g + m2 z_g^2, z_g = standardized log expression | `edger_curve_height()`, `edger_expression_score()` | `deg_edger_learned_prior.R` |
| **Learned prior**: general level u_g ~ N(curve, tau^2) | `edger_normal_on_grid()` | `deg_edger_learned_prior.R` |
| **Collection level and shifts**: log B_gh ~ N(u_g + c_h, tau_c^2), c = 0 for the tested embryos | `edger_set_kernels()`, `edger_evidence_by_set()` | `deg_edger_learned_prior.R` |
| **Marginal likelihood** that curve, spreads and shifts maximize, minus weak penalties | `edger_log_marginal_likelihood()`, `edger_prior_objective()` | `deg_edger_learned_prior.R` |
| **Posterior** of log C_g, and of log B_g in the tested embryos | `edger_dispersion_posterior()` | `deg_edger_learned_prior.R` |
| **Embryo weights** w_ig = 1 / (1/mu_ig + B + C f_i) **and effect variance** v_g = 1 / sum_k [K_k O_k / (K_k + O_k)] | `edger_log_effect_variance()`; the sum in `edger_effect_information()` | `deg_edger_test.R`, `deg_edger_embryo_means.R` |
| **Uncertainty** U_g = Var_B[log v_g] + Var_C[log v_g], and M_g = E_B[log v_g] | `edger_effect_variance_uncertainty()` | `deg_edger_test.R` |
| **Degrees of freedom** nu_g = 2 trigamma^-1(U_g) | `edger_degrees_of_freedom()` | `deg_edger_test.R` |
| **Dispersion used in the test**: the B with log v_g(B, C_g) = M_g - log(nu_g/2) + digamma(nu_g/2) | `edger_dispersion_for_test()` | `deg_edger_test.R` |
| **Likelihood ratio** Lambda_g of the models with and without beta_g | `edger_likelihood_ratio()` | `deg_edger_test.R` |
| **p-value** p_g = P(F(1, nu_g) >= Lambda_g) | `edger_test_knockout_effect()` | `deg_edger_test.R` |
| **Gene filter**: tested if 3.29 SE_g <= log 4 | `edger_filter_standard_error()`, `edger_filter_genes()` | `deg_edger_gene_filter.R` |

Two points that are easy to misread:

- The curve is the **median** dispersion at an expression level. The expected value is higher: by exp(tau^2 / 2) for C,
  and by exp((tau^2 + tau_c^2) / 2) for B, whose tested set varies around the general level as well.
- Every set of embryos varies around the gene's general level u_g, the tested set as well. A set is the shared
  collections together, or one other collection. The learned tau_c decides how much the other collections count.

## Settings

The defaults are the benchmarked method.

| Setting | Default | Choices |
|---|---|---|
| `embryo_dispersion` | `TRUE` | Estimate B, the variability between embryos, for each gene |
| `cell_dispersion` | `TRUE` | Estimate C, the variability between cells, for each gene. Needs `embryo_dispersion` |
| `gene_filter` | `"detectable_fold_change"` | or `"supplied"` (you name the genes), `"none"` |
| `collection_effect` | `TRUE` | Compare embryos within collections. `FALSE` only with original edgeR |
| `knockout_effect` | `"shared"` | One effect for all collections and ages; the only choice so far |
| `priors_learned_from` | `"all_genes"` | or `"supplied_genes"`, the default when genes are supplied |
| `detectable_fold_change`, `detectable_standard_errors` | 4 and 3.29 | Any number above 1, above 0 |
| `keep_likelihoods` | `FALSE` | `TRUE` stores what `plot_edger_dispersions()` needs for its left panels |

With both kinds of variability off, this is original edgeR: one dispersion per cell type and a quasi-dispersion per gene.
It does have variability between embryos, but only this one shared part. Its default gene filter is `"supplied"`.

Four combinations were benchmarked, one component added at a time:

```r
fit_edger(counts, metadata, edger_settings(embryo_dispersion = FALSE, cell_dispersion = FALSE), genes)
fit_edger(counts, metadata, edger_settings(cell_dispersion = FALSE, gene_filter = "supplied"), genes)
fit_edger(counts, metadata, edger_settings(gene_filter = "supplied"), genes)
fit_edger(counts, metadata)
```

Every other combination runs but has `fit$settings$validated = FALSE`. Impossible ones stop.

## Extending

A new component is a new setting, off by default, so that existing results do not change. For example, a knockout
effect that differs between collections or changes with age is a new choice of `knockout_effect`:

1. Name the choice in `EDGER_SETTING_CHOICES`, and stop on combinations that make no sense in `edger_check_components()`.
2. Give the expected counts their new effect: `edger_fit_embryo_means()`. The variability between embryos (step 3) and
   the test (step 4) both use it. **Both must change**: if B is still estimated around one shared effect, real
   differences between collections count as embryo variability, and the test stays too cautious.
3. Decide what is tested (is there any effect, does it differ) and adapt `edger_test_knockout_effect()`, which has one
   degree of freedom for the effect today.
4. Benchmark it, then add it to `EDGER_VALIDATED_COMBINATIONS`. Until then its fits say `validated = FALSE`.

## The fit

| Part | Contents |
|---|---|
| `results` | Every gene: fold change, p-values, `eligible` (was it tested?), `not_tested_reason` |
| `cell_variance`, `embryo_variance` | C and B with 90% posterior intervals, **only genes that were fitted**; for B also the value used in the test and U_g (`log_variance_uncertainty`) |
| `priors` | Learned curves, spreads, collection shifts; the likelihoods if they were kept |
| `normalization`, `design` | Offsets and UMI totals; embryos, collections, design matrix |
| `diagnostics` | Convergence, warnings, numerical checks |
| `settings`, `provenance` | All resolved settings and constants; versions, checksums of code and counts |

With original edgeR, `embryo_variance` holds edgeR's own dispersions and so has other columns.
`cell_variance`, `priors$cell` and `priors$embryo` are NULL; `priors$quasi_dispersion` holds edgeR's prior.
`fit$diagnostics$absent_parts` says why a part is absent, or why a column of `results` is NA.

Public functions: `fit_edger()`, `edger_settings()`, `write_edger_fit()`, `read_edger_fit()`,
`plot_edger_dispersions()`, and the `print` and `summary` methods. All others are internal.

## Good to know

- **Fold change of a gene absent in one group.** It is not finite, and the reported value only means "very large".
  The p-value is well defined.
- **Two standard errors.** `standard_error` belongs to the test: log2 scale, the gene's own B and C, within
  collections, predicted for no change. It is not a confidence interval for a large change. The gene filter uses
  another one: natural log, medians of genes with similar UMIs, collections pooled. It is reported as
  `smallest_detectable_fold_change`.
- **Genes that did not converge**, or have no finite p-value, are never tested, with either method. They get the reason
  "fit did not converge", a warning gives their number, and `fit$diagnostics$genes_not_converged` lists them.
- **Supplied genes.** Every supplied gene counts as a test. One without UMIs in the shared collections counts as p = 1.
- **Fewer than 20 supplied genes** cannot describe a curve. With `priors_learned_from = "supplied_genes"`, all genes are
  then used, with a warning; `fit$priors$used_all_genes_instead` and `n_supplied_genes` record it.
- **At most 1,500 genes** teach the curve, evenly spaced in expression. Ties are ordered by gene id, so the order of
  the rows does not matter.
- **Which embryos.** Original edgeR uses all embryos. The improved test uses the collections with both groups; the
  others only inform B and C.
- **Numerical precision.** The parameters of the learned prior come from a numerical search. Rounding alone, for
  example another order of the embryos, can move p-values by up to about 1e-4, relative. Compare fits with that
  tolerance, not bit by bit. The module sorts embryos itself, so the order of the input does not matter.

## Requirements

edgeR 4.4.2 and limma 3.62.2. Other versions stop, because they give different p-values.

## Tests

`tests/testthat/test-deg-edger-*.R`, made-up data only. They are skipped where the two versions above are missing.
