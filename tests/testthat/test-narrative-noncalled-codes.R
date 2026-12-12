# AU (Undetermined) and AN (Not assessed) assert no phenotype, like A0 (NON_CALLED_ABUNDANCE_CODES).
# v3.1.1-r1 (2026-12-02): 2,722 cell-type summaries read "This cell type shows au undetermined." and
# undetermined cell types were sent to the LLM as if they had changed.

test_that("humanize_pheno_label strips every code shape, including AU and AN", {
  expect_equal(platt:::humanize_pheno_label("A2 Depletion"), "depletion")
  expect_equal(platt:::humanize_pheno_label("F1 Proliferation change"), "proliferation change")
  expect_equal(platt:::humanize_pheno_label("AU Undetermined"), "undetermined")
  expect_equal(platt:::humanize_pheno_label("AN Not assessed"), "not assessed")
  expect_equal(platt:::humanize_pheno_label("depleted"), "depleted")
  expect_equal(platt:::humanize_pheno_label("AUX1 something"), "aux1 something")  # not a code
})

test_that("only called abundance codes count as a phenotype", {
  ap <- tibble::tibble(
    cell_group = c("a", "b", "c", "d", "e", "e", "f"),
    abundance_code = c("A0 No change", "AU Undetermined", "AN Not assessed", "A2 Depletion",
                       "AU Undetermined", "A1 Expansion", NA))
  has <- function(ct) platt:::has_abundance_phenotype(ap, ct)
  expect_false(has("a"))
  expect_false(has("b"))
  expect_false(has("c"))
  expect_true(has("d"))
  expect_true(has("e"))   # one called row is enough
  expect_false(has("f"))
  expect_false(has("absent"))
  expect_false(platt:::has_abundance_phenotype(NULL, "a"))
})

test_that("the gene/pathway table leaves out undetermined and not-assessed cell types", {
  pw <- tibble::tibble(name = "Wnt signaling", description = "d", dysregulated_genes = "ctnnb1\u2193")
  it <- tibble::tibble(
    cell_type = c("called", "undetermined", "not_assessed"),
    abundance_code = c("A2 Depletion", "AU Undetermined", "AN Not assessed"),
    identity_label = "I0 Identity intact", fitness_label = "F0 Normal",
    llm_disrupted_pathways = list(pw, pw, pw),
    llm_other_dysregulated_genes = list(character(0), character(0), character(0)))
  out <- platt:::filter_and_pivot_dysregulated_genes(it, phenotype_types = "abundance")
  expect_equal(out$gene, "ctnnb1")
  expect_equal(out$cell_types[[1]], "called")
})

# v3.1.1-r1 after platt#83 (2026-12-02): the model still wrote "no change in abundance" for 14,157 of
# 41,226 undetermined / not-assessed cell types, because its context gave the bare code plus
# "Abundance change size: none".
test_that("undetermined and not-assessed abundance are stated, not given a size", {
  au <- platt:::abundance_context_lines("AU Undetermined", "none")
  expect_length(au, 1)
  expect_match(au, "^Abundance change: undetermined \\(")
  expect_match(au, "neither a change nor no change can be claimed")
  expect_false(any(grepl("size", au)))
  expect_equal(platt:::abundance_context_lines("unknown (underpowered)", NA), au)

  an <- platt:::abundance_context_lines("AN Not assessed", "none")
  expect_equal(an, "Abundance change: not assessed (abundance was not tested for this cell type)")
  expect_equal(platt:::abundance_context_lines("unknown (not tested)", NA), an)

  expect_equal(platt:::abundance_context_lines("A2 Depletion", "moderate"),
               c("Abundance change: A2 Depletion", "Abundance change size: medium"))
  expect_equal(platt:::abundance_context_lines("A0 No change", "none"),
               c("Abundance change: A0 No change", "Abundance change size: none"))
  expect_equal(platt:::abundance_context_lines(NA_character_, NA),
               c("Abundance change: NA", "Abundance change size: NA"))
})

# The parent's abundance is its CODE when codes exist, so the old test against "no_change" listed
# A0/AU/AN parents as phenotypes, and fitness was tested against "F0 Normal" while the label is
# "F0 No significant phenotype" (2,945 such lines in 4 v3.1.1 experiments, 2026-12-02).
test_that("a parent's non-called results are not listed as its phenotype", {
  parts <- function(ab, fi = "F0 No significant phenotype", id = "I0 Identity intact")
    platt:::parent_phenotype_parts(list(abundance = ab, fitness_label = fi, identity_label = id))
  for (none in c("A0 No change", "AU Undetermined", "AN Not assessed", "no_change",
                 "unknown (underpowered)", "unknown (not tested)", NA))
    expect_length(parts(none), 0)
  expect_length(parts("AU Undetermined", fi = "F0 Normal"), 0)
  expect_equal(parts("A2 Depletion"), "abundance: depletion")
  expect_equal(parts("depleted"), "abundance: depleted")   # dact fallback value
  expect_equal(parts("AU Undetermined", id = "I4 Fate switch / misspecification"),
               "identity: fate switch / misspecification")
  expect_equal(parts("A0 No change", fi = "F0 No significant phenotype; F1 Proliferation change"),
               "fitness: proliferation change")
  expect_length(platt:::parent_phenotype_parts(list()), 0)
})
