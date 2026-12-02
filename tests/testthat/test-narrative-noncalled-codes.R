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
