# summarize_impact_in_lineage_context() without an LLM: a three-state lineage
# (prog -> a, prog -> b) with synthetic DEGs and phenotype calls.

impact_fixture <- function() {
    g <- igraph::graph_from_data_frame(
        data.frame(from = c("prog", "prog"), to = c("a", "b")),
        directed = TRUE
    )
    set_genes <- paste0("s", 1:20)
    other_genes <- paste0("o", 1:80)
    all_genes <- c(set_genes, other_genes)
    # In "a", the significant DEGs are exactly the 20 "set_up" genes; in "prog"
    # and "b" nothing is significant. "b" has no DEG rows at all.
    degs <- dplyr::bind_rows(
        tibble::tibble(
            cell_group = "a", gene_short_name = all_genes,
            perturb_to_ctrl_p_value = ifelse(all_genes %in% set_genes, 1e-6, 0.8),
            perturb_to_ctrl_shrunken_lfc = ifelse(all_genes %in% set_genes, -1.5, 0.01),
            present_above_thresh = TRUE
        ),
        tibble::tibble(
            cell_group = "prog", gene_short_name = all_genes,
            perturb_to_ctrl_p_value = 0.9, perturb_to_ctrl_shrunken_lfc = 0,
            present_above_thresh = TRUE
        )
    )
    ontology <- dplyr::bind_rows(
        tibble::tibble(gs_name = "SET_UP", gene_short_name = set_genes),
        tibble::tibble(gs_name = "SET_OTHER", gene_short_name = other_genes[1:20])
    )
    list(
        g = g,
        target_gene_expression = tibble::tibble(cell_group = "prog", gene_short_name = "tgt"),
        dact_results = tibble::tibble(cell_group = c("prog", "a", "b")),
        degs = degs,
        ref_expression = tibble::tibble(cell_group = character(), gene_short_name = character()),
        ontologies = list(BP = ontology),
        abundance_phenotypes = tibble::tibble(
            cell_group = c("prog", "a", "b"),
            abundance_code = c("A0 No change", "A2 Depletion", "A3 Near-loss"),
            abundance_severity = c("none", "moderate", "severe")
        ),
        fitness_phenotypes = tibble::tibble(
            cell_group = c("prog", "a", "a"),
            fitness_label = c("F0 No significant phenotype", "F1 Proliferation decrease", "F2 Apoptosis activation"),
            severity = c("none", "moderate", "severe"),
            evidence = c("", "Proliferation_S NES=-1.80 q=0.01", "Apoptosis NES=2.20 q=0.001")
        ),
        identity_phenotypes = tibble::tibble(
            cell_group = c("prog", "a", "b"),
            identity_label = c("I0 Identity intact", "I3 Program failure within identity", "I0 Identity intact"),
            evidence = NA_character_
        )
    )
}

run_impact <- function(fx, ...) {
    suppressMessages(summarize_impact_in_lineage_context(
        target_gene_expression = fx$target_gene_expression,
        dact_results = fx$dact_results,
        degs = fx$degs,
        ref_expression = fx$ref_expression,
        ontologies = fx$ontologies,
        combined_psg = fx$g,
        abundance_phenotypes = fx$abundance_phenotypes,
        fitness_phenotypes = fx$fitness_phenotypes,
        identity_phenotypes = fx$identity_phenotypes,
        ...
    ))
}

test_that("summarize_impact_in_lineage_context is exported", {
    expect_true("summarize_impact_in_lineage_context" %in% getNamespaceExports("platt"))
})

test_that("without llm_fun or ai_notes_path it builds the impact table", {
    fx <- impact_fixture()
    res <- run_impact(fx)

    expect_setequal(res$cell_type, c("prog", "a", "b"))
    a <- res[res$cell_type == "a", ]
    expect_equal(a$abundance_code, "A2 Depletion")
    expect_equal(a$identity_label, "I3 Program failure within identity")
    expect_equal(a$fitness_label, "F1 Proliferation decrease; F2 Apoptosis activation")
    expect_true(is.na(a$not_assessed_reason))
    # "b" has no DEG rows: kept, marked, abundance call preserved
    b <- res[res$cell_type == "b", ]
    expect_equal(b$not_assessed_reason, "no_deg_rows")
    expect_equal(b$abundance_code, "A3 Near-loss")
    # LLM columns are dropped by default when llm_fun is NULL
    expect_false(any(c("llm_summary", "lineage_context_summary",
                       "llm_disrupted_pathways", "llm_other_dysregulated_genes") %in% names(res)))
    # No pathway source supplied: every pathway is tested, and SET_UP is enriched in "a"
    expect_true("SET_UP" %in% a$pathways[[1]]$pathway)
    expect_false("SET_OTHER" %in% a$pathways[[1]]$pathway)
    # No perturbation_description: no "Perturbation:" line
    expect_false(grepl("Perturbation:", a$summary, fixed = TRUE))
    # The result feeds straight into impact_to_phenos()
    expect_s3_class(impact_to_phenos(res), "tbl_df")
})

test_that("drop_llm_columns = FALSE keeps the LLM columns", {
    res <- run_impact(impact_fixture(), drop_llm_columns = FALSE)
    expect_true(all(c("llm_summary", "llm_disrupted_pathways") %in% names(res)))
})

test_that("a supplied pathway source with nothing for a cell type skips enrichment", {
    empty_notes <- withr::local_tempdir()
    res <- run_impact(impact_fixture(), ai_notes_path = empty_notes)
    expect_equal(nrow(res$pathways[[which(res$cell_type == "a")]]), 0)
})

test_that("sig_pathways_by_cell_type restricts enrichment to the listed pathways", {
    fx <- impact_fixture()
    keep_other_only <- list(a = tibble::tibble(pathway = "SET_OTHER"))
    res <- run_impact(fx, sig_pathways_by_cell_type = keep_other_only)
    expect_false("SET_UP" %in% res$pathways[[which(res$cell_type == "a")]]$pathway)
    # The restricted universe is the listed pathways' own genes, so list two
    res2 <- run_impact(fx, sig_pathways_by_cell_type = list(a = tibble::tibble(pathway = c("SET_UP", "SET_OTHER"))))
    expect_true("SET_UP" %in% res2$pathways[[which(res2$cell_type == "a")]]$pathway)
})

test_that("get_descendants and get_roots are exported and walk the lineage", {
    expect_true(all(c("get_descendants", "get_roots") %in% getNamespaceExports("platt")))
    g <- impact_fixture()$g
    expect_setequal(get_descendants("prog", g), c("a", "b"))
    expect_equal(get_roots("a", g), "prog")
    expect_equal(get_descendants("missing", g), character(0))
})
