# Directory name of a cell type's AI notes: dash_filename() after spelling out
# prime marks (a prime not followed by a letter -> " prime" / " double prime"),
# or "Kolmer-Agduhr neuron, spinal cord (KA')" and "(KA'')" share one directory.
# "Kupffer's vesicle" is unchanged. Must match the writers: sulston's
# sanitize_name and zscapetools::ai_note_dirname.
ai_note_dirname <- function(x) {
  x <- gsub("(''|\u2033)(?![A-Za-z])", " double prime", x, perl = TRUE)
  x <- gsub("('|\u2032)(?![A-Za-z])", " prime", x, perl = TRUE)
  blogdown:::dash_filename(x)
}

# Load one cell type's precomputed sig_pathways.rds (Sulston's marker-specificity
# fgsea output) from a directory laid out as <path>/<ai_note_dirname(ct)>/sig_pathways.rds.
# Standalone so callers who only want the pathway restriction, not the markdown
# background files, can use it through `sig_pathways_path`.
load_sig_pathways_for_cell_type <- function(ct, sig_pathways_path) {
  rds_path <- file.path(sig_pathways_path, ai_note_dirname(ct), "sig_pathways.rds")
  if (fs::file_exists(rds_path)) {
    tryCatch(
      readRDS(rds_path),
      error = function(e) {
        message(paste("Error loading sig_pathways.rds for", ct, ":", e$message))
        return(NULL)
      }
    )
  } else {
    message(paste("No sig_pathways.rds file found for cell type", ct))
    return(NULL)
  }
}

load_ai_precompute_for_cell_types <- function(cell_types, ai_notes_path = "../../../ai_notes/cell_types/") {
  breakFun <- function(x) {
    if (nchar(x) == 0) {
      return("\n\n")
    } else {
      return(x)
    }
  }

  # bg_type may list several names; the first that exists is read.
  read_cell_type_background <- function(ct, ai_notes_path, bg_type = "genetic_req.md") {
    candidates <- paste(ai_notes_path, ai_note_dirname(ct), bg_type, sep = "/")
    ai_bg_path <- candidates[fs::file_exists(candidates)][1]
    if (!is.na(ai_bg_path)) {
      storeLines <- readLines(ai_bg_path, warn = FALSE)
      bg_content <- paste0(storeLines, collapse = "\n")
      return(bg_content)
    } else {
      message(paste("No", paste(bg_type, collapse = " or "), "file found for cell type", ct))
      return(NA_character_)
    }
  }

  # Sulston replaced genetic_req.md with genetic_req_narrative.md (sulston 8c78f81); read either.
  ai_gen_req_bg <- lapply(cell_types, read_cell_type_background, ai_notes_path = ai_notes_path,
                          bg_type = c("genetic_req_narrative.md", "genetic_req.md"))
  names(ai_gen_req_bg) <- cell_types

  ai_kinetic_bg <- lapply(cell_types, read_cell_type_background, ai_notes_path = ai_notes_path, bg_type = "kinetic_summary.md")
  names(ai_kinetic_bg) <- cell_types

  ai_lineage_bg <- lapply(cell_types, read_cell_type_background, ai_notes_path = ai_notes_path, bg_type = "lineage_summary.md")
  names(ai_lineage_bg) <- cell_types

  # pathway_summary.md and regulator_pathway_summary.md are no longer read:
  # Sulston stopped writing them (neither was shown on the portal). The impact
  # prompt gets the cell type's genes-required claims instead (cell_type_claims
  # in summarize_impact_in_lineage_context).

  ai_summary_bg <- lapply(cell_types, read_cell_type_background, ai_notes_path = ai_notes_path, bg_type = "summary.md")
  names(ai_summary_bg) <- cell_types

  # Load sig_pathways.rds for each cell type
  sig_pathways <- lapply(cell_types, load_sig_pathways_for_cell_type, sig_pathways_path = ai_notes_path)
  names(sig_pathways) <- cell_types

  bg_tibble <- tibble(
    cell_type = names(ai_gen_req_bg),
    genetic_req_background = unlist(ai_gen_req_bg),
    kinetic_background = unlist(ai_kinetic_bg),
    lineage_background = unlist(ai_lineage_bg),
    summary_background = unlist(ai_summary_bg),
    sig_pathways = sig_pathways
  )

  return(bg_tibble)
}

# Repeated-glyph arrow encoding the MAGNITUDE of a fold change, so larger
# effects get more arrows and a gene list sorted by |LFC| reads with a
# monotonically shrinking arrow stack. Direction comes from dysreg_type (or the
# sign of the shrunken log2 fold change); the count is bucketed by |log2FC|
# against `breaks` (default: <1 -> 1 arrow, 1-2 -> 2, >=2 -> 3). No detectable
# direction -> "" (no arrow). Vectorized. Kept as one helper so format_goi and
# format_pathway_regulatory_genes speak the same arrow language.
magnitude_arrow <- function(lfc, dysreg_type = NA_character_, breaks = c(1, 2)) {
  up <- "\u2191"
  down <- "\u2193"
  dir <- dplyr::case_when(
    !is.na(dysreg_type) & dysreg_type == "Overexpressed" ~ 1,
    !is.na(dysreg_type) & dysreg_type == "Underexpressed" ~ -1,
    !is.na(lfc) & lfc > 0 ~ 1,
    !is.na(lfc) & lfc < 0 ~ -1,
    TRUE ~ 0
  )
  n <- ifelse(
    is.na(lfc), 1L,
    1L + as.integer(abs(lfc) >= breaks[1]) + as.integer(abs(lfc) >= breaks[2])
  )
  glyph <- dplyr::case_when(dir > 0 ~ up, dir < 0 ~ down, TRUE ~ "")
  ifelse(glyph == "", "", strrep(glyph, n))
}

# Build the per-cell "genes of interest" line. Two compartments -- regulators
# (transcription factors, i.e. genes in `genes_of_interest`) first, then all
# other dysregulated genes -- so the prose the LLM writes (which may name any
# significant DEG, not just regulators) is anchored to something the reader can
# see. Within each compartment genes are sorted by |log2FC| descending (largest
# effect first; NA/zero LFC last, alphabetical), carry magnitude arrows, and are
# capped at `max_per_compartment` with a trailing "[+K more]".
format_goi <- function(cell_type_degs, genes_of_interest = NULL,
                       max_per_compartment = 15) {
  empty <- list(goi_vector_sorted = character(0), goi_line = "none")
  if (
    is.null(cell_type_degs) ||
      !is.data.frame(cell_type_degs) ||
      nrow(cell_type_degs) == 0 ||
      !"gene_short_name" %in% colnames(cell_type_degs)
  ) {
    return(empty)
  }
  df <- cell_type_degs
  if (!"dysreg_type" %in% colnames(df)) df$dysreg_type <- NA_character_
  if (!"perturb_to_ctrl_shrunken_lfc" %in% colnames(df)) {
    df$perturb_to_ctrl_shrunken_lfc <- NA_real_
  }
  df <- df %>%
    dplyr::filter(!is.na(gene_short_name), nzchar(gene_short_name)) %>%
    dplyr::distinct(gene_short_name, .keep_all = TRUE) %>%
    dplyr::mutate(
      lfc = perturb_to_ctrl_shrunken_lfc,
      abs_lfc = abs(lfc),
      arrow = magnitude_arrow(lfc, dysreg_type),
      gene_arrow = paste0(gene_short_name, arrow),
      # Case-insensitive: some regulators are listed lowercase in the panel but
      # appear uppercase in the DEG table (e.g. RNF14 vs rnf14); a case-sensitive
      # match wrongly dropped them into the non-regulator compartment.
      is_regulator = if (!is.null(genes_of_interest)) {
        tolower(gene_short_name) %in% tolower(genes_of_interest)
      } else {
        FALSE
      }
    )
  if (nrow(df) == 0) return(empty)

  render_compartment <- function(sub) {
    if (nrow(sub) == 0) return(character(0))
    # arrange() sends NA abs_lfc to the end even under desc(), so NA/zero-effect
    # genes fall to the bottom of the compartment with an alphabetical tiebreak.
    genes <- sub %>%
      dplyr::arrange(dplyr::desc(abs_lfc), gene_short_name) %>%
      dplyr::pull(gene_arrow)
    if (length(genes) > max_per_compartment) {
      extra <- length(genes) - max_per_compartment
      genes <- c(genes[seq_len(max_per_compartment)], paste0("[+", extra, " more]"))
    }
    genes
  }

  reg <- render_compartment(df %>% dplyr::filter(is_regulator))
  oth <- render_compartment(df %>% dplyr::filter(!is_regulator))
  goi_vector_sorted <- c(reg, oth)
  if (length(goi_vector_sorted) == 0) return(empty)
  list(
    goi_vector_sorted = goi_vector_sorted,
    goi_line = paste(goi_vector_sorted, collapse = ", ")
  )
}

format_pathway_regulatory_genes <- function(goi_in_pathway, degs_of_interest) {
  if (is.null(degs_of_interest) ||
    !is.data.frame(degs_of_interest) ||
    !"gene_short_name" %in% colnames(degs_of_interest) ||
    is.null(goi_in_pathway) || length(goi_in_pathway) == 0) {
    return("")
  }
  # Ensure columns exist
  if (!"dysreg_type" %in% colnames(degs_of_interest)) {
    degs_of_interest$dysreg_type <- NA_character_
  }
  if (!"perturb_to_ctrl_shrunken_lfc" %in% colnames(degs_of_interest)) {
    degs_of_interest$perturb_to_ctrl_shrunken_lfc <- NA_real_
  }
  goi_df <- degs_of_interest %>%
    filter(gene_short_name %in% goi_in_pathway) %>%
    mutate(
      lfc = perturb_to_ctrl_shrunken_lfc,
      arrow = magnitude_arrow(lfc, dysreg_type),
      gene_arrow = paste0(gene_short_name, arrow)
    ) %>%
    # |LFC| descending so the arrow stack shrinks down the list (NA last).
    arrange(dplyr::desc(abs(lfc)), gene_short_name)
  paste(goi_df$gene_arrow, collapse = ", ")
}

# Strip the leading A#/F#/I# code token from a phenotype label so an ancestor's
# phenotype, when quoted in a no-signal cell's summary, reads in plain words --
# the reader never sees the coding scheme. "F1 Proliferation change" ->
# "proliferation change"; a plain word like "depleted" is returned unchanged.
humanize_pheno_label <- function(x) {
  x <- as.character(x)
  tolower(sub("^\\s*[AFI][0-9]\\s+", "", x))
}

# Build a gene-allowlist map for the LLM impact call.
# Returns a named list keyed by lowercase gene symbol, with values
# "up" / "down" / "any" based on the sign of perturb_to_ctrl_shrunken_lfc.
# Empty list when the DEG tibble is absent or has no gene column.
build_allowed_degs_map <- function(deg_tbl) {
  if (is.null(deg_tbl) || !is.data.frame(deg_tbl) || nrow(deg_tbl) == 0) {
    return(list())
  }
  if (!"gene_short_name" %in% colnames(deg_tbl)) {
    return(list())
  }
  lfc_col <- "perturb_to_ctrl_shrunken_lfc"
  tbl <- deg_tbl %>%
    dplyr::filter(!is.na(gene_short_name), nzchar(gene_short_name)) %>%
    dplyr::distinct(gene_short_name, .keep_all = TRUE)
  if (nrow(tbl) == 0) {
    return(list())
  }
  direction <- if (lfc_col %in% colnames(tbl)) {
    lfc <- tbl[[lfc_col]]
    dplyr::case_when(
      is.na(lfc) ~ "any",
      lfc > 0 ~ "up",
      lfc < 0 ~ "down",
      TRUE ~ "any"
    )
  } else {
    rep("any", nrow(tbl))
  }
  setNames(as.list(direction), tolower(tbl$gene_short_name))
}

# Helper: Build pathway_tbl for an ancestor
build_pathway_tbl <- function(info, sig_p_val_thresh, top_n_pathways) {
  pathway_tbl <- tibble()
  if (!is.null(info$deg_enrichment_in_specific_pathways) && nrow(info$deg_enrichment_in_specific_pathways) > 0) {
    sig_pathways <- info$deg_enrichment_in_specific_pathways %>%
      filter(pval < sig_p_val_thresh) %>%
      group_by(ontology) %>%
      slice_min(order_by = pval, n = top_n_pathways, with_ties = FALSE) %>%
      arrange(ontology, pval)
    if (nrow(sig_pathways) > 0) {
      pathway_tbl <- sig_pathways %>%
        mutate(
          regulatory_genes = purrr::map_chr(
            genes_of_interest_in_pathway,
            ~ format_pathway_regulatory_genes(.x, info$degs_of_interest)
          )
        )
    }
  }
  pathway_tbl
}

#' Get All Descendants of a Cell State in a State Graph
#'
#' Retrieves every downstream descendant of a given cell state, the
#' counterpart to [get_all_parents()] in the other direction.
#'
#' @param cell_type The cell state for which to find descendants.
#' @param combined_psg A `cell_state_graph` object or an `igraph`.
#'
#' @return A character vector of descendant node names, excluding `cell_type`
#'   itself. Returns an empty character vector if `cell_type` is not in the
#'   graph or has no descendants.
#'
#' @export
get_descendants <- function(cell_type, combined_psg) {
  g <- coerce_state_graph(combined_psg)
  if (!cell_type %in% igraph::V(g)$name) {
    return(character(0))
  }
  igraph::subcomponent(g, cell_type, mode = "out") %>%
    names() %>%
    setdiff(cell_type)
}

#' Get the Root Nodes of a Cell State's Connected Component
#'
#' Finds every node with no incoming edges in the connected component
#' containing `ct`, i.e. the origin(s) of `ct`'s lineage, treating the graph
#' as undirected for the purpose of finding the component.
#'
#' @param ct The cell state whose component's roots should be found.
#' @param combined_psg A `cell_state_graph` object or an `igraph`.
#'
#' @return A character vector of root node names in `ct`'s connected
#'   component. Returns an empty character vector if `ct` is not in the graph.
#'
#' @export
get_roots <- function(ct, combined_psg) {
  g <- coerce_state_graph(combined_psg)
  # Find all vertices in the connected component containing ct
  if (!ct %in% igraph::V(g)$name) {
    return(character(0))
  }
  component_nodes <- igraph::subcomponent(g, ct, mode = "all") %>% names()
  # Roots are nodes in this component with no incoming edges
  roots <- component_nodes[
    sapply(component_nodes, function(v) length(igraph::neighbors(g, v, mode = "in")) == 0)
  ]
  roots
}

humanize_pathway_name <- function(pathway) {
  # Remove ontology prefix (e.g., "GOBP_", "GOMF_", "GOCC_")
  pathway <- sub("^(GOBP_|GOMF_|GOCC_)", "", pathway)
  # Replace underscores with spaces
  pathway <- gsub("_", " ", pathway)
  # Make lower case, then capitalize first letter
  pathway <- stringr::str_to_sentence(pathway)
  pathway
}

# --- DACT literature-expectation grounding (consumes the EXISTING forecast) ----
# The per-cell DACT expectation output (dact_expectations.tsv, produced upstream)
# already carries literature citations, but they sit in the verbose `thinking`
# field rather than the summary-ready `rationale`. These helpers surface a
# compact, cited "Literature expectation" line from that existing output so the
# summary prompts can ground the expectation in the key papers. They do NOT
# change how expectations are generated.
extract_dact_pmids <- function(x, max_n = 4L) {
  if (is.null(x) || all(is.na(x))) return(character(0))
  ids <- unique(unlist(stringr::str_extract_all(as.character(x), "PMID\\d+")))
  utils::head(ids, max_n)
}

build_dact_grounding <- function(expectation, rationale, thinking) {
  exp <- if (is.null(expectation) || is.na(expectation)) "" else trimws(as.character(expectation))
  rat <- if (is.null(rationale) || is.na(rationale)) "" else trimws(as.character(rationale))
  if (!nzchar(exp) && !nzchar(rat)) return("")
  pmids <- unique(c(extract_dact_pmids(thinking), extract_dact_pmids(rationale)))
  refs <- if (length(pmids)) paste0(" [", paste0("@", pmids, collapse = "; "), "]") else ""
  body <- if (nzchar(rat)) rat else exp
  lead <- if (nzchar(exp)) paste0(exp, " — ") else ""
  paste0(lead, body, refs)
}

# Compact cited grounding for one cell type, looked up from the loaded table.
dact_grounding_for <- function(ct, dact_expectations) {
  if (is.null(dact_expectations) || !is.data.frame(dact_expectations) || nrow(dact_expectations) == 0)
    return("")
  key <- intersect(c("cell_group", "cell_type"), colnames(dact_expectations))
  if (length(key) == 0) return("")
  row <- dact_expectations[!is.na(dact_expectations[[key[1]]]) & dact_expectations[[key[1]]] == ct, , drop = FALSE]
  if (nrow(row) == 0) return("")
  exp <- if ("expectation" %in% names(row)) row[["expectation"]][1] else if ("lit_expectation" %in% names(row)) row[["lit_expectation"]][1] else NA
  rat <- if ("rationale" %in% names(row)) row[["rationale"]][1] else NA
  thk <- if ("thinking" %in% names(row)) row[["thinking"]][1] else NA
  build_dact_grounding(exp, rat, thk)
}

# The words the narrative prompt uses for an `abundance_severity` tier.
#
# The tier is a bucket of |change in log abundance| (assign_abundance_severity),
# unsigned and blind to whether the change is harmful, so a 7-fold expansion is
# "severe". Shown to a language model as "Abundance severity: severe" it reads as
# a verdict on how bad the change is. Describe the size instead (platt#58, part
# a). The stored column and its values are unchanged; renaming them is part b.
abundance_magnitude_words <- function(tier) {
  words <- c(none = "none", mild = "small", moderate = "medium", severe = "large")
  out <- unname(words[tolower(trimws(as.character(tier)))])
  ifelse(is.na(out), as.character(tier), out)
}

summarize_cell_type_impact <- function(
  ct,
  perturbation_description = NULL,
  target_gene_expression,
  dact_results,
  degs,
  ref_expression,
  ontologies,
  ai_notes_path = NULL,
  sig_p_val_thresh = 0.05,
  genes_of_interest = NULL,
  empirical_p_thresh = 1.0,
  power_thresh = 0.8,
  top_n_pathways = 5,
  abundance_phenotypes = NULL,
  fitness_phenotypes = NULL,
  identity_phenotypes = NULL, # <-- NEW ARGUMENT
  dact_expectations = NULL, # per-cell literature expectation output (expectation/rationale/thinking)
  effect_type = NULL, # "Cell-autonomous" / "Non-autonomous" for this summarize pass
  # Precomputed marker-specificity GSEA (fgsea output with a `pathway` column),
  # as a named list keyed by cell type: the same content ai_notes_path supplies
  # from <ai_notes_path>/<dir>/sig_pathways.rds, without the directory convention.
  # Checked first.
  sig_pathways_by_cell_type = NULL,
  # Directory of per-cell-type sig_pathways.rds files in the ai_notes_path layout,
  # without the markdown background files. Checked after sig_pathways_by_cell_type
  # and before ai_notes_path.
  sig_pathways_path = NULL
) {
  # 1. Abundance change (from abundance_phenotypes if available)
  abundance_row <- if (!is.null(abundance_phenotypes)) {
    abundance_phenotypes %>% filter(cell_group == ct)
  } else {
    tibble()
  }
  abundance_code <- if (nrow(abundance_row) > 0) abundance_row$abundance_code[1] else NA_character_
  abundance_severity <- if (nrow(abundance_row) > 0) abundance_row$abundance_severity[1] else NA_character_

  # Fallback to dact_results if abundance_phenotypes is not available
  dact_row <- dact_results %>% filter(cell_group == ct)
  abundance_summary <- if (!is.na(abundance_code)) {
    abundance_code
  } else if (nrow(dact_row) > 0 && all(c("delta_q_value", "delta_log_abund") %in% colnames(dact_row))) {
    # An empty q-value means the contrast was not tested (hooke's `support_by`
    # guard, or a likelihood-ratio fit that failed). That is neither a change
    # nor a null, and `if (NA < x)` is an error.
    if (is.na(dact_row$delta_q_value[1])) {
      "unknown (not tested)"
    } else if (dact_row$delta_q_value[1] < sig_p_val_thresh) {
      if (dact_row$delta_log_abund[1] < 0) {
        "depleted"
      } else if (dact_row$delta_log_abund[1] > 0) {
        "enriched"
      } else {
        "significant_no_direction"
      }
    } else {
      # Calling a non-significant result "no_change" claims we could have seen
      # a change worth calling and did not. `power` cannot support that claim:
      # it is Hooke's observed_power, a restatement of delta_p_value, so it
      # tracks the observed effect rather than how precisely the cell type was
      # measured. `power_at_margin` is effect-independent and is the quantity
      # the claim actually needs.
      #
      # Absent (tables predating Hooke 0.0.3) or NA means the claim cannot be
      # made, so the narrative says so instead of asserting no change.
      pam <- if ("power_at_margin" %in% colnames(dact_row)) {
        suppressWarnings(as.numeric(dact_row$power_at_margin[1]))
      } else {
        NA_real_
      }
      if (!is.na(pam) && pam >= power_thresh) {
        "no_change"
      } else {
        "unknown (underpowered)"
      }
    }
  } else {
    NA_character_
  }

  # 2. Fitness phenotype (from fitness_phenotypes if available)
  fitness_rows <- if (!is.null(fitness_phenotypes)) {
    fitness_phenotypes %>% filter(cell_group == ct)
  } else {
    tibble()
  }
  fitness_label <- if (nrow(fitness_rows) > 0) paste(unique(fitness_rows$fitness_label), collapse = "; ") else NA_character_
  fitness_severity <- if (nrow(fitness_rows) > 0) paste(unique(fitness_rows$severity), collapse = "; ") else NA_character_
  fitness_evidence <- if (nrow(fitness_rows) > 0) paste(unique(fitness_rows$evidence), collapse = "; ") else NA_character_

  # 3. Identity/maturation phenotype (from identity_phenotypes if available)
  identity_rows <- if (!is.null(identity_phenotypes)) {
    identity_phenotypes %>% filter(cell_group == ct)
  } else {
    tibble()
  }
  identity_label <- if (nrow(identity_rows) > 0) paste(unique(identity_rows$identity_label), collapse = "; ") else NA_character_
  identity_evidence <- if (nrow(identity_rows) > 0) paste(unique(identity_rows$evidence), collapse = "; ") else NA_character_

  # 4. DEGs and key regulatory genes.
  # Foreground for BOTH the FORA/GO enrichment and the named genes-of-interest is
  # the artifact-aware set: genes whose standardized effect stands out beyond the
  # control-sampling-artifact null (empirical_p <= empirical_p_thresh). Unlike a
  # nominal-p foreground, this drops the low-expression artifact calls that
  # otherwise drown real on-lineage programs; unlike the BH empirical_fdr, it
  # resolves per gene and does not hit the per-cell FDR floor. Falls back to
  # nominal p when the empirical_p column is absent (undecorated tables).
  cell_type_degs <- degs %>% filter(cell_group == ct)
  # Every gene tested in this cell type, before the significance filter: the ORA
  # universe when no pathway restriction was supplied at all (see step 5).
  all_tested_genes <- unique(cell_type_degs$gene_short_name)
  all_tested_genes <- all_tested_genes[!is.na(all_tested_genes) & nzchar(all_tested_genes)]
  # Whether the abundance analysis judged this cell type reliably present in the
  # experiment (longest-contiguous window above the abundance threshold; see
  # assembly_utils.R). Captured from the full cell DEGs BEFORE the empirical_p
  # filter so it survives even when the significant set is empty. Cells that are
  # not present-above-threshold cannot be captured by this perturbation; they get
  # no LLM interpretation and are kept in the impact table as not-assessed rows
  # (mark_not_assessed_cell_types()).
  cell_present_above_thresh <- "present_above_thresh" %in% names(cell_type_degs) &&
    isTRUE(any(cell_type_degs$present_above_thresh, na.rm = TRUE))
  # No DEG rows at all (e.g. no perturbed pseudobulks for an ablated cell type) also reads as not present above;
  # mark_not_assessed_cell_types() tells the two apart for the impact table.
  cell_has_deg_rows <- nrow(cell_type_degs) > 0
  if (!is.null(empirical_p_thresh) && empirical_p_thresh < 1 &&
      "empirical_p" %in% colnames(cell_type_degs)) {
    cell_type_degs <- cell_type_degs %>%
      filter(!is.na(empirical_p), empirical_p <= empirical_p_thresh)
  } else {
    cell_type_degs <- cell_type_degs %>%
      filter(perturb_to_ctrl_p_value < sig_p_val_thresh)
  }
  degs_of_interest <- if (!is.null(genes_of_interest)) {
    cell_type_degs %>% filter(tolower(gene_short_name) %in% tolower(genes_of_interest))
  } else {
    cell_type_degs
  }
  # goi_line now spans ALL significant DEGs (regulators first, then the rest) so
  # the LLM prose -- which may name any significant DEG -- stays anchored to
  # something the reader sees. `degs_of_interest` (regulators only) is still used
  # below for pathway regulatory-gene chips and for the has_regulator_goi gate.
  # max_per_compartment is tunable (see plan open items).
  goi <- format_goi(cell_type_degs, genes_of_interest, max_per_compartment = 15)

  # 5. Pathway enrichment. fora() is restricted to the pathways an ancestor
  # flagged as significant (Sulston's precomputed marker-specificity GSEA), read
  # from the first source supplied: sig_pathways_by_cell_type, sig_pathways_path,
  # then ai_notes_path. If a source was supplied but holds nothing for this cell
  # type, enrichment is skipped, exactly as before. Only when NO source is
  # supplied (a standalone run, e.g. with llm_fun = NULL) is every pathway in each
  # ontology tested, against every gene measured in this cell type.
  has_pathway_source <- !is.null(sig_pathways_by_cell_type) || !is.null(sig_pathways_path) || !is.null(ai_notes_path)
  sig_pathways <- NULL
  if (!is.null(sig_pathways_by_cell_type) && ct %in% names(sig_pathways_by_cell_type)) {
    sig_pathways <- sig_pathways_by_cell_type[[ct]]
  }
  if (is.null(sig_pathways) && !is.null(sig_pathways_path)) {
    sig_pathways <- load_sig_pathways_for_cell_type(ct, sig_pathways_path)
  }
  if (is.null(sig_pathways) && !is.null(ai_notes_path)) {
    precompute_data <- load_ai_precompute_for_cell_types(cell_types = ct, ai_notes_path = ai_notes_path)
    sig_pathways <- precompute_data$sig_pathways[[1]]
  }
  if (is.null(sig_pathways) || !is.data.frame(sig_pathways)) {
    sig_pathways <- tibble::tibble(pathway = character())
  }
  ancestor_specific_pathways <- sig_pathways %>%
    distinct(pathway) %>%
    rename(gs_name = pathway)
  deg_genes <- cell_type_degs$gene_short_name
  fora_res_list <- list()
  for (ont in names(ontologies)) {
    gene_set <- ontologies[[ont]]
    pathway_gene_sets <- split(gene_set$gene_short_name, gene_set$gs_name)
    if (!is.null(ancestor_specific_pathways) && nrow(ancestor_specific_pathways) > 0) {
      candidate_pathways <- pathway_gene_sets[names(pathway_gene_sets) %in% ancestor_specific_pathways$gs_name]
      universe_genes <- unique(unlist(candidate_pathways))
    } else if (!has_pathway_source) {
      candidate_pathways <- pathway_gene_sets
      universe_genes <- all_tested_genes
    } else {
      next
    }
    if (length(universe_genes) > 0 && length(candidate_pathways) > 0) {
      fora_res <- suppressWarnings(
        fgsea::fora(
          genes = deg_genes,
          pathways = candidate_pathways,
          universe = universe_genes
        )
      )
      fora_res_list[[ont]] <- fora_res %>%
        arrange(pval) %>%
        mutate(ontology = ont)
    }
  }
  fora_res <- bind_rows(fora_res_list)
  if (ncol(fora_res) == 0) {
    # fora_res_list stayed empty (no ancestor-specific pathways / no universe
    # genes for any ontology), so bind_rows(list()) collapsed to a 0-row,
    # 0-column tibble instead of fora()'s usual schema. Force the schema
    # fora() would have returned, incl. the `ontology` column added below,
    # so every cell type's `pathways` value has a consistent shape whether
    # or not enrichment actually ran -- otherwise bind_rows() further
    # downstream (combining primary/secondary impact explanations) fails
    # with "Can't combine `pathways` <data.table> and <list>".
    fora_res <- data.table::data.table(
      pathway = character(),
      pval = double(),
      padj = double(),
      overlap = integer(),
      size = integer(),
      overlapGenes = list(),
      ontology = character()
    )
  }

  # 6. Target genes expressed in this cell type
  expressed_targets <- character(0)
  if (!is.null(target_gene_expression)) {
    ancestor_expr <- target_gene_expression %>%
      filter(cell_group == ct)
    if (nrow(ancestor_expr) > 0) {
      expressed_targets <- unique(ancestor_expr$gene_short_name)
    }
  }
  expressed_targets_line <- if (length(expressed_targets) > 0) {
    paste(expressed_targets, collapse = ", ")
  } else {
    "none"
  }

  # 7. Pathway summary lines (top N by adjusted p-value, FDR-significant only).
  # Was raw `pval`; switched to `padj` so pathways shown to the LLM are
  # multiple-testing-corrected. Empirically this drops ~85-95% of the prior
  # candidate set (most fora hits in this run had padj ~ 0.99 despite raw
  # pval < 0.05), cutting noise the LLM was previously grasping at.
  pathway_lines <- ""
  pathway_genes_in_pathways <- character(0)
  if (!is.null(fora_res) && nrow(fora_res) > 0) {
    sig_pathways <- fora_res %>%
      filter(padj < sig_p_val_thresh) %>%
      arrange(padj) %>%
      group_by(ontology) %>%
      slice_head(n = top_n_pathways) %>%
      ungroup()
    if (nrow(sig_pathways) > 0) {
      pathway_lines <- paste(
        apply(sig_pathways, 1, function(row) {
          pathway_name <- humanize_pathway_name(row[["pathway"]])
          ontology <- row[["ontology"]]
          padj <- signif(as.numeric(row[["padj"]]), 2)
          # Genes of interest in this pathway
          pathway_genes <- if ("overlapGenes" %in% names(row)) row[["overlapGenes"]] else character(0)
          goi_in_pathway <- intersect(pathway_genes, degs_of_interest$gene_short_name)
          # Get arrows for these genes
          goi_arrows <- ""
          if (length(goi_in_pathway) > 0) {
            goi_arrows <- format_pathway_regulatory_genes(goi_in_pathway, degs_of_interest)
          }
          # Track all genes mentioned in pathways
          pathway_genes_in_pathways <<- union(pathway_genes_in_pathways, goi_in_pathway)
          paste0(
            "- [", ontology, "] ", pathway_name,
            " (padj=", padj,
            if (goi_arrows != "") paste0(", regulatory genes: ", goi_arrows) else "",
            ")"
          )
        }),
        collapse = "\n"
      )
      pathway_lines <- paste0("Top perturbed pathways:\n", pathway_lines)
    } else {
      pathway_lines <- "Top perturbed pathways: none"
    }
  } else {
    pathway_lines <- "Top perturbed pathways: none"
  }

  # 8. Other regulatory genes (not in any enriched pathway)
  other_regulatory_genes <- setdiff(degs_of_interest$gene_short_name, pathway_genes_in_pathways)
  other_regulatory_genes_line <- ""
  if (length(other_regulatory_genes) > 0) {
    other_regulatory_genes_line <- paste0(
      "Other regulatory genes: ",
      format_pathway_regulatory_genes(other_regulatory_genes, degs_of_interest)
    )
  }

  # 9. Build summary for this cell type
  perturbed_genes <- if (!is.null(target_gene_expression) && "gene_short_name" %in% colnames(target_gene_expression)) {
    unique(target_gene_expression$gene_short_name)
  } else {
    character(0)
  }
  perturbed_genes_line <- if (length(perturbed_genes) > 0) {
    paste0("Perturbed genes in this experiment: ", paste(perturbed_genes, collapse = ", "), ".")
  } else {
    "Perturbed genes in this experiment: [not specified]."
  }

  # Compact, cited literature expectation for this cell type, surfaced from the
  # existing DACT forecast output (see build_dact_grounding). Empty string if
  # this cell type has no expectation on record.
  dact_grounding <- dact_grounding_for(ct, dact_expectations)

  summary_text <- paste(
    perturbed_genes_line,
    if (!is.null(perturbation_description) && nzchar(perturbation_description)) paste0("Perturbation: ", perturbation_description),
    paste0("Cell type: ", ct),
    if (!is.null(effect_type) && nzchar(effect_type)) paste0("Effect type: ", effect_type),
    paste0("Abundance change: ", abundance_summary),
    paste0("Abundance change size: ", abundance_magnitude_words(abundance_severity)),
    paste0("Fitness label: ", fitness_label),
    paste0("Fitness severity: ", fitness_severity),
    paste0("Fitness evidence: ", fitness_evidence),
    paste0("Identity label: ", identity_label), # <-- NEW LINE
    paste0("Identity evidence: ", identity_evidence), # <-- NEW LINE
    paste0("Target genes expressed in this cell type: ", expressed_targets_line),
    if (nzchar(dact_grounding)) paste0("Literature expectation: ", dact_grounding),
    pathway_lines,
    if (other_regulatory_genes_line != "") other_regulatory_genes_line,
    sep = "\n"
  )

  list(
    summary = summary_text,
    abundance = abundance_summary,
    abundance_code = abundance_code,
    abundance_severity = abundance_severity,
    fitness_label = fitness_label,
    fitness_severity = fitness_severity,
    fitness_evidence = fitness_evidence,
    identity_label = identity_label, # <-- NEW FIELD
    identity_evidence = identity_evidence, # <-- NEW FIELD
    present_above_thresh = cell_present_above_thresh,
    has_deg_rows = cell_has_deg_rows,
    degs = cell_type_degs,
    goi_line = goi$goi_line,
    # Compact cited literature-expectation grounding for this cell type (from the
    # existing DACT forecast output); "" when none on record. Surfaced for the
    # overall-impact evidence block and for reviewer display.
    dact_grounding = dact_grounding,
    # Whether this cell has any REGULATOR (TF) genes of interest. goi_line now
    # also includes non-regulator DEGs, so it can no longer be used to gate the
    # LLM call (that would widen which cells get called); gate on this instead.
    has_regulator_goi = nrow(degs_of_interest) > 0,
    # Store only FDR-significant, non-empty-overlap pathways (same bar the LLM
    # prompt uses) instead of the raw fora dump -- the unfiltered result is
    # ~90%+ padj~1 / zero-overlap padding that bloats the impact table and any
    # downstream consumer without adding signal.
    pathways = if (!is.null(fora_res) && nrow(fora_res) > 0) {
      fora_res %>%
        dplyr::filter(!is.na(padj), padj < sig_p_val_thresh, overlap > 0) %>%
        dplyr::arrange(padj)
    } else {
      fora_res
    }
  )
}

build_lineage_context <- function(ct, parents, results, all_types = NULL) {
  # Only include parent summaries for parents in all_types (if provided)
  if (!is.null(all_types)) {
    parents <- intersect(parents, all_types)
  }

  # Build parent summaries. Pass the ancestor's LLM narrative (where nailed-down
  # literature and citations live), plus its genes-of-interest and enriched
  # pathways, so the descendant's call can reason about how an upstream defect
  # shapes this cell's own changes. This is CONTEXT only -- the descendant must
  # still name only its own <allowed_genes> in its output.
  parent_summaries <- unlist(lapply(parents, function(p) {
    pr <- results[[p]]
    if (is.null(pr)) return(NULL)
    # The distilled running summary is the bounded carrier of ancestral mechanism:
    # it is re-distilled at every called node and passed through unchanged by
    # empty nodes, so the salient root->...->here thread reaches this cell without
    # dumping the full ancestral chain into the prompt.
    narrative <- pr$lineage_context_summary
    if (is.null(narrative) || is.na(narrative)) narrative <- pr$llm_summary
    if (is.null(narrative) || is.na(narrative)) narrative <- pr$summary
    # Carry the IMMEDIATE parent's genes-of-interest across this one edge so the
    # model can connect an upstream regulator (down in the parent) to its target
    # (down in this cell). One hop only -- not accumulated up the whole lineage.
    goi_line <- if (!is.null(pr$goi_line) && !is.na(pr$goi_line) && nzchar(pr$goi_line) && pr$goi_line != "none") {
      paste0("\n  Immediate-parent genes of interest (look for upstream-regulator -> this-cell-target links): ", pr$goi_line)
    } else ""
    paste0("Ancestor (", p, ") [upstream context, do NOT report as this cell's own]:\n",
           narrative, goi_line)
  }), use.names = FALSE)

  # Build current cell type summary
  ct_context <- paste0(
    "Current Cell Type (", ct, "):\n",
    if (!is.null(results[[ct]]$llm_summary)) results[[ct]]$llm_summary else results[[ct]]$summary
  )

  # Combine parent summaries and current cell type summary
  context_text <- paste(
    c(parent_summaries, ct_context),
    collapse = "\n\n"
  )

  context_text
}

# Helper: Convert a list of Python DisruptedPathway objects to a tibble
py_disrupted_pathways_to_tibble <- function(x) {
  if (inherits(x, "data.frame")) {
    return(tibble::as_tibble(x))
  }
  if (is.null(x) || length(x) == 0) {
    return(tibble::tibble(
      name = character(),
      description = character(),
      dysregulated_genes = character()
    ))
  }
  # If reticulate hands back a python object (not yet converted), coerce again
  if (inherits(x, "python.builtin.object")) {
    x <- reticulate::py_to_r(x)
  }
  # If a data.frame/tibble already, just return it
  if (is.data.frame(x)) {
    return(tibble::as_tibble(x))
  }
  # If x is a character vector, not a list of lists
  if (is.atomic(x) && !is.list(x)) {
    return(tibble::tibble(
      name = as.character(x),
      description = NA_character_,
      dysregulated_genes = NA_character_
    ))
  }
  # If x is a single object with named fields, wrap it in a list
  if (!is.list(x)) {
    x <- list(x)
  }
  # Normalize any python objects inside the list
  x <- purrr::map(x, function(el) {
    if (inherits(el, "python.builtin.object")) reticulate::py_to_r(el) else el
  })
  # If x is a list of lists (the expected case)
  tryCatch(
    {
      tibble::tibble(
        name = purrr::map_chr(x, ~ .x$name %||% NA_character_),
        description = purrr::map_chr(x, ~ .x$description %||% NA_character_),
        dysregulated_genes = purrr::map_chr(x, ~ {
          dg <- .x$dysregulated_genes
          if (is.null(dg) || length(dg) == 0) return(NA_character_)
          if (is.list(dg)) dg <- unlist(dg)
          dg <- as.character(dg)
          dg <- dg[!is.na(dg) & nzchar(dg)]
          if (length(dg) == 0) NA_character_ else paste(dg, collapse = ", ")
        })
      ) %>%
        # Drop pathways the model named but could not ground in any gene from
        # <allowed_genes>. An ungrounded pathway carries no cell-specific
        # evidence; empirically these are the model anchoring on the
        # perturbation's canonical function (e.g. naming a myogenic pathway in a
        # non-muscle cell) rather than reading this cell's data. Demote-only.
        dplyr::filter(!is.na(.data$dysregulated_genes))
    },
    error = function(e) {
      preview <- paste(utils::capture.output(str(x, max.level = 2)), collapse = " ")
      message("LLM disrupted_pathways parse error; structure preview: ", preview)
      stop(e)
    }
  )
}

# Same typed-empty shape py_disrupted_pathways_to_tibble() returns for a
# NULL/empty input. Used as the fallback when parsing a malformed LLM payload
# fails, so a bad cell type gets an empty tibble instead of leaking its raw,
# unconverted value (a bare list or reticulate object) into `results[[ct]]
# $llm_disrupted_pathways` -- mirrors how `pathways` is always forced into a
# consistent data.table shape (see build_pathway_tbl), which is what lets it
# combine safely across cell types where an untyped fallback here couldn't.
empty_disrupted_pathways_tbl <- function() {
  tibble::tibble(
    name = character(),
    description = character(),
    dysregulated_genes = character()
  )
}

# --- Magnitude-arrow re-encoding of LLM-emitted gene lists -------------------
# The LLM returns gene tokens with a SINGLE direction arrow (copied from the
# <allowed_genes> block, e.g. "myod1 ↓"). To show fold-change MAGNITUDE in the
# rendered impact table -- in BOTH the report (goi_line) and the portal
# (dysregulated_genes) -- without adding per-surface logic, we rewrite those
# tokens once here, upstream: look each gene's shrunken log2FC up in this cell's
# DEG table, swap in magnitude arrows (see magnitude_arrow), and sort by |LFC|.

# Named vectors mapping lowercased gene symbol -> shrunken LFC and dysreg_type.
build_deg_arrow_lookup <- function(degs) {
  empty <- list(
    lfc = stats::setNames(numeric(0), character(0)),
    dir = stats::setNames(character(0), character(0))
  )
  if (is.null(degs) || !is.data.frame(degs) || nrow(degs) == 0 ||
    !"gene_short_name" %in% colnames(degs)) {
    return(empty)
  }
  d <- degs %>%
    dplyr::filter(!is.na(gene_short_name), nzchar(gene_short_name)) %>%
    dplyr::distinct(gene_short_name, .keep_all = TRUE)
  key <- tolower(d$gene_short_name)
  lfc <- if ("perturb_to_ctrl_shrunken_lfc" %in% colnames(d)) {
    as.numeric(d$perturb_to_ctrl_shrunken_lfc)
  } else {
    rep(NA_real_, nrow(d))
  }
  dir <- if ("dysreg_type" %in% colnames(d)) {
    as.character(d$dysreg_type)
  } else {
    rep(NA_character_, nrow(d))
  }
  list(lfc = stats::setNames(lfc, key), dir = stats::setNames(dir, key))
}

# Rewrite gene tokens (a character vector and/or comma-joined strings) with
# magnitude arrows, sorted by |LFC| descending (unmatched/NA last, alphabetical).
reencode_gene_arrows <- function(genes, lookup) {
  if (is.null(genes) || length(genes) == 0) {
    return(genes)
  }
  toks <- unlist(strsplit(as.character(genes), ","))
  toks <- trimws(toks)
  toks <- toks[!is.na(toks) & nzchar(toks)]
  if (length(toks) == 0) {
    return(character(0))
  }
  name <- trimws(sub("[↑↓]+$", "", toks))
  key <- tolower(name)
  lfc <- unname(lookup$lfc[key])
  dir <- unname(lookup$dir[key])
  out <- paste0(name, magnitude_arrow(lfc, dir))
  out[order(-abs(lfc), name)]
}

# Re-encode the dysregulated_genes string column of a disrupted-pathways tibble.
reencode_pathway_arrows <- function(tbl, lookup) {
  if (is.null(tbl) || !is.data.frame(tbl) || nrow(tbl) == 0 ||
    !"dysregulated_genes" %in% names(tbl)) {
    return(tbl)
  }
  tbl$dysregulated_genes <- vapply(
    tbl$dysregulated_genes,
    function(s) {
      if (is.na(s)) {
        return(NA_character_)
      }
      paste(reencode_gene_arrows(s, lookup), collapse = ", ")
    },
    character(1),
    USE.NAMES = FALSE
  )
  tbl
}

# One cell type's entry in a cell_type_claims vector/list, or "".
claims_for_cell_type <- function(cell_type_claims, ct) {
  if (is.null(cell_type_claims) || !(ct %in% names(cell_type_claims))) return("")
  x <- cell_type_claims[[ct]]
  if (is.null(x) || length(x) != 1 || is.na(x)) "" else as.character(x)
}

# Prefix an impact call's context with the claims it may cite: the perturbed
# genes' claims, then the cell type's own. No block when both are empty.
with_pre_cited_claims <- function(cell_impact_text, gene_claims = NULL, cell_type_claims_text = "") {
  parts <- c(gene_claims, cell_type_claims_text)
  parts <- parts[!is.na(parts) & nzchar(parts)]
  if (length(parts) == 0) return(cell_impact_text)
  paste0(
    "<pre_cited_claims>\n",
    paste(parts, collapse = "\n\n"),
    "\n</pre_cited_claims>\n\n",
    cell_impact_text
  )
}

#' Build a lineage-wide perturbation impact table
#'
#' Walks every cell type reachable from the states that express the perturbed
#' gene(s), and for each one collects its abundance, identity and fitness calls,
#' its significant DEGs and genes of interest, and GO over-representation
#' (`fgsea::fora()`) on those DEGs. The result is the impact table, one row per
#' cell type, that [impact_to_phenos()] and [plot_phenotypes_from_impact()] take.
#'
#' `llm_fun` is optional. When supplied, it is called for each cell type with a
#' phenotype, regulator genes of interest or pathway enrichment of its own, and
#' writes the narrative columns (`llm_summary`, `lineage_context_summary`,
#' `llm_disrupted_pathways`, `llm_other_dysregulated_genes`). Left at `NULL`, no
#' LLM, Python or `reticulate` setup is needed, and those columns are dropped by
#' default (see `drop_llm_columns`).
#'
#' Pathway enrichment is restricted to the pathways a cell type's ancestors
#' already flagged as significant when a precomputed source is supplied
#' (`sig_pathways_by_cell_type`, `sig_pathways_path` or `ai_notes_path`, checked
#' in that order); a cell type with nothing in the supplied source gets no
#' enrichment. With no source at all, every pathway in `ontologies` is tested
#' against every gene measured in the cell type.
#'
#' @param perturbation_description Optional free-text description of the
#'   perturbation, added to each cell type's `summary`.
#' @param target_gene_expression Data frame of where the perturbed gene(s) are
#'   expressed (`cell_group`, `gene_short_name`, ...). Its cell groups, plus
#'   their descendants in `combined_psg`, are the cell types analyzed when
#'   `cell_types` is `NULL`.
#' @param dact_results Differential abundance table, one row per cell type
#'   (`cell_group`, ...). Used for the plain-language `abundance` column when
#'   `abundance_phenotypes` has no row for a cell type.
#' @param degs The perturbation's DEG table (`cell_group`, `gene_short_name`,
#'   `perturb_to_ctrl_p_value`, `perturb_to_ctrl_shrunken_lfc`, and optionally
#'   `empirical_p` and `present_above_thresh`).
#' @param ref_expression Reference (wild-type) expression table.
#' @param ontologies Named list of gene-set tables (`gs_name`, `gene_short_name`),
#'   e.g. `list(BP = ..., MF = ..., CC = ...)`, used for pathway enrichment.
#' @param combined_psg A `cell_state_graph` or `igraph` giving the lineage.
#' @param ai_notes_path Optional directory of Sulston's per-cell-type precompute
#'   (`<ai_notes_path>/<cell type>/sig_pathways.rds` and markdown backgrounds).
#'   Restricts pathway enrichment as described in Details.
#' @param sig_p_val_thresh Nominal p-value cutoff for a significant DEG (used
#'   when `empirical_p` is unavailable or `empirical_p_thresh` is `1`), and the
#'   adjusted p-value cutoff for keeping an enriched pathway.
#' @param genes_of_interest Optional character vector (e.g. a regulator/TF
#'   panel). These genes are listed first in `goi_line` and set
#'   `has_regulator_goi`.
#' @param empirical_p_thresh Artifact-aware DEG cutoff on `empirical_p`; `1`
#'   (the default) disables it and falls back to `sig_p_val_thresh`.
#' @param llm_fun Optional function that writes a per-cell-type narrative; see
#'   Details. `NULL` (the default) builds the table without an LLM.
#' @param max_lineage_depth Currently has no effect.
#' @param cell_types Optional cell types to seed the traversal instead of those
#'   in `target_gene_expression`. Their descendants are included.
#' @param primary_impact_summary Text summary of an earlier (e.g.
#'   cell-autonomous) pass, passed to `llm_fun`.
#' @param excluded_cell_types Optional cell types to leave out.
#' @param abundance_phenotypes Per-cell-type abundance calls (`cell_group`,
#'   `abundance_code`, `abundance_severity`).
#' @param fitness_phenotypes Per-cell-type fitness calls (`cell_group`,
#'   `fitness_label`, `severity`, `evidence`).
#' @param identity_phenotypes Per-cell-type identity calls (`cell_group`,
#'   `identity_label`, `evidence`).
#' @param dact_expectations Optional per-cell-type literature expectations
#'   (`cell_group` or `cell_type`, `expectation`, `rationale`), reported in
#'   `dact_grounding` and `summary`.
#' @param effect_type Optional label for this pass (e.g. `"Cell-autonomous"`),
#'   added to each `summary`.
#' @param pre_cited_gene_claims Optional pre-cited literature text about the
#'   perturbed genes, passed to `llm_fun`.
#' @param cell_type_claims Optional named character vector or list of
#'   per-cell-type pre-cited literature claims, passed to `llm_fun`.
#' @param verbose If `TRUE`, print debug messages instead of a progress bar.
#' @param sig_pathways_by_cell_type Optional named list, keyed by cell type, of
#'   precomputed marker-specificity GSEA results (with a `pathway` column).
#' @param sig_pathways_path Optional directory of per-cell-type
#'   `sig_pathways.rds` files in the `ai_notes_path` layout.
#' @param drop_llm_columns If `TRUE`, drop `llm_summary`,
#'   `lineage_context_summary`, `llm_disrupted_pathways` and
#'   `llm_other_dysregulated_genes`. Defaults to `TRUE` when `llm_fun` is `NULL`,
#'   where those columns hold only canned placeholder text.
#' @param ... Further arguments passed to `llm_fun`.
#'
#' @return A tibble with one row per cell type and the columns `cell_type`,
#'   `abundance_code`, `abundance_severity`, `abundance` (plain-language
#'   fallback), `identity_label`, `identity_evidence`, `fitness_label`,
#'   `fitness_severity`, `fitness_evidence` (multiple fitness labels joined with
#'   `"; "`), `degs` (list-column of significant DEGs), `goi_line`,
#'   `has_regulator_goi`, `pathways` (list-column of `fora()` results with
#'   adjusted p below `sig_p_val_thresh`), `dact_grounding`, `summary`,
#'   `context`, `not_assessed_reason`, and, unless dropped, the LLM columns.
#'   `not_assessed_reason` is `NA` for assessed cell types, and
#'   `"below_presence_threshold"` or `"no_deg_rows"` for cell types whose
#'   expression could not be interpreted; those rows keep their abundance,
#'   identity and fitness codes but have empty DEGs and pathways.
#'
#' @examples
#' \dontrun{
#' impact_table <- summarize_impact_in_lineage_context(
#'   target_gene_expression = target_gene_expression,
#'   dact_results           = dact_summary_tbl,
#'   degs                   = perturb_degs,
#'   ref_expression         = ref_expression,
#'   ontologies             = list(BP = gene_set_BP, MF = gene_set_MF, CC = gene_set_CC),
#'   combined_psg           = state_graph,
#'   abundance_phenotypes   = abundance_phenotypes,
#'   fitness_phenotypes     = fitness_phenotypes,
#'   identity_phenotypes    = identity_phenotypes
#' )
#' plot_phenotypes_from_impact(state_graph, impact_table)
#' }
#' @export
summarize_impact_in_lineage_context <- function(
  perturbation_description = NULL,
  target_gene_expression,
  dact_results,
  degs,
  ref_expression,
  ontologies,
  combined_psg,
  ai_notes_path = NULL,
  sig_p_val_thresh = 0.05,
  genes_of_interest = NULL,
  empirical_p_thresh = 1.0,
  llm_fun = NULL,
  max_lineage_depth = Inf,
  cell_types = NULL,
  primary_impact_summary = "",
  excluded_cell_types = NULL,
  abundance_phenotypes = NULL,
  fitness_phenotypes = NULL,
  identity_phenotypes = NULL,
  dact_expectations = NULL,
  effect_type = NULL,
  pre_cited_gene_claims = NULL,
  # Named character vector or list: cell type -> that cell type's own literature
  # claims (rendered bullets with [@PMID] citations). Added to the cell's
  # <pre_cited_claims> block so the model may cite them.
  cell_type_claims = NULL,
  verbose = FALSE,
  # See summarize_cell_type_impact(): precomputed pathway restrictions supplied
  # without the full ai_notes_path convention.
  sig_pathways_by_cell_type = NULL,
  sig_pathways_path = NULL,
  # With no llm_fun the LLM columns hold only canned placeholders (or NA), so they
  # are dropped unless the caller asks to keep them.
  drop_llm_columns = is.null(llm_fun),
  ...
) {
  g <- if (class(combined_psg) == "cell_state_graph") combined_psg@graph else combined_psg

  # Determine which cell types to analyze
  if (is.null(cell_types)) {
    expressing_cell_types <- unique(target_gene_expression$cell_group)
    all_types <- unique(unlist(lapply(expressing_cell_types, function(ct) {
      if (ct %in% igraph::V(g)$name) {
        c(ct, get_descendants(ct, combined_psg))
      } else {
        ct
      }
    })))
  } else {
    all_types <- unique(unlist(lapply(cell_types, function(ct) {
      if (ct %in% igraph::V(g)$name) {
        c(ct, get_descendants(ct, combined_psg))
      } else {
        ct
      }
    })))
  }
  # Exclude specified cell types
  if (!is.null(excluded_cell_types)) {
    all_types <- setdiff(all_types, excluded_cell_types)
  }

  remaining <- all_types
  results <- list()
  processed <- character(0)
  max_iter <- length(all_types) * 2 # Prevent infinite loop
  iter <- 0
  # Cell types where the LLM call itself threw (not just a canned/skipped
  # cell) -- retried once more after the full pass completes, see below.
  failed_cell_types <- character(0)

  if (!verbose) {
    pb <- txtProgressBar(min = 0, max = length(all_types), style = 3)
  }

  while (length(remaining) > 0 && iter < max_iter) {
    iter <- iter + 1
    progress <- FALSE

    ready <- purrr::keep(remaining, function(ct) {
      parents <- get_parents(combined_psg, ct)
      relevant_parents <- intersect(parents, all_types)
      all(relevant_parents %in% processed) || length(relevant_parents) == 0
    })
    if (length(ready) == 0) {
      ready <- remaining
    }
    for (ct in ready) {
      parents <- get_parents(combined_psg, ct)
      if (verbose) message(sprintf("[DEBUG] Processing cell type: %s (iteration %d)", ct, iter))
      results[[ct]] <- summarize_cell_type_impact(
        ct,
        perturbation_description,
        target_gene_expression,
        dact_results,
        degs,
        ref_expression,
        ontologies,
        ai_notes_path,
        sig_p_val_thresh,
        genes_of_interest,
        empirical_p_thresh = empirical_p_thresh,
        abundance_phenotypes = abundance_phenotypes,
        fitness_phenotypes = fitness_phenotypes,
        identity_phenotypes = identity_phenotypes,
        dact_expectations = dact_expectations,
        effect_type = effect_type,
        sig_pathways_by_cell_type = sig_pathways_by_cell_type,
        sig_pathways_path = sig_pathways_path
      )
      cell_impact_text <- with_pre_cited_claims(
        build_lineage_context(ct, parents, results, all_types),
        pre_cited_gene_claims,
        claims_for_cell_type(cell_type_claims, ct)
      )

      expresses_target <- !is.null(target_gene_expression) && ct %in% target_gene_expression$cell_group
      has_abundance <- !is.null(abundance_phenotypes) &&
        ct %in% abundance_phenotypes$cell_group &&
        !all(abundance_phenotypes %>% filter(cell_group == ct) %>% pull(abundance_code) %in% c("A0 No change"))

      has_fitness <- !is.null(fitness_phenotypes) &&
        ct %in% fitness_phenotypes$cell_group &&
        !all(fitness_phenotypes %>% filter(cell_group == ct) %>% pull(fitness_label) %in% c("F0 Normal", "F0 No significant phenotype"))

      has_identity <- !is.null(identity_phenotypes) &&
        ct %in% identity_phenotypes$cell_group &&
        !all(identity_phenotypes %>% filter(cell_group == ct) %>% pull(identity_label) %in% c("I0 Identity intact"))

      # A cell has something to explain if it shows its OWN transcriptional signal,
      # even without an abundance/fitness/identity phenotype label: its own
      # genes-of-interest (a key regulator moving is worth explaining regardless of
      # GO enrichment) or its own enriched pathways. We do NOT recycle an ancestor's
      # pathways as this cell's -- the ancestor is passed only as context (below).
      # Gate on regulator (TF) genes of interest only. goi_line was widened to
      # include non-regulator DEGs, so keying off it would call the LLM for cells
      # that previously fell through to the canned no-signal path. has_regulator_goi
      # preserves the original semantics (goi_line != "none" over regulators only).
      has_own_goi <- isTRUE(results[[ct]]$has_regulator_goi)
      has_own_enrichment <- !is.null(results[[ct]]$pathways) &&
        is.data.frame(results[[ct]]$pathways) && nrow(results[[ct]]$pathways) > 0

      # Distilled ancestral summary this cell forwards to its children. For a
      # called or excluded cell it is the cell's own concise_summary (set below);
      # a no-signal cell instead passes its parents' distilled summary straight
      # through, so the running narrative survives empty intermediate nodes.
      lineage_ctx_passthrough <- NULL

      if (!is.null(excluded_cell_types) && ct %in% excluded_cell_types) {
        if (verbose) message(sprintf("[DEBUG] Cell type %s is excluded.", ct))
        concise_summary <- NA_character_
        disrupted_pathways <- NULL
        other_dysregulated_genes <- NULL
      } else if (isTRUE(results[[ct]]$present_above_thresh) &&
                 (has_abundance || has_fitness || has_identity || has_own_goi || has_own_enrichment)) {
        if (verbose) message(sprintf("[DEBUG] Calling LLM for cell type: %s (expresses_target: %s, has_abundance: %s, has_fitness: %s, has_identity: %s, has_own_goi: %s, has_own_enrichment: %s)", ct, expresses_target, has_abundance, has_fitness, has_identity, has_own_goi, has_own_enrichment))
        allowed_degs_map <- build_allowed_degs_map(results[[ct]]$degs)
        if (verbose) {
          message(sprintf("[DEBUG] allowed_degs for %s: %d genes", ct, length(allowed_degs_map)))
        }
        if (length(allowed_degs_map) == 0) {
          # No callable genes -> skip the LLM and emit a short, factual line with
          # NO mechanistic interpretation (Amy's feedback: these near-loss /
          # no-gene cells were getting over-interpreted paragraphs).
          #
          # BUT still state the abundance / identity / fitness phenotype in plain
          # words. The per-tissue (cell_loss_mechanisms) and overall summaries are
          # built from THIS concise_summary text (via collect_cell_loss_explanations),
          # not from the impact-table row's abundance column -- so a phenotype we
          # leave out here is invisible to them. A severe abundance phenotype
          # (near-loss / ablation) is exactly the case that yields zero DEGs, so
          # dropping it hid the strongest phenotypes (e.g. otic near-loss) from the
          # tissue/overall summaries entirely.
          if (verbose) message(sprintf("[DEBUG] No allowed genes for %s; canned no-gene summary (LLM skipped).", ct))
          .nogene_label <- function(df, col) {
            if (is.null(df) || !(ct %in% df$cell_group)) return(NA_character_)
            v <- df %>% dplyr::filter(cell_group == ct) %>% dplyr::pull(!!col)
            if (length(v) >= 1) humanize_pheno_label(v[[1]]) else NA_character_
          }
          pheno_bits <- character(0)
          if (has_abundance) pheno_bits <- c(pheno_bits, .nogene_label(abundance_phenotypes, "abundance_code"))
          if (has_identity)  pheno_bits <- c(pheno_bits, .nogene_label(identity_phenotypes, "identity_label"))
          if (has_fitness)   pheno_bits <- c(pheno_bits, .nogene_label(fitness_phenotypes, "fitness_label"))
          pheno_bits <- pheno_bits[!is.na(pheno_bits) & nzchar(pheno_bits)]
          pheno_lead <- if (length(pheno_bits) > 0) {
            paste0("This cell type shows ", paste(pheno_bits, collapse = " and "), ". ")
          } else ""
          concise_summary <- paste0(
            pheno_lead,
            "No genes passed the significance threshold in this cell type, so no ",
            "cell-type-specific molecular mechanism is inferred here."
          )
          disrupted_pathways <- NULL
          other_dysregulated_genes <- NULL
        } else {
        llm_structured <- tryCatch(
          {
            if (!is.null(llm_fun)) {
              llm_res <- reticulate::py_to_r(
                llm_fun(
                  cell_type = ct,
                  cell_impact_text = cell_impact_text,
                  primary_effect_summary = primary_impact_summary,
                  allowed_degs = allowed_degs_map,
                  ...
                )
              )
              if (verbose) {
                message(sprintf("[DEBUG] LLM structured payload for %s:", ct))
                utils::str(llm_res, max.level = 2)
              }
              llm_res
            } else {
              NULL
            }
          },
          error = function(e) {
            if (verbose) message(sprintf("[ERROR] LLM call failed for cell type '%s': %s", ct, e$message))
            failed_cell_types <<- c(failed_cell_types, ct)
            NULL
          }
        )
        if (verbose && !is.null(llm_structured)) {
          message(sprintf("[DEBUG] LLM structured keys for %s: %s", ct, paste(names(llm_structured), collapse = ", ")))
          dp <- llm_structured$disrupted_pathways
          message(sprintf("[DEBUG] LLM disrupted_pathways for %s: %s", ct, paste(utils::capture.output(str(dp, max.level = 2)), collapse = " ")))
        }
        concise_summary <- if (!is.null(llm_structured) && !is.null(llm_structured$concise_summary)) llm_structured$concise_summary else NA_character_
        disrupted_pathways <- if (!is.null(llm_structured)) llm_structured$disrupted_pathways else NULL
        other_dysregulated_genes <- if (!is.null(llm_structured)) llm_structured$other_dysregulated_genes else NULL
        # Defensive: ensure it's a character vector or NULL
        if (!is.null(other_dysregulated_genes) && !is.character(other_dysregulated_genes)) {
          other_dysregulated_genes <- as.character(other_dysregulated_genes)
        }
        # Re-encode single-arrow LLM gene tokens into magnitude arrows (1/2/3)
        # using this cell's DEG LFCs, so the report and portal render effect size
        # directly. disrupted_pathways is converted to a tibble here (idempotent
        # with the assembly-time conversion below).
        deg_lookup <- build_deg_arrow_lookup(results[[ct]]$degs)
        other_dysregulated_genes <- reencode_gene_arrows(other_dysregulated_genes, deg_lookup)
        disrupted_pathways <- tryCatch(
          reencode_pathway_arrows(py_disrupted_pathways_to_tibble(disrupted_pathways), deg_lookup),
          error = function(e) {
            if (verbose) message(sprintf("[WARN] arrow re-encode failed for %s: %s", ct, e$message))
            empty_disrupted_pathways_tbl()
          }
        )
        }
      } else {
        if (verbose) message(sprintf("[DEBUG] Skipping LLM for cell type: %s (no abundance, fitness, or identity phenotype)", ct))
        parent_phenotype_summaries <- sapply(parents, function(p) {
          parent_info <- results[[p]]
          parent_has_phenotype <- !is.null(parent_info$abundance) && !is.na(parent_info$abundance) && parent_info$abundance != "no_change"
          parent_has_fitness <- !is.null(parent_info$fitness_label) && !is.na(parent_info$fitness_label) && parent_info$fitness_label != "F0 Normal"
          parent_has_identity <- !is.null(parent_info$identity_label) && !is.na(parent_info$identity_label) && parent_info$identity_label != "I0 Identity intact"
          if (parent_has_phenotype || parent_has_fitness || parent_has_identity) {
            paste0(
              p, " of ", ct, " has phenotype: ",
              paste(
                c(
                  if (parent_has_phenotype) paste0("abundance: ", humanize_pheno_label(parent_info$abundance)),
                  if (parent_has_fitness) paste0("fitness: ", humanize_pheno_label(parent_info$fitness_label)),
                  if (parent_has_identity) paste0("identity: ", humanize_pheno_label(parent_info$identity_label))
                ),
                collapse = "; "
              )
            )
          } else {
            NULL
          }
        })
        parent_phenotype_summaries <- parent_phenotype_summaries[!is.na(parent_phenotype_summaries) & parent_phenotype_summaries != "" & parent_phenotype_summaries != "NULL"]

        # This branch is only reached when the cell has NO own signal of any kind
        # (no phenotype, no goi, no enrichment) -- there is nothing cell-autonomous
        # to explain. We record a pointer to any upstream (ancestral) phenotype as
        # context, but we do NOT fabricate a mechanism for this cell by copying the
        # ancestor's pathways/genes onto it -- that would pass off an ancestral
        # problem as a descendant problem. Its pathways/genes stay empty.
        if (length(parent_phenotype_summaries) == 0) {
          if (verbose) message(sprintf("[DEBUG] Cell type %s and its parents have no detectable phenotypes.", ct))
          concise_summary <- paste0(
            "No cell-autonomous signal for '", ct, "': no phenotype, genes-of-interest, or pathway enrichment in this cell type or its ancestors."
          )
        } else {
          if (verbose) message(sprintf("[DEBUG] Cell type %s: no own signal; noting upstream ancestral phenotype as context only (no pathways recycled).", ct))
          concise_summary <- paste0(
            "No cell-autonomous transcriptional signal for '", ct,
            "'. Downstream of ancestral phenotype(s): ",
            paste(parent_phenotype_summaries, collapse = " "),
            " See the ancestor(s) for the upstream mechanism."
          )
        }

        disrupted_pathways <- NULL
        other_dysregulated_genes <- NULL

        # Pass the parents' distilled running summary through unchanged (no
        # accretion), so this no-signal cell does not break the top-down summary
        # chain for its own descendants. Its displayed row still says "no own
        # change" (concise_summary above); this is only what it forwards.
        ups <- vapply(parents, function(p) {
          v <- results[[p]]$lineage_context_summary
          if (is.null(v) || is.na(v)) v <- results[[p]]$llm_summary
          if (is.null(v) || is.na(v)) NA_character_ else as.character(v)
        }, character(1))
        ups <- ups[!is.na(ups) & nzchar(ups)]
        lineage_ctx_passthrough <- if (length(ups) == 0) NA_character_ else paste(ups, collapse = "\n\n")
      }

      results[[ct]]$context <- cell_impact_text
      results[[ct]]$llm_summary <- ifelse(is.null(concise_summary) || concise_summary == "NULL", NA_character_, concise_summary)
      # Forwarded (distilled) ancestral summary: parents' pass-through for a
      # no-signal cell, else this cell's own concise_summary.
      results[[ct]]$lineage_context_summary <- if (!is.null(lineage_ctx_passthrough)) lineage_ctx_passthrough else results[[ct]]$llm_summary
      results[[ct]]$llm_disrupted_pathways <- disrupted_pathways
      results[[ct]]$llm_other_dysregulated_genes <- other_dysregulated_genes
      processed <- c(processed, ct)
      progress <- TRUE

      # Update progress bar or debug message for each cell processed
      if (!verbose) {
        setTxtProgressBar(pb, length(processed) + 1)
      } else {
        message(sprintf("[DEBUG] %d cell types remaining to process.", length(all_types) - length(processed)))
      }
    }
    remaining <- setdiff(remaining, ready)
    if (!progress) break
  }

  if (!verbose) close(pb)

  # Auto-repair pass: retry cell types whose LLM call threw during the main
  # pass, once, after everything else has finished. This is a second line of
  # defense on top of the per-call backoff in ask_llm_explain_genetic_...
  # (zscapeaitools/vllm_instructor.py) -- if that call's own retry budget was
  # entirely burned by a connection error (e.g. heavy concurrent load against
  # a shared OPENROUTER_API_KEY across many perturbations/experiments running
  # at once), waiting until the rest of this cell type's siblings are done
  # gives real contention more time to clear before trying again, instead of
  # permanently losing that cell type's summary to a transient blip.
  # cell_impact_text/allowed_degs_map are recomputed here (not stashed from
  # the first attempt) since they're cheap, pure functions of `results`,
  # which is now fully populated -- including for a failed cell type whose
  # parent also failed and was just fixed by this same retry pass.
  failed_cell_types <- unique(failed_cell_types)
  # Cell types that are still unresolved after the retry pass below -- i.e.
  # this perturbation's impact table is genuinely incomplete for them, not
  # just slow. Surfaced to the caller via an attribute (see the `attr()` call
  # near the end of this function) so it can be written out as a small
  # manifest file for the portal to warn on, instead of silently shipping a
  # page that looks complete but is missing some cell types' analysis.
  still_failed_cell_types <- character(0)
  if (length(failed_cell_types) > 0) {
    if (verbose) {
      message(sprintf(
        "[DEBUG] Retrying %d cell type(s) whose LLM call failed: %s",
        length(failed_cell_types), paste(failed_cell_types, collapse = ", ")
      ))
    }
    for (ct in failed_cell_types) {
      parents <- get_parents(combined_psg, ct)
      cell_impact_text <- with_pre_cited_claims(
        build_lineage_context(ct, parents, results, all_types),
        pre_cited_gene_claims,
        claims_for_cell_type(cell_type_claims, ct)
      )
      allowed_degs_map <- build_allowed_degs_map(results[[ct]]$degs)
      if (length(allowed_degs_map) == 0 || is.null(llm_fun)) {
        still_failed_cell_types <- c(still_failed_cell_types, ct)
        next
      }

      # Jittered pause before retrying, distinct from (and in addition to)
      # the per-call backoff inside llm_fun itself: that backoff is bounded
      # to a single call's retry window, while this gives the *system*
      # (other concurrent perturbations/experiments) more time to finish and
      # relieve contention on the shared API key before we try this cell
      # type again.
      Sys.sleep(stats::runif(1, 5, 15))
      if (verbose) message(sprintf("[DEBUG] Retry: calling LLM for cell type: %s", ct))
      llm_structured <- tryCatch(
        reticulate::py_to_r(
          llm_fun(
            cell_type = ct,
            cell_impact_text = cell_impact_text,
            primary_effect_summary = primary_impact_summary,
            allowed_degs = allowed_degs_map,
            ...
          )
        ),
        error = function(e) {
          if (verbose) message(sprintf("[ERROR] Retry LLM call failed for cell type '%s': %s", ct, e$message))
          NULL
        }
      )
      if (!is.null(llm_structured)) {
        concise_summary <- if (!is.null(llm_structured$concise_summary)) llm_structured$concise_summary else NA_character_
        disrupted_pathways <- llm_structured$disrupted_pathways
        other_dysregulated_genes <- llm_structured$other_dysregulated_genes
        if (!is.null(other_dysregulated_genes) && !is.character(other_dysregulated_genes)) {
          other_dysregulated_genes <- as.character(other_dysregulated_genes)
        }
        deg_lookup <- build_deg_arrow_lookup(results[[ct]]$degs)
        other_dysregulated_genes <- reencode_gene_arrows(other_dysregulated_genes, deg_lookup)
        disrupted_pathways <- tryCatch(
          reencode_pathway_arrows(py_disrupted_pathways_to_tibble(disrupted_pathways), deg_lookup),
          error = function(e) empty_disrupted_pathways_tbl()
        )
        results[[ct]]$llm_summary <- ifelse(is.null(concise_summary) || concise_summary == "NULL", NA_character_, concise_summary)
        results[[ct]]$lineage_context_summary <- results[[ct]]$llm_summary
        results[[ct]]$llm_disrupted_pathways <- disrupted_pathways
        results[[ct]]$llm_other_dysregulated_genes <- other_dysregulated_genes
        if (verbose) message(sprintf("[DEBUG] Retry succeeded for cell type: %s", ct))
      } else {
        still_failed_cell_types <- c(still_failed_cell_types, ct)
      }
    }
  }

  results <- tibble(
    cell_type = names(results),
    data = unname(results)
  ) %>% unnest_wider(data)

  # unnest_wider's own reconciliation of the per-cell-type `pathways` values
  # (each a data.table from summarize_cell_type_impact()) is inconsistent: when
  # every cell type happens to have a populated fora() result, it can pack the
  # whole column into a single unified data.table; otherwise it stays a plain
  # list, and some entries can come out as bare NULL rather than an empty
  # data.table. That inconsistency (data.table-as-column vs list-of-NULLs) is
  # what breaks the later bind_rows(primary, secondary) combine with
  # "Can't combine `pathways` <data.table> and <list>". Force it back into a
  # single well-defined shape here: a plain list column where every element is
  # a real (possibly 0-row) data.table with fora()'s schema.
  if ("pathways" %in% names(results)) {
    empty_pathways <- function() {
      data.table::data.table(
        pathway = character(), pval = double(), padj = double(),
        overlap = integer(), size = integer(), overlapGenes = list(), ontology = character()
      )
    }
    results$pathways <- if (is.data.frame(results$pathways)) {
      # unnest_wider packed it into a single data.table for the whole column --
      # split back into one data.table per row.
      lapply(seq_len(nrow(results)), function(i) results$pathways[i, ])
    } else {
      lapply(results$pathways, function(p) if (is.null(p) || !is.data.frame(p)) empty_pathways() else p)
    }
  }

  # Ensure llm_disrupted_pathways column exists before mutate
  if (!"llm_disrupted_pathways" %in% names(results)) {
    results$llm_disrupted_pathways <- vector("list", nrow(results))
  }

  # Same unnest_wider packing inconsistency already handled for `pathways`
  # above: when every cell type's llm_disrupted_pathways happens to already
  # be a tibble (no NULLs mixed in across cell types), unnest_wider can pack
  # the WHOLE column into a single combined tibble instead of a list of
  # one-tibble-per-row. That single tibble's length() is its column count
  # (3: name/description/dysregulated_genes), not nrow(results), so the
  # mutate() below -- which assumes one element per row -- fails with
  # "must be size N or 1, not 3". Confirmed via live reproduction (ATOH7,
  # 2026-07-31, Bug 2). Split it back into one tibble per row first.
  if (is.data.frame(results$llm_disrupted_pathways)) {
    results$llm_disrupted_pathways <- lapply(seq_len(nrow(results)), function(i) results$llm_disrupted_pathways[i, ])
  }

  # And for llm_other_dysregulated_genes: when every row holds at most one gene (or none), unnest_wider makes it a
  # plain character column, and the caller's bind_rows(primary, secondary) then fails with "Can't combine <list> and
  # <character>" (GENE5 pax8,sox3, 2026-10-07: a 2-row secondary table). Keep it a list, NA -> NULL as elsewhere.
  if ("llm_other_dysregulated_genes" %in% names(results) && !is.list(results$llm_other_dysregulated_genes)) {
    results$llm_other_dysregulated_genes <- lapply(results$llm_other_dysregulated_genes, function(g) if (is.na(g)) NULL else g)
  }

  # Cell types this perturbation could not assess transcriptionally (not present above threshold at the sampled
  # stages, or no DEG rows at all) keep a marked row rather than vanishing. Done after the lineage loop, so the
  # context they passed to present descendants is unchanged.
  n_not_assessed <- if ("present_above_thresh" %in% names(results)) sum(!(results$present_above_thresh %in% TRUE)) else 0
  results <- mark_not_assessed_cell_types(results)
  if (verbose && n_not_assessed > 0) {
    message(sprintf("[DEBUG] Marked %d cell types as not assessed in the impact table.", n_not_assessed))
  }

  results <- tryCatch({
    results %>%
    mutate(
      llm_disrupted_pathways = purrr::map(llm_disrupted_pathways, function(x) {
        tryCatch(
          py_disrupted_pathways_to_tibble(x),
          error = function(e) {
            warning(sprintf("Error processing llm_disrupted_pathways: %s", e$message))
            tibble::tibble(
              name = character(),
              description = character(),
              dysregulated_genes = character()
            )
          }
        )
      })
    )
  }, error = function(e) {
    message("llm_disrupted_pathways consolidation failed. Top-level message: ", conditionMessage(e))
    message("Full condition (all parents):")
    cnd <- e
    depth <- 0
    while (!is.null(cnd)) {
      message(sprintf("  [%d] %s: %s", depth, paste(class(cnd), collapse=","), conditionMessage(cnd)))
      cnd <- cnd$parent
      depth <- depth + 1
    }
    stop(e)
  })

  # Surface which cell types never got a real LLM-authored summary (failed the
  # main pass and the retry pass) so the caller can persist this for the
  # portal to warn on -- an attribute, not a column, so it isn't accidentally
  # treated as impact-table data by anything that reads this tibble.
  if (isTRUE(drop_llm_columns)) {
    results <- results %>%
      select(-any_of(c(
        "llm_summary", "lineage_context_summary",
        "llm_disrupted_pathways", "llm_other_dysregulated_genes"
      )))
  }

  attr(results, "llm_failed_cell_types") <- unique(still_failed_cell_types)

  results
}

# Mark the impact-table rows of cell types the perturbation could not assess transcriptionally.
#
# These used to be dropped: no row, no code, no reason, so "could not assess here" was indistinguishable from "not
# in the experiment", and an ablated cell type with no DEG rows lost its abundance phenotype from the table. They are
# kept with `not_assessed_reason`:
#   - "below_presence_threshold": DEG rows exist, but the cell type is not present above threshold at the sampled
#     stages, so its expression changes are not interpreted;
#   - "no_deg_rows": the DEG step returned nothing for it (e.g. no perturbed pseudobulks).
# Assessed rows get NA. A not-assessed row keeps its abundance / fitness / identity codes and gets a one-line factual
# `summary`; its LLM fields, DEGs, pathways, genes-of-interest line and literature grounding are blanked, so the
# tissue and overall summaries, which read llm_summary and dact_grounding, are unchanged. `present_above_thresh`
# and `has_deg_rows` are dropped: readers use `not_assessed_reason` (a FALSE flag on a "no_deg_rows" row would grey
# out an ablated cell type).
mark_not_assessed_cell_types <- function(results) {
  if (!"present_above_thresh" %in% names(results)) {
    return(results)
  }
  has_rows <- if ("has_deg_rows" %in% names(results)) results$has_deg_rows %in% TRUE else rep(TRUE, nrow(results))
  not_assessed <- !(results$present_above_thresh %in% TRUE)
  results$not_assessed_reason <- dplyr::case_when(
    !not_assessed ~ NA_character_,
    !has_rows ~ "no_deg_rows",
    TRUE ~ "below_presence_threshold"
  )
  idx <- which(not_assessed)
  if (length(idx) > 0) {
    # list columns get `empty(element)`; atomic columns get `atomic`; a packed data-frame column is left alone
    blank <- function(col, empty, atomic = NA) {
      if (!col %in% names(results)) return(invisible(NULL))
      x <- results[[col]]
      if (is.list(x) && !is.data.frame(x)) {
        x[idx] <- lapply(x[idx], empty)
      } else if (!is.data.frame(x)) {
        x[idx] <- atomic
      }
      results[[col]] <<- x
    }
    results$summary[idx] <- ifelse(
      results$not_assessed_reason[idx] == "no_deg_rows",
      "Not assessed transcriptionally: the expression analysis returned no results for this cell type (for example, no perturbed cells were captured). Its abundance phenotype, if any, is still reported.",
      "Not assessed transcriptionally: this cell type is not present above the abundance threshold at this experiment's sampled stages, so its expression changes are not interpreted."
    )
    blank("llm_summary", function(v) NA_character_, NA_character_)
    blank("llm_disrupted_pathways", function(v) NULL)
    blank("llm_other_dysregulated_genes", function(v) NULL)
    blank("degs", function(d) if (is.data.frame(d)) d[0, , drop = FALSE] else d)
    blank("pathways", function(p) if (is.data.frame(p)) p[0, ] else p)
    blank("goi_line", function(v) NA_character_, NA_character_)
    blank("dact_grounding", function(v) "", "")
    blank("has_regulator_goi", function(v) FALSE, FALSE)
  }
  dplyr::select(results, -dplyr::any_of(c("present_above_thresh", "has_deg_rows")))
}

collect_cell_loss_explanations <- function(explanations_df) {
  # Carry each cell type's autonomy classification into the per-cell block so the
  # downstream per-tissue synthesis can weight cell-autonomous cells and treat
  # non-autonomous (secondary) cells collectively. Guard for callers whose frame
  # predates the effect_type column.
  if (!"effect_type" %in% names(explanations_df)) {
    explanations_df$effect_type <- NA_character_
  }
  explanations_df %>%
    rowwise() %>%
    mutate(
      pathway_explanations = {
        if (is.null(llm_disrupted_pathways) || !is.data.frame(llm_disrupted_pathways) || nrow(llm_disrupted_pathways) == 0) {
          "No disrupted pathways."
        } else {
          paste(
            apply(llm_disrupted_pathways, 1, function(pathway_row) {
              glue::glue(
                "- Name: {pathway_row[['name']]}\n  Description: {pathway_row[['description']]}\n  Dysregulated genes: {paste(as.character(pathway_row[['dysregulated_genes']]), collapse=', ')}"
              )
            }),
            collapse = "\n"
          )
        }
      },
      other_genes_explanation = if (is.null(llm_other_dysregulated_genes)) {
        "Other dysregulated genes: None"
      } else {
        paste(
          "Other dysregulated genes:",
          paste(as.character(llm_other_dysregulated_genes), collapse = ", ")
        )
      },
      explanation = paste(
        "Cell type:", cell_type,
        if (!is.na(effect_type) && nzchar(effect_type)) paste0(" [", effect_type, "]") else "",
        "\nSummary:", llm_summary,
        "\nDisrupted pathways:\n", pathway_explanations,
        "---------------------\n"
      )
    ) %>%
    ungroup() %>%
    pull(explanation)
}

# Helper to get cell type link
cell_type_link <- function(cell_type) {
  post_file <- cell_type_post_tbl %>%
    filter(cell_type == !!cell_type) %>%
    pull(post_file)
  if (length(post_file) > 0 && !is.na(post_file)) {
    gt::html(as.character(htmltools::a(href = post_link(post_file, prefix = "^content", base_url = base_url), cell_type)))
  } else {
    cell_type
  }
}

# Helper to get gene link
gene_link <- function(gene) {
  post_file <- gene_post_tbl %>%
    filter(gene == !!gene) %>%
    pull(post_file)
  if (length(post_file) > 0 && !is.na(post_file)) {
    gt::html(as.character(htmltools::a(href = post_link(post_file, prefix = "^content", base_url = base_url), gene)))
  } else {
    gene
  }
}


zscape_gt_perturbation_impact_table <- function(
  impact_table,
  cell_type_post_tbl,
  gene_post_tbl,
  cell_types_of_interest = NULL,
  base_url = "",
  show_only_with_pathways = TRUE
) {
  # Helper to get cell type link
  cell_type_link <- function(cell_type) {
    post_file <- cell_type_post_tbl %>%
      filter(cell_type == !!cell_type) %>%
      pull(post_file)
    if (length(post_file) > 0 && !is.na(post_file)) {
      gt::html(as.character(htmltools::a(href = post_link(post_file, prefix = "^content", base_url = base_url), cell_type)))
    } else {
      cell_type
    }
  }

  # Helper to get gene link
  gene_link <- function(gene) {
    post_file <- gene_post_tbl %>%
      filter(gene == !!gene) %>%
      pull(post_file)
    if (length(post_file) > 0 && !is.na(post_file)) {
      gt::html(as.character(htmltools::a(href = post_link(post_file, prefix = "^content", base_url = base_url), gene)))
    } else {
      gene
    }
  }

  # Optionally filter to cell types of interest
  if (!is.null(cell_types_of_interest)) {
    impact_table <- impact_table %>% filter(cell_type %in% cell_types_of_interest)
  }

  # Only proceed if there are valid pathway explanations
  if (!is.null(impact_table) && nrow(impact_table) > 0 &&
    "llm_disrupted_pathways" %in% colnames(impact_table) &&
    any(!purrr::map_lgl(impact_table$llm_disrupted_pathways, is.null))) {
    pathway_table <- impact_table %>%
      group_by(cell_type) %>%
      mutate(
        phenotype_summary = paste(
          na.omit(
            c(
              if (!is.na(abundance_code) && !(abundance_code %in% c("A0 No change"))) abundance_code else NULL,
              if (!is.na(fitness_label) && !(fitness_label %in% c("F0 No significant phenotype", "F0 Normal"))) fitness_label else NULL,
              if (!is.na(identity_label) && !(identity_label %in% c("I0 Identity intact"))) identity_label else NULL
            )
          ),
          collapse = "; "
        ),
        effect_type = paste(effect_type, phenotype_summary, sep = " - ")
      ) %>%
      ungroup() %>%
      dplyr::filter(!purrr::map_lgl(impact_table$llm_disrupted_pathways, is.null)) %>%
      tidyr::unnest(llm_disrupted_pathways) %>%
      select(
        cell_type,
        phenotype_summary,
        effect_type,
        pathway = name,
        description,
        dysregulated_genes
      ) %>%
      distinct() %>%
      ungroup() %>%
      arrange(effect_type, cell_type, pathway)

    pathway_table_linked <- pathway_table %>%
      arrange(cell_type, effect_type, pathway) %>%
      group_by(cell_type) %>%
      mutate(
        cell_type_row = row_number(),
        cell_type_display = ifelse(
          cell_type_row == 1,
          paste0(
            purrr::map_chr(cell_type, cell_type_link),
            "<br><span style='font-size:smaller;color:gray;'>", effect_type, "</span>"
          ),
          as.character(cell_type)
        ),
        dysregulated_genes = purrr::map(
          dysregulated_genes,
          ~ purrr::map(.x, gene_link)
        )
      ) %>%
      ungroup() %>%
      mutate(
        dysregulated_genes = purrr::map_chr(
          dysregulated_genes,
          ~ paste(purrr::map_chr(.x, as.character), collapse = ", ")
        )
      )

    # Render the gt table with markdown links
    pathway_table_linked %>%
      distinct() %>%
      arrange(cell_type, effect_type, pathway) %>%
      group_by(cell_type) %>%
      mutate(
        cell_type_display_row = row_number()
      ) %>%
      ungroup() %>%
      mutate(
        pathway = stringr::str_to_sentence(pathway),
        description = stringr::str_to_sentence(description),
        dysregulated_genes = stringr::str_replace_all(
          dysregulated_genes,
          "(↑)", "<span style='color:red;'>\\1</span>"
        ) %>%
          stringr::str_replace_all(
            "(↓)", "<span style='color:blue;'>\\1</span>"
          )
      ) %>%
      select(cell_type_display, pathway, description, dysregulated_genes, cell_type_display_row) %>%
      gt::gt() %>%
      gt::fmt_markdown(columns = c(cell_type_display, dysregulated_genes)) %>%
      gt::tab_style(
        style = gt::cell_text(color = "transparent"),
        locations = gt::cells_body(
          columns = "cell_type_display",
          rows = .data$cell_type_display_row != 1
        )
      ) %>%
      gt::tab_style(
        style = list(gt::cell_text(size = "smaller")),
        locations = gt::cells_body()
      ) %>%
      gt::tab_style(
        style = gt::cell_borders(sides = c("top", "bottom"), weight = px(0)),
        locations = gt::cells_body(
          rows = .data$cell_type_display_row != 1
        )
      ) %>%
      gt::cols_hide(columns = c("cell_type_display_row")) %>%
      gt::cols_width(
        cell_type_display ~ px(200),
        pathway ~ px(200),
        dysregulated_genes ~ px(200)
      ) %>%
      gt::cols_label(
        cell_type_display = "Cell type",
        pathway = "Pathway",
        description = "LLM explanation",
        dysregulated_genes = "Dysregulated genes"
      ) %>%
      gt::opt_interactive(use_search = TRUE, use_compact_mode = TRUE)
  } else {
    gt::gt(data.frame(Message = "No valid LLM pathways found in impact_table."))
  }
}


filter_and_pivot_dysregulated_genes <- function(
  impact_table,
  phenotype_types = c("abundance", "identity", "stress")
) {
  # Ensure columns exist and are list-columns
  if (!"llm_disrupted_pathways" %in% names(impact_table)) {
    impact_table$llm_disrupted_pathways <- vector("list", nrow(impact_table))
  }
  if (!"llm_other_dysregulated_genes" %in% names(impact_table)) {
    impact_table$llm_other_dysregulated_genes <- vector("list", nrow(impact_table))
  }

  filtered <- impact_table %>%
    filter(
      (
        ("abundance" %in% phenotype_types & !is.na(abundance_code) & abundance_code != "A0 No change") |
          ("identity" %in% phenotype_types & !is.na(identity_label) & identity_label != "I0 Identity intact") |
          ("fitness" %in% phenotype_types & !is.na(fitness_label) & !(fitness_label %in% c("F0 No significant phenotype", "F0 Normal"))) |
          ("stress" %in% phenotype_types & !is.na(fitness_label) & stringr::str_detect(fitness_label, regex("stress|F3", ignore_case = TRUE)))
      )
    )

  # Unnest pathways and preserve up/down status
  pathways_long <- filtered %>%
    select(cell_type, llm_disrupted_pathways) %>%
    tidyr::unnest(llm_disrupted_pathways, keep_empty = TRUE) %>%
    mutate(
      gene_list = if ("dysregulated_genes" %in% names(.)) stringr::str_split(dysregulated_genes, ",\\s*") else list(NA)
    ) %>%
    select(cell_type, pathway_name = name, pathway_description = description, gene_list) %>%
    tidyr::unnest(gene_list, keep_empty = TRUE) %>%
    mutate(
      gene = stringr::str_remove_all(gene_list, "[↑↓]"),
      direction = dplyr::case_when(
        stringr::str_detect(gene_list, "↑") ~ "up",
        stringr::str_detect(gene_list, "↓") ~ "down",
        TRUE ~ NA_character_
      )
    ) %>%
    select(cell_type, gene, direction, pathway_name, pathway_description) %>%
    dplyr::filter(!is.na(cell_type) & !is.na(gene))

  # Unnest other genes and preserve up/down status
  other_genes_long <- filtered %>%
    select(cell_type, llm_other_dysregulated_genes) %>%
    tidyr::unnest(llm_other_dysregulated_genes, keep_empty = TRUE) %>%
    mutate(
      gene = stringr::str_remove_all(llm_other_dysregulated_genes, "[↑↓]"),
      direction = dplyr::case_when(
        stringr::str_detect(llm_other_dysregulated_genes, "↑") ~ "up",
        stringr::str_detect(llm_other_dysregulated_genes, "↓") ~ "down",
        TRUE ~ NA_character_
      )
    ) %>%
    select(cell_type, gene, direction) %>%
    filter(!is.na(gene) & !is.na(cell_type))

  # Combine all gene/cell_type/pathway info
  all_genes_long <- dplyr::bind_rows(
    pathways_long %>% select(cell_type, gene, direction, pathway_name, pathway_description),
    other_genes_long %>% mutate(pathway_name = NA_character_, pathway_description = NA_character_)
  )

  # Summarize for each gene
  result <- all_genes_long %>%
    group_by(gene) %>%
    summarize(
      cell_types = list(unique(cell_type)),
      n_cell_types = length(unique(cell_type)),
      cell_types_down = list(unique(cell_type[direction == "down"])),
      n_cell_types_down = length(unique(cell_type[direction == "down"])),
      pathways = list(
        na.omit(unique(
          tibble::tibble(
            name = pathway_name,
            description = pathway_description
          )
        ))
      ),
      .groups = "drop"
    ) %>%
    arrange(desc(n_cell_types_down))

  return(result)
}
