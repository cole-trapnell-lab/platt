# Made-up data for all tests.

# Original edgeR: neither kind of variability is estimated for each gene.
original_edger <- function(...) edger_settings(embryo_dispersion = FALSE, cell_dispersion = FALSE, ...)

simulate_cells <- function(n_genes = 200, cells_per_embryo = 25, seed = 1,
                           embryos = simulated_embryos(), cell_dispersion = 2, embryo_dispersion = 0.03,
                           changed_genes = integer(0), fold_change = 1) {
  set.seed(seed)
  embryo_of_cell <- rep(seq_len(nrow(embryos)), each = cells_per_embryo)
  n_cells <- length(embryo_of_cell)
  total_umis <- round(exp(rnorm(n_cells, 7, 0.4)))
  # The simulated genes hold about half of a cell's UMIs; the rest stand for genes not simulated.
  rate <- exp(rnorm(n_genes, 0, 1.3))
  rate <- rate / sum(rate) / 2
  embryo_factor <- matrix(rgamma(n_genes * nrow(embryos), 1 / embryo_dispersion, 1 / embryo_dispersion), n_genes)
  knockout_factor <- matrix(1, n_genes, nrow(embryos))
  knockout_factor[changed_genes, embryos$group == "knockout"] <- fold_change
  expected <- (rate * embryo_factor * knockout_factor)[, embryo_of_cell] * rep(total_umis, each = n_genes)
  counts <- matrix(rnbinom(length(expected), mu = expected, size = 1 / cell_dispersion), n_genes)
  dimnames(counts) <- list(sprintf("gene_%03d", seq_len(n_genes)), sprintf("cell_%04d", seq_len(n_cells)))
  list(
    counts = as_sparse(counts),
    metadata = data.frame(
      cell = colnames(counts),
      embryo = embryos$embryo[embryo_of_cell],
      group = embryos$group[embryo_of_cell],
      collection = embryos$collection[embryo_of_cell],
      total_umis = pmax(total_umis, colSums(counts))
    )
  )
}

# Two collections with both groups, and one with control embryos only.
simulated_embryos <- function() {
  data.frame(
    embryo = sprintf("embryo_%02d", 1:15),
    group = c(rep("knockout", 6), rep("control", 9)),
    collection = c("a", "a", "a", "b", "b", "b", "a", "a", "a", "b", "b", "b", "c", "c", "c")
  )
}

# A second copy of the module whose functions see each other. Tests may change it: the module itself
# can be locked, as the namespace of a package is.
copy_module <- function() {
  home <- environment(fit_edger)
  copy <- new.env(parent = parent.env(home))
  for (name in ls(home, pattern = "^(fit_edger$|edger_|EDGER_)")) {
    object <- get(name, envir = home)
    if (is.function(object)) {
      environment(object) <- copy
    }
    assign(name, object, envir = copy)
  }
  copy
}

as_sparse <- function(counts) {
  as(as(Matrix::Matrix(counts, sparse = TRUE), "generalMatrix"), "CsparseMatrix")
}
