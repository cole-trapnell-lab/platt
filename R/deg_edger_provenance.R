# Where a fit came from: software versions, code and input.

EDGER_MODULE_VERSION <- "1.1.0"


#' Everything needed to tell whether two fits came from the same code and the same input
#'
#' @return A list: `module_version`, `code_md5`, `R`, `packages` (all loaded packages, edgeR and limma, with version),
#'   `blas`, `lapack`, `platform`, `created`, `identifiers` (from the caller) and `input_md5`.
#' @noRd
edger_describe_provenance <- function(counts, metadata, supplied_genes, identifiers) {
  session <- utils::sessionInfo()
  # edgeR and limma are pinned, so they are listed even if this method did not need to load them.
  loaded <- sort(union(loadedNamespaces(), names(EDGER_PINNED_VERSIONS)), method = "radix")
  list(
    module_version = EDGER_MODULE_VERSION,
    code_md5 = edger_code_md5(),
    R = as.character(getRversion()),
    packages = vapply(loaded, function(name) as.character(utils::packageVersion(name)), character(1)),
    blas = session$BLAS,
    lapack = session$LAPACK,
    platform = session$platform,
    created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    identifiers = identifiers,
    input_md5 = c(
      counts = edger_md5_of_counts(counts),
      metadata = edger_md5_of_lines(do.call(paste, c(lapply(
        metadata[, c("cell", "embryo", "group", "collection", "total_umis")],
        function(column) if (is.numeric(column)) sprintf("%.15g", column) else as.character(column)
      ), sep = "\t"))),
      supplied_genes = if (is.null(supplied_genes)) {
        NA_character_
      } else {
        edger_md5_of_lines(sort(supplied_genes, method = "radix"))
      }
    )
  )
}


#' Checksum of the code and constants that fit_edger() uses
#'
#' Starts at fit_edger() and follows the module's functions (names that start with edger_) and
#' constants (EDGER_). It therefore does not matter whether the module was sourced or is part of a
#' package. Comments, other variables of the user and other functions of the package do not count.
#' @noRd
edger_code_md5 <- function() {
  home <- environment(fit_edger)
  is_module_object <- function(name) {
    (startsWith(name, "edger_") && exists(name, envir = home, mode = "function", inherits = FALSE)) ||
      (startsWith(name, "EDGER_") && exists(name, envir = home, inherits = FALSE))
  }
  found <- character(0)
  to_visit <- "fit_edger"
  while (length(to_visit) > 0) {
    name <- to_visit[1]
    to_visit <- to_visit[-1]
    found <- c(found, name)
    object <- get(name, envir = home, inherits = FALSE)
    if (is.function(object)) {
      used <- codetools::findGlobals(object, merge = TRUE)
      to_visit <- union(to_visit, setdiff(Filter(is_module_object, used), found))
    }
  }
  code <- lapply(sort(found, method = "radix"), function(name) {
    c(name, deparse(get(name, envir = home, inherits = FALSE), control = c("keepNA", "keepInteger", "digits17")))
  })
  edger_md5_of_lines(unlist(code))
}


#' Checksum of lines of text, the same on every system
#' @noRd
edger_md5_of_lines <- function(lines) {
  path <- tempfile("edger_md5_")
  on.exit(unlink(path))
  writeLines(lines, path, useBytes = TRUE)
  unname(tools::md5sum(path))
}


#' Checksum of the counts; stored zeros do not count
#' @noRd
edger_md5_of_counts <- function(counts) {
  counts <- Matrix::drop0(counts)
  path <- tempfile("edger_md5_")
  on.exit(unlink(path))
  write_counts <- function() {
    connection <- file(path, "wb")
    on.exit(close(connection))
    writeBin(counts@i, connection)
    writeBin(counts@p, connection)
    writeBin(counts@x, connection)
    writeLines(c(rownames(counts), colnames(counts)), connection, useBytes = TRUE)
  }
  write_counts()
  unname(tools::md5sum(path))
}
