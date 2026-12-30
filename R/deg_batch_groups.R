#' Collection-batch groups for one knockout-vs-control contrast, with a fallback for batches with no controls
#'
#' With a collection batch term (`compare_genes_within_state_graph(batch_col = )`) a knockout's effect is
#' estimated within the batches holding both it and its controls, so knockout embryos in a batch with no
#' controls add nothing to it. This gives the batch label to fit each embryo with. Every label is the embryo's
#' own batch, except where knockout embryos have no controls in their batch: they are then compared with the
#' control embryos collected at the same timepoint in another batch.
#'
#' For the uncovered knockout embryos of one timepoint, the control embryos of that timepoint come from:
#' * batches without this knockout, all of them, if they hold at least `min_controls` such controls in total;
#' * otherwise the batch that also holds this knockout and has the most such controls (ties take the first
#'   label), if it has at least `min_controls`. Knockout embryos of that timepoint already in the batch come along.
#'   The batch's other knockout embryos keep their label and lose these controls, so a batch that would leave them
#'   with fewer than `min_controls` controls is not used;
#' * nowhere, if neither has enough: the embryos keep their batch and stay out of the comparison.
#'
#' The uncovered embryos and those controls form a group of their own (`"<time>_across_batches"`), so they are
#' compared at one age. The fit gives one effect over all groups, so a difference between the batches becomes
#' part of it, and the empirical null does not price that (its fake knockouts are drawn within batches). Many of the
#' added calls can be batch differences, so fit with these labels only on purpose, and with a warning.
#'
#' Only batches with no controls at all are uncovered. Knockout embryos whose batch has controls of another age
#' only are still compared with those, as without the fallback.
#'
#' @param embryo,batch,time Embryo id, collection batch and timepoint: one value per cell or per embryo.
#' @param is_perturbed Whether the embryo is a knockout embryo (`TRUE`) or one of its controls (`FALSE`), as long
#'   as `embryo`.
#' @param min_controls Fewest control embryos at the timepoint, over the batches they would come from, for the
#'   fallback to be used.
#' @return A list:
#' * `group`: the batch label of each embryo (character, named by embryo).
#' * `uncovered`: one row per timepoint with knockout embryos in a batch without controls: `time`, `batch` (their
#'   batches), `n_perturbed` (those embryos), `compared` (whether the fallback applies), `control_batch` (the
#'   batches the controls come from, `NA` if none), `n_controls` (control embryos at that timepoint in them).
#'   Several batches are joined with "/". No rows when every knockout embryo has controls in its batch.
#' * `n_perturbed`: knockout embryos in the contrast.
#' @export
deg_batch_groups <- function(embryo, batch, time, is_perturbed, min_controls = 2L) {
  embryo <- as.character(embryo); batch <- as.character(batch)
  # 24, "24" and factor("24") are one timepoint
  time <- as.character(time); num <- suppressWarnings(as.numeric(time))
  time <- ifelse(is.na(num), time, as.character(num))
  n <- length(embryo)
  if (length(batch) != n || length(time) != n || length(is_perturbed) != n)
    stop("deg_batch_groups: embryo, batch, time and is_perturbed must have the same length")
  if (anyNA(embryo) || anyNA(is_perturbed)) stop("deg_batch_groups: missing embryo id or is_perturbed")
  if (anyNA(batch)) stop("deg_batch_groups: ", length(unique(embryo[is.na(batch)])), " embryo(s) have no batch")
  e <- unique(data.frame(e = embryo, b = batch, t = time, ko = as.logical(is_perturbed), stringsAsFactors = FALSE))
  if (anyDuplicated(e$e))
    stop("deg_batch_groups: embryo(s) with several batches, timepoints or groups: ",
         paste(utils::head(unique(e$e[duplicated(e$e)]), 5), collapse = ", "))
  e$group <- e$b
  with_ctrl <- unique(e$b[!e$ko]); with_ko <- unique(e$b[e$ko])
  unc <- e$ko & !e$b %in% with_ctrl
  tms <- unique(e$t[unc]); tms <- tms[order(suppressWarnings(as.numeric(tms)), tms)]
  joined <- function(x) paste(sort(unique(x)), collapse = "/")
  rows <- lapply(tms, function(tm) {
    here <- unc & e$t %in% tm
    ctl <- !e$ko & !is.na(tm) & e$t %in% tm
    free <- ctl & !e$b %in% with_ko
    from <- NULL
    if (sum(free) >= min_controls) {
      from <- free
    } else {
      nb <- table(e$b[ctl & e$b %in% with_ko])                          # names in sorted order, so ties are stable
      # the batch's other knockout embryos must keep enough controls, among those not already lent
      spares <- vapply(names(nb), function(b) {
        left <- e$group == b & !e$t %in% tm
        !any(left & e$ko) || sum(left & !e$ko) >= min_controls
      }, NA)
      nb <- nb[nb >= min_controls & spares]
      if (length(nb)) from <- ctl & e$b == names(nb)[which.max(nb)]
    }
    if (!is.null(from)) {
      along <- e$ko & e$t %in% tm & e$b %in% unique(e$b[from])
      e$group[here | from | along] <<- paste0(tm, "_across_batches")
    }
    data.frame(time = tm, batch = joined(e$b[here]), n_perturbed = sum(here), compared = !is.null(from),
               control_batch = if (is.null(from)) NA_character_ else joined(e$b[from]),
               n_controls = if (is.null(from)) 0L else sum(from), stringsAsFactors = FALSE)
  })
  uncovered <- if (length(rows)) do.call(rbind, rows) else
    data.frame(time = character(), batch = character(), n_perturbed = integer(), compared = logical(),
               control_batch = character(), n_controls = integer(), stringsAsFactors = FALSE)
  list(group = stats::setNames(e$group, e$e), uncovered = uncovered, n_perturbed = sum(e$ko))
}
