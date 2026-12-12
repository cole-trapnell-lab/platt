# Labels compare_genes_in_cell_state() gives a state lower than its parent, with no siblings and one
# child: the mirror of the upregulated labels (platt#85). Before the fix "Transiently downregulated"
# was never assigned and the dip was called "Decreasingly downregulated".
test_that("a state below its parent is labelled by how its child compares", {
  set.seed(3)
  level <- log(0.05)
  n_bg <- 2000
  bg <- matrix(level + rnorm(n_bg, sd = 0.02), n_bg, 3)
  shapes <- rbind(
    dip     = c(level, level - 3, level),     # falls, then recovers in the child
    falling = c(level, level - 2, level - 5), # keeps falling in the child
    flat    = c(level, level - 3, level - 3), # falls, child level with it
    peak    = c(level, level + 3, level)      # the upregulated mirror of dip
  )
  est <- rbind(shapes, bg)
  dimnames(est) <- list(c(rownames(shapes), paste0("g", seq_len(n_bg))), c("p", "s", "c"))
  se <- matrix(0.05, nrow(est), 3, dimnames = dimnames(est))
  graph <- igraph::graph_from_edgelist(rbind(c("p", "s"), c("s", "c")))

  res <- suppressMessages(platt:::compare_genes_in_cell_state("s", graph, est, se,
    n = 500, cv_threshold = 100, expected_effect_mode_interval = c(-10, 10)
  ))
  labels <- setNames(res$interpretation, res$gene_id)
  expect_equal(unname(labels["dip"]), "Transiently downregulated")
  expect_equal(unname(labels["falling"]), "Decreasingly downregulated")
  expect_equal(unname(labels["flat"]), "Downregulated")
  expect_equal(unname(labels["peak"]), "Transiently upregulated")
})
