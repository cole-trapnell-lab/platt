# flag_changes_when_present(): the rows estimate_loss_timing() summarises as losses and gains. The gain rule used to be
# delta > -abs(thresh): at thresh > 0 it also took no-change and small-loss rows, and the summary's two-sided p-value
# could then call a cell group with only small, precise losses "gained".

rows <- tibble::tibble(
  cell_group = c("big_loss", "mild_loss", "flat", "mild_gain", "big_gain", "absent_loss", "absent_gain"),
  delta_log_abund_when_present = c(-1, -0.3, 0, 0.3, 1, -1, 1),
  present_in_log_abund_window = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE)
)

test_that("at the default threshold 0 the flags are the same as before", {
  out <- flag_changes_when_present(rows)
  d <- rows$delta_log_abund_when_present; present <- rows$present_in_log_abund_window
  expect_equal(out$is_lost_when_present, present & d < -abs(0))
  expect_equal(out$is_gained_when_present, present & d > -abs(0)) # the old rule, verbatim: same at 0
  expect_equal(out$cell_group[out$is_gained_when_present], c("mild_gain", "big_gain"))
})

test_that("a threshold drops small changes in both directions", {
  out <- flag_changes_when_present(rows, 0.5)
  expect_equal(out$cell_group[out$is_lost_when_present], "big_loss")
  expect_equal(out$cell_group[out$is_gained_when_present], "big_gain")
  # the old gain rule took mild_loss, flat and mild_gain here too
  old_gained <- rows$present_in_log_abund_window & rows$delta_log_abund_when_present > -0.5
  expect_equal(rows$cell_group[old_gained], c("mild_loss", "flat", "mild_gain", "big_gain"))
})

test_that("the threshold's sign does not matter and absent rows are never flagged", {
  expect_equal(flag_changes_when_present(rows, -0.5), flag_changes_when_present(rows, 0.5))
  out <- flag_changes_when_present(rows, 0.5)
  expect_false(any(out$is_lost_when_present[!rows$present_in_log_abund_window]))
  expect_false(any(out$is_gained_when_present[!rows$present_in_log_abund_window]))
})

test_that("a precise small loss is no longer called gained", {
  # estimate_loss_timing()'s gain summary on the flagged rows: mean t, two-sided p
  x <- tibble::tibble(cell_group = "mild_loss", delta_log_abund_when_present = rep(-0.3, 3),
                      delta_log_abund_when_present_se = 0.05, present_in_log_abund_window = TRUE)
  t_of <- function(f) { g <- f[f$is_gained_when_present, ]
    if (!nrow(g)) return(NA_real_); mean(g$delta_log_abund_when_present / g$delta_log_abund_when_present_se) }
  old <- x; old$is_gained_when_present <- old$delta_log_abund_when_present > -0.5
  expect_equal(t_of(old), -6) # old rule: |t| = 6, two-sided p ~ 1e-5, so "gained"
  expect_true(is.na(t_of(flag_changes_when_present(x, 0.5)))) # new rule: not a gain candidate
})
