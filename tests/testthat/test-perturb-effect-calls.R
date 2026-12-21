# adjust_perturb_effect_calls(): the loss/gain calls assess_perturbation_effects() returns. It used to Bonferroni-adjust
# already Bonferroni-adjusted q-values and then call on the raw p-value; now one correction over all rows, chosen by
# p_adjust_method, default "none" (= the raw-p calls it has made since 830539a).

perturbs <- tibble::tibble(
  perturb_name = c("a", "a", "a", "b", "b"),
  cell_group = c("c1", "c2", "c3", "c1", "c2"),
  loss_when_present_p_value = c(0.001, 0.02, NA, 0.004, 0.3),
  loss_when_present_q_val = c(0.003, 0.06, 1, 0.008, 0.6), # estimate_loss_timing()'s per-perturbation Bonferroni
  gain_when_present_p_value = c(NA, NA, 0.005, NA, 0.04),
  gain_when_present_q_val = c(1, 1, 0.005, 1, 0.08)
)

test_that("default 'none' makes the same calls as before (raw p < q_val)", {
  out <- adjust_perturb_effect_calls(perturbs, q_val = 0.01)
  # The old expression, verbatim. It gave NA where the p-value is missing; the new code gives FALSE there. Every
  # reader drops both alike (filter(is_lost_when_present); !is.na(x) & x in get_perturbation_paths()).
  old_lost <- perturbs$loss_when_present_p_value < 0.01
  old_gained <- perturbs$gain_when_present_p_value < 0.01
  expect_equal(out$is_lost_when_present, old_lost %in% TRUE)
  expect_equal(out$is_gained_when_present, old_gained %in% TRUE)
  expect_false(anyNA(out$is_lost_when_present) || anyNA(out$is_gained_when_present))
  expect_equal(out$loss_when_present_q_val, c(0.001, 0.02, 1, 0.004, 0.3))
})

test_that("bonferroni is one global correction over the non-missing p-values, from the raw p", {
  out <- adjust_perturb_effect_calls(perturbs, q_val = 0.01, p_adjust_method = "bonferroni")
  # 4 loss tests (one NA), 2 gain tests (three NA)
  expect_equal(out$loss_when_present_q_val, c(0.004, 0.08, 1, 0.016, 1))
  expect_equal(out$gain_when_present_q_val, c(1, 1, 0.01, 1, 0.08))
  expect_equal(out$is_lost_when_present, c(TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(out$is_gained_when_present, c(FALSE, FALSE, FALSE, FALSE, FALSE))
})

test_that("BH works and missing p-values are never called", {
  out <- adjust_perturb_effect_calls(perturbs, q_val = 0.05, p_adjust_method = "BH")
  expect_equal(out$loss_when_present_q_val, stats::p.adjust(perturbs$loss_when_present_p_value, "BH") |> (\(q) ifelse(is.na(q), 1, q))())
  expect_false(any(out$is_lost_when_present[is.na(perturbs$loss_when_present_p_value)]))
  expect_false(any(out$is_gained_when_present[is.na(perturbs$gain_when_present_p_value)]))
})

test_that("an unknown method errors", {
  expect_error(adjust_perturb_effect_calls(perturbs, q_val = 0.01, p_adjust_method = "holmes"))
})
