# adjust_recip_time_q_values(): the q-values get_paths_between_recip_time_nodes() filters on. It used to write a
# Holm-adjusted value into to_delta_p_value and leave to_delta_q_value as the per-contrast BH.

.edges <- function() {
  tibble::tibble(
    t1 = c(24, 24, 24, 48),
    t2 = c(48, 48, 48, 72),
    from = c("a", "a", "b", "a"),
    to = c("b", "c", "c", "b"),
    from_delta_p_value = c(0.01, 0.01, 0.04, 0.02),
    to_delta_p_value = c(0.04, 0.03, 0.03, 0.05),
    from_delta_q_value = 0.9,
    to_delta_q_value = 0.9
  )
}

test_that("p columns are left alone and both q columns are rewritten", {
  e <- .edges()
  out <- adjust_recip_time_q_values(e)
  expect_equal(out$from_delta_p_value, e$from_delta_p_value)
  expect_equal(out$to_delta_p_value, e$to_delta_p_value)
  expect_false(any(out$from_delta_q_value == 0.9))
  expect_false(any(out$to_delta_q_value == 0.9))
})

test_that("q is BH over distinct (contrast, cell group) tests, shared by both ends", {
  out <- adjust_recip_time_q_values(.edges())
  # distinct tests: 24-48 a 0.01, b 0.04, c 0.03; 48-72 a 0.02, b 0.05
  p <- c(a1 = 0.01, b1 = 0.04, c1 = 0.03, a2 = 0.02, b2 = 0.05)
  q <- stats::p.adjust(p, method = "BH")
  expect_equal(out$from_delta_q_value, unname(q[c("a1", "a1", "b1", "a2")]))
  expect_equal(out$to_delta_q_value, unname(q[c("b1", "c1", "c1", "b2")]))
  # the same test gets the same q whichever end of an edge it is on
  expect_equal(out$to_delta_q_value[1], out$from_delta_q_value[3])
})

test_that("NA p-values stay NA and are not counted", {
  e <- .edges()
  e$to_delta_p_value[4] <- NA
  out <- adjust_recip_time_q_values(e)
  expect_true(is.na(out$to_delta_q_value[4]))
  p <- c(0.01, 0.04, 0.03, 0.02)
  expect_equal(out$from_delta_q_value[4], stats::p.adjust(p, "BH")[4])
})
