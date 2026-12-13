log_norm2 <- function(x) -0.5 * sum(x^2)

starts2 <- function() {
  list(x0 = rbind(c(-2, 2), c(2, -2)), xp0 = rbind(c(-1, 1), c(1, -1)))
}

test_that("runs record their running time", {
  set.seed(1)
  fit <- twalk(log_norm2, 500, x0 = c(-1, 1), xp0 = c(1, -1),
               show_progress = FALSE)
  expect_true(is.numeric(fit$elapsed) && fit$elapsed >= 0)

  s <- starts2()
  set.seed(1)
  multi <- twalk(log_norm2, 500, x0 = s$x0, xp0 = s$xp0, n_chains = 2,
                 n_cores = 1, show_progress = FALSE)
  expect_true(is.numeric(multi$elapsed) && multi$elapsed >= 0)
  expect_length(multi$individual_chains, 2L)

  more <- twalk_continue(multi, log_norm2, 200, n_cores = 1,
                         show_progress = FALSE)
  expect_gte(more$elapsed, multi$elapsed)
  more1 <- twalk_continue(fit, log_norm2, 200, show_progress = FALSE)
  expect_gte(more1$elapsed, fit$elapsed)

  old <- fit
  old$elapsed <- NULL
  expect_true(is.na(twalk_continue(old, log_norm2, 100,
                                   show_progress = FALSE)$elapsed))
})

test_that("twalk_until starts from runs too short to diagnose and from old objects", {
  set.seed(3)
  tiny <- twalk(log_norm2, 1, x0 = c(-1, 1), xp0 = c(1, -1),
                show_progress = FALSE)
  out <- twalk_until(tiny, log_norm2, ess = 20, rhat = 1.5, max_iter = 20000,
                     show_progress = FALSE)
  expect_gt(nrow(out$samples), 3L)
  expect_true(out$stopping$converged)

  old <- twalk(log_norm2, 500, x0 = c(-1, 1), xp0 = c(1, -1),
               show_progress = FALSE)
  old$thin <- NULL
  out2 <- twalk_until(old, log_norm2, ess = 20, rhat = 1.5, max_iter = 20000,
                      show_progress = FALSE)
  expect_true(out2$stopping$converged)
})

test_that("twalk_efficiency reports ESS per evaluation and per second", {
  set.seed(2)
  fit <- twalk(log_norm2, 4000, x0 = c(-1, 1), xp0 = c(1, -1),
               show_progress = FALSE)
  eff <- twalk_efficiency(fit)
  expect_named(eff, c("Parameter", "ESS_bulk", "ESS_tail",
                      "ESS_per_1k_evals", "ESS_per_sec"))
  expect_equal(nrow(eff), 2L)
  expect_equal(
    eff$ESS_per_1k_evals,
    round(1000 * eff$ESS_bulk / (fit$n_evaluations + fit$n_errors), 2)
  )
  expect_true(all(eff$ESS_per_1k_evals > 0))

  fit$elapsed <- NULL
  expect_true(all(is.na(twalk_efficiency(fit)$ESS_per_sec)))

  expect_error(twalk_efficiency(1:3), "twalk")
})

test_that("summary shows efficiency", {
  set.seed(3)
  fit <- twalk(log_norm2, 3000, x0 = c(-1, 1), xp0 = c(1, -1),
               show_progress = FALSE)
  fit$elapsed <- 1  # a run this short can be timed as 0 seconds
  s <- summary(fit)
  expect_s3_class(attr(s, "efficiency"), "data.frame")
  out <- capture.output(print(s))
  expect_true(any(grepl("Efficiency", out)))
  expect_true(any(grepl("per second", out)))

  fit$elapsed <- NULL
  out <- capture.output(print(summary(fit)))
  expect_true(any(grepl("per 1000 evaluations", out)))
  expect_false(any(grepl("per second", out)))
})

test_that("twalk_until runs until the targets are met", {
  s <- starts2()
  set.seed(4)
  fit <- twalk(log_norm2, 500, x0 = s$x0, xp0 = s$xp0, n_chains = 2,
               n_cores = 1, show_progress = FALSE)
  res <- twalk_until(fit, log_norm2, ess = 300, max_iter = 50000,
                     n_cores = 1, show_progress = FALSE)
  expect_true(res$stopping$converged)
  expect_gte(res$stopping$min_ess_bulk, 300)
  expect_lt(res$stopping$max_rhat, 1.01)
  expect_gt(res$n_iter, 500L)
  expect_equal(nrow(res$samples), 2L * res$n_iter)
  expect_equal(res$stopping$n_blocks > 0L, TRUE)

  # Already satisfied: nothing is added.
  again <- twalk_until(res, log_norm2, ess = 300, n_cores = 1,
                       show_progress = FALSE)
  expect_equal(again$n_iter, res$n_iter)
  expect_equal(again$stopping$n_blocks, 0L)
})

test_that("twalk_until equals one long run and reports its progress", {
  set.seed(5)
  fit <- twalk(log_norm2, 400, x0 = c(-1, 1), xp0 = c(1, -1),
               show_progress = FALSE)
  set.seed(6)
  res <- suppressWarnings(
    twalk_until(fit, log_norm2, ess = 1e9, max_iter = 1600, block_iter = 400,
                show_progress = FALSE)
  )
  expect_equal(res$n_iter, 1600L)

  set.seed(5)
  fit <- twalk(log_norm2, 400, x0 = c(-1, 1), xp0 = c(1, -1),
               show_progress = FALSE)
  set.seed(6)
  manual <- fit
  for (i in 1:3) {
    manual <- twalk_continue(manual, log_norm2, 400, show_progress = FALSE)
  }
  expect_equal(res$samples, manual$samples)

  set.seed(5)
  msgs <- capture.output(
    suppressWarnings(
      twalk_until(fit, log_norm2, ess = 1e9, max_iter = 800,
                  show_progress = TRUE)
    ),
    type = "message"
  )
  expect_true(any(grepl("min ESS bulk", msgs)))
})

test_that("twalk_until warns when the budget is exhausted and validates input", {
  set.seed(7)
  fit <- twalk(log_norm2, 300, x0 = c(-1, 1), xp0 = c(1, -1),
               show_progress = FALSE)
  expect_warning(
    res <- twalk_until(fit, log_norm2, ess = 1e9, max_iter = 600,
                       show_progress = FALSE),
    "not reached"
  )
  expect_false(res$stopping$converged)
  expect_equal(res$n_iter, 600L)

  expect_error(twalk_until(1, log_norm2), "twalk")
  expect_error(twalk_until(fit, 1), "function")
  expect_error(twalk_until(fit, log_norm2, ess = -1), "ess")
  expect_error(twalk_until(fit, log_norm2, rhat = 1), "rhat")
  expect_error(twalk_until(fit, log_norm2, max_iter = 0), "max_iter")
  expect_error(twalk_until(fit, log_norm2, block_iter = 0), "block_iter")
  expect_error(twalk_until(fit, log_norm2, show_progress = NA),
               "show_progress")
})

test_that("twalk_until copes with thinning and very short runs", {
  set.seed(8)
  fit <- twalk(log_norm2, 8, x0 = c(-1, 1), xp0 = c(1, -1), thin = 2,
               show_progress = FALSE)
  res <- twalk_until(fit, log_norm2, ess = 100, max_iter = 20000,
                     show_progress = FALSE)
  expect_true(res$stopping$converged)
  expect_equal(res$thin, 2L)
})

test_that("twalk_init gives valid, dispersed starting points", {
  set.seed(9)
  init <- twalk_init(log_norm2, center = c(a = 0, b = 0), scale = 3,
                     n_chains = 4)
  expect_equal(dim(init$x0), c(4L, 2L))
  expect_equal(colnames(init$xp0), c("a", "b"))
  expect_gt(sd(init$x0[, 1]), 0)

  single <- twalk_init(log_norm2, center = c(a = 0, b = 0))
  expect_named(single$x0, c("a", "b"))
  expect_false(isTRUE(all.equal(single$x0, single$xp0)))

  one_dim <- twalk_init(function(x) dnorm(x, log = TRUE), center = 0,
                        n_chains = 3)
  expect_equal(dim(one_dim$x0), c(3L, 1L))

  fit <- twalk(log_norm2, 500, x0 = init$x0, xp0 = init$xp0, n_chains = 4,
               n_cores = 1, show_progress = FALSE)
  expect_equal(fit$n_chains, 4L)
})

test_that("twalk_init respects the support and fails informatively", {
  positive <- function(x) if (any(x <= 0)) -Inf else -sum(x)
  set.seed(10)
  init <- twalk_init(positive, center = c(0.1, 0.1), scale = 5, n_chains = 3)
  expect_true(all(init$x0 > 0) && all(init$xp0 > 0))

  expect_error(
    twalk_init(function(x) -Inf, center = 0, max_tries = 20),
    "No point inside the support"
  )
  expect_error(twalk_init(1, 0), "function")
  expect_error(twalk_init(log_norm2, numeric(0)), "center")
  expect_error(twalk_init(log_norm2, c(0, NA)), "center")
  expect_error(twalk_init(log_norm2, c(0, 0), scale = c(1, 2, 3)), "scale")
  expect_error(twalk_init(log_norm2, c(0, 0), scale = -1), "scale")
  expect_error(twalk_init(log_norm2, c(0, 0), n_chains = 0), "n_chains")
  expect_error(twalk_init(log_norm2, c(0, 0), max_tries = 5), "max_tries")
})

test_that("extra arguments are not captured by partial matching", {
  # `m` and `s` would partial-match `max_tries`/`max_iter` and `scale`/`show_progress`
  # if those options came before `...`
  target <- function(x, m, s) -0.5 * sum((x - m)^2) / s^2
  set.seed(12)
  init <- twalk_init(target, center = c(0, 0), scale = 2, m = 1, s = 1)
  expect_length(init$x0, 2L)

  fit <- twalk(target, 400, x0 = init$x0, xp0 = init$xp0,
               show_progress = FALSE, m = 1, s = 1)
  out <- twalk_until(fit, target, m = 1, s = 1, ess = 20, rhat = 1.2,
                     max_iter = 20000, show_progress = FALSE)
  expect_true(out$stopping$converged)
})

test_that("calculate_diagnostics accepts a twalk object", {
  s <- starts2()
  set.seed(11)
  fit <- twalk(log_norm2, 1000, x0 = s$x0, xp0 = s$xp0, n_chains = 2,
               n_cores = 1, show_progress = FALSE)
  from_object <- suppressMessages(
    capture.output(d1 <- calculate_diagnostics(fit))
  )
  d2 <- summary(fit)
  expect_equal(d1$ESS_bulk, d2$ESS_bulk)
  expect_equal(d1$Rhat, d2$Rhat)
})
