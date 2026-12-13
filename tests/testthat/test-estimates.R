fit_two <- function(names = TRUE) {
  set.seed(21)
  lp <- function(x) -0.5 * sum((x - c(1, -2))^2)
  x0 <- rbind(c(0, 0), c(2, -1)); xp0 <- rbind(c(1, 1), c(0, -3))
  if (names) colnames(x0) <- colnames(xp0) <- c("a", "b")
  twalk(lp, 3000, x0 = x0, xp0 = xp0, n_chains = 2, n_cores = 1,
        show_progress = FALSE)
}

test_that("as.matrix, as.data.frame and as.array give the draws", {
  fit <- fit_two()
  m <- as.matrix(fit)
  expect_equal(dim(m), c(6000L, 2L))
  expect_equal(colnames(m), c("a", "b"))
  expect_equal(m, rbind(fit$individual_chains[[1]]$samples,
                        fit$individual_chains[[2]]$samples))

  expect_equal(nrow(as.matrix(fit, burnin_frac = 0.5)), 3000L)

  df <- as.data.frame(fit)
  expect_equal(names(df), c("a", "b", ".chain"))
  expect_equal(as.integer(table(df$.chain)), c(3000L, 3000L))

  named <- as.data.frame(fit, row.names = paste0("d", seq_len(6000)))
  expect_equal(rownames(named)[c(1, 6000)], c("d1", "d6000"))

  a <- as.array(fit)
  expect_equal(dim(a), c(3000L, 2L, 2L))
  expect_equal(dimnames(a)$parameter, c("a", "b"))
  # Every chain and parameter must land in its own slice.
  for (k in 1:2) {
    for (p in c("a", "b")) {
      expect_equal(a[, k, p], fit$individual_chains[[k]]$samples[, p],
                   ignore_attr = TRUE)
    }
  }
  expect_equal(apply(a, 3, mean), colMeans(as.matrix(fit)))
})

test_that("as.array refuses chains of different lengths", {
  fit <- fit_two()
  fit$individual_chains[[2]]$samples <-
    fit$individual_chains[[2]]$samples[1:2500, ]
  expect_error(as.array(fit), "same length")
  expect_equal(nrow(as.matrix(fit)), 5500L)
})

test_that("estimates are the posterior mean, covariance and quantiles", {
  fit <- fit_two()
  d <- as.matrix(fit, burnin_frac = 0.2)
  expect_equal(coef(fit), colMeans(d))
  expect_equal(unname(coef(fit)), c(1, -2), tolerance = 0.1)
  expect_equal(vcov(fit), stats::cov(d))

  ci <- confint(fit, level = 0.9)
  expect_equal(dim(ci), c(2L, 2L))
  expect_equal(rownames(ci), c("a", "b"))
  expect_equal(colnames(ci), c("5 %", "95 %"))
  expect_equal(unname(ci["a", ]),
               unname(stats::quantile(d[, "a"], c(0.05, 0.95))))
  expect_equal(rownames(confint(fit, "b")), "b")
  expect_equal(rownames(confint(fit, parm = 2)), "b")
  expect_error(confint(fit, "zzz"), "Unknown parameter")
  expect_error(confint(fit, level = 1.5), "level")
})

test_that("unnamed parameters and single chains work", {
  fit <- fit_two(names = FALSE)
  expect_equal(colnames(as.matrix(fit)), c("theta1", "theta2"))
  expect_equal(names(coef(fit)), c("theta1", "theta2"))

  set.seed(2)
  one <- twalk(function(x) -0.5 * sum(x^2), 1000, x0 = c(0, 0), xp0 = c(1, 1),
               show_progress = FALSE)
  expect_equal(dim(as.matrix(one)), c(1000L, 2L))
  expect_equal(dim(as.array(one)), c(1000L, 1L, 2L))
  expect_equal(dim(vcov(one)), c(2L, 2L))
})
