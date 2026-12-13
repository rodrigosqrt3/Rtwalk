log_post <- function(x) -0.5 * sum(x^2)
x0 <- rbind(c(-2, 2), c(2, -2), c(1, 3))
xp0 <- rbind(c(-1, 1), c(1, -1), c(2, 2))

test_that("a supplied cluster gives the same chains and stays open", {
  cl <- parallel::makeCluster(2)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  set.seed(10)
  seq_fit <- twalk(log_post, 300, x0, xp0, n_chains = 3, n_cores = 1,
                   show_progress = FALSE)
  set.seed(10)
  cl_fit <- twalk(log_post, 300, x0, xp0, n_chains = 3, cluster = cl,
                  show_progress = FALSE)
  expect_equal(cl_fit$samples, seq_fit$samples)

  # The cluster survives the call and can be used again.
  expect_equal(unlist(parallel::clusterEvalQ(cl, 1 + 1)), c(2, 2))
  cont <- twalk_continue(cl_fit, log_post, 100, cluster = cl,
                         show_progress = FALSE)
  expect_equal(cont$n_iter, 400)
  expect_equal(unlist(parallel::clusterEvalQ(cl, 1 + 1)), c(2, 2))
})

test_that("twalk_until reuses one set of workers and matches the sequential run", {
  start <- function() {
    set.seed(3)
    twalk(log_post, 200, x0[1:2, ], xp0[1:2, ], n_chains = 2, n_cores = 1,
          show_progress = FALSE)
  }

  set.seed(4)
  seq_fit <- suppressWarnings(twalk_until(start(), log_post, ess = 1e9, max_iter = 800,
                         n_cores = 1, show_progress = FALSE))
  set.seed(4)
  par_fit <- suppressWarnings(twalk_until(start(), log_post, ess = 1e9, max_iter = 800,
                         n_cores = 2, show_progress = FALSE))
  expect_equal(par_fit$samples, seq_fit$samples)
  expect_equal(par_fit$stopping$n_blocks, seq_fit$stopping$n_blocks)

  cl <- parallel::makeCluster(2)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  set.seed(4)
  cl_fit <- suppressWarnings(twalk_until(start(), log_post, ess = 1e9, max_iter = 800,
                        cluster = cl, show_progress = FALSE))
  expect_equal(cl_fit$samples, seq_fit$samples)
  expect_equal(unlist(parallel::clusterEvalQ(cl, 1 + 1)), c(2, 2))
})

test_that("an invalid cluster or n_cores is rejected", {
  fit <- twalk(log_post, 100, x0[1, ], xp0[1, ], show_progress = FALSE)
  expect_error(
    twalk(log_post, 100, x0, xp0, n_chains = 3, cluster = "no",
          show_progress = FALSE),
    "cluster"
  )
  expect_error(
    twalk_continue(fit, log_post, 10, cluster = 1, show_progress = FALSE),
    "cluster"
  )
  expect_error(
    twalk_until(fit, log_post, cluster = list(), show_progress = FALSE),
    "cluster"
  )
  expect_error(
    twalk_until(fit, log_post, n_cores = 0, show_progress = FALSE),
    "n_cores"
  )
})
