lp <- function(x) -0.5 * sum(x^2)
x0 <- c(-1, 1)
xp0 <- c(1, -1)

test_that("a continued run keeps the thinning grid of one long run", {
  for (engine in c("cpp", "R")) {
    control <- twalk_control(engine = engine)
    set.seed(5)
    long <- twalk(lp, 2000, x0, xp0, thin = 30, control = control,
                  show_progress = FALSE)
    set.seed(5)
    part <- twalk(lp, 1000, x0, xp0, thin = 30, control = control,
                  show_progress = FALSE)
    # The continuation draws its own random numbers, so only the grid of
    # stored iterations (not the values) can be compared with the long run.
    cont <- twalk_continue(part, lp, 1000, show_progress = FALSE)
    expect_equal(nrow(cont$samples), 2000 %/% 30)
    expect_equal(nrow(long$samples), nrow(cont$samples))
    expect_equal(cont$final_state$thin_offset, 2000 %% 30)
  }
})

test_that("splitting a run at the engine level reproduces thinned draws exactly", {
  ctl <- twalk_control()
  make <- function(engine, x, xp, lpx, lpxp, n_iter, offset) {
    new_engine <- if (engine == "R") .engine_r_new else .engine_cpp_new
    new_engine(x, xp, lpx, lpxp, n_iter, 7L, min(2, ctl$n1) / 2, ctl$aw, ctl$at,
               cumsum(ctl$kernel_probs), TRUE, NULL, offset = offset)
  }
  for (engine in c("cpp", "R")) {
    lpx <- lp(x0)
    lpxp <- lp(xp0)
    set.seed(11)
    long <- make(engine, x0, xp0, lpx, lpxp, 2000L, 0L)
    long$run(lp, 2000L)
    long <- long$result()

    set.seed(11)
    a <- make(engine, x0, xp0, lpx, lpxp, 1000L, 0L)
    a$run(lp, 1000L)
    a <- a$result()
    # Same random stream, continued; the offset keeps the thinning grid.
    b <- make(engine, a$x, a$xp, a$lp_x, a$lp_xp, 1000L, 1000L %% 7L)
    b$run(lp, 1000L)
    b <- b$result()

    expect_equal(rbind(a$samples, b$samples), long$samples)
    expect_equal(b$x, long$x)
    expect_equal(b$xp, long$xp)
  }
})
test_that("objects from older versions without a thin offset still continue", {
  set.seed(2)
  fit <- twalk(lp, 500, x0, xp0, thin = 5, show_progress = FALSE)
  fit$final_state$thin_offset <- NULL
  cont <- twalk_continue(fit, lp, 500, show_progress = FALSE)
  expect_equal(nrow(cont$samples), 200)
})

test_that("twalk_until validates burnin_frac at once", {
  fit <- twalk(lp, 200, x0, xp0, show_progress = FALSE)
  for (bad in list(-1, 1, 1.5, NA, "a", c(0.1, 0.2))) {
    expect_error(
      twalk_until(fit, lp, burnin_frac = bad, max_iter = 100000,
                  show_progress = FALSE),
      "burnin_frac"
    )
  }
})

test_that("draw accessors validate burnin_frac, accept one draw and name parameters like summary()", {
  fit <- twalk(lp, 200, x0, xp0, show_progress = FALSE)
  expect_error(as.matrix(fit, burnin_frac = 1.5), "burnin_frac")
  expect_error(as.matrix(fit, burnin_frac = -0.1), "burnin_frac")

  empty <- fit
  empty$samples <- empty$samples[0, , drop = FALSE]
  expect_error(as.matrix(empty), "no stored draws")

  one <- twalk(lp, 30, x0, xp0, thin = 30, show_progress = FALSE)
  expect_equal(nrow(as.matrix(one)), 1L)
  expect_equal(dim(as.array(one)), c(1L, 1L, 2L))

  partial <- twalk(lp, 300, c(a = -1, 1), c(1, -1), show_progress = FALSE)
  expect_equal(colnames(as.matrix(partial)), c("theta1", "theta2"))
  expect_equal(as.data.frame(summary(partial))$Parameter,
               colnames(as.matrix(partial)))
})

test_that("a user's cluster keeps its own global objects", {
  skip_on_cran()
  cl <- parallel::makeCluster(2)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, { y <- "mine"; stash_free <- 1 })

  y <- c(1, 2, 3)
  lp_data <- function(x) -0.5 * sum((x - mean(y))^2)
  set.seed(1)
  fit <- twalk(lp_data, 200, rbind(c(-1, 1), c(1, -1)),
               rbind(c(1, -1), c(2, 2)), n_chains = 2, cluster = cl,
               show_progress = FALSE)
  expect_equal(fit$n_chains, 2L)
  seen <- parallel::clusterEvalQ(cl, list(y = y, has_stash = exists(".Rtwalk_stash")))
  for (s in seen) {
    expect_identical(s$y, "mine")
    expect_false(s$has_stash)
  }
})

test_that("a cluster with one worker is used for several chains", {
  skip_on_cran()
  cl <- parallel::makeCluster(1)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  starts <- rbind(c(-1, 1), c(1, -1))
  set.seed(4)
  a <- twalk(lp, 200, starts, starts * 2, n_chains = 2, cluster = cl,
             show_progress = FALSE)
  set.seed(4)
  b <- twalk(lp, 200, starts, starts * 2, n_chains = 2, n_cores = 1,
             show_progress = FALSE)
  expect_equal(a$samples, b$samples)
})

test_that("the first error is kept when a run is continued", {
  bad <- function(x) {
    if (x[1] > 1.2 && x[1] < 1.3) stop("boom")
    -0.5 * sum(x^2)
  }
  set.seed(3)
  fit <- suppressWarnings(twalk(bad, 3000, x0, xp0, show_progress = FALSE))
  skip_if(fit$n_errors == 0L, "no error was triggered")
  first <- fit$first_error
  cont <- suppressWarnings(twalk_continue(fit, bad, 500, show_progress = FALSE))
  expect_identical(cont$first_error, first)
})
