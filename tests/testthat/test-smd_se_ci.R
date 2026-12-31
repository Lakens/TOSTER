# Standard errors and confidence limits for d(z), d(rm), and trimmed SMDs

pair_est <- function(denom, ci, r = 0.8, n = 40, m1 = 0.5, m2 = 0, type = "d",
                     sd2 = 1, alpha = 0.05) {
  d_est_pair(n = n, m1 = m1, m2 = m2, sd1 = 1, sd2 = sd2, r12 = r,
             type = type, denom = denom, smd_ci = ci, alpha = alpha)
}

limits <- function(x) c(x$dlow, x$dhigh)

# d(z) --------

test_that("d(z) depends on r12 only through the SD of the differences", {
  # same mean difference and SD of differences, different correlations
  sdif <- 1
  for (ci in c("nct", "goulet", "t", "z")) {
    a <- d_est_pair(30, 0.5, 0, 1, 1, r12 = 0.5, type = "g", smd_ci = ci)
    b <- d_est_pair(30, 0.5, 0, sqrt(5), sqrt(5), r12 = 0.9, type = "g",
                    smd_ci = ci)
    expect_equal(a$d_denom, sdif)
    expect_equal(b$d_denom, sdif)
    expect_equal(a$d_sigma, b$d_sigma)
    expect_equal(limits(a), limits(b))
  }
})

test_that("d(z) SE is close to the large-sample value", {
  for (r in c(0, 0.5, 0.8)) {
    d <- 0.5 / sqrt(2 * (1 - r))
    for (ci in c("goulet", "t", "z")) {
      expect_equal(pair_est("z", ci, r = r, n = 200)$d_sigma,
                   sqrt(1 / 200 + d^2 / (2 * 199)), tolerance = 0.01)
    }
  }
})

test_that("d(z) goulet limits use n - 1 df and sqrt(n)", {
  s <- pair_est("z", "goulet")
  d <- 0.5 / sqrt(0.4)
  expect_equal(s$d_df, 39)
  expect_equal(limits(s), qt(c(.05, .95), 39, ncp = d * sqrt(40)) / sqrt(40))

  neg <- pair_est("z", "goulet", m1 = 0, m2 = 0.5)
  expect_equal(limits(neg), -rev(limits(s)))
  expect_equal(neg$d_lambda, -s$d_lambda)

  zero <- pair_est("z", "goulet", m1 = 0)
  expect_equal(limits(zero), qt(c(.05, .95), 39) / sqrt(40))
})

# d(rm) --------

test_that("d(rm) nct limits are d(z) limits rescaled by the correlation", {
  for (r in c(0.2, 0.5, 0.8)) {
    k <- sqrt(2 * (1 - r))
    rm <- pair_est("rm", "nct", r = r)
    z <- pair_est("z", "nct", r = r)
    expect_equal(rm$d, z$d * k)
    expect_equal(limits(rm), limits(z) * k, tolerance = 1e-6)
  }
  # r = 0.5: no rescaling, so the limits are the same as in earlier versions
  expect_equal(limits(pair_est("rm", "nct", r = 0.5, alpha = 0.025)),
               c(0.168, 0.826), tolerance = 2e-3)
})

test_that("d(rm) nct limits narrow as the correlation increases", {
  w <- sapply(c(0, 0.3, 0.6, 0.9), function(r) {
    diff(limits(pair_est("rm", "nct", r = r)))
  })
  expect_true(all(diff(w) < 0))
})

# Trimmed --------

test_that("trimmed independent SEs match Yuen-type calculations", {
  set.seed(42)
  x <- rnorm(30, 1)
  y <- rnorm(45, 0, 2)
  n <- c(30, 45)
  h <- c(18, 27)
  cg <- trim_rescale(0.2)
  v <- c(winvar(x, 0.2), winvar(y, 0.2))
  dif <- mean(x, trim = 0.2) - mean(y, trim = 0.2)
  est <- function(...) {
    smd_calc(x, y, tr = 0.2, bias_correction = FALSE, alpha = 0.10,
             output = "data.frame", ...)
  }

  # pooled
  sp2 <- sum((n - 1) * v) / sum(n - 1)
  k2 <- cg^2 * sum(n - 1) / (sum(h) - 2) * sum(1 / h)
  d <- cg * dif / sqrt(sp2)
  res <- est(var.equal = TRUE, smd_ci = "z")
  expect_equal(res$estimate, d)
  expect_equal(res$SE, sqrt(k2 + d^2 / (2 * (sum(h) - 2))))
  expect_equal(res$upper.ci, d + qnorm(.95) * res$SE)

  # average SD
  q <- v * (n - 1) / (h * (h - 1))
  sa2 <- mean(v)
  d <- cg * dif / sqrt(sa2)
  k <- cg * sqrt(sum(q) / sa2)
  res <- est(var.equal = FALSE, smd_ci = "nct")
  expect_equal(res$SE, sqrt(k^2 + d^2 * sum(v^2 / (h - 1)) / (8 * sa2^2)))
  df <- sum(q)^2 / sum(q^2 / (h - 1))
  ncp <- c(res$lower.ci, res$upper.ci) / k
  expect_equal(suppressWarnings(pt(dif / sqrt(sum(q)), df, ncp = ncp)),
               c(.95, .05), tolerance = 1e-4)
})

test_that("trimmed d(z) SE grows with the size of the effect", {
  f <- function(m1) {
    d_est_pair(50, m1, 0, 1, 1, 0.5, type = "d", smd_ci = "z", tr = 0.2)
  }
  k2 <- trim_rescale(0.2)^2 * 49 / (30 * 29)
  expect_equal(f(0)$d_sigma, sqrt(k2))
  expect_equal(f(1)$d_sigma, sqrt(k2 + f(1)$d^2 / (2 * 29)))
})

# One sample --------

test_that("one-sample t and z intervals have the requested level", {
  x <- as.numeric(scale(qnorm(ppoints(25)))) + 0.6
  for (ci in c("t", "z")) {
    q <- function(p) if (ci == "t") qt(p, 24) else qnorm(p)
    res <- smd_calc(x, smd_ci = ci, alpha = 0.05, output = "data.frame")
    expect_equal(res$upper.ci - res$estimate, q(.975) * res$SE)
    expect_equal(res$estimate - res$lower.ci, q(.975) * res$SE)

    # t_TOST reports 1 - 2 * alpha
    tost <- t_TOST(x, eqb = 1, smd_ci = ci, alpha = 0.05)$effsize[2, ]
    expect_equal(tost$conf.level, 0.90)
    expect_equal(tost$upper.ci - tost$estimate, q(.95) * tost$SE)
  }
})

test_that("trimmed one-sample SE grows with the size of the effect", {
  k2 <- trim_rescale(0.2)^2 * 49 / (30 * 29)
  res <- d_est_one(50, 2, 1, 0, type = "d", smd_ci = "nct", tr = 0.2)
  expect_equal(res$d_sigma, sqrt(k2 + res$d^2 / (2 * 29)))
})

# Uncorrected estimates --------

test_that("the SE is not inflated when bias correction is off", {
  # d = 1.2, compared with the large-sample SE of each estimator
  n <- 100
  big <- function(k2, df, d = 1.2) sqrt(k2 + d^2 / (2 * df))
  for (ci in c("nct", "goulet", "t", "z")) {
    one <- d_est_one(n, 1.2, 1, 0, type = "d", smd_ci = ci)
    expect_equal(one$d_sigma, big(1 / n, n - 1), tolerance = 0.03)

    ind <- d_est_ind(n, n, 1.2, 0, 1, 1, type = "d", smd_ci = ci)
    expect_equal(ind$d_sigma, big(2 / n, 2 * n - 2), tolerance = 0.03)

    dz <- d_est_pair(n, 1.2, 0, 1, 1, 0.5, type = "d", smd_ci = ci)
    expect_equal(dz$d_sigma, big(1 / n, n - 1), tolerance = 0.03)

    rm <- d_est_pair(n, 1.2, 0, 1, 1, 0.5, type = "d", denom = "rm",
                     smd_ci = ci)
    expect_equal(rm$d_sigma, big(1 / n, rm$d_df), tolerance = 0.03)
  }
  avg <- d_est_ind(n, n, 1.2, 0, 1, 1, type = "d", var.equal = FALSE,
                   smd_ci = "goulet")
  expect_equal(avg$d_sigma, big(2 / n, 2 * n - 2), tolerance = 0.03)
})

# Goulet method --------

test_that("goulet limits are continuous at an effect of exactly zero", {
  ests <- list(
    one = function(m) d_est_one(20, m, 1, 0, smd_ci = "goulet"),
    z = function(m) pair_est("z", "goulet", m1 = m),
    rm = function(m) pair_est("rm", "goulet", m1 = m),
    glass = function(m) pair_est("glass1", "goulet", m1 = m),
    pooled = function(m) d_est_ind(20, 50, m, 0, 1, 1, smd_ci = "goulet"),
    avg = function(m) d_est_ind(20, 50, m, 0, 1, 3, var.equal = FALSE,
                                smd_ci = "goulet"))
  for (f in ests) {
    expect_equal(limits(f(0)), limits(f(1e-8)), tolerance = 1e-5)
    expect_equal(f(0)$dlow, -f(0)$dhigh)
  }
})

test_that("average SD goulet uses both variances with unequal n", {
  k <- sqrt((1 / 10 + 9 / 40) / 5)
  d <- 1 / sqrt(5)
  s <- d_est_ind(10, 40, 1, 0, 1, 3, type = "d", var.equal = FALSE,
                 smd_ci = "goulet")
  expect_equal(s$d_lambda, d / k)
  expect_equal(limits(s), qt(c(.05, .95), s$d_df, ncp = d / k) * k)
})

test_that("pooled SD goulet uses the harmonic mean of the sample sizes", {
  # the pooled method assumes equal variances, whatever the sample SDs are
  k <- sqrt(1 / 10 + 1 / 40)
  s <- d_est_ind(10, 40, 1, 0, 1, 3, type = "d", smd_ci = "goulet")
  expect_equal(s$ntilde, 2 * 10 * 40 / 50)
  expect_equal(limits(s), qt(c(.05, .95), 48, ncp = s$d / k) * k)
})

# Coverage --------

test_that("corrected intervals have near nominal coverage", {
  skip_if_not_extended()
  set.seed(42)
  covers <- function(delta, paired, ...) {
    # replicate() masks `...`, so bind the arguments first
    est <- function(x, y) {
      suppressMessages(
        smd_calc(x, y, paired = paired, alpha = 0.10,
                 output = "data.frame", ...))
    }
    mean(replicate(1000, {
      x <- rnorm(60)
      y <- if (paired) 0.8 * x + 0.6 * rnorm(60) else rnorm(60)
      e <- est(x + 0.5, y)
      e$lower.ci < delta && e$upper.ci > delta
    }))
  }
  dz <- 0.5 / sqrt(0.4)
  expect_equal(covers(dz, TRUE, smd_ci = "z"), 0.9, tolerance = 0.04)
  expect_equal(covers(dz, TRUE, smd_ci = "goulet"), 0.9, tolerance = 0.04)
  expect_equal(covers(0.5, TRUE, denom = "rm", smd_ci = "nct"), 0.9,
               tolerance = 0.04)
  one <- mean(replicate(1000, {
    e <- smd_calc(rnorm(40, 1.2), smd_ci = "z", bias_correction = FALSE,
                  alpha = 0.10, output = "data.frame")
    e$lower.ci < 1.2 && e$upper.ci > 1.2
  }))
  expect_equal(one, 0.9, tolerance = 0.04)
  expect_equal(covers(0.5, FALSE, var.equal = TRUE, tr = 0.2, smd_ci = "z"),
               0.9, tolerance = 0.04)
  expect_equal(covers(0.5, FALSE, var.equal = FALSE, tr = 0.2, smd_ci = "nct"),
               0.9, tolerance = 0.04)
})
