# Glass's delta: the SD of the other group/condition must be carried through
# the standard error, noncentrality parameter, and confidence limits (#129)

ci_methods <- c("nct", "goulet", "t", "z")

glass_sum <- function(ci, sd2 = 1, m1 = 1, m2 = 0, n1 = 1000, n2 = 1000,
                      glass = "glass1", sd1 = 1, ...) {
  suppressMessages(
    tsum_TOST(m1 = m1, sd1 = sd1, n1 = n1, m2 = m2, sd2 = sd2, n2 = n2,
              eqb = 0.5, glass = glass, bias_correction = FALSE,
              smd_ci = ci, ...)
  )
}

# exact sample moments, so expected values can be written in closed form
exact <- function(n, m, s) as.numeric(scale(qnorm(ppoints(n)))) * s + m

# noncentral t limits from first principles
nct_limits <- function(t, df, scale, conf.level) {
  a <- (1 - conf.level) / 2
  f <- function(p) {
    uniroot(function(ncp) suppressWarnings(pt(t, df, ncp)) - p,
            interval = t + c(-10, 10), tol = 1e-10)$root
  }
  c(f(1 - a), f(a)) * scale
}

# Independent samples --------

test_that("issue #129 example gives sensible limits", {
  nct3 <- glass_sum("nct", sd2 = 3)$effsize[2, ]
  expect_equal(nct3$lower.ci, 0.831, tolerance = 2e-3)
  expect_equal(nct3$upper.ci, 1.168, tolerance = 2e-3)

  gou3 <- glass_sum("goulet", sd2 = 3)$effsize[2, ]
  expect_equal(gou3$lower.ci, 0.833, tolerance = 2e-3)
  expect_equal(gou3$upper.ci, 1.170, tolerance = 2e-3)
  # simulated SD of the estimate is about 0.103 to 0.105
  expect_equal(gou3$SE, 0.103, tolerance = 0.02)

  # equal SDs and sizes: goulet limits are unchanged from earlier versions
  gou1 <- glass_sum("goulet", sd2 = 1)$effsize[2, ]
  expect_equal(gou1$lower.ci, 0.9192439, tolerance = 1e-5)
  expect_equal(gou1$upper.ci, 1.0839117, tolerance = 1e-5)
})

test_that("independent nct limits match a direct noncentral t calculation", {
  res <- glass_sum("nct", sd1 = 2, sd2 = 5, m1 = 3, n1 = 25, n2 = 60)
  k <- sqrt(1 / 25 + 5^2 / (60 * 2^2))
  expect_equal(res$smd$d_df, 24)
  expect_equal(c(res$smd$dlow, res$smd$dhigh),
               nct_limits((3 / 2) / k, 24, k, 0.90),
               tolerance = 1e-4)
})

test_that("glass1 and glass2 are mirror images with unequal n and SD", {
  for (ci in ci_methods) {
    g1 <- glass_sum(ci, m1 = 1, sd1 = 1, n1 = 20, m2 = 0, sd2 = 3, n2 = 50,
                    glass = "glass1")$smd
    g2 <- glass_sum(ci, m1 = 0, sd1 = 3, n1 = 50, m2 = 1, sd2 = 1, n2 = 20,
                    glass = "glass2")$smd
    expect_equal(g1$d, -g2$d)
    expect_equal(g1$d_df, g2$d_df)
    expect_equal(g1$d_sigma, g2$d_sigma)
    expect_equal(c(g1$dlow, g1$dhigh), -c(g2$dhigh, g2$dlow))
  }
})

test_that("the interval contains the estimate and widens with the other SD", {
  for (ci in ci_methods) {
    es <- do.call(rbind, lapply(c(0.5, 1, 3, 10), function(s) {
      glass_sum(ci, sd2 = s, n1 = 50, n2 = 50)$effsize[2, ]
    }))
    expect_true(all(es$lower.ci < es$estimate & es$estimate < es$upper.ci))
    expect_true(all(diff(es$upper.ci - es$lower.ci) > 0))
    expect_true(all(diff(es$SE) > 0))
  }
})

test_that("limits are symmetric around zero when the means are equal", {
  for (ci in ci_methods) {
    s <- glass_sum(ci, m1 = 0, sd2 = 3, n1 = 20, n2 = 50)$smd
    expect_equal(s$dlow, -s$dhigh, tolerance = 1e-4)
    # central t limits scaled by the SE of the mean difference
    if (ci == "goulet") {
      expect_equal(s$dhigh, qt(.95, 19) * sqrt(1 / 20 + 9 / 50))
    }
  }
})

test_that("smd_calc uses n_c - 1 degrees of freedom for the t test", {
  x <- exact(15, 1, 1)
  y <- exact(40, 0, 2)
  res <- suppressWarnings(
    smd_calc(x, y, glass = "glass1", smd_ci = "nct",
             alternative = "two.sided", test_method = "t"))
  expect_equal(unname(res$parameter), 14)
})

# Paired samples --------

test_that("paired nct limits use the SD of the differences", {
  for (r in c(0, 0.5, 0.9)) {
    s <- suppressMessages(
      tsum_TOST(m1 = 1, sd1 = 1, n1 = 40, m2 = 0, sd2 = 2, n2 = 40, r12 = r,
                eqb = 0.5, paired = TRUE, glass = "glass1",
                bias_correction = FALSE, smd_ci = "nct"))$smd
    k <- sqrt((1 + 4 - 2 * r * 2) / 40)
    expect_equal(c(s$dlow, s$dhigh), nct_limits(1 / k, 39, k, 0.90),
                 tolerance = 1e-4)
  }
})

test_that("paired goulet limits use the SD of the differences and n - 1 df", {
  k <- sqrt((1 + 4 - 2 * 0.5 * 2) / 40)
  f <- function(m1, m2) {
    suppressMessages(
      tsum_TOST(m1 = m1, sd1 = 1, n1 = 40, m2 = m2, sd2 = 2, n2 = 40, r12 = 0.5,
                eqb = 0.5, paired = TRUE, glass = "glass1",
                bias_correction = FALSE, smd_ci = "goulet"))$smd
  }
  s <- f(1, 0)
  expect_equal(s$d_df, 39)
  expect_equal(c(s$dlow, s$dhigh), qt(c(.05, .95), 39, ncp = 1 / k) * k)

  neg <- f(0, 1)
  expect_equal(c(neg$dlow, neg$dhigh), -c(s$dhigh, s$dlow))
  expect_equal(neg$d_lambda, -s$d_lambda)

  zero <- f(1, 1)
  expect_equal(c(zero$dlow, zero$dhigh), qt(c(.05, .95), 39) * k)
})

# Trimmed --------

test_that("trimmed Glass SE and limits include both groups", {
  set.seed(129)
  x <- rnorm(30, 1)
  y <- rnorm(45, 0, 3)
  tr <- 0.2
  h <- c(18, 27)
  cg <- trim_rescale(tr)
  sw <- sqrt(c(winvar(x, tr), winvar(y, tr)))
  dif <- mean(x, trim = tr) - mean(y, trim = tr)
  se <- sqrt(sum(sw^2 * (c(30, 45) - 1) / (h * (h - 1))))
  k <- cg * se / sw[1]
  d <- cg * dif / sw[1]

  res <- smd_calc(x, y, glass = "glass1", bias_correction = FALSE, tr = tr,
                  smd_ci = "nct", alpha = 0.10, output = "data.frame")
  expect_equal(res$estimate, d)
  expect_equal(res$SE, sqrt(k^2 + d^2 / (2 * 17)))
  expect_equal(c(res$lower.ci, res$upper.ci),
               nct_limits(dif / se, 17, k, 0.90), tolerance = 1e-4)

  flip <- smd_calc(y, x, glass = "glass2", bias_correction = FALSE, tr = tr,
                   smd_ci = "nct", alpha = 0.10, output = "data.frame")
  expect_equal(c(flip$estimate, flip$SE), c(-res$estimate, res$SE))
  expect_equal(c(flip$lower.ci, flip$upper.ci), -c(res$upper.ci, res$lower.ci))
})

test_that("trimmed paired Glass uses Yuen's SE for dependent means", {
  set.seed(129)
  x <- rnorm(40, 1)
  y <- 2 * (0.7 * x + rnorm(40))
  tr <- 0.1
  h <- 32
  wx <- winsorize(x, tr)
  wy <- winsorize(y, tr)
  expect_equal(var(wx), winvar(x, tr))
  dif <- mean(x, trim = tr) - mean(y, trim = tr)
  se <- sqrt(var(wx - wy) * 39 / (h * (h - 1)))
  k <- trim_rescale(tr) * se / sd(wx)

  res <- suppressMessages(
    smd_calc(x, y, paired = TRUE, glass = "glass1", bias_correction = FALSE,
             tr = tr, smd_ci = "nct", alpha = 0.10, output = "data.frame"))
  expect_equal(res$SE, sqrt(k^2 + res$estimate^2 / (2 * (h - 1))))
  expect_equal(c(res$lower.ci, res$upper.ci),
               nct_limits(dif / se, h - 1, k, 0.90), tolerance = 1e-4)
})

test_that("winsorize keeps order and returns input when nothing is trimmed", {
  x <- c(5, 1, 3, 100, 2)
  expect_equal(winsorize(x, 0.2), c(5, 2, 3, 5, 2))
  expect_equal(winsorize(x, 0.1), x)
})

# Coverage --------

test_that("Glass nct and goulet intervals have near nominal coverage", {
  skip_if_not_extended()
  set.seed(129)
  covers <- function(ci, paired) {
    mean(replicate(1000, {
      x <- rnorm(50)
      y <- if (paired) 2 * (0.5 * x + sqrt(0.75) * rnorm(50)) else rnorm(50, 0, 2)
      e <- suppressMessages(
        smd_calc(x + 1, y, paired = paired, glass = "glass1", smd_ci = ci,
                 bias_correction = FALSE, alpha = 0.10, output = "data.frame"))
      e$lower.ci < 1 && e$upper.ci > 1
    }))
  }
  for (ci in c("nct", "goulet")) {
    for (paired in c(FALSE, TRUE)) {
      expect_equal(covers(ci, paired), 0.90, tolerance = 0.04)
    }
  }
})
