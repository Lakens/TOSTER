# SMD plots use the reported limits (#133) --------

curve_limits <- function(res, alpha = 0.05) {
  s <- res$smd
  d_CI(d = s$d, df = s$d_df, lambda = s$d_lambda, sigma = s$d_sigma,
       t_stat = s$t_stat, alpha = 2 * alpha, smd_ci = s$smd_ci,
       ci_scale = s$ci_scale)
}

test_that("consonance curves reproduce the reported SMD limits", {
  base <- list(sd1 = 1, n1 = 12, sd2 = 2, n2 = 20, eqb = 1)
  designs <- list(
    pooled = list(var.equal = TRUE),
    avg = list(var.equal = FALSE),
    glass = list(glass = "glass1"),
    dz = list(n2 = 12, paired = TRUE, r12 = 0.6),
    drm = list(n2 = 12, paired = TRUE, r12 = 0.6, rm_correction = TRUE),
    glass_pair = list(n2 = 12, paired = TRUE, r12 = 0.6, glass = "glass2"))
  for (des in designs) {
    for (ci in c("nct", "goulet", "t", "z")) {
      for (m in list(c(1, 0), c(0, 1), c(0, 0))) {
        args <- modifyList(base, c(des, list(m1 = m[1], m2 = m[2], smd_ci = ci)))
        res <- suppressMessages(do.call(tsum_TOST, args))
        expect_equal(curve_limits(res), c(res$smd$dlow, res$smd$dhigh),
                     tolerance = 1e-5)
      }
    }
  }
  one <- tsum_TOST(m1 = 0.5, sd1 = 1, n1 = 12, eqb = 1, smd_ci = "nct")
  expect_equal(curve_limits(one), c(one$smd$dlow, one$smd$dhigh),
               tolerance = 1e-5)
})

test_that("goulet curves are finite for an effect of exactly zero", {
  res <- tsum_TOST(m1 = 0, sd1 = 1, n1 = 10, m2 = 0, sd2 = 1, n2 = 10,
                   eqb = 1, smd_ci = "goulet")
  dat <- d_curv(res, steps = 50)
  expect_false(anyNA(dat[[2]]$x))
  expect_error(plot_smd(d = 0, df = 18, lambda = 0, smd_ci = "goulet"),
               "lambda is 0")
  skip_on_cran()
  expect_s3_class(plot(res, type = "cd"), "ggplot")
})

# Notes about interval accuracy (#130, #131, #132) --------

test_that("notes appear only where intervals are known to be inaccurate", {
  expect_null(smd_ci_note_text("rm", 20, r12 = 0.7))
  expect_match(smd_ci_note_text("rm", 20, r12 = 0.9), "d\\(rm\\)")
  expect_null(smd_ci_note_text("z", 20, r12 = 0.9))
  expect_match(smd_ci_note_text("z", 40, r12 = 0.9, tr = 0.2), "paired")
  expect_match(smd_ci_note_text("glass1", 40, r12 = 0.9, tr = 0.2), "paired")
  expect_null(smd_ci_note_text("d", c(40, 40), tr = 0.2))
  expect_match(smd_ci_note_text("d", c(40, 10), tr = 0.2), "fewer than 10")
})

test_that("rm_correction is ignored without a note for one sample", {
  x <- c(-0.7, 0.1, 0.4, 0.9, 1.3, 1.8, 2.2, 0.6)
  expect_no_message(t_TOST(x, eqb = 1, rm_correction = TRUE),
                    class = "toster_ci_note")
  expect_no_message(tsum_TOST(m1 = 1, sd1 = 1, n1 = 8, eqb = 1,
                              rm_correction = TRUE),
                    class = "toster_ci_note")
  expect_no_message(smd_calc(x, rm_correction = TRUE),
                    class = "toster_ci_note")
})

test_that("analytic functions give the note and bootstrap functions do not", {
  set.seed(133)
  x <- rnorm(20)
  y <- x + rnorm(20, 0.5, 0.2)
  expect_message(smd_calc(x, y, paired = TRUE, rm_correction = TRUE),
                 class = "toster_ci_note")
  expect_message(smd_calc(x, y, paired = TRUE, tr = 0.1),
                 class = "toster_ci_note")
  expect_message(smd_calc(x[1:10], tr = 0.2), class = "toster_ci_note")
  expect_no_message(smd_calc(x, y, paired = TRUE))
  expect_message(t_TOST(x, y, paired = TRUE, rm_correction = TRUE, eqb = 1),
                 "boot_t_TOST", class = "toster_ci_note")
  expect_message(
    tsum_TOST(m1 = 1, sd1 = 1, n1 = 20, m2 = 0, sd2 = 1, n2 = 20, r12 = 0.9,
              paired = TRUE, rm_correction = TRUE, eqb = 1),
    class = "toster_ci_note")
  expect_no_message(
    boot_smd_calc(x, y, paired = TRUE, rm_correction = TRUE, R = 19,
                  boot_ci = "perc"),
    class = "toster_ci_note")
  expect_no_message(
    boot_t_TOST(x, y, paired = TRUE, rm_correction = TRUE, eqb = 1, R = 19,
                boot_ci = "perc"),
    class = "toster_ci_note")
})
