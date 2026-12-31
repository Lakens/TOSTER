#' @title Bootstrapped Standardized Mean Difference (SMD) Calculation
#' @description
#' `r lifecycle::badge('maturing')`
#'
#' Calculates standardized mean differences (SMDs) with bootstrap confidence intervals,
#' with optional hypothesis testing.
#'
#' @section Purpose:
#' Use this function when:
#'
#'   * You need more robust confidence intervals for standardized mean differences
#'   * You want to account for non-normality or heterogeneity in your effect size estimates
#'   * Sample sizes are small or standard error approximations may be unreliable
#'   * You prefer resampling-based confidence intervals over parametric approximations
#'   * You need to quantify uncertainty in SMD estimates more accurately
#'   * You want to test hypotheses about effect size magnitudes using bootstrap methods
#'
#' @inheritParams boot_t_TOST
#' @param mu null value to adjust the calculation. If non-zero, the function calculates x-y-mu (default = 0).
#' @param ... further arguments to be passed to or from methods.
#' @param output a character string specifying the output format:
#'     - "htest": (default) Returns an object of class "htest" compatible with standard R output.
#'     - "data.frame": Returns a data frame for backward compatibility.
#' @param null.value a number or vector specifying the null hypothesis value(s) on the SMD scale:
#'     - For standard alternatives: a single value (default = 0)
#'     - For equivalence/minimal.effect: two values representing the lower and upper bounds
#' @param alternative a character string specifying the alternative hypothesis:
#'     - "none": (default) No hypothesis test is performed; only effect size and CI are returned.
#'     - "two.sided": Test whether SMD differs from null.value
#'     - "less": Test whether SMD is less than null.value
#'     - "greater": Test whether SMD is greater than null.value
#'     - "equivalence": Test whether SMD is between specified bounds
#'     - "minimal.effect": Test whether SMD is outside specified bounds
#' @param denom a character string specifying the denominator for standardization:
#'     - "auto": (default) Uses the standard denominator based on design and other arguments
#'       (glass, rm_correction, var.equal).
#'     - "z": SD of differences (Cohen's d_z). Valid for paired and one-sample designs.
#'     - "rm": Repeated-measures corrected (Cohen's d_rm). Valid for paired designs only.
#'     - "pooled": Pooled SD (Cohen's d_s). Valid for independent samples only.
#'     - "avg": Root-mean-square SD (Cohen's d_av). Valid for independent samples only.
#'     - "glass1": First group's (x) SD (Glass's delta). Valid for paired and independent designs.
#'     - "glass2": Second group's (y) SD (Glass's delta). Valid for paired and independent designs.
#'
#'     When set to any value other than "auto", this overrides the glass, rm_correction,
#'     and var.equal arguments. The bias_correction argument is not affected.
#' @param tr a numeric value specifying the proportion of observations to trim from each
#'     tail when computing trimmed means and Winsorized variances (default = 0, no trimming).
#'     Must be in the range \[0, 0.5). Common choices are 0.1 (10\% trimming) and 0.2
#'     (20\% trimming). When tr > 0, the effect size uses trimmed means for the numerator
#'     and the rescaled Winsorized standard deviation for the denominator, following
#'     Algina, Keselman, and Penfield (2005). The rescaling ensures the robust effect
#'     size equals Cohen's delta when data are normally distributed.
#'     Note: tr > 0 is not compatible with denom = "rm".
#'
#' @details
#' This function calculates bootstrapped confidence intervals for standardized mean differences.
#' It is an extension of the `smd_calc()` function that uses resampling to provide more robust
#' confidence intervals, especially for small sample sizes or when data violate assumptions
#' of parametric methods.
#'
#' The function implements the following bootstrap approach:
#'   * Calculate the raw SMD and its standard error using the original data
#'   * Create R bootstrap samples by resampling with replacement from the original data
#'   * Calculate the SMD and its standard error for each bootstrap sample
#'   * Calculate confidence intervals using the specified method
#'
#' Four bootstrap confidence interval methods are available via the `boot_ci` argument:
#'   - **Bias-corrected and accelerated ("bca")**: Corrects for both bias and skewness in the
#'     bootstrap distribution using jackknife-based acceleration. This is the default.
#'     It is computationally more expensive than the other methods because of the
#'     jackknife step.
#'   - **Studentized bootstrap ("stud")**: Uses the bootstrap distribution of pivotal
#'     statistics, \eqn{(d^* - \hat{d}) / SE^*}, where \eqn{SE^*} is the parametric
#'     standard error of the SMD computed in each bootstrap sample. Because that
#'     standard error is derived under normality, the pivot is not pivotal when the
#'     data are skewed, and the interval can be too narrow (see below).
#'   - **Basic bootstrap ("basic")**: Reflects the bootstrap distribution of estimates
#'     around the observed value. Simple approach that works well for symmetric distributions.
#'   - **Percentile bootstrap ("perc")**: Uses percentiles of the bootstrap distribution directly.
#'     It tends to be conservative at equivalence bounds, which costs power.
#'
#' **Choice of default.** Earlier versions defaulted to `boot_ci = "stud"`. In
#' simulations of two independent groups with skewed (lognormal) data, the
#' studentized interval was liberal: two-sided Type I error rates were about
#' 0.10 to 0.11 at a nominal 0.05 with 20 or 50 observations per group, and the
#' rate did not improve as the sample size increased. The BCa interval stayed at or
#' below the nominal rate in every condition studied (normal, skewed, and unequal
#' variances; 10 to 50 observations per group), so it is now the default. Under
#' normality and with unequal variances, all four methods performed acceptably.
#' Note that this differs from [boot_t_test()], where the studentized bootstrap
#' is preferred: the t-statistic is close to pivotal, whereas the studentized SMD
#' relies on a normal-theory standard error for the SMD.
#'
#' When hypothesis testing is requested (i.e., `alternative` is not `"none"`),
#' the p-value is computed using the method that matches the selected `boot_ci`,
#' ensuring that p < alpha if and only if the corresponding confidence interval
#' excludes the null value (CI inversion principle). Previously, all bootstrap
#' CI methods used the studentized (pivot) p-value, which could produce p-values
#' inconsistent with non-studentized CIs.
#'
#' The function supports various SMD variants:
#'   * Classic standardized mean difference (bias_correction = FALSE)
#'   * Bias-corrected version (bias_correction = TRUE)
#'   * Glass's delta: Uses only one group's standard deviation as the denominator (glass = "glass1" or "glass2")
#'   * Repeated measures d: Accounts for correlation in paired designs (rm_correction = TRUE)
#'
#' The function supports three study designs:
#'   * One-sample design: Standardizes the difference between the sample mean and zero (or other specified value)
#'   * Two-sample independent design: Standardizes the difference between two group means
#'   * Paired samples design: Standardizes the mean difference between paired observations
#'
#' The `denom` parameter provides a direct way to select the standardization denominator.
#' When `denom` is not "auto", it takes precedence over the `glass`, `rm_correction`, and
#' `var.equal` arguments, which are overridden as needed. A message is emitted if any
#' explicitly provided arguments are overridden. The `bias_correction` argument is always
#' respected regardless of `denom`.
#'
#' For detailed information on calculation methods, see `vignette("SMD_calcs")`.
#'
#' @references
#' Algina, J., Keselman, H. J., & Penfield, R. D. (2005). An alternative to Cohen's
#'   standardized mean difference effect size: A robust parameter and confidence interval
#'   in the two independent groups case. \emph{Psychological Methods}, \emph{10}(3), 317-328.
#'
#' @return
#' If `output = "htest"` (default), returns a list with class `"htest"` containing:
#'   - estimate: The SMD estimate (Cohen's d, Hedges' g, or Glass's delta)
#'   - stderr: Standard error estimated from the bootstrap distribution
#'   - conf.int: Bootstrap confidence interval with conf.level attribute
#'   - alternative: A character string describing the alternative hypothesis
#'   - method: A character string indicating what type of test was performed
#'   - note: A character string describing the bootstrap CI method used
#'   - boot: The bootstrap distribution of SMD estimates
#'   - data.name: A character string giving the name(s) of the data
#'   - call: The matched call
#'   - statistic: z-statistic (only if alternative != "none")
#'   - p.value: Bootstrap p-value (only if alternative != "none")
#'   - null.value: The specified hypothesized value(s) (only if alternative != "none")
#'
#' If `output = "data.frame"`, returns a data frame containing:
#'   - estimate: The SMD calculated from the original data
#'   - bias: Estimated bias (difference between original estimate and median of bootstrap estimates)
#'   - SE: Standard error estimated from the bootstrap distribution
#'   - lower.ci: Lower bound of the bootstrap confidence interval
#'   - upper.ci: Upper bound of the bootstrap confidence interval
#'   - conf.level: Confidence level (1-alpha)
#'   - boot_ci: The bootstrap confidence interval method used
#'
#' @examples
#' # Example 1: Independent groups comparison with studentized bootstrap CI
#' set.seed(123)
#' group1 <- rnorm(30, mean = 100, sd = 15)
#' group2 <- rnorm(30, mean = 110, sd = 18)
#'
#' # Use fewer bootstrap replicates for a quick example
#' result <- boot_smd_calc(x = group1, y = group2,
#'                       boot_ci = "stud",
#'                       R = 999)
#'
#' # Example 2: Using formula notation with basic bootstrap and Hedges' g
#' df <- data.frame(
#'   value = c(group1, group2),
#'   group = factor(rep(c("A", "B"), each = 30))
#' )
#' result <- boot_smd_calc(formula = value ~ group,
#'                       data = df,
#'                       boot_ci = "basic",
#'                       bias_correction = TRUE,
#'                       R = 999)
#'
#' # Example 3: Paired samples with percentile bootstrap
#' set.seed(456)
#' before <- rnorm(30)
#' after <- rnorm(30)
#' result <- boot_smd_calc(x = before,
#'                       y = after,
#'                       paired = TRUE,
#'                       boot_ci = "perc",
#'                       R = 999)
#'
#' # Example 4: Glass's delta with homogeneous variances
#' set.seed(456)
#' control <- rnorm(25, mean = 50, sd = 10)
#' treatment <- rnorm(25, mean = 60, sd = 10)
#' result <- boot_smd_calc(x = control,
#'                       y = treatment,
#'                       glass = "glass1",
#'                       boot_ci = "stud",
#'                       R = 999)
#'
#' # Example 5: Two-sided hypothesis test
#' result <- boot_smd_calc(x = group1, y = group2,
#'                       alternative = "two.sided",
#'                       null.value = 0,
#'                       R = 999)
#'
#' # Example 6: Equivalence test with bootstrap
#' result <- boot_smd_calc(x = group1, y = group2,
#'                       alternative = "equivalence",
#'                       null.value = c(-0.5, 0.5),
#'                       R = 999)
#'
#' # Example 7: Legacy data.frame output
#' result <- boot_smd_calc(x = group1, y = group2,
#'                       output = "data.frame",
#'                       R = 999)
#'
#' @family effect sizes
#' @name boot_smd_calc
#' @export boot_smd_calc

# Bootstrap -------

# TODO: add xname and yname arguments to allow user-specified group labels
#smd_calc <- setClass("smd_calc")
boot_smd_calc <- function(x, ...,
                          paired = FALSE,
                          var.equal = FALSE,
                          alpha = 0.05,
                          bias_correction = TRUE,
                          rm_correction = FALSE,
                          glass = NULL,
                          denom = c("auto", "z", "rm", "pooled", "avg",
                                    "glass1", "glass2"),
                          boot_ci = c("bca","stud","basic","perc"),
                          R = 1999,
                          output = c("htest", "data.frame"),
                          null.value = 0,
                          alternative = c("none", "two.sided", "less", "greater",
                                          "equivalence", "minimal.effect"),
                          tr = 0){
  UseMethod("boot_smd_calc")
}



#' @rdname boot_smd_calc
#' @method boot_smd_calc default
#' @export
boot_smd_calc.default = function(x,
                                 y = NULL,
                                 paired = FALSE,
                                 var.equal = FALSE,
                                 alpha = 0.05,
                                 mu = 0,
                                 bias_correction = TRUE,
                                 rm_correction = FALSE,
                                 glass = NULL,
                                 denom = c("auto", "z", "rm", "pooled", "avg",
                                           "glass1", "glass2"),
                                 boot_ci = c("bca","stud","basic","perc"),
                                 R = 1999,
                                 output = c("htest", "data.frame"),
                                 null.value = 0,
                                 alternative = c("none", "two.sided", "less", "greater",
                                                 "equivalence", "minimal.effect"),
                                 tr = 0,
                                 ...) {
  denom = match.arg(denom)
  boot_ci = match.arg(boot_ci)
  output = match.arg(output)
  alternative = match.arg(alternative)

  # Validate tr
  if (!is.numeric(tr) || length(tr) != 1 || tr < 0 || tr >= 0.5) {
    stop("'tr' must be a single numeric value in [0, 0.5)")
  }

  # Capture explicit-pass status before any modifications
  var.equal_explicit <- !missing(var.equal)
  rm_correction_explicit <- !missing(rm_correction)
  glass_explicit <- !missing(glass)

  if((denom == "auto" & (!is.null(glass))) || denom == "glass1" || denom == "glass2" ){
    if(rm_correction){
    origin_author_text = "bias-corrected Glass's"
    } else{
      origin_author_text = "Glass's"
    }
  } else {
    if(bias_correction){
      origin_author_text = "Hedges's"
    } else{
      origin_author_text = "Cohen's"
    }
  }

  # Determine sample_type early for denom resolution
  if(is.null(y)){
    sample_type = "One Sample"
  } else if(paired == TRUE) {
    sample_type = "Paired Sample"
  } else {
    sample_type = "Two Sample"
  }

  # Resolve denom ONCE - messages emitted here, not in loop
  resolved <- resolve_denom(
    denom = denom,
    sample_type = sample_type,
    var.equal = var.equal,
    rm_correction = rm_correction,
    glass = if (glass_explicit) glass else NULL,
    var.equal_explicit = var.equal_explicit,
    rm_correction_explicit = rm_correction_explicit,
    glass_explicit = glass_explicit
  )

  for (msg in resolved$messages) message(msg)

  # Apply resolved values for all subsequent smd_calc calls
  var.equal <- resolved$var.equal
  rm_correction <- resolved$rm_correction
  glass <- resolved$glass

  # tr > 0 with rm denom
  if (tr > 0 && isTRUE(rm_correction)) {
    stop("The repeated measures denominator (denom = 'rm') is not currently supported with trimming (tr > 0). ",
         "Consider using denom = 'z' for paired designs with trimming.")
  }

  # Handle equivalence/minimal.effect bounds
  if (alternative %in% c("equivalence", "minimal.effect")) {
    if (length(null.value) != 2) {
      stop("For equivalence or minimal.effect testing, null.value must be a vector of two values (lower and upper bounds)")
    }
    low_bound <- min(null.value)
    high_bound <- max(null.value)
    conf.level <- 1 - alpha * 2
  } else {
    if (length(null.value) > 1) {
      warning("null.value has length > 1; only the first element will be used")
      null.value <- null.value[1]
    }
    low_bound <- null.value
    high_bound <- null.value
    conf.level <- 1 - alpha
  }

  # Get data name
  if (!is.null(y)) {
    dname <- paste(deparse(substitute(x)), "and", deparse(substitute(y)))
  } else {
    dname <- deparse(substitute(x))
  }

  if(paired == TRUE && !missing(y)){
    i1 <- x
    i2 <- y
    data <- data.frame(x = i1, y = i2)
    data <- na.omit(data)
    raw_smd = quiet_ci_note(smd_calc(x = data$x,
                       y = data$y,
                       paired = paired,
                       var.equal = var.equal,
                       alpha = alpha,
                       mu = mu,
                       bias_correction = bias_correction,
                       rm_correction = rm_correction,
                       glass = glass,
                       tr = tr,
                       smd_ci = "z",
                       output = "data.frame"))

    boots = c()
    boots_se = c()

    for(i in 1:R){
      sampler = sample(1:nrow(data), replace = TRUE)
      res_boot = quiet_ci_note(smd_calc(x = data$x[sampler],
                          y = data$y[sampler],
                          paired = paired,
                          var.equal = var.equal,
                          alpha = alpha,
                          mu = mu,
                          bias_correction = bias_correction,
                          rm_correction = rm_correction,
                          glass = glass,
                          tr = tr,
                          smd_ci = "z",
                          output = "data.frame"))
      boots = c(boots, res_boot$estimate)
      boots_se = c(boots_se, res_boot$SE)
    }


  } else if(!missing(y)){

    i1 <- na.omit(x)
    i2 <- na.omit(y)
    data <- data.frame(values = c(i1,i2),
                       group = c(rep("x",length(i1)),
                                 rep("y",length(i2))))

    raw_smd = quiet_ci_note(smd_calc(x = i1,
                       y = i2,
                       paired = paired,
                       var.equal = var.equal,
                       alpha = alpha,
                       mu = mu,
                       bias_correction = bias_correction,
                       rm_correction = rm_correction,
                       glass = glass,
                       tr = tr,
                       smd_ci = "z",
                       output = "data.frame"))

    boots = c()
    boots_se = c()
    for(i in 1:R){
      # Resample within each group so group sizes stay fixed
      x_boot = i1[sample.int(length(i1), replace = TRUE)]
      y_boot = i2[sample.int(length(i2), replace = TRUE)]
      res_boot = quiet_ci_note(smd_calc(x = x_boot,
                          y = y_boot,
                          paired = paired,
                          var.equal = var.equal,
                          alpha = alpha,
                          mu = mu,
                          bias_correction = bias_correction,
                          rm_correction = rm_correction,
                          glass = glass,
                          tr = tr,
                          smd_ci = "z",
                          output = "data.frame"))
      boots = c(boots, res_boot$estimate)
      boots_se = c(boots_se, res_boot$SE)
    }

  } else {

    x1 = na.omit(x)
    n1 = length(x1)
    raw_smd = quiet_ci_note(smd_calc(x = x1,
                       paired = paired,
                       var.equal = var.equal,
                       alpha = alpha,
                       mu = mu,
                       bias_correction = bias_correction,
                       rm_correction = rm_correction,
                       glass = glass,
                       tr = tr,
                       smd_ci = "z",
                       output = "data.frame"))

    boots = c()
    boots_se = c()
    for(i in 1:R){
      sampler = sample(1:length(x1), replace = TRUE)
      x_boot = x1[sampler]

      res_boot = quiet_ci_note(smd_calc(x = x_boot,
                          paired = paired,
                          var.equal = var.equal,
                          alpha = alpha,
                          mu = mu,
                          bias_correction = bias_correction,
                          rm_correction = rm_correction,
                          glass = glass,
                          tr = tr,
                          smd_ci = "z",
                          output = "data.frame"))
      boots = c(boots, res_boot$estimate)
      boots_se = c(boots_se, res_boot$SE)
    }

  }

  # Jackknife for BCa (if needed)
  if (boot_ci == "bca") {
    if (paired == TRUE && !missing(y)) {
      # Paired: delete one pair at a time
      n_jack <- nrow(data)
      jack_est <- numeric(n_jack)
      for (j in seq_len(n_jack)) {
        res_jack <- quiet_ci_note(smd_calc(x = data$x[-j],
                             y = data$y[-j],
                             paired = paired,
                             var.equal = var.equal,
                             alpha = alpha,
                             mu = mu,
                             bias_correction = bias_correction,
                             rm_correction = rm_correction,
                             glass = glass,
                             tr = tr,
                             smd_ci = "z",
                             output = "data.frame"))
        jack_est[j] <- res_jack$estimate
      }
    } else if (!missing(y)) {
      # Two-sample: pooled jackknife (delete one from combined)
      n1 <- length(i1)
      n2 <- length(i2)
      n_total <- n1 + n2
      jack_est <- numeric(n_total)
      for (j in seq_len(n1)) {
        res_jack <- quiet_ci_note(smd_calc(x = i1[-j],
                             y = i2,
                             paired = paired,
                             var.equal = var.equal,
                             alpha = alpha,
                             mu = mu,
                             bias_correction = bias_correction,
                             rm_correction = rm_correction,
                             glass = glass,
                             tr = tr,
                             smd_ci = "z",
                             output = "data.frame"))
        jack_est[j] <- res_jack$estimate
      }
      for (j in seq_len(n2)) {
        res_jack <- quiet_ci_note(smd_calc(x = i1,
                             y = i2[-j],
                             paired = paired,
                             var.equal = var.equal,
                             alpha = alpha,
                             mu = mu,
                             bias_correction = bias_correction,
                             rm_correction = rm_correction,
                             glass = glass,
                             tr = tr,
                             smd_ci = "z",
                             output = "data.frame"))
        jack_est[n1 + j] <- res_jack$estimate
      }
    } else {
      # One-sample: delete one observation at a time
      n_jack <- length(x1)
      jack_est <- numeric(n_jack)
      for (j in seq_len(n_jack)) {
        res_jack <- quiet_ci_note(smd_calc(x = x1[-j],
                             paired = paired,
                             var.equal = var.equal,
                             alpha = alpha,
                             mu = mu,
                             bias_correction = bias_correction,
                             rm_correction = rm_correction,
                             glass = glass,
                             tr = tr,
                             smd_ci = "z",
                             output = "data.frame"))
        jack_est[j] <- res_jack$estimate
      }
    }
  }

  ci_alpha <- if(alternative %in% c("equivalence", "minimal.effect")) alpha * 2 else alpha
  ci = switch(boot_ci,
              "stud" = stud(boots_est = boots, boots_se = boots_se,
                            se0=raw_smd$SE[1L], t0 = raw_smd$estimate[1L],
                            alpha = ci_alpha),
              "perc" = perc(boots, ci_alpha),
              "basic" = basic(boots, t0 = raw_smd$estimate[1L],
                              alpha = ci_alpha),
              "bca" = bca_ci(boots_est = boots, t0 = raw_smd$estimate[1L],
                             jack_est = jack_est, alpha = ci_alpha))

  # Derive int_denom from resolved state (mirrors smd_calc logic)
  int_denom <- if (!is.null(glass) && glass %in% c("glass1", "glass2")) {
    glass
  } else if (sample_type != "Two Sample") {
    if (isTRUE(rm_correction)) "rm" else "z"
  } else {
    "d"
  }

  # Derive denom_tag for estimate label subscript --------
  denom_tag <- if (int_denom == "d") {
    if (var.equal) "s" else "av"
  } else if (int_denom %in% c("z", "rm")) {
    int_denom
  } else if (int_denom == "glass1") {
    "x"
  } else if (int_denom == "glass2") {
    "y"
  } else {
    NULL
  }

  # Determine SMD label --------
  smd_type_letter <- if (bias_correction) "g" else "d"
  trim_note <- if (tr > 0) paste0(", ", tr * 100, "% trimmed") else ""
  smd_label <- paste0("SMD (", smd_type_letter, "[", denom_tag, "]", trim_note, ")")

  # Bootstrap SE (for reporting in stderr field)
  boot_se <- sd(boots, na.rm = TRUE)

  # Studentized bootstrap pivot: centered at observed estimate, scaled by bootstrap SE
  # Analogous to TSTAT in boot_t_test
  # TODO: improve the SE used in the studentized pivot. boots_se comes from the
  #   normal-theory SE of the SMD (e.g., Bonett's d_av variance in d_est_ind), so
  #   the pivot is not pivotal under skewness; simulations showed two-sided Type I
  #   error of ~0.10-0.11 with skewed data (n = 20-50 per group), which is why the
  #   default moved to "bca". Options to evaluate (see
  #   junk/boot_cor_smd_type1_summary.md):
  #   1. Distribution-free Bonett SE: replace the normal-theory moments with sample
  #      moments, e.g. for d_av
  #      Var(d) ~ (s1^2/n1 + s2^2/n2)/S^2
  #               + d^2 * ((m4_1 - s1^4)/n1 + (m4_2 - s2^4)/n2) / (16 S^4)
  #               - d * (m3_1/n1 - m3_2/n2) / (2 S^3)
  #      with S^2 = (s1^2 + s2^2)/2 and m3/m4 the 3rd/4th central moments.
  #      Reduces to the current formula under normality. Needs a variance floor
  #      and separate derivations for each denom (pooled, glass, z, rm) and tr > 0.
  #   2. Jackknife SE within each bootstrap resample: nonparametric, works for
  #      every denom and tr > 0 without new derivations; O(n) per resample if
  #      leave-one-out means/variances are computed in closed form.
  #   Option 1 is the same approach now used by boot_cor_test(boot_ci = "stud"):
  #   a per-resample influence-function (sandwich) SE, see .cor_se() in
  #   R/corr_calcs.R. Follow its structure (and its HC-type small-sample
  #   correction) for the SMD.
  #   Compare both by simulation (normal and skewed DGPs) before changing "stud".
  TSTAT <- (boots - raw_smd$estimate[1L]) / boots_se

  # Pre-compute BCa parameters for p-value use
  z0 <- NULL; acc <- NULL
  if (boot_ci == "bca") {
    bca_par <- bca_params(boots, raw_smd$estimate[1L], jack_est)
    z0 <- bca_par$z0; acc <- bca_par$acc
  }

  # Compute p-value (method-consistent with CI)
  if (alternative != "none") {
    est_val <- raw_smd$estimate[1L]
    se_obs <- raw_smd$SE[1L]

    if (alternative %in% c("two.sided", "greater", "less")) {
      boot.pval <- boot_pvalue(bvec = boots, est = est_val, null = null.value,
                               alternative = alternative, boot_ci = boot_ci,
                               tvec = TSTAT, se_obs = se_obs,
                               z0 = z0, acc = acc, nboot = R)
    } else if (alternative == "equivalence") {
      p_l <- boot_pvalue(bvec = boots, est = est_val, null = low_bound,
                         alternative = "greater", boot_ci = boot_ci,
                         tvec = TSTAT, se_obs = se_obs,
                         z0 = z0, acc = acc, nboot = R)
      p_u <- boot_pvalue(bvec = boots, est = est_val, null = high_bound,
                         alternative = "less", boot_ci = boot_ci,
                         tvec = TSTAT, se_obs = se_obs,
                         z0 = z0, acc = acc, nboot = R)
      boot.pval <- max(p_l, p_u)
    } else if (alternative == "minimal.effect") {
      p_l <- boot_pvalue(bvec = boots, est = est_val, null = high_bound,
                         alternative = "greater", boot_ci = boot_ci,
                         tvec = TSTAT, se_obs = se_obs,
                         z0 = z0, acc = acc, nboot = R)
      p_u <- boot_pvalue(bvec = boots, est = est_val, null = low_bound,
                         alternative = "less", boot_ci = boot_ci,
                         tvec = TSTAT, se_obs = se_obs,
                         z0 = z0, acc = acc, nboot = R)
      boot.pval <- min(p_l, p_u)
    }

    # Report z-observed (analogous to t-observed in boot_t_test)
    if (alternative %in% c("equivalence", "minimal.effect")) {
      z_obs_l <- (est_val - low_bound) / se_obs
      z_obs_u <- (est_val - high_bound) / se_obs
      if (alternative == "equivalence") {
        z_stat <- if (p_l >= p_u) z_obs_l else z_obs_u
      } else {
        z_stat <- if (p_l <= p_u) z_obs_l else z_obs_u
      }
    } else {
      z_stat <- (est_val - null.value) / se_obs
    }
  }

  # Build output
  if (output == "data.frame") {
    effsize = data.frame(
      estimate = raw_smd$estimate,
      bias = raw_smd$estimate - median(boots, na.rm=TRUE),
      SE = sd(boots),
      lower.ci = ci[1],
      upper.ci = ci[2],
      conf.level = conf.level,
      boot_ci = boot_ci,
      row.names = row.names(raw_smd)
    )
    return(effsize)

  } else {
    # htest output
    estimate <- raw_smd$estimate
    names(estimate) <- smd_label

    conf.int <- c(ci[1], ci[2])
    attr(conf.int, "conf.level") <- conf.level

    # Compute SMD notation label for method description
    XNAME <- "x"
    YNAME <- if (!is.null(y)) "y" else NULL
    sd_label <- resolve_sd_label(denom, int_denom,
                                 xname = XNAME,
                                 yname = if (!is.null(y)) "y" else "x",
                                 var.equal = var.equal)
    notation <- smd_notation_label(xname = XNAME, yname = YNAME, denom_label = sd_label)

    # Merge notation into the SMD label: "SMD (g[av]=(x-y)/SD_avg)"
    smd_method_label <- paste0("bootstrapped Standardized Mean Difference (SMD; ", origin_author_text, " ", smd_type_letter, "[", denom_tag, "]=", notation, trim_note, ")")

    #method_suffix <- if (alternative != "none") "test" else "estimate with CI"
    # removed suffix to avoid redundancy with method description in htest output, which already indicates the test type and CI level
    method_desc <- paste0(sample_type, " ", smd_method_label)

    note_text <- paste0("Bootstrap CI: ", boot_ci)

    rval <- list(
      estimate = estimate,
      stderr = boot_se,
      conf.int = conf.int,
      alternative = alternative,
      method = method_desc,
      note = note_text,
      boot = boots,
      data.name = dname,
      call = match.call()
    )

    if (alternative != "none") {
      names(z_stat) <- "z-observed"

      if (alternative %in% c("equivalence", "minimal.effect")) {
        null_val <- c(low_bound, high_bound)
        names(null_val) <- c("lower bound", "upper bound")
      } else {
        null_val <- null.value
        names(null_val) <- "SMD"
      }

      rval$statistic <- z_stat
      rval$p.value <- boot.pval
      rval$null.value <- null_val
    }

    class(rval) <- "htest"
    return(rval)
  }

}

#' @rdname boot_smd_calc
#' @method boot_smd_calc formula
#' @export

boot_smd_calc.formula = function(formula,
                                 data,
                                 subset,
                                 na.action, ...) {

  if(missing(formula)
     || (length(formula) != 3L)
     || (length(attr(terms(formula[-2L]), "term.labels")) != 1L))
    stop("'formula' missing or incorrect")

  # Check for paired argument in ... and warn user
  dots <- list(...)
  if("paired" %in% names(dots)){
    if(isTRUE(dots$paired)){
      message("Using 'paired = TRUE' with the formula interface is not recommended. Please ensure your data is sorted appropriately to make the correct paired comparison.")
    }
  }

  m <- match.call(expand.dots = FALSE)
  if(is.matrix(eval(m$data, parent.frame())))
    m$data <- as.data.frame(data)
  ## need stats:: for non-standard evaluation
  m[[1L]] <- quote(stats::model.frame)
  m$... <- NULL
  mf <- eval(m, parent.frame())
  DNAME <- paste(names(mf), collapse = " by ")
  names(mf) <- NULL
  response <- attr(attr(mf, "terms"), "response")
  g <- factor(mf[[-response]])
  if(nlevels(g) != 2L)
    stop("grouping factor must have exactly 2 levels")
  DATA <- setNames(split(mf[[response]], g), c("x", "y"))
  y <- do.call("boot_smd_calc", c(DATA, list(...)))

  # Update data.name and relabel notation in method string for htest output
  if (inherits(y, "htest")) {
    y$data.name <- DNAME

    # Replace generic "(x"/"(y" notation with actual group names
    XNAME <- levels(g)[1]
    YNAME <- levels(g)[2]
    xq <- quote_if_numeric(XNAME)
    yq <- quote_if_numeric(YNAME)
    y$method <- gsub("=\\(x-y\\)", paste0("=(", xq, "-", yq, ")"), y$method)
    y$method <- gsub("=\\(x\\)", paste0("=(", xq, ")"), y$method)
    y$method <- gsub("/SD_x\\)", paste0("/SD_", xq, ")"), y$method)
    y$method <- gsub("/SD_y\\)", paste0("/SD_", yq, ")"), y$method)

    # Replace generic group names in estimate label and method string
    # (Glass bracket notation: [x] -> [A], [y] -> [B])
    est_name <- names(y$estimate)
    est_name <- gsub("\\[x\\]", paste0("[", xq, "]"), est_name)
    est_name <- gsub("\\[y\\]", paste0("[", yq, "]"), est_name)
    names(y$estimate) <- est_name

    y$method <- gsub("\\[x\\]", paste0("[", xq, "]"), y$method)
    y$method <- gsub("\\[y\\]", paste0("[", yq, "]"), y$method)
  }

  y

}
