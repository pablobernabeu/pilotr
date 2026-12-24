# Simulation-based power and design analysis (Type S and Type M), mirroring power.py.

#' Simulation-based power and design analysis for a two-group Gaussian design
#'
#' Estimate power by repeatedly simulating from the specification and applying a two-sample
#' t-test, alongside the Type S (sign) and Type M (magnitude) design-analysis errors of
#' Gelman and Carlin (2014).
#'
#' @details
#' The t-test treats every row as an independent observation, which is valid only when each
#' subject contributes one row and no rows share a cluster. `power_design()` therefore takes a
#' Gaussian design with exactly one two-level factor between subjects and no item unit, within
#' factor or grouping factor besides `subject`. Continuous predictors and by-subject random
#' effects are allowed, since with one row per subject they vary independently from row to row.
#' Any other design is refused with a message naming what makes its rows correlated.
#' [power_mixed()] fits the model that such a design implies. Take 30 subjects crossed with 20
#' items, with by-subject and residual standard deviations of 1 and a by-item one of 0.3. With
#' no true effect, a t-test of every row is significant in about half of all replicates.
#'
#' Each level of the factor needs at least two subjects, so a design needs at least 4. The
#' subjects are split into two blocks in level order, and the second level holds `floor(N / 2)`.
#' With one subject at a level, the pooled variance rests on the other level alone, and with one at
#' each it has no degree of freedom at all.
#'
#' The true effect is the difference between the levels that the coefficients imply. It sums every
#' coefficient on a contrast of the factor, and in an interaction with a continuous predictor the
#' coefficient is multiplied by the predictor's mean. With `group` coded -0.5 and 0.5 and `age`
#' drawn with a mean of 40, coefficients of -0.2 for `group` and 0.01 for `group:age` give a true
#' effect of 0.2. Without such a coefficient, or when the terms cancel, the true effect is 0, so
#' `type_s` and `type_m` are `NaN`.
#'
#' Power, Type S and Type M are each estimated from a finite number of replicates, so each is
#' reported with its Monte Carlo error. Power has its standard error and a 95% Wilson interval,
#' one of the intervals Brown, Cai and DasGupta (2001) recommend in place of the Wald interval. It
#' stays between 0 and 1 and does not shrink to a point when power is 0 or 1. Type S and Type M
#' rest on the significant replicates alone, often a handful. Type S has a Wilson interval,
#' because its standard error is zero whenever no sign is wrong. Type M has its standard error,
#' the standard deviation of the exaggeration ratios over the square root of their number.
#'
#' A rounded response can leave a small group without spread. When neither group has any, the
#' t statistic is taken as infinite if the groups differ, and the replicate as not significant if
#' they do not.
#'
#' A directional prediction calls for a one-sided test, which `alternative` selects. The estimate
#' is the mean of the second level minus that of the first, whose true value is `true_effect`.
#' `"greater"` tests whether it is positive and `"less"` whether it is negative, by
#' `stats::t.test()` with the same `alternative`. The one-sided p-value is half the two-sided one
#' when the estimate lies in the tested direction. A one-sided test at `alpha` therefore rejects in
#' exactly the replicates in which the two-sided test at `2 * alpha` rejects with the estimate in
#' that direction. Type S and Type M are taken over the replicates significant in the tested
#' direction. When that is the direction of the true effect, Type S is 0 by construction, and
#' Type M is the exaggeration among the replicates that would support the prediction.
#'
#' A one-sided power at `alpha`, in the direction of the true effect, can be read off a two-sided
#' result at `2 * alpha`: it is
#' `power * (1 - type_s)`. Type M is recovered only when that result's Type S is 0, since the
#' wrong-signed replicates cannot otherwise be told apart from the others.
#'
#' @param spec A design specification (path or list) for a two-group Gaussian design with one
#'   row per subject (see Details).
#' @param n_sims Number of Monte Carlo replicates. A power estimate carries a Monte Carlo
#'   standard error of about `sqrt(p * (1 - p) / n_sims)`, reported as `power_mcse`, and
#'   `type_s` and `type_m` average over the significant replicates alone, so they settle more
#'   slowly still. At least 200 replicates are advisable for study planning.
#' @param alpha Significance level of the test, two-sided unless `alternative` says otherwise.
#' @param workers Number of local worker processes over which to spread the replicates.
#'   The default of 1 runs serially. Because every replicate takes its own seed from
#'   [replicate_seeds()], any worker count returns results identical to a serial run.
#' @param cl A cluster made by [parallel::makeCluster()] to run the replicates on, in place of one
#'   started for this call, in which case `workers` is ignored. The cluster is left running for its
#'   owner to stop, and through [sweep_spec()] one cluster serves every grid point.
#' @param alternative The test's alternative hypothesis: `"two.sided"`, the default, or
#'   `"greater"` or `"less"` for a one-sided test of a directional prediction (see Details).
#' @return A list with elements `n_sims`, `alpha`, `alternative`, `power`, `power_mcse` (its
#'   Monte Carlo standard error), `power_lo` and `power_hi` (its 95% Wilson interval),
#'   `n_significant`, `true_effect` and `mean_estimate`. Then come `type_s` (sign-error rate
#'   among significant replicates), `type_s_lo` and `type_s_hi` (its 95% Wilson interval),
#'   `type_m` (mean exaggeration ratio among significant replicates) and `type_m_mcse` (its Monte
#'   Carlo standard error). Both design-analysis quantities are `NaN` when no replicate reached
#'   significance and when the true effect is zero, as in the null condition
#'   [design_conditions()] produces: neither is defined without a true value to compare
#'   against, and Type M divides by it. Their interval and standard error are `NaN` then too,
#'   and `type_m_mcse` is also `NaN` when a single replicate reached significance, since a
#'   standard deviation needs two.
#' @references Brown, L. D., Cai, T. T. and DasGupta, A. (2001). Interval estimation for a
#'   binomial proportion. \emph{Statistical Science}, 16(2), 101-133.
#'   \doi{10.1214/ss/1009213286}
#'
#'   Gelman, A. and Carlin, J. (2014). Beyond power calculations: Assessing Type S
#'   (sign) and Type M (magnitude) errors. \emph{Perspectives on Psychological Science},
#'   9(6), 641-651. \doi{10.1177/1745691614551642}
#' @examples
#' spec <- build_spec(list(name = "d", seed = 1, design_kind = "between",
#'   factor_name = "group", lev1 = "a", lev2 = "b", n_subject = 64,
#'   intercept = 100, effect = 5, family = "gaussian", resp_name = "", sigma = 10))
#' # n_sims is small so the example runs quickly. Use 200 or more for real planning.
#' power_design(spec, n_sims = 50)
#' @export
power_design <- function(spec, n_sims = 1000, alpha = 0.05, workers = 1, cl = NULL,
                         alternative = c("two.sided", "greater", "less")) {
  alternative <- match.arg(alternative)
  spec <- .as_spec(spec)
  refusal <- .two_group_refusal(spec)
  if (is.null(refusal)) refusal <- .two_group_size_refusal(spec)
  if (!is.null(refusal)) stop(refusal, call. = FALSE)
  f <- Filter(function(f) !is.null(f[["between"]]), spec[["factors"]])[[1]]
  fname <- f[["name"]]; lev0 <- f[["levels"]][1]; lev1 <- f[["levels"]][2]
  true_effect <- .two_group_difference(spec, f[["contrasts"]])
  yname <- spec[["response"]][["name"]]
  seeds <- replicate_seeds(spec[["seed"]], n_sims)

  workers <- .check_workers(workers)
  cl <- .check_cluster(cl)
  if (is.null(cl) && workers > 1L) {
    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
  }
  res <- .p_lapply(seq_len(n_sims), .power_design_rep, cl = cl, spec = spec, seeds = seeds,
                   yname = yname, fname = fname, lev0 = lev0, lev1 = lev1,
                   alternative = alternative)
  est <- vapply(res, `[[`, numeric(1), 1L)
  pv  <- vapply(res, `[[`, numeric(1), 2L)
  # Under a one-sided test, these are the replicates significant in the tested direction, so Type
  # S and Type M below are taken over them alone.
  sig <- which(pv < alpha)
  n_sig <- length(sig)
  # Type S and Type M are defined relative to a true value, and Type M divides by it, so both
  # stay NaN when the true effect is zero, rather than an infinity for Type M and, for Type S,
  # the share of significant estimates that are positive. Same rule as
  # power_mixed(), and the null condition design_conditions() recommends is exactly this case.
  usable <- n_sig > 0L && !is.na(true_effect) && true_effect != 0
  wrong <- (est[sig] > 0) != (true_effect > 0)
  ratios <- abs(est[sig]) / abs(true_effect)
  # Each carries its Monte Carlo error, NaN wherever the rate is, and Type M's needs two
  # significant replicates. The result is a plain list, as code written for earlier versions
  # expects.
  type_s_ci <- if (usable) .type_s_interval(sum(wrong), n_sig, true_effect) else c(NaN, NaN)
  c(list(n_sims = n_sims, alpha = alpha, alternative = alternative),
    .rate_with_error(n_sig, n_sims, "power"),
    list(n_significant = n_sig, true_effect = true_effect, mean_estimate = mean(est),
         type_s = if (usable) mean(wrong) else NaN,
         type_s_lo = type_s_ci[1], type_s_hi = type_s_ci[2],
         type_m = if (usable) mean(ratios) else NaN,
         type_m_mcse = if (usable && n_sig >= 2L) .type_m_mcse(ratios) else NaN))
}

# The refusal for a design whose rows are correlated, byte-identical in the Python twin. It sends
# the user of either twin to R's power_mixed(), which fits every such design. The Python
# power_mixed() fits one only when it declares random effects.
.correlated_rows_message <- function(what) {
  sprintf(paste0(
    "power_design() in R and power() in Python t-test every row as an independent observation, ",
    "which is valid only when each subject contributes one row and no rows share a cluster. ",
    "This design has %s, so its rows are correlated and the t-test would overstate power and ",
    "understate Type M. Use power_mixed() in the R package, which fits the model the ",
    "specification implies."), what)
}

# Why the two-group backend cannot analyse a validated specification, or NULL when it can.
# A t-test of every row needs independent rows. Applied under the null to 30 subjects crossed
# with 20 items, it is significant in 105 of 200 replicates. An item unit, a within factor or an
# extra grouping factor is therefore refused, the first found being named. Predictors and a
# `subject` entry stay allowed, since with one row per subject they vary independently from row
# to row. A between factor on items needs an item unit, so the item test covers it. Mirrors
# _two_group_refusal() in power.py, message for message.
.two_group_refusal <- function(spec) {
  if (!identical(spec[["response"]][["family"]], "gaussian"))
    return("The power backend currently handles only the gaussian two-group design.")
  factors <- spec[["factors"]]
  between <- Filter(function(f) !is.null(f[["between"]]), factors)
  if (length(between) != 1L || length(between[[1L]][["levels"]]) != 2L)
    return("The power backend expects exactly one 2-level between factor.")
  # A factor can set `vary_within` alongside `between`, and it then varies within subjects.
  within <- Filter(function(f) !is.null(f[["vary_within"]]), factors)
  # The grouping factors simulate_design() draws: an `item` entry without an item unit groups
  # nothing, and with one the item unit is named first.
  extra <- setdiff(names(spec[["random"]]), c("subject", "item"))
  what <- if (!is.null(spec[["units"]][["item"]])) "an item unit"
          else if (length(within)) sprintf("the within factor '%s'", within[[1L]][["name"]])
          else if (length(extra)) sprintf("the grouping factor '%s'", extra[[1L]])
          else NULL
  if (is.null(what)) NULL else .correlated_rows_message(what)
}

# Why a design that .two_group_refusal() accepts has too few units for the t-test, or NULL when it
# has enough. Unit u of N takes the second level when u > N / 2, so that level holds floor(N / 2),
# never more than the first. With one subject at each level, stats::t.test() stopped with "not
# enough observations" while scipy returned a NaN p-value that the Python twin counted as a
# non-significant replicate, so the twins reported an error and a power of 0 for one
# specification. One subject at a level leaves the pooled variance to the other level, so two are
# required, the minimum the no-code app already asks for. Mirrors _two_group_size_refusal() in
# power.py, message for message.
.two_group_size_refusal <- function(spec) {
  f <- Filter(function(f) !is.null(f[["between"]]), spec[["factors"]])[[1L]]
  unit <- f[["between"]]
  if (spec[["units"]][[unit]][["n"]] %/% length(f[["levels"]]) >= 2) return(NULL)
  sprintf("The power backend needs at least 2 %ss at each level of the between factor.", unit)
}

# The mean of x^k for a continuous predictor x as simulate_design() draws it, uniform or normal, by
# recursion over the powers. For k = 1, it is the predictor's mean. Mirrors _predictor_moment() in
# power.py, operation for operation, so that the twins return the same double.
.predictor_moment <- function(p, k) {
  if (identical(p[["dist"]], "uniform")) {
    lo <- as.numeric(p[["min"]]); hi <- as.numeric(p[["max"]])
    s <- 1; pw <- 1                          # the sum of lo^i * hi^(j - i) over i, and hi^j
    for (j in seq_len(k)) { pw <- pw * hi; s <- s * lo + pw }
    return(s / (k + 1))
  }
  m <- as.numeric(.orelse(p[["mean"]], 0)); sd <- as.numeric(.orelse(p[["sd"]], 1))
  v <- sd * sd
  before <- 0; now <- 1
  for (j in seq_len(k)) { nxt <- m * now + (j - 1) * v * before; before <- now; now <- nxt }
  now
}

# The mean of the factor's second level minus that of its first, as the coefficients imply it.
# Every coefficient counts, not only that of one contrast, since the factor may have several and an
# interaction moves the difference by its coefficient times the mean of the predictor. Predictors
# are drawn independently, so the mean of a product of different ones is the product of their
# means. A coefficient that does not involve the factor adds 0, and with no coefficient at all, as
# in `{}`, the difference is 0. Terms that cancel can leave a rounding residue such as 5.6e-17, by
# which Type M would be divided, so a sum within a few units of rounding of its terms is 0. `size`
# holds the sum of their absolute values. Mirrors _two_group_difference() in power.py, in the same
# order.
.two_group_difference <- function(spec, contrasts) {
  predictors <- as.list(spec[["predictors"]])
  names(predictors) <- vapply(predictors, function(p) p[["name"]], character(1))
  coefs <- spec[["fixed"]][["coefficients"]]
  difference <- 0; size <- 0
  for (key in names(coefs)) {
    parts <- strsplit(key, ":", fixed = TRUE)[[1L]]
    lower <- 1; upper <- 1
    for (i in seq_along(parts)) {
      values <- contrasts[[parts[i]]]
      if (!is.null(values)) {
        lower <- lower * values[1L]; upper <- upper * values[2L]
      } else if (!parts[i] %in% parts[seq_len(i - 1L)]) {
        m <- .predictor_moment(predictors[[parts[i]]], sum(parts == parts[i]))
        lower <- lower * m; upper <- upper * m
      }
    }
    if (upper != lower) {
      difference <- difference + coefs[[key]] * (upper - lower)
      size <- size + abs(coefs[[key]]) * (abs(upper) + abs(lower))
    }
  }
  if (abs(difference) <= 8 * 2^-52 * size) 0 else difference
}

# One Monte Carlo replicate of the two-group analysis. Kept at top level, out of a closure, so
# that only the arguments travel to PSOCK workers. Returns c(estimate, p). t.test() takes a
# one-sided p-value from the same t as the two-sided one, the upper tail for "greater" and the
# lower for "less", so it is half the two-sided p-value when t lies in the tested direction.
.power_design_rep <- function(i, spec, seeds, yname, fname, lev0, lev1,
                              alternative = "two.sided") {
  s <- spec; s[["seed"]] <- seeds[i]           # same seeds as the Python port
  d <- simulate_design(s, validate = FALSE)
  g0 <- d[[yname]][d[[fname]] == lev0]
  g1 <- d[[yname]][d[[fname]] == lev1]
  p <- if (all(g0 == g0[1L]) && all(g1 == g1[1L]))
    .constant_groups_p(g1[1L] - g0[1L], alternative)
  else stats::t.test(g1, g0, var.equal = TRUE, alternative = alternative)$p.value
  c(mean(g1) - mean(g0), p)
}

# The p-value when neither group varies, as a rounded response in small groups can give, from the
# limit of t as the spread goes to 0. t is infinite when the groups differ, and it is undefined,
# hence NaN and not significant, when they do not. t.test() stops on such data, and scipy's answer
# depends on how the means are rounded. Mirrors _constant_groups_p() in power.py.
.constant_groups_p <- function(difference, alternative) {
  if (difference == 0) return(NaN)
  if (alternative == "two.sided" || (alternative == "greater") == (difference > 0)) 0 else 1
}
