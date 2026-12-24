# power_design() t-tests every row, and that test holds its level only with one row per subject
# and no shared cluster. It used to accept any Gaussian design with a two-level between factor,
# and report power for a test that did not hold its level. Each refusal below is byte-identical
# to the Python twin's, which tools/parity/validate_cross.py checks.

# A two-group Gaussian design with one row per subject, the design the t-test analyses.
one_row_per_subject <- function(n = 40, effect = 0.5) {
  build_spec(list(name = "tg", seed = 11, design_kind = "between", n_subject = n,
                  factor_name = "group", lev1 = "a", lev2 = "b", intercept = 0,
                  effect = effect, family = "gaussian", resp_name = "y", sigma = 1))
}

correlated_rows <- function(what) {
  paste0("power_design() in R and power() in Python t-test every row as an independent ",
         "observation, which is valid only when each subject contributes one row and no rows ",
         "share a cluster. This design has ", what, ", so its rows are correlated and the ",
         "t-test would overstate power and understate Type M. Use power_mixed() in the R ",
         "package, which fits the model the specification implies.")
}

test_that("a design crossed with items is refused", {
  # 30 subjects by 20 items with no true effect. Analysed row by row, 105 of 200 replicates were
  # significant, against 16 for a t-test of the subject means on the same data.
  spec <- one_row_per_subject(n = 30, effect = 0)
  spec$units$item <- list(n = 20L)
  spec$random <- list(subject = list(intercept_sd = 1), item = list(intercept_sd = 0.3))
  expect_error(power_design(spec, n_sims = 2), correlated_rows("an item unit"), fixed = TRUE)
})

test_that("subjects nested in sites are refused, and the grouping factor is named", {
  # One row per subject, but the rows of a site share its effect: 0.200 under the null.
  spec <- one_row_per_subject(n = 120, effect = 0)
  spec$random <- list(site = list(intercept_sd = 0.5, over = "subject", n = 12L))
  expect_error(power_design(spec, n_sims = 2), correlated_rows("the grouping factor 'site'"),
               fixed = TRUE)
})

test_that("a within factor is refused, and named", {
  spec <- one_row_per_subject()
  spec$factors[[2]] <- list(name = "block", levels = c("x", "y"),
                            contrasts = list(blk = c(-0.5, 0.5)), vary_within = "subject")
  expect_error(power_design(spec, n_sims = 2), correlated_rows("the within factor 'block'"),
               fixed = TRUE)
})

test_that("predictors and by-subject random effects keep one row per subject", {
  spec <- one_row_per_subject()
  spec$random <- list(subject = list(intercept_sd = 0.5))
  spec$predictors <- list(list(name = "age", varies_by = "subject", mean = 0, sd = 1),
                          list(name = "noise", varies_by = "observation", mean = 0, sd = 1))
  spec$fixed$coefficients$age <- 0.2
  r <- power_design(spec, n_sims = 20)
  expect_identical(r$true_effect, 0.5)
  expect_true(r$power >= 0 && r$power <= 1)
})

test_that("designs the backend never covered keep their messages", {
  counts <- one_row_per_subject()
  counts$response <- list(family = "poisson", name = "count")
  expect_error(power_design(counts, n_sims = 2),
               "The power backend currently handles only the gaussian two-group design.",
               fixed = TRUE)
  three <- one_row_per_subject()
  three$factors[[1]]$levels <- c("a", "b", "c")
  three$factors[[1]]$contrasts <- list(effect = c(-1, 0, 1))
  expect_error(power_design(three, n_sims = 2),
               "The power backend expects exactly one 2-level between factor.", fixed = TRUE)
})

test_that("a level of the between factor with fewer than two subjects is refused", {
  # Subject u of N takes the second level when u > N / 2, so that level holds floor(N / 2). With one
  # subject at each level, stats::t.test() stopped with "not enough observations" while the Python
  # twin returned a power of 0, and with one subject in all the two stopped with different errors.
  # With three, the pooled variance rests on one degree of freedom. Both twins refuse any N below 4
  # in these words, the minimum the no-code app already asks for.
  refusal <- "The power backend needs at least 2 subjects at each level of the between factor."
  for (n in 1:3)
    expect_error(power_design(one_row_per_subject(n = n), n_sims = 2), refusal, fixed = TRUE,
                 info = n)
  r <- power_design(one_row_per_subject(n = 4), n_sims = 2)
  expect_true(r$power >= 0 && r$power <= 1)
})

test_that("a specification with no coefficient for the contrast has a true effect of 0", {
  # `"coefficients": {}` is a valid way to write a null design. power_design() stopped with
  # "missing value where TRUE/FALSE needed".
  spec <- one_row_per_subject()
  spec$fixed$coefficients <- list()
  r <- power_design(spec, n_sims = 20)
  expect_identical(r$true_effect, 0)
  expect_true(is.nan(r$type_s))
  expect_true(is.nan(r$type_m))
  expect_true(r$power >= 0 && r$power <= 1)
})

# The difference between the levels that the coefficients imply. The Python twin's test_power.py
# holds the same designs and values, in hexadecimal so that both halves have to return one double.
test_that("the true effect takes in every coefficient on the factor, at the predictors' means", {
  # true_effect was the first contrast's coefficient alone. An interaction with a predictor whose
  # mean is not 0 was left out, so a design whose true difference is 0.2 was given one of -0.2 and
  # a Type S error of 1, and an effect on a second contrast was given a true value of 0.
  design <- function(coefficients, predictors = list(), contrasts = list(grp = c(-0.5, 0.5))) {
    spec <- one_row_per_subject(n = 40)
    spec$factors[[1]]$contrasts <- contrasts
    if (length(predictors)) spec$predictors <- list(c(list(varies_by = "subject"), predictors))
    spec$fixed$coefficients <- coefficients
    spec
  }
  truth <- function(...) power_design(design(...), n_sims = 1)$true_effect
  age <- list(name = "age", mean = 40, sd = 10)
  expect_identical(truth(list(grp = -0.2, age = 0.01, "grp:age" = 0.01), age), 0.2)
  expect_identical(truth(list(grp = 0.2, age = 0.01, "age:grp" = 0.01), age), 0x1.3333333333334p-1)
  expect_identical(truth(list(c1 = 0, c2 = 0.8),
                         contrasts = list(c1 = c(-0.5, 0.5), c2 = c(0, 1))), 0.8)
  expect_identical(truth(list(c1 = 0.3, "c1:c2" = 0.8),
                         contrasts = list(c1 = c(-0.5, 0.5), c2 = c(0, 1))), 0.7)
  # A predictor's mean is 0 unless the specification gives it, and a uniform one's is halfway.
  expect_identical(truth(list(grp = 0.3, "grp:x" = 5), list(name = "x")), 0.3)
  expect_identical(truth(list("grp:x" = 0.3),
                         list(name = "x", dist = "uniform", min = 2.1, max = 7.3)), 1.41)
  # A key that repeats a predictor takes the mean of its power, not the power of its mean: here
  # 1.3^2 + 0.7^2 = 2.18, then 0.4 (1.3^3 + 3 * 1.3 * 0.7^2) = 1.6432 and, for the uniform one,
  # 0.4 (2.6^4 - 1.1^4) / (4 * 3.7) = 1.1955.
  x <- list(name = "x", mean = 1.3, sd = 0.7)
  expect_identical(truth(list("grp:x:x" = 1), x), 2.18)
  expect_identical(truth(list("x:grp:x:x" = 0.4), x), 0x1.a4a8c154c9860p+0)
  expect_identical(truth(list("x:grp:x:x" = 0.4),
                         list(name = "x", dist = "uniform", min = -1.1, max = 2.6)),
                   0x1.320c49ba5e356p+0)
  # The estimates average the value reported.
  r <- power_design(design(list(grp = -0.2, age = 0.01, "grp:age" = 0.01), age), n_sims = 100)
  expect_lt(abs(r$mean_estimate - 0.2), 0.12)
  expect_lt(r$type_s, 0.5)
})

test_that("coefficients that cancel give a true effect of 0, without a rounding residue", {
  # The sum could come out as 5.6e-17 where the terms cancel. Type S was then 0.5 and Type M about
  # 1.3e16, in place of the NaN of a null effect. The Python twin's test_power.py holds the same
  # designs.
  design <- function(coefficients, contrasts = list(grp = c(-0.5, 0.5)), mean = 3) {
    spec <- one_row_per_subject(n = 40)
    spec$factors[[1]]$contrasts <- contrasts
    spec$predictors <- list(list(name = "x", varies_by = "subject", mean = mean, sd = 1))
    spec$fixed$coefficients <- coefficients
    spec
  }
  truth <- function(...) power_design(design(...), n_sims = 1)$true_effect
  r <- power_design(design(list(grp = -0.3, x = 0.1, "grp:x" = 0.1)), n_sims = 100)
  expect_gt(r$n_significant, 0)
  expect_identical(r$true_effect, 0)
  expect_identical(r$type_s, NaN)
  expect_identical(r$type_m, NaN)
  expect_identical(truth(list(grp = -0.3, "grp:x" = 0.1), list(grp = c(0.1, 0.7))), 0)
  expect_identical(truth(list(c1 = 0.1, c2 = 0.2, c3 = -0.3),
                         list(c1 = c(0, 1), c2 = c(0, 1), c3 = c(0, 1))), 0)
  # A small difference is no residue, and neither is one that the contrast gives or one beside a
  # large coefficient that does not involve the factor.
  expect_equal(truth(list(grp = -0.3, "grp:x" = 0.1 + 1e-13)), 3e-13, tolerance = 0.01)
  expect_equal(truth(list(grp = 0.4), list(grp = c(1, 1 + 1e-12))), 4e-13, tolerance = 0.01)
  expect_identical(truth(list(grp = 1e-20)), 1e-20)
  expect_identical(truth(list(grp = 1e-9, x = 1e9)), 1e-9)
})

test_that("a replicate without spread in either group counts, and does not end the run", {
  # With a response in whole units and few subjects, a replicate in which each group has one value
  # is near certain over hundreds of runs. stats::t.test() stops on it, and every replicate was
  # lost. The Python twin's test_power.py holds the same design and values.
  spec <- build_spec(list(name = "d", seed = 1, design_kind = "between", factor_name = "g",
                          lev1 = "a", lev2 = "b", n_subject = 8, intercept = 4, effect = 0.7,
                          family = "gaussian", resp_name = "rating", sigma = 0.6))
  spec$response$round <- 0
  r <- power_design(spec, n_sims = 300)
  expect_identical(r$n_significant, 88L)
  expect_equal(r$type_m, 1.712662, tolerance = 1e-6)
  greater <- power_design(spec, n_sims = 300, alternative = "greater")
  expect_identical(greater$n_significant, 128L)
  expect_equal(greater$type_m, 1.590402, tolerance = 1e-6)
  expect_identical(power_design(spec, n_sims = 300, alternative = "less")$n_significant, 0L)

  # Two groups with one value each: the difference is certain, and no difference is not
  # significant. scipy called the second one significant for some values and group sizes, when the
  # two means differed in their last digit.
  same <- one_row_per_subject(n = 15, effect = 0)
  same$fixed$intercept <- 4.1
  same$response$sigma <- 0.005; same$response$round <- 1
  p <- function(spec, ...) power_design(spec, n_sims = 4, ...)$power
  expect_identical(p(same), 0)
  same$fixed$coefficients$effect <- 0.3
  expect_identical(c(p(same), p(same, alternative = "greater"), p(same, alternative = "less")),
                   c(1, 1, 0))
})
