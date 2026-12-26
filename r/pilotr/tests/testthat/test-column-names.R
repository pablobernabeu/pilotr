# The names in a specification become columns of the analysis data, and SPEC.md asks only that they
# be non-blank and different. model_formula() wrote every name as it stood, so a column called
# 'I(x^2)' was not read at all: lmer() computed the square of x again, and the power reported for
# the simulated effect was the alpha level. A name with a space or a hyphen made a formula that
# failed. The formula now quotes the names that are not syntactic, those that make.names() would
# change, and the readers of a fit find its coefficients under the quoted names. The Python twin
# quotes the same names, which tools/parity/formula_cross.py checks.

# The numbers of a result, without the names of its effects.
bare <- function(x) lapply(unclass(x), function(v) if (is.list(v)) v else unname(v))

test_that("model_formula() quotes the names that are not syntactic, and only those", {
  one <- function(n) {
    s <- named_spec()
    s$predictors[[1]]$name <- n
    s$random <- NULL
    s$fixed$coefficients <- stats::setNames(list(1), n)
    deparse(model_formula(s))
  }
  for (n in c("freq", "a.b", "a_b", ".a", "T", "x2"))
    expect_identical(one(n), paste(".y ~", n), info = n)
  for (n in c("I(x^2)", "log-freq", "word freq", "2nd", ".2way", "_a", "if", "TRUE", "NA", "Inf"))
    expect_identical(one(n), sprintf(".y ~ `%s`", n), info = n)
  # A backtick or a backslash within the name is escaped, as the parser needs it.
  expect_identical(one("scale(`log-freq`)"), ".y ~ `scale(\\`log-freq\\`)`")
  expect_identical(one("a\\b"), ".y ~ `a\\\\b`")
})

test_that("every part of the formula is quoted, under each structure", {
  s <- named_spec("cond2-1", "log-freq", "test site")
  text <- function(...) paste(deparse(model_formula(s, ...), width.cutoff = 500L), collapse = " ")
  fixed <- ".y ~ `cond2-1` + `log-freq` + `cond2-1_log-freq` + "
  expect_identical(text(), paste0(fixed, "(1 + `cond2-1` | subject) + (1 | item) + ",
                                  "(1 | `test site`)"))
  expect_identical(text("zcp"), paste0(fixed, "(1 + `cond2-1` || subject) + (1 | item) + ",
                                       "(1 | `test site`)"))
  expect_identical(text("intercepts"), paste0(fixed, "(1 | subject) + (1 | item) + ",
                                              "(1 | `test site`)"))
  # A specification whose names are all syntactic keeps the formula it had.
  s <- named_spec()
  expect_identical(text(), paste(".y ~ cond + freq + cond_freq + (1 + cond | subject) +",
                                 "(1 | item) + (1 | site)"))
})

test_that("a name with letters beyond ASCII stays as it is, and a name with other signs is quoted", {
  skip_if_not(isTRUE(l10n_info()[["UTF-8"]]), "the session's encoding is not UTF-8")
  s <- named_spec("condici\u00f3n", "x\u00b2")
  expect_identical(deparse(model_formula(s, "intercepts"), width.cutoff = 500L)[1],
                   paste0(".y ~ condici\u00f3n + `x\u00b2` + `condici\u00f3n_x\u00b2` + ",
                          "(1 | subject) + (1 | item) + (1 | site)"))
})

test_that("a column named like a term of a formula is read, not computed again", {
  # Power for 'I(x^2)' was the alpha level, since lmer() and lm() squared x in place of reading the
  # simulated column.
  skip_if_not_installed("lme4")
  skip_if_not_installed("lmerTest")
  s <- list(spec_version = "0.3", name = "square", seed = 5,
            units = list(subject = list(n = 12L), item = list(n = 8L)),
            predictors = list(list(name = "x", varies_by = "observation"),
                              list(name = "I(x^2)", varies_by = "observation", mean = 1, sd = 1.4)),
            fixed = list(intercept = 0, coefficients = list(x = 0.3, "I(x^2)" = 0.8)),
            random = list(subject = list(intercept_sd = 0.3)),
            response = list(family = "gaussian", name = "y", sigma = 1))
  mixed <- power_mixed(s, n_sims = 4)
  expect_identical(mixed$power[["I(x^2)"]], 1)
  expect_equal(mixed$mean_estimate[["I(x^2)"]], 0.8, tolerance = 0.2)
  s$random <- NULL
  flat <- power_mixed(s, n_sims = 4)
  expect_identical(flat$fitter, "stats::lm, t")
  expect_identical(flat$power[["I(x^2)"]], 1)
  expect_equal(flat$mean_estimate[["I(x^2)"]], 0.8, tolerance = 0.2)
  s$response <- list(family = "bernoulli", name = "y")
  logit <- power_mixed(s, n_sims = 4)
  expect_identical(logit$fitter, "stats::glm (binomial), Wald z")
  expect_identical(logit$power[["I(x^2)"]], 1)
})

test_that("the results do not depend on whether the names are syntactic", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("lmerTest")
  odd <- named_spec("cond2-1", "log freq", "test site")
  plain <- named_spec()
  # The single coefficients, a ladder, a one-sided test, the joint test of a set and the intervals.
  expect_no_warning(r <- power_mixed(odd, n_sims = 3))
  expect_named(r$power, c("cond2-1", "log freq", "cond2-1_log freq"))
  expect_false(anyNA(r$power))
  expect_identical(bare(r), bare(power_mixed(plain, n_sims = 3)))
  ladder <- c("maximal", "zcp", "intercepts")
  expect_identical(
    bare(power_mixed(odd, focal = c("log freq" = 0.3), formula = ladder, alternative = "greater",
                     n_sims = 3)),
    bare(power_mixed(plain, focal = c(freq = 0.3), formula = ladder, alternative = "greater",
                     n_sims = 3)))
  joint <- power_mixed(odd, focal = list(both = c("cond2-1", "cond2-1_log freq")), n_sims = 3)
  expect_false(is.na(joint$power[["both"]]))
  expect_identical(joint$power,
                   power_mixed(plain, focal = list(both = c("cond", "cond_freq")), n_sims = 3)$power)
  expect_identical(precision_design(odd, n_sims = 3)[-1], precision_design(plain, n_sims = 3)[-1])
})

test_that("a joint test finds quoted coefficients in lm() and glm() fits", {
  skip_if_not_installed("lme4")
  set.seed(3)
  d <- data.frame(x = rnorm(60), z = rnorm(60))
  d$y <- 0.4 * d$x + rnorm(60)
  d$hit <- rbinom(60, 1, 0.5)
  names(d)[1:2] <- c("log-x", "z z")
  set <- c("log-x", "z z")
  fit <- stats::lm(y ~ `log-x` + `z z`, d)
  expect_equal(pilotr:::.joint_test(fit, set)$statistic, summary(fit)$fstatistic[["value"]])
  # A name written as the fit writes it, with its backticks, goes on being found.
  expect_identical(pilotr:::.joint_test(fit, set), pilotr:::.joint_test(fit, c("`log-x`", "`z z`")))
  fit <- stats::glm(hit ~ `log-x` + `z z`, d, family = stats::binomial())
  expect_false(is.na(pilotr:::.joint_test(fit, set)$p))
})

test_that("a formula the user writes accepts a focal name with or without its backticks", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("lmerTest")
  s <- named_spec("cond", "log-freq")
  f <- .y ~ cond * `log-freq` + (1 | subject)
  estimate <- function(focal) unname(power_mixed(s, focal, formula = f, n_sims = 2)$mean_estimate)
  expect_identical(estimate("log-freq"), estimate("`log-freq`"))
  expect_false(is.na(estimate("cond:`log-freq`")))
})

test_that("a focal name the model lacks is reported beside the names the specification uses", {
  # The Python twin raises the same words.
  skip_if_not_installed("lme4")
  skip_if_not_installed("lmerTest")
  s <- named_spec("cond", "log-freq")
  s$fixed$coefficients <- s$fixed$coefficients[1:2]
  expect_warning(power_mixed(s, focal = "nope", n_sims = 1),
                 "the fitted coefficients are '(Intercept)', 'cond', 'log-freq'", fixed = TRUE)
  expect_warning(power_mixed(s, focal = list(both = c("log-freq", "nope")), n_sims = 1),
                 paste("since the fitted model lacks 'nope', so its results are empty by",
                       "construction. The fitted coefficients are '(Intercept)', 'cond', 'log-freq'."),
                 fixed = TRUE)
})
