# Tests for spec_from_model(), which reads a design specification off a fitted lmer. The
# round-trip is the property that matters: a specification simulated, fitted and read back
# has to land on the same design, with estimates near the generating values, because the
# whole point of the function is that the recovered specification can be scaled up and
# trusted to describe the pilot it came from. Kept modest: two small fits, no replicates.

# A small crossed design with a within factor, a between factor and random slopes, and the
# maximal fit of its own modelling data. `grp` is the true effect of the between factor, and
# `lmer` the fitter, lme4's or lmerTest's.
sfm_fit <- function(grp = 0.1, lmer = lme4::lmer) {
  spec <- build_spec(list(name = "pilot", seed = 42, design_kind = "within",
                          include_items = TRUE, n_subject = 30, n_item = 20,
                          factor_name = "cond", lev1 = "a", lev2 = "b",
                          intercept = 6, effect = 0.05,
                          subj_int_sd = 0.12, subj_slope_sd = 0.04, subj_corr = 0.2,
                          item_int_sd = 0.08, item_slope_sd = 0, item_corr = 0,
                          family = "gaussian", resp_name = "", sigma = 0.3))
  spec$factors[[2]] <- list(name = "grp", levels = c("x", "y"),
                            contrasts = list(grp = c(-0.5, 0.5)), between = "subject")
  spec$fixed$coefficients$grp <- grp
  d <- simulate_design(spec)
  list(spec = spec,
       fit = lmer(model_formula(spec), data = model_data(spec, d)))
}

test_that("spec_from_model round-trips units, placement and estimates from a pilot fit", {
  skip_if_not_installed("lme4")
  f <- sfm_fit()
  rec <- suppressMessages(spec_from_model(f$fit, n_subject = 60, n_item = 40))

  # The requested sizes land in the units; without them the fit's own level counts do.
  expect_identical(rec$units$subject$n, 60L)
  expect_identical(rec$units$item$n, 40L)
  asis <- suppressMessages(spec_from_model(f$fit))
  expect_identical(asis$units$subject$n, 30L)
  expect_identical(asis$units$item$n, 20L)

  # Placement: the within factor's contrast column ("effect", build_spec's key) varies
  # inside both units, the between factor's is constant within subjects. Both come back
  # as two-valued numeric columns.
  fac_of <- function(s, contrast) {
    hit <- Filter(function(fc) identical(names(fc$contrasts), contrast), s$factors)
    expect_length(hit, 1L)
    hit[[1]]
  }
  expect_setequal(fac_of(rec, "effect")$vary_within, c("subject", "item"))
  expect_identical(fac_of(rec, "grp")$between, "subject")
  expect_identical(attr(rec, "column_kinds")[["effect"]], "factor")
  expect_identical(attr(rec, "column_kinds")[["grp"]], "factor")

  # The estimates sit near the generating values. The tolerances are wide because one
  # 30-by-20 pilot estimates a variance component with few effective observations, but
  # they still separate the right reading from a wrong field or a wrong scale.
  expect_identical(rec$response$family, "gaussian")
  expect_equal(rec$response$sigma, 0.3, tolerance = 0.1)
  expect_equal(rec$fixed$intercept, 6, tolerance = 0.02)
  expect_equal(rec$fixed$coefficients$effect, 0.05, tolerance = 0.6)
  expect_equal(rec$fixed$coefficients$grp, 0.1, tolerance = 0.6)
  expect_equal(rec$random$subject$intercept_sd, 0.12, tolerance = 0.5)
  expect_equal(rec$random$item$intercept_sd, 0.08, tolerance = 0.5)
  expect_equal(rec$random$subject$slopes$effect, 0.04, tolerance = 0.8)

  # The recovered specification is itself usable: validated on return, simulable now.
  d2 <- simulate_design(rec)
  expect_identical(nrow(d2), 60L * 40L * 2L)   # subjects x items x within-factor levels
})

# The messages a call raises, muffled and without message()'s closing newline, together with the
# call's value.
sfm_said <- function(expr) {
  said <- character(0)
  value <- withCallingHandlers(expr, message = function(m) {
    said <<- c(said, sub("\n$", "", conditionMessage(m)))
    invokeRestart("muffleMessage")
  })
  list(value = value, said = said)
}

# The fit's estimates and standard errors, keyed by term.
sfm_estimates <- function(fit) {
  list(est = lme4::fixef(fit), se = sqrt(diag(as.matrix(stats::vcov(fit)))))
}

test_that("spec_from_model says which fixed effects it took from the pilot, and keeps them", {
  skip_if_not_installed("lme4")
  f <- sfm_fit()
  e <- sfm_estimates(f$fit)
  out <- sfm_said(spec_from_model(f$fit))
  rec <- out$value

  # The default is unchanged: the coefficients are the pilot's point estimates, as they were.
  expect_identical(rec$fixed$coefficients, list(effect = e$est[["effect"]], grp = e$est[["grp"]]))
  expect_identical(attr(rec, "effects"),
                   list(method = "estimate", level = NA_real_, sesoi = character(0)))
  expect_identical(suppressMessages(spec_from_model(f$fit, effects = "estimate")), rec)

  # One message lists them with their values and recommends a SESOI or a safeguard value.
  said <- grep("as the pilot estimated them", out$said, value = TRUE, fixed = TRUE)
  expect_length(said, 1L)
  expect_match(said, sprintf("took 'effect' = %s and 'grp' = %s from the fit",
                             format(e$est[["effect"]], digits = 3),
                             format(e$est[["grp"]], digits = 3)), fixed = TRUE)
  expect_match(said, "smallest effect size of interest with `sesoi`", fixed = TRUE)
  expect_match(said, "effects = \"safeguard\"", fixed = TRUE)
})

test_that("effects = 'safeguard' takes the bound of each 60% interval nearer zero", {
  skip_if_not_installed("lme4")
  f <- sfm_fit()
  e <- sfm_estimates(f$fit)
  out <- sfm_said(spec_from_model(f$fit, effects = "safeguard"))
  rec <- out$value

  # Both estimates are positive, so the bound nearer zero is the lower one, est - qnorm(0.8) se.
  for (k in c("effect", "grp")) {
    v <- rec$fixed$coefficients[[k]]
    expect_gt(v, 0)
    expect_lt(v, e$est[[k]])
    expect_equal(v, e$est[[k]] - stats::qnorm(0.8) * e$se[[k]], tolerance = 1e-12)
  }
  expect_identical(attr(rec, "effects"),
                   list(method = "safeguard", level = 0.6, sesoi = character(0)))
  said <- grep("safeguard values", out$said, value = TRUE, fixed = TRUE)
  expect_length(said, 1L)
  expect_match(said, sprintf("took 'effect' = %s and 'grp' = %s from the fit as safeguard values",
                             format(rec$fixed$coefficients$effect, digits = 3),
                             format(rec$fixed$coefficients$grp, digits = 3)), fixed = TRUE)
  expect_match(said, "60% interval, computed with the normal distribution", fixed = TRUE)
  expect_false(grepl("tends to be underpowered", said, fixed = TRUE))

  # Nothing else changes: the intercept, the variance components and the design are the fit's.
  asis <- suppressMessages(spec_from_model(f$fit))
  rec$fixed$coefficients <- asis$fixed$coefficients
  attr(rec, "effects") <- attr(asis, "effects") <- NULL
  expect_identical(rec, asis)
  # The level can be changed. At 70%, both bounds move further from the estimates and stay above
  # zero, grp's by about a third of its standard error.
  wide <- suppressMessages(spec_from_model(f$fit, effects = "safeguard", safeguard_level = 0.7))
  for (k in c("effect", "grp"))
    expect_equal(wide$fixed$coefficients[[k]],
                 e$est[[k]] - stats::qnorm(0.85) * e$se[[k]], tolerance = 1e-12)
  expect_identical(attr(wide, "effects")$level, 0.7)
})

test_that("the safeguard value of a negative effect is its upper bound", {
  skip_if_not_installed("lme4")
  f <- sfm_fit(grp = -0.2)
  e <- sfm_estimates(f$fit)
  v <- suppressMessages(spec_from_model(f$fit, effects = "safeguard"))$fixed$coefficients$grp
  expect_lt(e$est[["grp"]], v)
  expect_lt(v, 0)
  expect_equal(v, e$est[["grp"]] + stats::qnorm(0.8) * e$se[["grp"]], tolerance = 1e-12)
})

test_that("a lmerTest fit takes its safeguard values from Satterthwaite's t", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("lmerTest")
  fit <- sfm_fit(lmer = lmerTest::lmer)$fit
  expect_s4_class(fit, "lmerModLmerTest")
  co <- summary(fit)$coefficients
  out <- sfm_said(spec_from_model(fit, effects = "safeguard"))
  for (k in c("effect", "grp"))
    expect_equal(out$value$fixed$coefficients[[k]],
                 co[k, "Estimate"] - stats::qt(0.8, co[k, "df"]) * co[k, "Std. Error"],
                 tolerance = 1e-12)
  expect_match(grep("safeguard values", out$said, value = TRUE, fixed = TRUE),
               "computed with the t distribution with Satterthwaite's degrees of freedom",
               fixed = TRUE)
})

test_that("a lmerTest fit without Satterthwaite's degrees of freedom takes the normal quantile", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("lmerTest")
  fit <- sfm_fit(lmer = lmerTest::lmer)$fit
  # lmerTest computes the degrees of freedom from the covariance of the variance parameters that
  # it keeps in the fit. Blanking that matrix leaves summary() reporting them as NA.
  skip_if_not(methods::.hasSlot(fit, "vcov_varpar"), "this lmerTest keeps no vcov_varpar slot")
  fit@vcov_varpar[] <- NA_real_
  e <- sfm_estimates(fit)
  out <- sfm_said(spec_from_model(fit, effects = "safeguard"))
  for (k in c("effect", "grp"))
    expect_equal(out$value$fixed$coefficients[[k]],
                 e$est[[k]] - stats::qnorm(0.8) * e$se[[k]], tolerance = 1e-12)
  expect_match(grep("safeguard values", out$said, value = TRUE, fixed = TRUE),
               "computed with the normal distribution", fixed = TRUE)
})

test_that("an effect whose 60% interval includes zero stops the safeguard, pointing to sesoi", {
  skip_if_not_installed("lme4")
  # With a true effect of 0.05, this pilot estimates grp at about 0.003 with a standard error of
  # about 0.039, so its 60% interval holds zero and the pilot leaves even the sign open. A value of
  # zero would plan a study of no effect at all, so the call stops.
  f <- sfm_fit(grp = 0.05)
  err <- tryCatch(suppressMessages(spec_from_model(f$fit, effects = "safeguard")),
                  error = identity)
  expect_s3_class(err, "error")
  msg <- conditionMessage(err)
  expect_match(msg, "cannot give 'grp' a safeguard value: its 60% interval, from ", fixed = TRUE)
  expect_match(msg, "includes zero", fixed = TRUE)
  expect_match(msg, "sesoi = c(grp = ...)", fixed = TRUE)
  expect_false(grepl("'effect'", msg, fixed = TRUE))

  # A smallest effect size of interest for grp lets the safeguard go ahead for the other effect.
  out <- sfm_said(spec_from_model(f$fit, effects = "safeguard", sesoi = c(grp = 0.04)))
  rec <- out$value
  expect_identical(rec$fixed$coefficients$grp, 0.04)
  e <- sfm_estimates(f$fit)
  expect_equal(rec$fixed$coefficients$effect,
               e$est[["effect"]] - stats::qnorm(0.8) * e$se[["effect"]], tolerance = 1e-12)
  expect_identical(attr(rec, "effects"), list(method = "safeguard", level = 0.6, sesoi = "grp"))
  expect_true(any(grepl("set 'grp' = 0.04 from `sesoi` and took 'effect' = ", out$said,
                        fixed = TRUE)))
})

test_that("sesoi sets the effects it names and leaves the others as estimated", {
  skip_if_not_installed("lme4")
  f <- sfm_fit()
  e <- sfm_estimates(f$fit)
  out <- sfm_said(spec_from_model(f$fit, sesoi = c(grp = 0.03)))
  rec <- out$value
  expect_identical(rec$fixed$coefficients, list(effect = e$est[["effect"]], grp = 0.03))
  expect_identical(attr(rec, "effects"), list(method = "estimate", level = NA_real_, sesoi = "grp"))
  said <- grep("from `sesoi`", out$said, value = TRUE, fixed = TRUE)
  expect_length(said, 1L)
  expect_match(said, sprintf(paste0("set 'grp' = 0.03 from `sesoi` and took 'effect' = %s from ",
                                    "the fit, as the pilot estimated it."),
                             format(e$est[["effect"]], digits = 3)), fixed = TRUE)
  # With every effect named, nothing is left to take from the fit, and nothing to recommend.
  out <- sfm_said(spec_from_model(f$fit, sesoi = c(grp = 0.03, effect = 0.02)))
  expect_identical(out$value$fixed$coefficients, list(effect = 0.02, grp = 0.03))
  said <- grep("from `sesoi`", out$said, value = TRUE, fixed = TRUE)
  expect_identical(said, "spec_from_model() set 'effect' = 0.02 and 'grp' = 0.03 from `sesoi`.")
})

test_that("spec_from_model refuses an unknown sesoi name and malformed effect arguments", {
  skip_if_not_installed("lme4")
  f <- sfm_fit()
  # The names are checked once the fit's terms have their keys, after the messages about how the
  # columns were read.
  expect_error(suppressMessages(spec_from_model(f$fit, sesoi = c(cond = 0.03))),
               paste0("`sesoi` names 'cond', which is not a coefficient of the returned ",
                      "specification. Its coefficients are 'effect' and 'grp'."), fixed = TRUE)
  # The intercept is a location, which a specification keeps out of its coefficients.
  expect_error(suppressMessages(spec_from_model(f$fit, sesoi = c(intercept = 6, cond = 0.03))),
               "`sesoi` names 'intercept' and 'cond', which are not coefficients", fixed = TRUE)
  for (bad in list(0.03, c(grp = NA), c(grp = Inf), list(grp = 0.03), c(grp = "0.03"),
                   c(0.1, grp = 0.03), c(grp = 0.03, grp = 0.05), numeric(0)))
    expect_error(spec_from_model(f$fit, sesoi = bad), "`sesoi` must be NULL or", fixed = TRUE)
  for (bad in list(0, 1, -0.5, 1.5, NA_real_, "0.6", c(0.6, 0.8)))
    expect_error(spec_from_model(f$fit, effects = "safeguard", safeguard_level = bad),
                 "`safeguard_level` must be a single number greater than 0 and less than 1",
                 fixed = TRUE)
  # No option sets the effects to zero, since design_conditions() builds that null design for a
  # sweep.
  expect_error(spec_from_model(f$fit, effects = "zero"), "should be one of")
})

test_that("spec_from_model re-keys a product column to its interaction", {
  skip_if_not_installed("lme4")
  spec <- load_spec(pilotr_example("reading_time_continuous"))
  spec$units$subject$n <- 24
  spec$units$item$n <- 16
  d <- simulate_design(spec)
  fit <- lme4::lmer(model_formula(spec), data = model_data(spec, d))
  rec <- suppressMessages(spec_from_model(fit, family = "lognormal"))

  # model_data() wrote the interaction "SyntaxPC:age" as the product column "SyntaxPC_age";
  # reading it back as an independent predictor would add a term the design never had.
  keys <- names(rec$fixed$coefficients)
  expect_true("SyntaxPC:age" %in% keys)
  expect_false("SyntaxPC_age" %in% keys)
  expect_false("SyntaxPC_age" %in% names(attr(rec, "column_kinds")))

  # The continuous predictors keep their unit of variation.
  vb <- vapply(rec$predictors, function(p) p$varies_by, character(1))
  names(vb) <- vapply(rec$predictors, function(p) p$name, character(1))
  expect_identical(unname(vb[c("SyntaxPC", "age")]), c("item", "subject"))
  expect_identical(attr(rec, "column_kinds")[["age"]], "predictor")
  expect_identical(rec$response$family, "lognormal")

  # `sesoi` is keyed as the returned specification is, so the interaction is "SyntaxPC:age", and
  # the product column's name is refused.
  set <- suppressMessages(spec_from_model(fit, family = "lognormal",
                                          sesoi = c("SyntaxPC:age" = 0.01)))
  expect_identical(set$fixed$coefficients[["SyntaxPC:age"]], 0.01)
  expect_error(suppressMessages(
    spec_from_model(fit, family = "lognormal", sesoi = c(SyntaxPC_age = 0.01))),
    "`sesoi` names 'SyntaxPC_age', which is not a coefficient", fixed = TRUE)
})

test_that("the sesoi example in a refusal quotes a key that is not a syntactic name", {
  expect_identical(.sesoi_example(c("grp", "SyntaxPC:age")),
                   "sesoi = c(grp = ..., `SyntaxPC:age` = ...)")
})

test_that("spec_from_model combines factors between one unit into one factor of cells", {
  skip_if_not_installed("lme4")
  # A balanced 2 x 2 between-subjects pilot, 10 subjects per cell, simulated from the encoding
  # that keeps every cell. Read back as two factors between subjects, it used to give cells of
  # 40, 0, 0 and 40 at 80 subjects, and a refit that dropped B and the interaction.
  pilot <- list(name = "pilot", seed = 11,
                units = list(subject = list(n = 40), item = list(n = 6)),
                factors = list(list(name = "cell", levels = c("a1.b1", "a1.b2", "a2.b1", "a2.b2"),
                                    contrasts = list(a = c(-0.5, -0.5, 0.5, 0.5),
                                                     b = c(-0.5, 0.5, -0.5, 0.5)),
                                    between = "subject")),
                fixed = list(intercept = 10, coefficients = list(a = 0.5, b = 0.3, "a:b" = 0.2)),
                random = list(subject = list(intercept_sd = 1), item = list(intercept_sd = 0.5)),
                response = list(family = "gaussian", name = "y", sigma = 1))
  d <- simulate_design(pilot)
  d$A <- factor(substr(d$cell, 1, 2))
  d$B <- factor(substr(d$cell, 4, 5))
  fit <- lme4::lmer(y ~ A * B + (1 | subject) + (1 | item), data = d)

  said <- character(0)
  keep <- function(m) { said <<- c(said, conditionMessage(m)); invokeRestart("muffleMessage") }
  rec <- withCallingHandlers(spec_from_model(fit, n_subject = 80), message = keep)
  # The message gives the reason that holds from specification version 0.4, which allocates two
  # between factors jointly: the factor of cells keeps the specification readable by releases
  # that read only 0.3. It used to say that the factors would otherwise confound their effects.
  expect_true(any(grepl(paste0(
    "spec_from_model() combined the factors 'A' and 'B', both constant within subject, into one ",
    "factor 'A_B' whose levels are their cells. It allocates the subjects as the separate factors ",
    "would under specification version 0.4, and releases that read only version 0.3 read it too."),
    said, fixed = TRUE)))

  # One factor of cells, the first-listed factor varying slowest, carrying both factors' fitted
  # contrast columns, so that every coefficient key the fit produced still names a column.
  expect_length(rec$factors, 1L)
  f <- rec$factors[[1]]
  expect_identical(f$name, "A_B")
  expect_identical(f$between, "subject")
  expect_identical(f$levels, c("a1.b1", "a1.b2", "a2.b1", "a2.b2"))
  expect_identical(f$contrasts, list(Aa2 = c(0, 0, 1, 1), Bb2 = c(0, 1, 0, 1)))
  expect_setequal(names(rec$fixed$coefficients), c("Aa2", "Bb2", "Aa2:Bb2"))
  # Every release that reads version 0.3 reads a factor of cells, so the specification declares
  # 0.3, where two factors between subjects would have needed 0.4.
  expect_identical(names(rec)[1], "spec_version")
  expect_identical(rec$spec_version, "0.3")

  d2 <- simulate_design(rec)
  expect_identical(as.vector(table(d2$A_B[!duplicated(d2$subject)])), rep(20L, 4))
  said <- character(0)
  refit <- withCallingHandlers(lme4::lmer(model_formula(rec), data = model_data(rec, d2)),
                               message = keep)
  expect_false(any(grepl("rank deficient", said, fixed = TRUE)))
  fe <- lme4::fixef(refit)
  expect_identical(names(fe), c("(Intercept)", "Aa2", "Bb2", "Aa2_Bb2"))
  expect_false(anyNA(fe))
})

test_that("factors between items combine too, keeping each cell's contrasts and a free name", {
  facs <- list(
    list(name = "A", levels = c("a1", "a2"), contrasts = list(Aa2 = c(0, 1)), between = "item"),
    list(name = "cond", levels = c("x", "y"), contrasts = list(cond = c(-0.5, 0.5)),
         vary_within = c("subject", "item")),
    list(name = "B", levels = c("b1", "b2", "b3"),
         contrasts = list(Bb2 = c(0, 1, 0), Bb3 = c(0, 0, 1)), between = "item"))
  expect_message(out <- .combine_between(facs, used = c("A", "B", "cond", "A_B")),
                 paste0("combined the factors 'A' and 'B', both constant within item, into one ",
                        "factor 'A_B_' whose levels are their cells. It allocates the items as ",
                        "the separate factors would"), fixed = TRUE)
  # The combined factor takes the first component's place, and the within factor is untouched.
  expect_identical(vapply(out, function(f) f$name, character(1)), c("A_B_", "cond"))
  expect_identical(out[[2]], facs[[2]])
  f <- out[[1]]
  expect_identical(f$between, "item")
  expect_identical(f$levels, c("a1.b1", "a1.b2", "a1.b3", "a2.b1", "a2.b2", "a2.b3"))
  expect_identical(f$contrasts, list(Aa2 = c(0, 0, 0, 1, 1, 1), Bb2 = c(0, 1, 0, 0, 1, 0),
                                     Bb3 = c(0, 0, 1, 0, 0, 1)))
})

# A pilot of `n` subjects in `k` sites, four trials each, whose subjects take the levels that `level`
# gives them, as numbers from 1, given their number within the site and the number of the site.
sfm_sites <- function(level, n = 48, k = 4) {
  set.seed(21)
  d <- expand.grid(trial = 1:4, subject = seq_len(n))
  d$site <- (d$subject - 1) %/% (n / k) + 1
  at <- level((d$subject - 1) %% (n / k) + 1, d$site)
  d$group <- factor(letters[at])
  d$num <- at - 1.5
  d$y <- stats::rnorm(k, 0, 0.6)[d$site] + stats::rnorm(n, 0, 0.5)[d$subject] +
    0.5 * (at == 2) + stats::rnorm(4 * n)
  d
}

# The specification read off `formula` fitted to `d`, with the messages and warnings of the call and,
# as `held`, the number of units that each group of `by` holds at each combination of the contrasts.
sfm_nested <- function(formula, d, by = "site", ...) {
  fit <- suppressWarnings(suppressMessages(lme4::lmer(formula, d)))
  warned <- capture_warnings(out <- sfm_said(spec_from_model(fit, ...)))
  sim <- model_data(out$value, simulate_design(out$value))
  sim <- sim[!duplicated(sim[[out$value$random[[by]]$over]]), ]
  contrasts <- unlist(lapply(out$value$factors, function(f) names(f$contrasts)))
  held <- unclass(table(sim[[by]], interaction(sim[contrasts], drop = TRUE)))
  list(rec = out$value, said = out$said, warned = warned,
       held = matrix(held, nrow(held)))
}

test_that("a factor that the pilot varied inside each site comes back nested in the sites", {
  skip_if_not_installed("lme4")
  # Half of each site's subjects are in each group. The factor and the sites were both allocated in
  # blocks, so that sites 1 and 2 held one group and sites 3 and 4 the other, without a word.
  d <- sfm_sites(function(i, site) 1 + (i > 6))
  for (f in list(y ~ group + (1 | site/subject), y ~ group + (1 | site) + (1 | subject),
                 y ~ num + (1 + num | site) + (1 | subject))) {
    out <- sfm_nested(f, d)
    expect_identical(out$warned, character(0))
    expect_identical(out$held, matrix(6L, 4, 2))
    expect_length(out$rec$factors, 1L)
    expect_identical(out$rec$factors[[1]]$between, "subject")
  }
  expect_identical(names(out$rec$random$site$slopes), "num")
  # The groups vary slowest, and the contrast repeats under the name that keys its coefficient.
  out <- sfm_nested(y ~ group + (1 | site/subject), d, sesoi = c(groupb = 0.4))
  expect_identical(out$rec$factors[[1]]$levels, paste0("site", rep(1:4, each = 2), c(".a", ".b")))
  expect_identical(out$rec$factors[[1]]$contrasts, list(groupb = rep(c(0, 1), 4)))
  expect_identical(out$rec$fixed$coefficients, list(groupb = 0.4))
  expect_true(any(out$said == paste0(
    "spec_from_model() nested the levels of 'group' in the groups of 'site', since every group of ",
    "the pilot holds every level. The factor has 8 levels, 2 for each of the 4 groups, which gives ",
    "every group all of the pilot's levels. The levels go with that number of groups, so a change ",
    "to random$site$n needs them written again (see the last of the worked encodings in SPEC.md).")))
  # A number of subjects that is not a multiple of the levels keeps both groups at every site.
  for (n in c(8, 30, 101)) {
    held <- sfm_nested(y ~ group + (1 | site/subject), d, n_subject = n)$held
    expect_identical(sum(held), as.integer(n))
    expect_lte(max(held) - min(held), 1L)
  }
  # Three groups at each of two sites, and as many labels of two digits as twelve sites need.
  three <- sfm_nested(y ~ group + (1 | site/subject), sfm_sites(function(i, site) 1 + i %% 3, k = 2))
  expect_identical(three$held, matrix(8L, 2, 3))
  twelve <- sfm_nested(y ~ group + (1 | site/subject), sfm_sites(function(i, site) 1 + i %% 2, k = 12))
  expect_identical(twelve$rec$factors[[1]]$levels[c(1, 24)], c("site01.a", "site12.b"))
  # Shares of two to one are near enough to equal ones.
  uneven <- sfm_nested(y ~ group + (1 | site/subject), sfm_sites(function(i, site) 1 + (i > 8)))
  expect_identical(uneven$warned, character(0))
  expect_identical(uneven$held, matrix(6L, 4, 2))
})

test_that("item sets that hold an item of each condition keep both in every set", {
  skip_if_not_installed("lme4")
  set.seed(22)
  d <- expand.grid(item = 1:24, subject = 1:12)
  d$set <- (d$item - 1) %/% 2 + 1
  d$rel <- factor(ifelse(d$item %% 2 == 1, "rel", "unr"))
  d$y <- stats::rnorm(12)[d$set] + stats::rnorm(24)[d$item] + stats::rnorm(12)[d$subject] +
    stats::rnorm(288)
  # Sets 1 to 6 came back with related items only and sets 7 to 12 with unrelated ones.
  for (f in list(y ~ rel + (1 | subject) + (1 | set/item),
                 y ~ rel + (1 | subject) + (1 | set) + (1 | item))) {
    out <- sfm_nested(f, d, by = "set")
    expect_identical(out$warned, character(0))
    expect_identical(out$rec$factors[[1]]$between, "item")
    expect_identical(out$held, matrix(1L, 12, 2))
  }
  expect_identical(sfm_nested(f, d, by = "set", n_item = 48)$held, matrix(2L, 12, 2))
  # Half as many items cannot give each of the twelve sets both conditions.
  few <- sfm_nested(f, d, by = "set", n_item = 12)
  expect_match(few$warned, "but here 12 items are too few for 2 levels in each of 12 groups",
               fixed = TRUE)
  expect_identical(few$rec$factors[[1]]$levels, c("rel", "unr"))
})

test_that("the cells of two factors between subjects nest in the sites too", {
  skip_if_not_installed("lme4")
  d <- sfm_sites(function(i, site) 1 + i %% 2)
  d$A <- d$group
  d$B <- factor(c("x", "y")[1 + ((d$subject - 1) %/% 2) %% 2])
  out <- sfm_nested(y ~ A * B + (1 | site) + (1 | subject), d)
  expect_identical(out$warned, character(0))
  expect_length(out$rec$factors, 1L)
  expect_identical(out$rec$factors[[1]]$levels[1:5],
                   c("site1.a.x", "site1.a.y", "site1.b.x", "site1.b.y", "site2.a.x"))
  expect_identical(out$rec$factors[[1]]$contrasts,
                   list(Ab = rep(c(0, 0, 1, 1), 4), By = rep(c(0, 1), 8)))
  expect_identical(out$held, matrix(3L, 4, 4))
})

test_that("a pilot that assigned whole sites to a condition comes back as it did", {
  skip_if_not_installed("lme4")
  whole <- sfm_nested(y ~ group + (1 | site/subject), sfm_sites(function(i, site) 1 + site %% 2))
  expect_identical(whole$warned, character(0))
  expect_false(any(grepl("nested", whole$said, fixed = TRUE)))
  expect_identical(whole$rec$factors, list(list(
    name = "group", levels = c("a", "b"), contrasts = list(groupb = c(0, 1)), between = "subject")))
  expect_identical(whole$held, cbind(c(12L, 12L, 0L, 0L), c(0L, 0L, 12L, 12L)))
  # Levels that each belong to one site, two to a site, are allocated so by the blocks as well.
  own <- sfm_nested(y ~ group + (1 | site/subject),
                    sfm_sites(function(i, site) 2 * site - i %% 2))
  expect_identical(own$warned, character(0))
  expect_identical(own$rec$factors[[1]]$levels, letters[1:8])
  expect_identical(rowSums(own$held > 0), rep(2, 4))
})

test_that("a pilot that was itself allocated in blocks draws no warning about its sites", {
  skip_if_not_installed("lme4")
  # Five sites hold two groups in blocks as 10, 10, 5 and 5, 10 and 10, which is what the
  # specification allocates, so its power is that of the pilot. The order of the sites and a share of
  # six to four in the third do not matter. The third site held one group and one subject more here.
  f <- y ~ group + (1 | site/subject)
  blocks <- matrix(c(10L, 10L, 5L, 0L, 0L, 0L, 0L, 5L, 10L, 10L), 5)
  for (first in c(25, 26)) {
    d <- sfm_sites(function(i, site) 1 + ((site - 1) * 10 + i > first), n = 50, k = 5)
    d$site <- c(3, 5, 1, 2, 4)[d$site]
    out <- sfm_nested(f, d)
    expect_identical(out$warned, character(0))
    expect_identical(out$held, blocks)
  }
  nine <- sfm_sites(function(i, site) 1 + ((site - 1) * 10 + i > 29), n = 50, k = 5)
  expect_match(sfm_nested(f, nine)$warned, "some groups of 'site' lack some of the levels", fixed = TRUE)
  # Six levels in blocks over four sites, and three regions of six sites that each hold one group.
  six <- sfm_nested(f, sfm_sites(function(i, site) 1 + ((site - 1) * 12 + i - 1) %/% 8))
  expect_identical(six$warned, character(0))
  expect_identical(six$rec$factors[[1]]$levels, letters[1:6])
  d <- sfm_sites(function(i, site) 1 + (site > 3), k = 6)
  d$region <- (d$site + 1) %/% 2
  expect_identical(sfm_nested(y ~ group + (1 | region) + (1 | site) + (1 | subject), d)$warned,
                   character(0))
})

test_that("spec_from_model warns when whole sites cannot be shared out among the conditions", {
  skip_if_not_installed("lme4")
  # Three sites had one condition and two the other. The blocks put both into the third site, whose
  # subjects are then compared without the differences between sites.
  five <- sfm_nested(y ~ group + (1 | site/subject),
                     sfm_sites(function(i, site) 1 + site %% 2, n = 50, k = 5))
  expect_identical(five$warned, paste0(
    "spec_from_model(): in the pilot, each group of 'site' held one level of 'group', but the ",
    "returned specification assigns the subjects to both in blocks, and 5 groups cannot be shared ",
    "out equally among 2 levels. At least one group therefore holds more than one level. The ",
    "comparison inside it is free of the differences between the groups, so the power computed from ",
    "the specification is too high for a design that assigns whole groups to a level. To plan such a ",
    "design, set random$site$n to a multiple of 2."))
  expect_identical(five$rec$factors[[1]]$levels, c("a", "b"))
  expect_identical(five$held[3, ], c(5L, 5L))
  # As the warning says, six sites hold one condition each.
  five$rec$random$site$n <- 6L
  sim <- simulate_design(five$rec)
  expect_identical(max(table(unique(sim[c("site", "group")])$site)), 1L)
})

test_that("spec_from_model warns when the sites cannot hold the pilot's assignment", {
  skip_if_not_installed("lme4")
  warned <- function(reason, whole = TRUE, groups = "'site'") paste0(
    "spec_from_model(): in the pilot, 'group' varied within the groups of ", groups, ", but the ",
    "returned specification assigns the subjects to both in blocks, so that ",
    if (whole) "whole groups fall into one level. " else "a group holds only some of the levels. ",
    "The effect of 'group' is then confounded with the differences between the groups, and the ",
    "power computed from the specification is not that of the pilot's design. Levels nested in the ",
    "groups avoid that when a single grouping factor has every level in every group in similar ",
    "numbers, but here ", reason, ". The last of the worked encodings in SPEC.md shows how to write ",
    "such levels by hand.")
  read <- function(level, ..., formula = y ~ group + (1 | site) + (1 | subject), data = identity)
    sfm_nested(formula, data(sfm_sites(level)), ...)
  # One site without the second group, and sites that each hold two of three groups.
  lacking <- "some groups of 'site' lack some of the levels"
  one <- read(function(i, site) ifelse(site == 1, 1, 1 + i %% 2))
  expect_identical(one$warned, warned(lacking))
  expect_identical(one$rec$factors[[1]]$levels, c("a", "b"))
  expect_identical(read(function(i, site) 1 + (site + i %% 2) %% 3)$warned, warned(lacking))
  # Three subjects in one group for each in the other.
  expect_identical(read(function(i, site) 1 + (i > 9))$warned,
                   warned("the groups of 'site' hold the levels in unequal numbers"))
  # Too few subjects for each site to hold both, as when their number is lowered.
  expect_identical(read(function(i, site) 1 + i %% 2, n_subject = 6)$warned,
                   warned("6 subjects are too few for 2 levels in each of 4 groups"))
  two <- function(d) { d$site <- (d$site + 1) %/% 2; d }
  expect_identical(read(function(i, site) 1 + i %% 3, n_subject = 5, data = two)$warned,
                   warned("5 subjects are too few for 3 levels in each of 2 groups", whole = FALSE))
  # Sites in regions. The warning names the grouping factors inside which the factor varied, and a
  # factor assigned to whole regions, and so to whole sites, draws none.
  regions <- function(d) { d$region <- (d$site + 1) %/% 2; d }
  f <- y ~ group + (1 | region) + (1 | site) + (1 | subject)
  both <- "the subjects are in the groups of 'site' and 'region'"
  expect_identical(read(function(i, site) 1 + i %% 2, formula = f, data = regions)$warned,
                   warned(both, groups = "'site' and 'region'"))
  expect_identical(read(function(i, site) 1 + site %% 2, formula = f, data = regions)$warned,
                   warned(both, groups = "'region'"))
  expect_identical(read(function(i, site) 1 + (site > 2), formula = f, data = regions)$warned,
                   character(0))
})

# Contrasts of a factor of `k` levels, as named columns.
sfm_dummies <- function(k) stats::setNames(
  lapply(2:k, function(j) as.numeric(seq_len(k) == j)), paste0("d", 2:k))
sfm_sums <- function(k) stats::setNames(
  lapply(seq_len(k - 1), function(j) c(as.numeric(seq_len(k - 1) == j), -1)),
  paste0("s", seq_len(k - 1)))

test_that("the numeric columns that hold the contrasts of one factor are found together", {
  rows <- function(contrasts) as.data.frame(contrasts)
  one <- function(contrasts) list(names(contrasts))
  nested <- list(a = c(-1, -1, 1, 1), b1 = c(-1, 1, 0, 0), b2 = c(0, 0, -1, 1))
  crossed <- list(a = c(-1, -1, 1, 1), b = c(-1, 1, -1, 1))
  for (contrasts in list(
    sfm_dummies(3), sfm_sums(3), list(h1 = c(-1, 1, 0), h2 = c(-1, -1, 2)), nested,
    c(crossed, list(joint = c(1, -1, -1, 1))),
    # Any two dummies of a factor of four levels meet the rule with two of the levels taken for one.
    sfm_dummies(4), sfm_dummies(7), sfm_sums(5), sfm_sums(6),
    # The dummy of the reference level, and two codings of one factor of two levels.
    c(sfm_dummies(3), list(d1 = c(1, 0, 0))), list(x = c(-0.5, 0.5), x01 = c(0, 1))))
    expect_identical(.coding_sets(rows(contrasts)), one(contrasts))
  # The contrasts of a 2 x 2 design without its interaction, and covariates, are not such a set.
  expect_identical(.coding_sets(rows(crossed)), list())
  expect_identical(.coding_sets(data.frame(x = c(0.3, 1.2, 0.7, 2.5), z = c(4, 1, 3, 2.2),
                                           w = c(1, 4, 2, 9))[c(1:4, 1:4), 1:2]), list())
  expect_identical(.coding_sets(data.frame(x = 1:3)), list())
  # Two factors crossed are two sets, in any order of their columns, until the columns of their
  # interaction join them.
  g <- expand.grid(f = 1:3, h = 1:4)
  both <- data.frame(b = +(g$f == 2), t2 = +(g$h == 2), c = +(g$f == 3), t3 = +(g$h == 3),
                     t4 = +(g$h == 4))
  expect_identical(.coding_sets(both), list(c("b", "c"), c("t2", "t3", "t4")))
  joint <- both[both$t3 + both$t4 == 0, c("b", "c", "t2")]
  joint$bt <- joint$b * joint$t2
  joint$ct <- joint$c * joint$t2
  expect_identical(.coding_sets(joint), list(names(joint)))
})

test_that("a factor held in several numeric columns comes back as one factor", {
  skip_if_not_installed("lme4")
  # Each column was read by itself. Two 0/1 dummies became two crossed factors, with a cell that
  # cannot exist and a third more observations, and sum-coded columns became random predictors,
  # with a third of them.
  pilot <- function(contrasts, placed = list(vary_within = c("subject", "item")), n = 12) {
    k <- length(contrasts[[1]])
    spec <- list(spec_version = "0.4", name = "coded", seed = 31,
                 units = list(subject = list(n = n), item = list(n = 12)),
                 factors = list(c(list(name = "f", levels = letters[seq_len(k)],
                                       contrasts = contrasts), placed)),
                 fixed = list(intercept = 1, coefficients = stats::setNames(
                   as.list(rep(0.2, length(contrasts))), names(contrasts))),
                 random = list(subject = list(intercept_sd = 0.5), item = list(intercept_sd = 0.5)),
                 response = list(family = "gaussian", name = "y", sigma = 1))
    d <- model_data(spec, simulate_design(spec))
    list(d = d, fit = suppressMessages(lme4::lmer(model_formula(spec), d)))
  }
  # The numbers of rows at each combination of the contrasts.
  held <- function(d, columns) as.vector(table(do.call(paste, d[columns])))
  same_design <- function(p, contrasts, ...) {
    warned <- capture_warnings(out <- sfm_said(spec_from_model(p$fit, ...)))
    expect_identical(warned, character(0))
    rec <- out$value
    cols <- names(contrasts)
    expect_length(rec$factors, 1L)
    expect_null(rec$predictors)
    expect_identical(rec$factors[[1]]$name, paste0(paste(cols, collapse = "_"), "_level"))
    expect_identical(names(rec$factors[[1]]$contrasts), cols)
    expect_identical(names(rec$fixed$coefficients), cols)
    expect_identical(attr(rec, "column_kinds"), stats::setNames(rep("factor", length(cols)), cols))
    sim <- model_data(rec, simulate_design(rec))
    expect_identical(held(sim, cols), held(p$d, cols))
    out
  }
  codings <- list(sfm_dummies(3), sfm_sums(3), list(h1 = c(-1, 1, 0), h2 = c(-1, -1, 2)),
                  sfm_dummies(4),
                  list(a = c(-0.5, -0.5, 0.5, 0.5), b1 = c(-0.5, 0.5, 0, 0), b2 = c(0, 0, -0.5, 0.5)),
                  list(a = c(-0.5, -0.5, 0.5, 0.5), b = c(-0.5, 0.5, -0.5, 0.5),
                       joint = c(0.25, -0.25, -0.25, 0.25)))
  for (contrasts in codings) {
    out <- same_design(pilot(contrasts), contrasts)
    expect_identical(out$value$factors[[1]]$vary_within, c("subject", "item"))
  }
  out <- same_design(pilot(codings[[1]]), codings[[1]])
  expect_identical(out$value$factors[[1]][c("levels", "contrasts")], list(
    levels = c("d2=0 d3=0", "d2=0 d3=1", "d2=1 d3=0"),
    contrasts = list(d2 = c(0, 0, 1), d3 = c(0, 1, 0))))
  expect_true(any(grepl(paste0(
    "spec_from_model() read 'd2' and 'd3', which take 3 combinations of values, as the contrasts ",
    "of one factor of 3 levels, 'd2_d3_level'. A fitted model does not record"), out$said,
    fixed = TRUE)))
  for (unit in c("subject", "item")) for (contrasts in codings[c(1, 2, 4)]) {
    out <- same_design(pilot(contrasts, list(between = unit)), contrasts)
    expect_identical(out$value$factors[[1]]$between, unit)
  }
  # A rotation over three lists was read as four conditions over four.
  turned <- pilot(codings[[1]], list(vary_within = c("subject", "item"), counterbalance = TRUE))
  out <- same_design(turned, codings[[1]])
  expect_true(out$value$factors[[1]]$counterbalance)
  expect_identical(max(simulate_design(out$value)$list), 3L)
  expect_true(any(grepl("one level of 'd2_d3_level' (a counterbalanced", out$said, fixed = TRUE)))

  # Beside another factor and its products with it, the columns stay one factor.
  d <- expand.grid(item = 1:8, x = c(-0.5, 0.5), f = 1:3, subject = 1:10)
  set.seed(32)
  d$b <- +(d$f == 2)
  d$c <- +(d$f == 3)
  d$freq <- stats::rnorm(8)[d$item]
  d$len <- stats::rnorm(8)[d$item]
  d$y <- stats::rnorm(10)[d$subject] + stats::rnorm(8)[d$item] + stats::rnorm(480)
  read <- function(formula) sfm_said(spec_from_model(suppressMessages(lme4::lmer(formula, d))))
  out <- read(y ~ (b + c) * x + freq + len + (1 | subject) + (1 | item))
  rec <- out$value
  expect_identical(vapply(rec$factors, `[[`, "", "name"), c("b_c_level", "x_level"))
  expect_identical(nrow(simulate_design(rec)), 480L)
  expect_true(all(c("b:x", "c:x") %in% names(rec$fixed$coefficients)))
  expect_true(any(grepl(paste0(
    "read 'x' as categorical factor and 'freq', 'len' as continuous predictors. It read 'b' and 'c', ",
    "which take 3 combinations of values, as the contrasts of one factor of 3 levels, 'b_c_level'. A ",
    "fitted model does not record"), out$said, fixed = TRUE)))
  # Two covariates of the items stay predictors.
  expect_identical(vapply(rec$predictors, `[[`, "", "name"), c("freq", "len"))
  # Named otherwise than as products, the columns of the interaction make six conditions of one factor,
  # and the 0 of a product with a negative number is written as 0.
  d$bx <- d$b * d$x
  d$cx <- d$c * d$x
  rec <- read(y ~ b + c + x + bx + cx + (1 | subject) + (1 | item))$value
  expect_length(rec$factors, 1L)
  expect_identical(rec$factors[[1]]$levels[1], "b=0 c=0 x=-0.5 bx=0 cx=0")
  expect_identical(nrow(simulate_design(rec)), 480L)
})

test_that("spec_from_model warns about columns that code the same conditions but stay apart", {
  skip_if_not_installed("lme4")
  set.seed(33)
  d <- expand.grid(item = 1:8, x = c(-0.5, 0.5), subject = 1:12)
  d$a <- ifelse(d$subject > 6, 0.5, -0.5)
  d$both <- d$a * d$x
  d$x1 <- ifelse(d$a < 0, d$x, 0)
  d$x2 <- ifelse(d$a > 0, d$x, 0)
  d$A <- factor(d$a)
  d$X <- factor(d$x)
  d$y <- stats::rnorm(12)[d$subject] + stats::rnorm(8)[d$item] + stats::rnorm(192)
  read <- function(formula, data = d) {
    fit <- suppressWarnings(suppressMessages(lme4::lmer(formula, data)))
    w <- capture_warnings(rec <- suppressMessages(spec_from_model(fit)))
    list(w = w, rec = rec)
  }
  said <- function(n, columns, advice) paste0(
    "spec_from_model(): the pilot holds only ", n, " combinations of the values of ", columns, ", ",
    "but the returned specification treats them as separate terms. It therefore simulates ",
    "conditions that the pilot did not have, and the power computed from it is not that of the ",
    "pilot's design. ", advice)
  one <- paste0(
    "Refit the model with one factor column in place of them, whose levels are those combinations, ",
    "or with numeric columns that hold all the contrasts of that factor, and call spec_from_model() ",
    "again.")
  each <- paste0(
    "Refit the model with a factor column for each factor of the design in place of them, crossed ",
    "with `*` where they interact, and call spec_from_model() again.")
  # One column varies between subjects and the others within, so that no one factor holds them. The
  # first model came back with twice the pilot's rows and the second with half of them, the latter
  # with a warning about repeated trials of an item.
  expect_identical(read(y ~ a + x + both + (1 | subject) + (1 | item))$w,
                   said(4, "'a', 'x' and 'both'", each))
  expect_identical(read(y ~ a + x1 + x2 + (1 | subject) + (1 | item))$w,
                   said(4, "'a', 'x1' and 'x2'", each))
  refit <- read(y ~ A * X + (1 | subject) + (1 | item))
  expect_identical(refit$w, character(0))
  expect_identical(nrow(simulate_design(refit$rec)), nrow(d))
  # Only the second group had both conditions, which no specification can hold.
  some <- d[d$a > 0 | d$x < 0, ]
  expect_identical(read(y ~ A + X + (1 | subject) + (1 | item), some)$w, said(
    3, "'A' and 'X'",
    "A specification crosses such factors in full, so it cannot hold the pilot's design."))

  # A condition coded as a factor for its fixed effect and as a number for its random slope.
  expect_identical(read(y ~ X + (1 | subject) + (0 + x | subject) + (1 | item))$w,
                   said(2, "'X' and 'x'", one))
  refit <- read(y ~ x + (1 | subject) + (0 + x | subject) + (1 | item))
  expect_identical(refit$w, character(0))
  expect_identical(nrow(simulate_design(refit$rec)), nrow(d))
  # Two factors with an empty cell, and a trend beside the factor that fixes it.
  e <- expand.grid(item = 1:8, cond = 1:3, subject = 1:12)
  e$drug <- factor(c("no", "yes", "yes")[e$cond])
  e$dose <- factor(c("low", "low", "high")[e$cond])
  e$f <- factor(e$cond)
  e$z <- c(0, 1, 5)[e$cond]
  e$y <- stats::rnorm(12)[e$subject] + stats::rnorm(8)[e$item] + stats::rnorm(288)
  expect_identical(read(y ~ drug + dose + (1 | subject) + (1 | item), e)$w,
                   said(3, "'drug' and 'dose'", one))
  expect_identical(read(y ~ f + (1 | subject) + (0 + z | subject) + (1 | item), e)$w,
                   said(3, "'f' and 'z'", one))
  refit <- read(y ~ f + (1 | subject) + (1 | item), e)
  expect_identical(refit$w, character(0))
  expect_identical(nrow(simulate_design(refit$rec)), nrow(e))

  # A list of subjects and a set of items fix the condition that rotates over them, as intended.
  l <- expand.grid(item = 1:8, subject = 1:12)
  l$group <- ifelse(l$subject %% 2 == 1, -1, 1)
  l$set <- ifelse(l$item %% 2 == 1, -0.5, 0.5)
  l$cond <- l$group * l$set
  l$y <- stats::rnorm(12)[l$subject] + stats::rnorm(8)[l$item] + stats::rnorm(96)
  turned <- read(y ~ cond + group + set + (1 | subject) + (1 | item), l)
  expect_identical(turned$w, character(0))
  expect_identical(nrow(simulate_design(turned$rec)), nrow(l))
})

test_that("covariates beside a factor are not taken for contrasts that repeat it", {
  skip_if_not_installed("lme4")
  set.seed(35)
  d <- expand.grid(item = 1:8, cond = factor(1:2), subject = 1:8)
  bit <- function(k) factor(((d$subject - 1) %/% k) %% 2)
  d$A <- bit(1)
  d$B <- bit(2)
  d$C <- bit(4)
  # Two of the subjects are of one age.
  d$age <- c(20, 31, 22, 40, 25, 31, 28, 35)[d$subject]
  d$same <- 2
  d$y <- stats::rnorm(8)[d$subject] + stats::rnorm(8)[d$item] + stats::rnorm(128)
  read <- function(formula) {
    fit <- suppressWarnings(suppressMessages(lme4::lmer(formula, d)))
    suppressMessages(spec_from_model(fit))
  }
  # With one subject to each cell of the factors, the cells fix the ages by chance.
  rec <- expect_no_warning(read(y ~ cond + A + B + C + age + (1 | subject) + (1 | item)))
  expect_identical(rec$predictors[[1]]$name, "age")
  # A column with one value, whose coefficient the fit drops, stopped the call.
  rec <- expect_no_warning(read(y ~ cond + same + (1 | subject) + (1 | item)))
  expect_identical(rec$predictors[[1]][c("name", "sd")], list(name = "same", sd = 0))
  # A term of several columns, for which a specification has no field, is refused by its name.
  expect_error(read(y ~ cond + poly(age, 2) + (1 | subject) + (1 | item)),
               "names 'poly(age, 2)1', which is neither a contrast column nor a predictor",
               fixed = TRUE)
})

test_that("repeated trials of an item keep their warning beside columns that code the same conditions", {
  skip_if_not_installed("lme4")
  set.seed(36)
  d <- expand.grid(trial = 1:4, item = 1:8, f = 1:3, subject = 1:9)
  d$cond <- factor(d$f)
  d$z <- c(0, 1, 5)[d$f]
  d$drug <- factor(d$subject > 3)
  d$dose <- factor(d$subject > 6)
  d$block <- (d$item + d$subject) %% 3
  d$y <- stats::rnorm(9)[d$subject] + stats::rnorm(8)[d$item] + stats::rnorm(864)
  warned <- function(formula) {
    fit <- suppressWarnings(suppressMessages(lme4::lmer(formula, d)))
    capture_warnings(suppressMessages(spec_from_model(fit)))
  }
  repeated <- paste0(
    "spec_from_model(): the pilot holds several observations per cell of its design (864 ",
    "observations in 216 cells), but the returned specification simulates one, so the power computed ",
    "from it is too low. A specification has no field for repeated trials of an item. To plan the ",
    "pilot's observations, average those of each cell in its data, so that each row holds a mean, ",
    "and refit the model.")
  # Neither an empty cell of the factors nor a number that repeats a factor accounts for the trials.
  for (f in list(y ~ cond + drug + dose + (1 | subject) + (1 | item),
                 y ~ cond + (1 | subject) + (0 + z | subject) + (1 | item))) {
    w <- warned(f)
    expect_length(w, 2L)
    expect_match(w[1], "the pilot holds only 3 combinations of the values of", fixed = TRUE)
    expect_identical(w[2], repeated)
  }
  # A covariate with one value in each cell is not what the observations of a cell differ in.
  expect_identical(warned(y ~ cond + block + (1 | subject) + (1 | item)), repeated)
})

test_that("trends over the conditions are not taken for repeated trials of an item", {
  skip_if_not_installed("lme4")
  set.seed(34)
  d <- expand.grid(item = 1:8, session = 1:5, subject = 1:10)
  d$lin <- d$session - 3
  d$quad <- d$lin^2 - 2
  d$y <- stats::rnorm(10)[d$subject] + stats::rnorm(8)[d$item] + stats::rnorm(400)
  read <- function(formula) {
    w <- capture_warnings(rec <- suppressMessages(
      spec_from_model(suppressMessages(lme4::lmer(formula, d)))))
    list(w = w, rec = rec)
  }
  head <- paste0("spec_from_model(): the pilot holds several observations per cell of its design ",
                 "(400 observations in 80 cells), but the returned specification simulates one, so ",
                 "the power computed from it is too low. ")
  expect_identical(read(y ~ lin + quad + (1 | subject) + (1 | item))$w, paste0(
    head, "The numeric columns 'lin' and 'quad' take only 5 combinations of values, as the ",
    "contrasts of a factor do, and were read as continuous predictors. If they code a factor, refit ",
    "the model with a factor column in their place, which can keep the same contrasts, and call ",
    "spec_from_model() again."))
  expect_identical(read(y ~ lin + (1 | subject) + (1 | item))$w, paste0(
    head, "The numeric column 'lin' takes only 5 values, as a contrast of a factor does, and was ",
    "read as a continuous predictor. If it codes a factor, refit the model with a factor column in ",
    "its place, which can keep the same contrast, and call spec_from_model() again."))
  # A covariate with a value of its own on every observation is not one of the contrasts.
  d$z <- stats::rnorm(400)
  expect_match(read(y ~ lin + z + (1 | subject) + (1 | item))$w,
               "The numeric column 'lin' takes only 5 values", fixed = TRUE)
  # Refitted so, the model has the same coefficients and the specification the pilot's rows.
  d$f <- factor(d$session)
  stats::contrasts(d$f, 2) <- cbind(lin = -2:2, quad = (-2:2)^2 - 2)
  refit <- read(y ~ f + (1 | subject) + (1 | item))
  expect_identical(refit$w, character(0))
  expect_named(refit$rec$fixed$coefficients, c("flin", "fquad"))
  expect_identical(nrow(simulate_design(refit$rec)), nrow(d))
})

# The crossed priming example, simulated in full and then cut down to the rows a pilot ran.
# `keep` takes the data, whose `level` column holds each row's level index (0 or 1), and returns
# the rows to keep. The pilot carries the outcome as the log of the shifted reaction time, which
# is Gaussian under the example's shifted lognormal family. It carries the condition as a
# -0.5/0.5 column, as a user's own pilot data would.
sfm_priming_pilot <- function(keep) {
  spec <- load_spec(pilotr_example("crossed_mixed_rt"))
  d <- simulate_design(spec)
  d$level <- match(d$condition, spec$factors[[1]]$levels) - 1L
  d <- d[keep(d), ]
  d$y <- log(d$RT - spec$response$shift)
  d$cond <- d$level - 0.5
  d
}

# The pilot rotates two lists in a Latin square. Each subject sees each item once, and the level
# alternates over items within a subject and over subjects within an item, so every item appears
# in both conditions across subjects. This is how priming studies are run.
sfm_latin_fit <- function() {
  pilot <- sfm_priming_pilot(function(d) ((d$subject %% 2L) + d$item + d$level) %% 2L == 0L)
  fit <- suppressMessages(suppressWarnings(
    lme4::lmer(y ~ cond + (1 + cond | subject) + (1 + cond | item), data = pilot)))
  list(pilot = pilot, fit = fit)
}

test_that("spec_from_model counterbalances the factors a counterbalanced pilot rotated", {
  skip_if_not_installed("lme4")
  lf <- sfm_latin_fit()
  pilot <- lf$pilot
  expect_identical(nrow(pilot), 30L * 24L)
  expect_no_warning(msgs <- capture_messages(
    rec <- spec_from_model(lf$fit, n_subject = 30, n_item = 24)))
  # The pilot's -0.5/0.5 column becomes the factor cond_level, which the message names.
  expect_true(any(grepl(paste0(
    "spec_from_model(): in the pilot each subject saw each item under one level of 'cond' (a ",
    "counterbalanced, Latin-square design). The returned specification therefore sets ",
    "counterbalance to true on 'cond_level' and declares spec_version \"0.4\""), msgs,
    fixed = TRUE)))
  expect_identical(rec$spec_version, "0.4")
  expect_identical(rec$factors[[1]]$name, "cond_level")
  expect_true(rec$factors[[1]]$counterbalance)
  expect_setequal(rec$factors[[1]]$vary_within, c("subject", "item"))
  # One row per subject-item pair, at the level the pilot showed: the rotation of version 0.4 is
  # the pilot's, subject s meeting item t at level ((s - 1) + (t - 1)) mod 2.
  d <- simulate_design(rec)
  expect_identical(nrow(d), nrow(pilot))
  expect_identical(anyDuplicated(d[c("subject", "item")]), 0L)
  p <- pilot[order(pilot$subject, pilot$item), ]
  expect_identical(d$subject, p$subject)
  expect_identical(d$item, p$item)
  expect_identical(as.numeric(d$cond_level), p$cond)
  # The lists are the pilot's: the odd subjects saw the first item at the first level and the even
  # ones at the second, and each list saw every item at one level.
  expect_identical(d$list, (d$subject - 1L) %% 2L + 1L)
  expect_identical(d$list[d$item == 1], p$level[p$item == 1] + 1L)
  expect_identical(nrow(unique(data.frame(list = d$list, item = d$item, level = p$level))),
                   2L * 24L)
  # Items that are not a multiple of the lists leave them unequal, which warns and is not refused.
  expect_warning(rec <- suppressMessages(spec_from_model(lf$fit, n_subject = 30, n_item = 25)),
                 "the lists are unequal", fixed = TRUE)
  expect_true(rec$factors[[1]]$counterbalance)
  expect_identical(nrow(simulate_design(rec, validate = FALSE)), 30L * 25L)
})

test_that("counterbalance = FALSE returns the crossed specification, with the warning", {
  skip_if_not_installed("lme4")
  lf <- sfm_latin_fit()
  pilot <- lf$pilot
  expect_warning(
    rec <- suppressMessages(spec_from_model(lf$fit, n_subject = 30, n_item = 24,
                                            counterbalance = FALSE)),
    paste0("spec_from_model(): in the pilot each subject saw each item under one level of ",
           "'cond' (a counterbalanced, Latin-square design), but the returned specification ",
           "crosses every subject with every item under every level, doubling the observations ",
           "per subject and overstating power. To plan the pilot's design, set counterbalance to ",
           "true on 'cond_level' and declare spec_version \"0.4\" (see Counterbalanced lists in ",
           "SPEC.md). For a release that reads no version above 0.3, encode it as list (between ",
           "subject) x item set (between item), as in SPEC.md's two-list example."),
    fixed = TRUE)
  # As the warning says, the specification crosses every pair with both levels, so it simulates
  # twice the pilot's rows, and the releases that read 0.3 read it. Changed as the warning
  # advises, it simulates as many as the pilot had.
  expect_identical(rec$spec_version, "0.3")
  expect_null(rec$factors[[1]]$counterbalance)
  expect_setequal(rec$factors[[1]]$vary_within, c("subject", "item"))
  d <- simulate_design(rec)
  expect_identical(nrow(d), 2L * nrow(pilot))
  expect_false("list" %in% names(d))
  rec$spec_version <- "0.4"
  rec$factors[[1]]$counterbalance <- TRUE
  expect_identical(nrow(simulate_design(rec)), nrow(pilot))
  expect_error(spec_from_model(lf$fit, counterbalance = NA),
               "`counterbalance` must be TRUE or FALSE", fixed = TRUE)
})

test_that("a counterbalanced pilot whose subjects saw some of the items stays crossed", {
  skip_if_not_installed("lme4")
  # Each subject saw 16 of the 24 items, one level each. Version 0.4 counterbalances only a design
  # in which every subject sees every item, so the specification keeps per_subject, crosses the
  # factor and says why, where setting the field would have failed validation.
  pilot <- sfm_priming_pilot(function(d)
    ((d$subject %% 2L) + d$item + d$level) %% 2L == 0L & (d$subject + d$item) %% 3L != 0L)
  fit <- suppressMessages(suppressWarnings(
    lme4::lmer(y ~ cond + (1 | subject) + (1 | item), data = pilot)))
  w <- expect_warning(rec <- suppressMessages(spec_from_model(fit)),
                      "one level of 'cond' (a counterbalanced, Latin-square design)", fixed = TRUE)
  expect_match(conditionMessage(w), paste0(
    "overstating power. Specification version 0.4 counterbalances a factor only when every ",
    "subject sees every item, and in the pilot each subject saw some of the items, so the ",
    "returned specification keeps units.item.per_subject and does not set counterbalance. Encode ",
    "the design as list (between subject) x item set (between item), as in SPEC.md's two-list ",
    "example."), fixed = TRUE)
  expect_identical(rec$units$item$per_subject, 16L)
  expect_identical(rec$spec_version, "0.3")
  expect_null(rec$factors[[1]]$counterbalance)
})

test_that("a counterbalanced pilot whose model has a term named list stays crossed", {
  skip_if_not_installed("lme4")
  # Analyses of a counterbalanced design often fit the list as a factor, or give it a random
  # intercept. Version 0.4 names each subject's list in a column 'list' that no other column may
  # share, so setting counterbalance beside such a term stopped spec_from_model() with a refusal
  # from validate_spec(). The specification stays crossed instead, and the warning asks for the
  # term to be renamed.
  pilot <- sfm_latin_fit()$pilot
  pilot$list <- factor(ifelse(pilot$subject %% 2L == 1L, "first", "second"))
  rename <- paste0(
    "overstating power. Specification version 0.4 names each subject's list in a column 'list', ",
    "a name that the pilot's model uses already, so the returned specification does not set ",
    "counterbalance. To plan the pilot's design, rename 'list' in the pilot's data, refit the ",
    "model and call spec_from_model() again. For a release that reads no version above 0.3, ",
    "encode it as list (between subject) x item set (between item), as in SPEC.md's two-list ",
    "example.")
  fit <- suppressMessages(suppressWarnings(
    lme4::lmer(y ~ cond + list + (1 | subject) + (1 | item), data = pilot)))
  w <- expect_warning(rec <- suppressMessages(spec_from_model(fit)),
                      "one level of 'cond' (a counterbalanced, Latin-square design)", fixed = TRUE)
  expect_match(conditionMessage(w), rename, fixed = TRUE)
  expect_identical(rec$spec_version, "0.3")
  expect_identical(vapply(rec$factors, `[[`, "", "name"), c("cond_level", "list"))
  expect_null(rec$factors[[1]]$counterbalance)
  # The list as a grouping factor, and as a column of two numbers, whose contrast column takes the
  # name.
  fit <- suppressMessages(suppressWarnings(
    lme4::lmer(y ~ cond + (1 | subject) + (1 | item) + (1 | list), data = pilot)))
  expect_warning(rec <- suppressMessages(spec_from_model(fit)), rename, fixed = TRUE)
  expect_identical(names(rec$random), c("subject", "item", "list"))
  expect_null(rec$factors[[1]]$counterbalance)
  pilot$list <- as.numeric(pilot$list) - 1.5
  fit <- suppressMessages(suppressWarnings(
    lme4::lmer(y ~ cond + list + (1 | subject) + (1 | item), data = pilot)))
  expect_warning(rec <- suppressMessages(spec_from_model(fit)), rename, fixed = TRUE)
  expect_identical(names(rec$factors[[2]]$contrasts), "list")
  expect_null(rec$factors[[1]]$counterbalance)
  # Asked for the crossed specification, the warning gives the same advice, since setting the
  # field by hand would be refused.
  w <- expect_warning(suppressMessages(spec_from_model(fit, counterbalance = FALSE)), paste0(
    "a name that the pilot's model uses already, so a specification setting counterbalance would ",
    "be refused. To plan the pilot's design, rename 'list' in the pilot's data, refit the model ",
    "and call spec_from_model() again with counterbalance = TRUE."), fixed = TRUE)
  expect_false(grepl("set counterbalance to true", conditionMessage(w), fixed = TRUE))
  # Renamed and refitted, the pilot gives a counterbalanced specification.
  names(pilot)[names(pilot) == "list"] <- "lst"
  fit <- suppressMessages(suppressWarnings(
    lme4::lmer(y ~ cond + lst + (1 | subject) + (1 | item), data = pilot)))
  expect_no_warning(rec <- suppressMessages(spec_from_model(fit)))
  expect_identical(rec$spec_version, "0.4")
  expect_true(rec$factors[[1]]$counterbalance)
  expect_identical(nrow(simulate_design(rec)), nrow(pilot))
})

test_that("a crossed pilot with missing rows, or a factor between items, draws no such warning", {
  skip_if_not_installed("lme4")
  # Every tenth row dropped from the full crossing leaves most subject-item pairs with both
  # levels, so the pilot was crossed, however incomplete.
  crossed <- sfm_priming_pilot(function(d) seq_len(nrow(d)) %% 10L != 0L)
  fit <- suppressMessages(suppressWarnings(
    lme4::lmer(y ~ cond + (1 + cond | subject) + (1 + cond | item), data = crossed)))
  expect_no_warning(rec <- suppressMessages(spec_from_model(fit)))
  expect_null(rec$factors[[1]]$counterbalance)
  expect_identical(rec$spec_version, "0.3")
  # Here each item has one level for every subject, so the items carry the condition and the
  # factor is placed between items.
  by_item <- sfm_priming_pilot(function(d) (d$item + d$level) %% 2L == 0L)
  fit <- suppressMessages(suppressWarnings(
    lme4::lmer(y ~ cond + (1 + cond | subject) + (1 | item), data = by_item)))
  expect_no_warning(rec <- suppressMessages(spec_from_model(fit)))
  expect_identical(rec$factors[[1]]$between, "item")
  expect_null(rec$factors[[1]]$counterbalance)
})

test_that("the counterbalancing warning counts the levels of a factor with more than two", {
  skip_if_not_installed("lme4")
  # Three primes rotate over three lists and are read from a character column. The
  # specification crosses each subject-item pair with all three, three times the pilot's
  # observations.
  three <- list(name = "three", seed = 5,
                units = list(subject = list(n = 18), item = list(n = 12)),
                factors = list(list(name = "prime", levels = c("related", "neutral", "unrelated"),
                                    contrasts = list(p2 = c(0, 1, 0), p3 = c(0, 0, 1)),
                                    vary_within = c("subject", "item"))),
                fixed = list(intercept = 6, coefficients = list(p2 = 0.03, p3 = 0.06)),
                random = list(subject = list(intercept_sd = 0.1), item = list(intercept_sd = 0.05)),
                response = list(family = "gaussian", name = "y", sigma = 0.3))
  d <- simulate_design(three)
  level <- match(d$prime, three$factors[[1]]$levels) - 1L
  pilot <- d[(d$subject + d$item + level) %% 3L == 0L, ]
  fit <- suppressMessages(suppressWarnings(
    lme4::lmer(y ~ prime + (1 | subject) + (1 | item), data = pilot)))
  w <- expect_warning(rec <- suppressMessages(spec_from_model(fit, counterbalance = FALSE)),
                      "one level of 'prime'", fixed = TRUE)
  expect_match(conditionMessage(w),
               "every level, multiplying the observations per subject by 3 and overstating power",
               fixed = TRUE)
  # The two-list encoding writes two levels only, so the warning names the field alone.
  expect_true(endsWith(conditionMessage(w), paste0(
    "To plan the pilot's design, set counterbalance to true on 'prime' and declare spec_version ",
    "\"0.4\" (see Counterbalanced lists in SPEC.md).")))
  rec$spec_version <- "0.4"
  rec$factors[[1]]$counterbalance <- TRUE
  expect_identical(nrow(simulate_design(rec)), nrow(pilot))
  # By default the specification counterbalances the factor itself, over three lists.
  expect_no_warning(rec <- suppressMessages(spec_from_model(fit)))
  expect_identical(rec$spec_version, "0.4")
  expect_true(rec$factors[[1]]$counterbalance)
  d <- simulate_design(rec)
  expect_identical(nrow(d), nrow(pilot))
  expect_identical(d$list, (d$subject - 1L) %% 3L + 1L)
})

test_that("factors counterbalanced together draw one warning with their joint multiple", {
  skip_if_not_installed("lme4")
  # A 2 x 2 design rotated over four lists: each subject sees each item in one of the four cells.
  # The specification crosses every pair with all four cells, four times the pilot's rows, which
  # one warning per factor, each saying "doubling", would understate.
  cells <- list(name = "cells", seed = 3,
                units = list(subject = list(n = 16), item = list(n = 16)),
                factors = list(
                  list(name = "A", levels = c("a1", "a2"), contrasts = list(a = c(-0.5, 0.5)),
                       vary_within = c("subject", "item")),
                  list(name = "B", levels = c("b1", "b2"), contrasts = list(b = c(-0.5, 0.5)),
                       vary_within = c("subject", "item"))),
                fixed = list(intercept = 6, coefficients = list(a = 0.05, b = 0.05)),
                random = list(subject = list(intercept_sd = 0.1), item = list(intercept_sd = 0.05)),
                response = list(family = "gaussian", name = "y", sigma = 0.3))
  d <- simulate_design(cells)
  cell <- 2L * (match(d$A, c("a1", "a2")) - 1L) + match(d$B, c("b1", "b2")) - 1L
  pilot <- d[(d$subject + d$item + cell) %% 4L == 0L, ]
  fit <- suppressMessages(suppressWarnings(
    lme4::lmer(y ~ A * B + (1 | subject) + (1 | item), data = pilot)))
  # By default both factors are counterbalanced, and one message names them.
  msgs <- capture_messages(expect_no_warning(cb <- spec_from_model(fit)))
  expect_length(grep("Latin-square", msgs, fixed = TRUE), 1L)
  expect_match(msgs, paste0("one combination of the levels of 'A' and 'B' (a counterbalanced, ",
                            "Latin-square design). The returned specification therefore sets ",
                            "counterbalance to true on 'A' and 'B'"), fixed = TRUE, all = FALSE)
  expect_identical(vapply(cb$factors, function(f) isTRUE(f$counterbalance), logical(1)),
                   c(TRUE, TRUE))
  expect_identical(nrow(simulate_design(cb)), nrow(pilot))
  w <- capture_warnings(rec <- suppressMessages(spec_from_model(fit, counterbalance = FALSE)))
  expect_length(w, 1L)
  expect_match(w, paste0("each item under one combination of the levels of 'A' and 'B' (a ",
                         "counterbalanced, Latin-square design), but the returned specification ",
                         "crosses every subject with every item under every combination, ",
                         "multiplying the observations per subject by 4 and overstating power. ",
                         "To plan the pilot's design, set counterbalance to true on 'A' and 'B' ",
                         "and declare spec_version \"0.4\" (see Counterbalanced lists in ",
                         "SPEC.md)."),
               fixed = TRUE)
  expect_false(grepl("two-list", w, fixed = TRUE))
  expect_identical(nrow(simulate_design(rec)), 4L * nrow(pilot))
  # Counterbalanced together, the two factors rotate over the four lists, one cell per pair.
  rec$spec_version <- "0.4"
  expect_identical(vapply(rec$factors, `[[`, "", "name"), c("A", "B"))
  for (k in 1:2) rec$factors[[k]]$counterbalance <- TRUE
  expect_identical(nrow(simulate_design(rec)), nrow(pilot))
})

test_that("a correlation estimated a rounding error beyond one is read as one", {
  skip_if_not_installed("lme4")
  # lme4 computes the correlations of a singular fit by a division, which can return the double
  # next above 1. validate_spec() refused that value, and with it such a pilot.
  block <- matrix(c(2500, 500, 500, 100), 2)
  attr(block, "stddev") <- c("(Intercept)" = 50, condb = 10)
  for (sign in c(1, -1)) {
    r <- sign * (1 + .Machine$double.eps)
    attr(block, "correlation") <- matrix(c(1, r, r, 1), 2)
    entry <- .random_entry(list(subject = block), "subject", list())
    expect_identical(entry$correlations, list("intercept,condb" = sign))
  }
  # A singular pilot, whose correlation is estimated at 1.0000000000000002 on some platforms.
  set.seed(12)
  d <- expand.grid(item = 1:10, cond = factor(c("a", "b")), subject = 1:12)
  d$rt <- 600 + 30 * (d$cond == "b") +
    rnorm(12, 0, 50)[d$subject] * (1 + 0.2 * (d$cond == "b")) +
    rnorm(10, 0, 20)[d$item] + rnorm(240, 0, 100)
  fit <- suppressMessages(lme4::lmer(rt ~ cond + (1 + cond | subject) + (1 | item), data = d))
  rec <- suppressMessages(spec_from_model(fit))
  expect_lte(abs(rec$random$subject$correlations[["intercept,condb"]]), 1)
  expect_identical(nrow(simulate_design(rec)), nrow(d))
})

test_that("spec_from_model refuses the prior weights and the offset of a fit", {
  skip_if_not_installed("lme4")
  set.seed(1)
  d <- expand.grid(item = 1:8, subject = 1:10, cond = factor(c("a", "b")))
  d$rt <- 600 + 30 * (d$cond == "b") + rnorm(10, 0, 50)[d$subject] + rnorm(8, 0, 20)[d$item] +
    rnorm(160, 0, 100)
  d$count <- 20
  d$base <- 500
  d$none <- 0
  # Weights of 20 multiply sigma by sqrt(20), which the specification then gave to every simulated
  # observation, and an offset left the simulated responses short by its value.
  weighted <- lme4::lmer(rt ~ cond + (1 | subject) + (1 | item), data = d, weights = count)
  expect_error(spec_from_model(weighted), paste0(
    "spec_from_model() cannot carry the prior weights of this fit, since a specification has no ",
    "field for them. Refit the model without weights, on the single observations if each row is ",
    "a mean of several."), fixed = TRUE)
  as_term <- lme4::lmer(rt ~ cond + offset(base) + (1 | subject) + (1 | item), data = d)
  as_argument <- lme4::lmer(rt ~ cond + (1 | subject) + (1 | item), data = d, offset = base)
  for (fit in list(as_term, as_argument))
    expect_error(spec_from_model(fit), paste0(
      "spec_from_model() cannot carry the offset of this fit, since a specification has no field ",
      "for one. Subtract the offset from the response and refit the model, which gives the same ",
      "estimates."), fixed = TRUE)
  # As the message says, subtracting the offset leaves the estimates as they were.
  d$less <- d$rt - d$base
  shifted <- lme4::lmer(less ~ cond + (1 | subject) + (1 | item), data = d)
  expect_equal(lme4::fixef(shifted), lme4::fixef(as_term), tolerance = 1e-6)
  # Weights of 1 and an offset of 0 change nothing, and neither becomes a predictor.
  plain <- lme4::lmer(rt ~ cond + (1 | subject) + (1 | item), data = d)
  same <- lme4::lmer(rt ~ cond + offset(none) + (1 | subject) + (1 | item), data = d,
                     weights = count / 20)
  rec <- suppressMessages(spec_from_model(same))
  expect_null(rec$predictors)
  expect_equal(rec, suppressMessages(spec_from_model(plain)), tolerance = 1e-6)
})

test_that("neither the response nor a variable that only groups becomes a design column", {
  skip_if_not_installed("lme4")
  set.seed(3)
  d <- expand.grid(item = 1:12, cond = factor(c("a", "b")), subject = 1:24)
  d$site <- (d$subject - 1) %/% 6 + 1
  d$rt <- exp(6 + 0.05 * (d$cond == "b") + rnorm(24, 0, 0.2)[d$subject] +
                rnorm(12, 0, 0.1)[d$item] + rnorm(576, 0, 0.3))
  read <- function(formula, data = d)
    suppressMessages(spec_from_model(lme4::lmer(formula, data = data)))
  # The model frame holds the transformed response as a column named 'log(rt)', which came back as
  # a continuous predictor of its own.
  rec <- read(log(rt) ~ cond + (1 | subject) + (1 | item))
  expect_null(rec$predictors)
  expect_identical(rec$response$name, "rt")
  expect_identical(names(simulate_design(rec)), c("subject", "item", "cond", "rt"))

  # (1 | site/subject) groups by 'site' and 'subject:site', and leaves 'subject' in the model frame,
  # where it was read as a predictor, or as a factor of 24 levels.
  for (id in c("subject", "participant")) for (as_id in list(identity, factor)) {
    p <- d
    p$subject <- NULL
    p[[id]] <- as_id(d$subject)
    rec <- read(stats::reformulate(c("cond", sprintf("(1 | site/%s)", id), "(1 | item)"), "rt"), p)
    expect_identical(attr(rec, "column_kinds"), c(cond = "factor"))
    expect_identical(rec$units, list(subject = list(n = 24L), item = list(n = 12L)))
    expect_identical(names(rec$random), c("subject", "item", "site"))
    expect_identical(rec$random$site[c("over", "n")], list(over = "subject", n = 4L))
    expect_identical(names(simulate_design(rec)), c("subject", "item", "site", "cond", "rt"))
  }
  # A variable that groups and is a fixed effect too stays in the design.
  d$site <- factor(d$site)
  rec <- read(rt ~ site + cond + (1 | site:subject) + (1 | item))
  expect_identical(attr(rec, "column_kinds"), c(site = "factor", cond = "factor"))
  expect_identical(rec$factors[[1]]$between, "subject")
})

test_that("a grouping factor named item stays the items when it has the most levels", {
  skip_if_not_installed("lme4")
  # 30 items and 8 participants. The largest factor was taken as the subjects, which exchanged the
  # two units, so that n_subject set the number of items.
  set.seed(1)
  d <- expand.grid(item = 1:30, cond = factor(c("a", "b")), participant = 1:8)
  d$rt <- 600 + rnorm(8, 0, 50)[d$participant] + rnorm(30, 0, 20)[d$item] + rnorm(480, 0, 80)
  fit <- lme4::lmer(rt ~ cond + (1 | participant) + (1 | item), data = d)
  rec <- suppressMessages(spec_from_model(fit, n_subject = 60))
  expect_identical(rec$units, list(subject = list(n = 60L), item = list(n = 30L)))
  expect_identical(attr(rec, "group_mapping"), c(participant = "subject", item = "item"))
  # A model whose other grouping factor sorts the items has no subjects, and its items take their
  # place, as they did.
  d$category <- (d$item - 1) %/% 6 + 1
  fit <- suppressMessages(lme4::lmer(rt ~ cond + (1 | item) + (1 | category), data = d))
  rec <- suppressMessages(spec_from_model(fit))
  expect_identical(attr(rec, "group_mapping"), c(item = "subject", category = "category"))
  expect_identical(rec$random$category[c("over", "n")], list(over = "subject", n = 5L))
})

test_that("nested grouping factors keep the units that they name", {
  skip_if_not_installed("lme4")
  # 24 items and 10 subjects, whose largest nested factor, 'item:set', was taken as the subjects.
  # n_subject then set the number of items, and the two standard deviations were exchanged.
  set.seed(4)
  d <- expand.grid(item = 1:24, cond = factor(c("a", "b")), subject = 1:10)
  d$site <- (d$subject - 1) %/% 5 + 1
  d$set <- (d$item - 1) %/% 6 + 1
  d$rt <- 600 + 30 * (d$cond == "b") + rnorm(10, 0, 50)[d$subject] + rnorm(24, 0, 20)[d$item] +
    rnorm(480, 0, 80)
  d$participant <- d$subject
  d$stim <- d$item
  read <- function(...)
    suppressMessages(spec_from_model(suppressWarnings(
      lme4::lmer(stats::reformulate(c("cond", ...), "rt"), data = d)), n_subject = 60))
  plain <- read("(1 | subject)", "(1 | item)")
  units <- list(subject = list(n = 60L), item = list(n = 24L))
  both <- read("(1 | site/subject)", "(1 | set/item)")
  expect_identical(both$units, units)
  expect_identical(attr(both, "group_mapping"),
                   c("subject:site" = "subject", "item:set" = "item", set = "set", site = "site"))
  expect_identical(both$random$set[c("over", "n")], list(over = "item", n = 4L))
  expect_identical(both$random$site[c("over", "n")], list(over = "subject", n = 2L))
  sds <- function(rec) c(rec$random$subject$intercept_sd, rec$random$item$intercept_sd)
  expect_gt(sds(both)[1], sds(both)[2])
  # The nested factors alone name the units too, in any order of their variables, and so does one of
  # them beside a factor of another name.
  for (terms in list(c("(1 | site:subject)", "(1 | set:item)"),
                     c("(1 | subject:site)", "(1 | stim)"),
                     c("(1 | participant)", "(1 | item:set)"))) {
    rec <- read(terms)
    expect_identical(rec$units, units)
    expect_equal(sds(rec), sds(plain), tolerance = 0.01)
  }
  # Of two factors that hold the name, the one with the fewest groups holds whole subjects.
  d$half <- d$stim %% 2
  expect_error(read("(1 | site/subject)", "(1 | subject:half)", "(1 | stim)"),
               "cannot carry the random effects of 'subject:half', whose groups hold neither",
               fixed = TRUE)
  # Participants who each met one item are nested in the items, and stay the subjects.
  one <- d[d$item == d$subject, ]
  one <- rbind(one, one)
  one$participant <- rep(1:20, each = 2)[seq_len(nrow(one))]
  one$item <- (one$participant - 1) %/% 4 + 1
  one$rt <- one$rt + rnorm(5, 0, 90)[one$item] + rnorm(20, 0, 90)[one$participant]
  rec <- suppressMessages(spec_from_model(suppressWarnings(
    lme4::lmer(rt ~ cond + (1 | participant) + (1 | item), data = one))))
  expect_identical(attr(rec, "group_mapping"), c(participant = "subject", item = "item"))
  # Written as one nested term, the participants' factor holds the name of the items. It was left
  # out of the candidates, so the items became the subjects and the participants were refused.
  nested <- function(...) attr(suppressMessages(spec_from_model(suppressWarnings(
    lme4::lmer(stats::reformulate(c("cond", ...), "rt"), data = one)))), "group_mapping")
  units <- c("participant:item" = "subject", item = "item")
  expect_identical(nested("(1 | item/participant)"), units)
  expect_identical(nested("(1 | item) + (1 | participant:item)"), units)
  # A factor that sorts these participants and crosses the items is no candidate, since it would
  # leave the participants divided.
  one$day <- (one$participant - 1) %% 4 + 1
  expect_identical(nested("(1 | item/participant)", "(1 | day)"), c(units, day = "day"))
  expect_identical(nested("(1 | participant)", "(1 | item)", "(1 | day)"),
                   c(participant = "subject", item = "item", day = "day"))
  # A factor within the items does not displace participants who cross them.
  d$version <- 2 * d$item + (d$subject <= 5)
  expect_error(read("(1 | participant)", "(1 | item)", "(1 | version)"),
               "cannot carry the random effects of 'version', whose groups hold neither",
               fixed = TRUE)
})

test_that("the variables of a nested grouping factor are read however lme4 writes it", {
  expect_identical(.group_parts("subject"), "subject")
  expect_identical(.group_parts("subject:site"), c("subject", "site"))
  # Parentheses round the outer factors, and backticks round a name that is not syntactic.
  expect_identical(.group_parts("subject:(class:school)"), c("subject", "class", "school"))
  expect_identical(.group_parts("`subject id`:cond"), c("subject id", "cond"))
  expect_identical(.group_parts("a-b"), "a-b")
  # With such a name, the interaction was taken as the subjects.
  skip_if_not_installed("lme4")
  set.seed(4)
  d <- expand.grid(trial = 1:6, cond = factor(c("a", "b")), subject = 1:12)
  d$rt <- 600 + rnorm(12, 0, 50)[d$subject] +
    rnorm(24, 0, 60)[(d$subject - 1) * 2 + as.integer(d$cond)] + rnorm(144, 0, 80)
  d[["subject id"]] <- d$subject
  fit <- lme4::lmer(rt ~ cond + (1 | `subject id`) + (1 | `subject id`:cond), data = d)
  expect_error(spec_from_model(fit), paste0(
    "cannot carry the random effects of '`subject id`:cond', whose groups do not hold whole ",
    "subjects, since a specification has no field for them. Refit the model with a random slope ",
    "in place of this term, (1 + cond | `subject id`)."), fixed = TRUE)
})

test_that("spec_from_model warns when each unit it takes is split by a design variable", {
  skip_if_not_installed("lme4")
  set.seed(4)
  d <- expand.grid(item = 1:10, cond = factor(c("a", "b")), subject = 1:12)
  d$rt <- 600 + 30 * (d$cond == "b") + rnorm(12, 0, 50)[d$subject] + rnorm(10, 0, 40)[d$item] +
    rnorm(240, 0, 80)
  fit <- function(..., data = d) suppressMessages(
    lme4::lmer(stats::reformulate(c("cond", ...), "rt"), data = data))
  # Without (1 | subject) beside it, the term gives the subjects, so that 12 of them came back as 24
  # and their condition as one between subjects, without a word.
  said <- function(n, group, unit, id, k) paste0(
    "spec_from_model() took the ", n, " groups of '", group, "' as the ", unit, "s, so 'cond' ",
    "varies between ", unit, "s in the returned specification. The same values of '", id,
    "' occur with several values of 'cond'. If they are the same ", unit, "s, the pilot had ", k,
    " ", unit, "s, and 'cond' varied within them. The model then needs the random slope (1 + cond | ",
    id, ") in place of this term. If the numbering starts again with each value of 'cond', the ",
    "reading is right, and ", unit, "s numbered without repeats avoid this warning.")
  w <- capture_warnings(rec <- suppressMessages(
    spec_from_model(fit("(1 | subject:cond)", "(1 | item)"))))
  expect_identical(w, said(24, "subject:cond", "subject", "subject", 12))
  expect_identical(rec$units$subject$n, 24L)
  expect_identical(rec$factors[[1]]$between, "subject")
  w <- capture_warnings(rec <- suppressMessages(
    spec_from_model(fit("(1 | subject)", "(1 | cond:item)"))))
  expect_identical(w, said(20, "cond:item", "item", "item", 10))
  expect_identical(rec$factors[[1]]$between, "item")
  # The number that restarts in each group reads right, and so does one without repeats, which draws
  # no warning.
  between <- d[(d$subject <= 6) == (d$cond == "a"), ]
  between$sid <- (between$subject - 1) %% 6 + 1
  w <- capture_warnings(rec <- suppressMessages(
    spec_from_model(fit("(1 | cond:sid)", "(1 | item)", data = between))))
  expect_identical(w, said(12, "cond:sid", "subject", "sid", 6))
  expect_identical(rec$units$subject$n, 12L)
  expect_no_warning(rec <- suppressMessages(
    spec_from_model(fit("(1 | cond:subject)", "(1 | item)", data = between))))
  expect_identical(rec$units$subject$n, 12L)
  # A condition between subjects leaves the placement out of the warning on the items.
  w <- capture_warnings(suppressMessages(
    spec_from_model(fit("(1 | subject)", "(1 | item:cond)", data = between))))
  expect_match(w, "took the 20 groups of 'item:cond' as the items. The same values", fixed = TRUE)
})

test_that("a condition that the fixed effects hold under another name is found in the data", {
  skip_if_not_installed("lme4")
  # model_data() gives the condition `cond` a contrast column `effect`, which is what the fixed
  # effects hold, while the grouping factor can hold `cond` itself.
  set.seed(4)
  d <- expand.grid(item = 1:10, cond = factor(c("a", "b")), subject = 1:12)
  d$effect <- ifelse(d$cond == "b", 0.5, -0.5)
  d$age <- 20 + d$subject
  d$rt <- 600 + 30 * d$effect + rnorm(12, 0, 50)[d$subject] + rnorm(10, 0, 40)[d$item] +
    rnorm(24, 0, 60)[(d$subject - 1) * 2 + as.integer(d$cond)] + rnorm(240, 0, 80)
  d$participant <- d$subject
  read <- function(...) suppressMessages(spec_from_model(suppressWarnings(
    lme4::lmer(stats::reformulate(c(...), "rt"), data = d))))
  for (x in c("effect", "factor(cond)", "scale(effect)", "(cond == \"b\")")) {
    w <- capture_warnings(rec <- read(x, "age", "(1 | subject:cond)", "(1 | item)"))
    expect_length(w, 1L)
    column <- sub("^[(](.*)[)]$", "\\1", x)
    expect_match(w, paste0("24 groups of 'subject:cond' as the subjects, so '", column, "' varies"),
                 fixed = TRUE)
    expect_match(w, paste0("the random slope (1 + ", x, " | subject) in place"), fixed = TRUE)
    # Beside a term for the subjects, the message proposes the slope that a formula can hold.
    for (id in c("subject", "participant"))
      expect_error(read(x, sprintf("(1 | %s)", id), sprintf("(1 | %s:cond)", id), "(1 | item)"),
                   sprintf("in place of this term, (1 + %s | %s).", x, id), fixed = TRUE)
  }
  # Two contrast columns of a condition of three levels stand for it together.
  d3 <- expand.grid(item = 1:9, cond = factor(c("a", "b", "c")), subject = 1:12)
  d3$c1 <- c(-1, 1, 0)[d3$cond]
  d3$c2 <- c(-1, 0, 1)[d3$cond]
  d3$rt <- 600 + rnorm(12, 0, 50)[d3$subject] + rnorm(36, 0, 60)[interaction(d3$cond, d3$subject)] +
    rnorm(324, 0, 80)
  fit <- lme4::lmer(rt ~ c1 + c2 + (1 | subject) + (1 | subject:cond), data = d3)
  expect_error(spec_from_model(fit), "in place of this term, (1 + c1 + c2 | subject).",
               fixed = TRUE)
  # The slope of two crossed contrasts holds the variation of four cells only with their
  # interaction, whose standard error would otherwise be a third of what it is.
  d4 <- expand.grid(trial = 1:6, cell = factor(1:4), subject = 1:15)
  d4$a <- c(-0.5, 0.5, -0.5, 0.5)[d4$cell]
  d4$b <- c(-0.5, -0.5, 0.5, 0.5)[d4$cell]
  d4$rt <- 600 + rnorm(15, 0, 50)[d4$subject] + rnorm(60, 0, 60)[interaction(d4$cell, d4$subject)] +
    rnorm(360, 0, 80)
  fit <- lme4::lmer(rt ~ a * b + (1 | subject) + (1 | subject:cell), data = d4)
  expect_error(spec_from_model(fit), "in place of this term, (1 + a * b | subject).", fixed = TRUE)
  se <- function(m) sqrt(diag(as.matrix(stats::vcov(m))))[["a:b"]]
  expect_equal(se(suppressMessages(suppressWarnings(
    lme4::lmer(rt ~ a * b + (1 + a * b | subject), data = d4)))), se(fit), tolerance = 0.1)
  # A trend does not hold the variation between sessions, so these are not a condition. Under the
  # name that the trend has, the slope is that of the sessions as a factor.
  s5 <- expand.grid(item = 1:6, session = 1:5, participant = 1:8)
  s5$time <- s5$session * 1.5
  s5$rt <- 600 + 5 * s5$time + rnorm(8, 0, 50)[s5$participant] + rnorm(6, 0, 40)[s5$item] +
    rnorm(40, 0, 60)[(s5$participant - 1) * 5 + s5$session] + rnorm(240, 0, 60)
  rec <- suppressMessages(spec_from_model(
    lme4::lmer(rt ~ time + (1 | participant/session) + (1 | item), data = s5)))
  expect_identical(attr(rec, "group_mapping"), c("session:participant" = "subject", item = "item",
                                                 participant = "participant"))
  fit <- lme4::lmer(rt ~ session + (1 | participant) + (1 | participant:session), data = s5)
  expect_error(spec_from_model(fit), "in place of this term, (1 + factor(session) | participant).",
               fixed = TRUE)
  # A site groups the subjects, also when each site had one level of the condition.
  s <- d[(d$subject <= 6) == (d$cond == "a"), ]
  s$site <- as.integer(s$cond)
  s$sid <- (s$subject - 1) %% 6 + 1
  fit <- suppressWarnings(suppressMessages(
    lme4::lmer(rt ~ effect + (1 | site/sid) + (1 | item), data = s)))
  expect_no_warning(rec <- suppressMessages(spec_from_model(fit)))
  expect_identical(rec$units$subject$n, 12L)
})

test_that("spec_from_model refuses a grouping factor that divides both units", {
  skip_if_not_installed("lme4")
  set.seed(4)
  d <- expand.grid(item = 1:15, cond = factor(c("a", "b")), subject = 1:24)
  d$rt <- 600 + 30 * (d$cond == "b") +
    rnorm(48, 0, 60)[(d$subject - 1) * 2 + as.integer(d$cond)] +
    rnorm(15, 0, 20)[d$item] + rnorm(720, 0, 80)
  d$participant <- d$subject
  d$stim <- d$item
  fit <- function(...) suppressMessages(
    lme4::lmer(stats::reformulate(c("cond", ...), "rt"), data = d))
  said <- function(term, slope = NULL) paste0(
    "spec_from_model() cannot carry the random effects of '", term, "', whose groups hold neither ",
    "whole subjects nor whole items, since a specification has no field for them. Refit the model ",
    if (is.null(slope)) "without this term."
    else paste0("with a random slope in place of this term, ", slope, "."))
  # The term gives each subject an effect of its own in each condition. It was recorded as grouping
  # subjects, which gave each subject one draw for both conditions, so the data lacked the variation
  # of the effect between subjects and power was overstated.
  crossed <- fit("(1 | subject)", "(1 | subject:cond)", "(1 | item)")
  expect_error(spec_from_model(crossed), said("subject:cond", "(1 + cond | subject)"),
               fixed = TRUE)
  expect_error(spec_from_model(fit("(1 | subject)", "(1 | item)", "(1 | cond:item)")),
               said("cond:item", "(1 + cond | item)"), fixed = TRUE)
  # With other names, the largest grouping factor, 'cond:participant', was taken as 48 subjects.
  expect_error(spec_from_model(fit("(1 | participant)", "(1 | cond:participant)", "(1 | stim)")),
               said("cond:participant", "(1 + cond | participant)"), fixed = TRUE)
  expect_error(spec_from_model(fit("(1 | participant)", "(1 | stim)", "(1 | stim:cond)")),
               said("stim:cond", "(1 + cond | stim)"), fixed = TRUE)
  # Subjects or items that a nested factor gives take the slope over that factor.
  d$site <- (d$subject - 1) %/% 6 + 1
  d$set <- (d$item - 1) %/% 5 + 1
  nested <- function(...) tryCatch(suppressWarnings(suppressMessages(spec_from_model(fit(...)))),
                                   error = conditionMessage)
  expect_identical(nested("(1 | site/subject)", "(1 | subject:cond)", "(1 | item)"),
                   said("subject:cond", "(1 + cond | subject:site)"))
  expect_identical(nested("(1 | subject)", "(1 | set/item)", "(1 | item:cond)"),
                   said("item:cond", "(1 + cond | item:set)"))
  # Numbers that restart in each site name other subjects, so no slope holds the variation.
  d$sid <- (d$subject - 1) %% 6 + 1
  expect_identical(nested("(1 | site/sid)", "(1 | sid:cond)", "(1 | item)"), said("sid:cond"))
  # No slope stands in for a term that holds both units.
  expect_error(spec_from_model(fit("(1 | subject)", "(1 | item)", "(1 | subject:item)")),
               said("subject:item"), fixed = TRUE)
  expect_error(spec_from_model(fit("(1 | participant)", "(1 | stim)", "(1 | participant:stim)")),
               said("participant:stim"), fixed = TRUE)
  # Without items, the message speaks of subjects only.
  expect_error(spec_from_model(fit("(1 | subject)", "(1 | subject:cond)")),
               "'subject:cond', whose groups do not hold whole subjects, since", fixed = TRUE)

  # The model that the message proposes keeps the standard error of the effect, which follows from
  # the returned specification.
  slope <- fit("(1 + cond | subject)", "(1 | item)")
  rec <- suppressMessages(spec_from_model(slope))
  se <- sqrt(rec$random$subject$slopes$condb^2 / 24 + 2 * rec$response$sigma^2 / (24 * 15))
  expect_equal(se, sqrt(stats::vcov(crossed)["condb", "condb"]), tolerance = 0.01)
})

test_that("spec_from_model reads the contrasts that the model was fitted with", {
  skip_if_not_installed("lme4")
  set.seed(1)
  d <- expand.grid(item = 1:8, subject = 1:12, primed = factor(0:1),
                   size = factor(c("s", "m", "l")))
  d$rt <- 600 - 40 * (d$primed == 1) + 25 * (d$size == "l") + rnorm(12, 0, 50)[d$subject] +
    rnorm(8, 0, 20)[d$item] + rnorm(576, 0, 100)
  d$word <- as.character(d$size)
  # The mean of each level of the one factor in the specification, and the model's own.
  spec_means <- function(rec) {
    f <- rec$factors[[1]]
    by_column <- lapply(names(f$contrasts),
                        function(k) rec$fixed$coefficients[[k]] * f$contrasts[[k]])
    stats::setNames(rec$fixed$intercept + Reduce(`+`, by_column), f$levels)
  }
  model_means <- function(fit) {
    x <- stats::model.frame(fit)[[2]]
    vapply(split(stats::predict(fit, re.form = NA), x), `[[`, 0, 1L)
  }
  same_means <- function(fit) {
    rec <- suppressMessages(spec_from_model(fit))
    expect_equal(spec_means(rec), model_means(fit), tolerance = 1e-10)
    rec
  }
  # With the levels 0 and 1, the column 'primed1' of sum coding was read with treatment coding,
  # which halved the effect and turned its sign round. Other levels stopped the call.
  two <- d[d$size == "s", ]
  rec <- same_means(lme4::lmer(rt ~ primed + (1 | subject) + (1 | item), data = two,
                               contrasts = list(primed = "contr.sum")))
  expect_identical(rec$factors[[1]]$contrasts, list(primed1 = c(1, -1)))
  three <- d[d$primed == 0, ]
  same_means(lme4::lmer(rt ~ word + (1 | subject) + (1 | item), data = three,
                        contrasts = list(word = stats::contr.helmert)))
  # The option may be set for the fit alone.
  old <- options(contrasts = c("contr.sum", "contr.poly"))
  summed <- tryCatch(suppressMessages(lme4::lmer(rt ~ primed + (1 + primed | subject), data = two)),
                     finally = options(old))
  rec <- same_means(summed)
  expect_identical(names(rec$random$subject$slopes), "primed1")
  # A matrix with fewer columns than the factor has degrees of freedom, whether it comes with the
  # argument or with the column.
  one <- matrix(c(-1, 0, 1) / 2, 3, dimnames = list(NULL, ".trend"))
  f <- rt ~ size + (1 | subject) + (1 | item)
  by_argument <- same_means(lme4::lmer(f, data = three, contrasts = list(size = one)))
  stats::contrasts(three$size, 1) <- one
  by_column <- same_means(lme4::lmer(f, data = three))
  expect_identical(by_argument$factors[[1]]$contrasts, list(size.trend = c(-0.5, 0, 0.5)))
  expect_equal(by_argument, by_column)
})

test_that("spec_from_model refuses a coding that the random slope does not share", {
  skip_if_not_installed("lme4")
  set.seed(2)
  d <- expand.grid(item = 1:8, subject = 1:12, primed = factor(0:1))
  d$rt <- 600 - 40 * (d$primed == 1) + rnorm(12, 0, 50)[d$subject] +
    rnorm(12, 0, 60)[d$subject] * (d$primed == 1) + rnorm(192, 0, 100)
  # lme4 applies the `contrasts` argument to the fixed effects only. The slope 'primed1' then
  # belongs to a column of 0 and 1, and the effect 'primed1' to one of 1 and -1.
  f <- rt ~ primed + (1 + primed | subject)
  fit <- suppressMessages(lme4::lmer(f, data = d, contrasts = list(primed = "contr.sum")))
  expect_error(suppressMessages(spec_from_model(fit)), paste0(
    "spec_from_model() cannot carry the coding of 'primed'. The `contrasts` argument gave it to ",
    "the fixed effects only, and the random slope of 'primed' kept the coding of the data column. ",
    "Set the coding on the column, which has to be a factor, as in contrasts(data$primed) <- ",
    "\"contr.sum\", and refit the model without the argument."), fixed = TRUE)
  own <- matrix(c(-0.5, 0.5), 2)
  fit <- suppressMessages(lme4::lmer(f, data = d, contrasts = list(primed = own)))
  expect_error(suppressMessages(spec_from_model(fit)),
               "contrasts(data$primed) <- m for a matrix m, and refit", fixed = TRUE)
  # An argument for another factor leaves this one alone, whose coding came from the option in both
  # parts. The option is back at its default when the fit is read.
  d$size <- factor(ifelse(d$item > 4, "l", "s"))
  old <- options(contrasts = c("contr.sum", "contr.poly"))
  fit <- tryCatch(suppressMessages(
    lme4::lmer(rt ~ primed + size + (1 + primed | subject), data = d,
               contrasts = list(size = "contr.treatment"))), finally = options(old))
  rec <- suppressMessages(spec_from_model(fit))
  expect_identical(lapply(rec$factors, `[[`, "contrasts"),
                   list(list(primed1 = c(1, -1)), list(sizes = c(0, 1))))
  # An argument that can no longer be evaluated may have named the factor, so the call still stops.
  local({
    coding <- list(primed = "contr.sum")
    fit <<- suppressMessages(lme4::lmer(f, data = d, contrasts = coding))
  })
  expect_error(suppressMessages(spec_from_model(fit)), "cannot carry the coding of 'primed'",
               fixed = TRUE)
  # The same coding given twice is no obstacle.
  fit <- suppressMessages(lme4::lmer(f, data = d, contrasts = list(primed = "contr.treatment")))
  rec <- suppressMessages(spec_from_model(fit))
  expect_identical(rec$factors[[1]]$contrasts, list(primed1 = c(0, 1)))
  # Set on the column as the message says, the coding serves both parts, and the specification gives
  # the standard error of the effect, here half the difference between the conditions.
  stats::contrasts(d$primed) <- "contr.sum"
  fit <- suppressMessages(lme4::lmer(f, data = d))
  rec <- suppressMessages(spec_from_model(fit))
  expect_identical(rec$factors[[1]]$contrasts, list(primed1 = c(1, -1)))
  se <- sqrt(rec$random$subject$slopes$primed1^2 / 12 + rec$response$sigma^2 / 192)
  expect_equal(se, sqrt(stats::vcov(fit)["primed1", "primed1"]), tolerance = 1e-3)
})

test_that("spec_from_model carries the repeated trials of a pilot without random items", {
  skip_if_not_installed("lme4")
  set.seed(5)
  d <- expand.grid(trial = 1:20, cond = c("a", "b"), subject = 1:12)
  d$grp <- factor(d$subject %% 2)
  d$x <- rnorm(480)
  d$y <- 500 + 30 * (d$cond == "b") + rnorm(12, 0, 50)[d$subject] + 5 * d$x + rnorm(480, 0, 100)
  fit <- function(formula, data = d) suppressMessages(lme4::lmer(formula, data = data))
  # The specification held one trial per subject and condition, 24 rows for the pilot's 480, so the
  # power computed from it was far too low.
  out <- sfm_said(spec_from_model(fit(y ~ cond + (1 | subject))))
  rec <- out$value
  expect_identical(rec$units, list(subject = list(n = 12L), item = list(n = 20L)))
  expect_identical(rec$factors[[1]]$vary_within, c("subject", "item"))
  expect_identical(names(rec$random), "subject")
  expect_true(any(out$said == paste0(
    "spec_from_model() found about 40 observations per subject, so units.item carries 20 trials ",
    "for each of the 2 cells of the within factors. The pilot's model has no random effects of ",
    "items, and neither have these trials.")))
  sim <- expect_no_warning(simulate_design(rec))
  expect_identical(nrow(sim), nrow(d))
  expect_true(all(table(sim$subject, sim$cond) == 20L))
  expect_identical(deparse1(model_formula(rec)), ".y ~ condb + (1 | subject)")
  # Without a within factor, the trials are those of a subject. A predictor measured on every trial
  # takes a new value on each.
  out <- sfm_said(spec_from_model(fit(y ~ x + grp + (1 | subject)), n_subject = 30))
  expect_true(any(grepl("subject, so units.item carries 40 trials for each. The pilot's",
                        out$said, fixed = TRUE)))
  expect_identical(out$value$units$item$n, 40L)
  sim <- simulate_design(out$value)
  expect_identical(nrow(sim), 30L * 40L)
  expect_identical(anyDuplicated(sim$x), 0L)
  # Cells of unequal size, as when one condition is rare, keep the pilot's number of observations.
  rare <- d[d$cond == "a" | d$trial <= 4, ]
  out <- sfm_said(spec_from_model(fit(y ~ cond + (1 | subject), rare)))
  expect_identical(nrow(simulate_design(out$value)), nrow(rare))
  expect_true(any(grepl(paste0("within factors, as many in each, where the pilot's cells held ",
                               "from 4 to 20. The pilot's model"), out$said, fixed = TRUE)))
  # The trials are not items of the pilot, so n_item does not set their number.
  expect_error(spec_from_model(fit(y ~ cond + (1 | subject)), n_item = 40),
               "no second crossed grouping factor to treat as items", fixed = TRUE)
})

test_that("spec_from_model warns about the repeated trials it cannot carry", {
  skip_if_not_installed("lme4")
  set.seed(6)
  d <- expand.grid(rep = 1:4, item = 1:8, cond = factor(c("a", "b")), subject = 1:10)
  d$y <- 500 + 30 * (d$cond == "b") + rnorm(10, 0, 50)[d$subject] + rnorm(8, 0, 30)[d$item] +
    rnorm(640, 0, 100)
  fit <- function(formula, data = d) suppressMessages(lme4::lmer(formula, data = data))
  f <- y ~ cond + (1 | subject) + (1 | item)
  average <- paste0(" To plan the pilot's observations, average those of each cell in its data, ",
                    "so that each row holds a mean, and refit the model.")
  w <- capture_warnings(rec <- suppressMessages(spec_from_model(fit(f))))
  expect_identical(w, paste0(
    "spec_from_model(): the pilot holds several observations per cell of its design (640 ",
    "observations in 160 cells), but the returned specification simulates one, so the power ",
    "computed from it is too low. A specification has no field for repeated trials of an item.",
    average))
  expect_identical(nrow(simulate_design(rec)), 160L)
  # Averaged as the warning says, the pilot keeps its precision, and nothing is left out.
  means <- stats::aggregate(y ~ cond + item + subject, data = d, FUN = mean)
  expect_no_warning(rec <- suppressMessages(spec_from_model(fit(f, means))))
  expect_identical(nrow(simulate_design(rec)), nrow(means))
  se <- function(fit) sqrt(stats::vcov(fit)["condb", "condb"])
  expect_equal(se(fit(f, means)), se(fit(f)), tolerance = 0.15)
  # A pilot with excluded rows has fewer observations than the specification simulates, so a row or
  # two entered twice take nothing from its power.
  some <- means[sort(sample(160, 120)), ]
  some <- rbind(some, some[1:2, ])
  expect_no_warning(rec <- suppressMessages(spec_from_model(fit(f, some))))
  expect_identical(nrow(simulate_design(rec)), 160L)
  # Every cell of half the subjects' items, each four times, is more than it simulates.
  expect_warning(suppressMessages(spec_from_model(fit(f, d[(d$item + d$subject) %% 2 == 0, ]))),
                 "(320 observations in 80 cells)", fixed = TRUE)
  # Averaging would lose a predictor that changes within a cell, but not one with a value per cell.
  f <- y ~ cond + x + (1 | subject) + (1 | item)
  d$x <- rnorm(640)
  w <- capture_warnings(suppressMessages(spec_from_model(fit(f))))
  expect_match(w, "too low. A specification has no field for repeated trials of an item.$")
  d$x <- rep(rnorm(160), each = 4)
  w <- capture_warnings(suppressMessages(spec_from_model(fit(f))))
  expect_match(w, average, fixed = TRUE)

  # Without random items, the trials take the unit 'item', unless the model has a term of that name.
  w <- capture_warnings(rec <- suppressMessages(
    spec_from_model(fit(y ~ cond + item + (1 | subject)))))
  expect_match(w, paste0(
    "(640 observations in 20 cells), but the returned specification simulates one, so the power ",
    "computed from it is too low. A specification holds repeated trials as units named 'item', a ",
    "name that the pilot's model uses already. To plan them, rename 'item' in the pilot's data, ",
    "refit the model and call spec_from_model() again."), fixed = TRUE)
  expect_null(rec$units$item)
  d$position <- d$item
  expect_no_warning(rec <- suppressMessages(
    spec_from_model(fit(y ~ cond + position + (1 | subject)))))
  expect_identical(rec$units$item$n, 32L)
  # Too few repeated rows to make two trials per cell draw the warning too.
  few <- means[c(seq_len(nrow(means)), 1:8), ]
  few <- few[few$item == 1, ]
  w <- capture_warnings(rec <- suppressMessages(
    spec_from_model(fit(y ~ cond + (1 | subject), few))))
  expect_match(w, paste0("computed from it is too low.", average), fixed = TRUE)
  expect_null(rec$units$item)
})

test_that("spec_from_model refuses what it cannot read, saying what to do instead", {
  skip_if_not_installed("lme4")
  # No random effects: the part of a specification hardest to guess is missing.
  lmfit <- stats::lm(y ~ x, data = data.frame(x = 1:20, y = rnorm(20)))
  expect_error(spec_from_model(lmfit), "A model with no random effects", fixed = TRUE)
  # A generalised model keeps its random effects on the link scale.
  gdat <- data.frame(y = rep(c(0L, 1L), 20), g = factor(rep(1:8, each = 5)))
  gfit <- suppressWarnings(suppressMessages(
    lme4::glmer(y ~ 1 + (1 | g), data = gdat, family = stats::binomial())))
  expect_error(spec_from_model(gfit), "fitted with glmer()", fixed = TRUE)
  # Not a model at all.
  expect_error(spec_from_model(42), "not an object of class 'numeric'", fixed = TRUE)
})

test_that("a pilot's columns may have names that a formula quotes", {
  # R writes the coefficient of such a column in backticks. The backticks went into the
  # specification's keys, which then named no column, so the call stopped.
  skip_if_not_installed("lme4")
  set.seed(8)
  d <- expand.grid(item = 1:12, subject = 1:16)
  d$type <- factor(ifelse(d$item > 6, "word", "nonword"))
  d$freq <- stats::rnorm(12)[d$item]
  d$site <- (d$subject - 1) %/% 4
  d$rt <- 0.3 * d$freq + 0.4 * (d$type == "word") + stats::rnorm(16, 0, 0.5)[d$subject] +
    stats::rnorm(192)
  d[["reaction time"]] <- d$rt
  d[["word type"]] <- d$type
  d[["log-freq"]] <- d$freq
  d[["test site"]] <- d$site
  read <- function(formula, ...)
    suppressWarnings(suppressMessages(spec_from_model(lme4::lmer(formula, d), ...)))
  odd <- read(`reaction time` ~ `word type` * `log-freq` + (1 + `log-freq` || subject) +
                (1 | item) + (1 | `test site`))
  plain <- read(rt ~ type * freq + (1 + freq || subject) + (1 | item) + (1 | site))
  expect_named(odd$fixed$coefficients,
               c("word typeword", "log-freq", "word typeword:log-freq"))
  expect_named(odd$random$subject$slopes, "log-freq")
  expect_identical(odd$response$name, "reaction time")
  # The same design as under plain names, with the same numbers.
  renamed <- jsonlite::toJSON(unclass(odd)[names(odd)], digits = NA, auto_unbox = TRUE)
  for (n in list(c("reaction time", "rt"), c("word type", "type"), c("log-freq", "freq"),
                 c("test site", "site")))
    renamed <- gsub(n[1], n[2], renamed, fixed = TRUE)
  expect_identical(as.character(renamed), as.character(
    jsonlite::toJSON(unclass(plain)[names(plain)], digits = NA, auto_unbox = TRUE)))
  # The safeguard value is read under the fit's own name for the coefficient.
  careful <- read(`reaction time` ~ `log-freq` + (1 | subject), effects = "safeguard")
  expect_gt(careful$fixed$coefficients[["log-freq"]], 0)
  # A column computed by a call that quotes a name keeps the call as its name.
  scaled <- read(rt ~ scale(`log-freq`) + (1 | subject))
  expect_named(scaled$fixed$coefficients, "scale(`log-freq`)")
  expect_identical(deparse(model_formula(scaled)),
                   ".y ~ `scale(\\`log-freq\\`)` + (1 | subject)")
})
