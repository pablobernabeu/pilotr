# Headless test of the live Shiny reactive graph via shiny::testServer (no browser). Drives
# the real server in the installed-package app dir: sets inputs, checks the JSON output,
# triggers Simulate and the (synchronous, from-source) power analysis and power curve. A staged
# copy of the browser build is then driven for the text it gives the designs its power tab cannot
# analyse. tests/testthat/test-run-app.R covers run_app() and the asynchronous path, which needs
# the package's namespace.

library(shiny)
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
app_dir <- file.path(here, "..", "inst", "app")

ok <- TRUE
check <- function(cond, msg) { cat(if (cond) "  [PASS] " else "  [FAIL] ", msg, "\n", sep = ""); ok <<- ok && cond }
# The sign both apps print between Type M and its standard error, built here so that this file
# stays ASCII.
plus_minus <- intToUtf8(0xB1)

# The designs whose not-supported text both apps route, built with the app's own build_spec().
# They are crossed reaction times and crossed accuracy with one within factor, a Likert and a
# proportion design between subjects, a Gaussian design crossed with items that has no within
# factor, a Gaussian design within subjects without items and a lognormal design between subjects
# that declares no random effect.
route_designs <- function(build_spec) {
  rt <- build_spec(list(name = "rt", seed = 1, design_kind = "within", include_items = TRUE,
                        n_subject = 12, n_item = 8, factor_name = "cond", lev1 = "a",
                        lev2 = "b", intercept = 6, effect = 0.1, subj_int_sd = 0.1,
                        subj_slope_sd = 0, item_int_sd = 0.1, item_slope_sd = 0,
                        family = "shifted_lognormal", resp_name = "", sigma = 0.3,
                        shift = 200))
  acc <- rt
  acc$response <- list(family = "bernoulli", name = "accuracy")
  acc$fixed$intercept <- 1
  between <- function(family, ...)
    build_spec(list(name = family, seed = 1, design_kind = "between", n_subject = 40,
                    factor_name = "group", lev1 = "a", lev2 = "b", intercept = 0,
                    effect = 0.8, family = family, resp_name = "", ...))
  crossed <- between("gaussian", sigma = 1)
  crossed$units$item <- list(n = 20L)
  crossed$random <- list(subject = list(intercept_sd = 1), item = list(intercept_sd = 0.3))
  subjects <- build_spec(list(name = "subjects", seed = 1, design_kind = "within",
                              include_items = FALSE, n_subject = 12, factor_name = "cond",
                              lev1 = "a", lev2 = "b", intercept = 0, effect = 0.5,
                              subj_int_sd = 0.5, subj_slope_sd = 0, family = "gaussian",
                              resp_name = "", sigma = 1))
  list(rt = rt, acc = acc, likert = between("ordinal", thresholds = "-1, 0, 1"),
       prop = between("beta", phi = 8), crossed = crossed, subjects = subjects,
       fixed = between("lognormal", sigma = 0.5))
}

# The power at each point of an app's curve, worked out from the size and seed the curve gives
# that point. Both apps put the engine in the global environment, which is where this finds
# power_design() and replicate_seeds().
power_at_points <- function(spec, curve, n_sims) {
  vapply(seq_along(curve$grid), function(j) {
    s <- spec
    s$units$subject$n <- as.integer(curve$grid[j])
    s$seed <- curve$seeds[j]
    power_design(s, n_sims = n_sims)$power
  }, numeric(1))
}

# The power curve starts from half, three quarters, one, one and a half and twice N subjects. Each
# point takes the next of replicate_seeds(seed, 10) in the order the points are computed, which is
# the starting grid in increasing order, then any points added above it in increasing order, then
# any added below it in decreasing order. A point added below therefore never changes the seed of
# a point already computed. These are the seeds the points of `grid` should carry by that rule.
expected_seeds <- function(seed, n, grid) {
  start <- unique(pmax(4, round(n * c(0.5, 0.75, 1, 1.5, 2))))
  run_order <- c(start, sort(grid[grid > max(start)]),
                 sort(grid[grid < min(start)], decreasing = TRUE))
  replicate_seeds(seed, 10)[match(grid, run_order)]
}

# Stand-ins for power_design() of known power, so that the checks of how the curve extends its
# grid run in moments. Each gives the power at n subjects. They are not flat, since a curve whose
# power is the same at every point is refused for having no trend before anything else is asked of
# it. `crossing` is the normal approximation to the power of the default design, a Gaussian effect
# of 5 with an SD of 10, which crosses 0.80 at 125.6 subjects.
stand_ins <- list(
  below = function(n) 0.1 + n / 10000,
  above = function(n) 0.95 + n / 10000,
  crossing = function(n) pnorm(0.25 * sqrt(n) - 1.96))

# Puts a stand-in for power_design() in the global environment, where both apps look for the
# engine, and records the size and seed of each call in `calls`. The app sources the engine there
# again whenever a session starts, so this is called inside the session, and `restore` returns the
# engine's own function.
stub_power <- function(power, calls) {
  real <- get("power_design", envir = globalenv())
  calls$n <- numeric(0)
  calls$seed <- numeric(0)
  assign("power_design", function(spec, n_sims = 1000, ...) {
    calls$n <- c(calls$n, spec$units$subject$n)
    calls$seed <- c(calls$seed, spec$seed)
    list(power = power(spec$units$subject$n))
  }, envir = globalenv())
  function() assign("power_design", real, envir = globalenv())
}

# The analytic sample size of the default design, from the two-sample t-test that power_design()
# simulates, which both apps print beside the curve's own solve.
analytic_default <- 2 * stats::power.t.test(delta = 5, sd = 10, power = 0.8)$n

# The not-supported text sends each design to the analysis that fits it. power_mixed() in R fits
# every family but ordinal and Beta, which go to the Bayesian design analysis. Python's
# power_mixed(), from pilotr 0.4.0, fits any design that declares a random effect and refuses one
# that declares none, and it fits a linear model on the response's own scale. Its lines are
# offered only for a design with a random effect, in a family whose coefficients are on that scale
# (gaussian, ex-Gaussian) or on the log scale it analyses. `out` holds each design's text,
# `opening` the sentence each text starts from.
check_routes <- function(out, opening, app) {
  check(all(vapply(out, grepl, logical(1), pattern = opening, fixed = TRUE)),
        sprintf("%s: every routed design opens with the app's own scope", app))
  check(grepl("power_mixed(spec", out$rt, fixed = TRUE) && grepl("Python", out$rt, fixed = TRUE),
        sprintf("%s: a crossed reaction-time design with one within factor is sent to both packages", app))
  check(grepl("power_mixed(spec", out$acc, fixed = TRUE) && !grepl("Python", out$acc, fixed = TRUE),
        sprintf("%s: a crossed accuracy design is sent to R's power_mixed() alone", app))
  for (nm in c("likert", "prop"))
    check(grepl("generate_design_analysis(", out[[nm]], fixed = TRUE) &&
            grepl("brms_bridge(", out[[nm]], fixed = TRUE) &&
            !grepl("power_mixed(", out[[nm]], fixed = TRUE),
          sprintf("%s: a '%s' design is sent to the Bayesian design analysis", app, nm))
  check(grepl("power_mixed(spec", out$crossed, fixed = TRUE) &&
          grepl("Python", out$crossed, fixed = TRUE),
        sprintf("%s: a crossed design with no within factor is sent to both packages", app))
  check(grepl("power_mixed(spec", out$subjects, fixed = TRUE) &&
          grepl("Python", out$subjects, fixed = TRUE),
        sprintf("%s: a design within subjects without items is sent to both packages", app))
  check(grepl("power_mixed(spec", out$fixed, fixed = TRUE) &&
          !grepl("Python", out$fixed, fixed = TRUE),
        sprintf("%s: a design without random effects is sent to R's power_mixed() alone", app))
}

testServer(app = app_dir, {
  session$setInputs(
    name = "t", seed = 2024, n_subject = 64, design_kind = "between",
    include_items = FALSE, n_item = 24, factor_name = "group",
    lev1 = "control", lev2 = "treatment", intercept = 100, effect = 5,
    family = "gaussian", resp_name = "", sigma = 10)
  check(jsonlite::validate(output$json), "server renders valid JSON spec")
  # Before a run, the power tab gives the app's cap and says where more simulations come from.
  # It said "unlimited once you install the package", inside the installed package's own app,
  # whose cap PILOTR_MAX_SIMS sets.
  po_first <- output$power_out
  cap <- as.integer(Sys.getenv("PILOTR_MAX_SIMS", "5000"))
  check(grepl(sprintf("The app caps the number at %d.", cap), po_first, fixed = TRUE) &&
          grepl("call power_design() directly, or set PILOTR_MAX_SIMS", po_first, fixed = TRUE) &&
          !grepl("unlimited", po_first, fixed = TRUE),
        "before a run, the power tab names the cap and the two ways past it")
  session$setInputs(simulate = 1)
  d <- sim()$data
  check(nrow(d) == 64 && all(c("subject", "group", "score") %in% names(d)), "Simulate produces the 64-row data set")
  session$setInputs(n_sims = 300, run_power = 1)
  po <- output$power_out
  check(grepl("Power", po), "power analysis output rendered")
  cat("  power output:\n", gsub("\n", "\n    ", po), "\n")
  # Every rate is shown with its Monte Carlo error: power with its standard error and Wilson
  # interval, Type S with its Wilson interval and Type M with its standard error. The output
  # gave the bare rates, and Type M rests on the significant replicates alone.
  r <- power_result()
  check(grepl(sprintf("Power        : %.3f (MCSE %.3f; 95%% Wilson [%.3f, %.3f])",
                      r$power, r$power_mcse, r$power_lo, r$power_hi), po, fixed = TRUE),
        "power is shown with its Monte Carlo standard error and Wilson interval")
  check(grepl(sprintf("Type S error : %.4f (95%% Wilson [%.4f, %.4f])",
                      r$type_s, r$type_s_lo, r$type_s_hi), po, fixed = TRUE),
        "Type S is shown with its Wilson interval")
  check(grepl(sprintf("Type M (exag): %.3f %s %.3f (MCSE)",
                      r$type_m, plus_minus, r$type_m_mcse), po, fixed = TRUE),
        "Type M is shown with its Monte Carlo standard error")
  # With no true effect, Type S and Type M are undefined, and so is their uncertainty, so both
  # are shown bare, as before. The click count is set apart from the ones below, since a click
  # that repeats the previous value fires nothing.
  session$setInputs(effect = 0, run_power = 101)
  po0 <- output$power_out
  check(grepl("Type S error : NaN\n", po0, fixed = TRUE) &&
          grepl("Type M (exag): NaN\n", po0, fixed = TRUE) &&
          grepl("(MCSE ", po0, fixed = TRUE),
        "a design with no true effect shows Type S and Type M bare and power with its error")
  session$setInputs(effect = 5)

  # A cleared Simulations box arrives as NA. Clamping it left NA, and power_design() then
  # stopped with "vector size cannot be NA", which says nothing about the emptied box. The
  # count now falls back to the value the box starts at, 1000.
  session$setInputs(n_sims = NA_integer_, run_power = 2)
  po_na <- output$power_out
  check(grepl("Power", po_na), "a cleared Simulations box still runs a power analysis")
  check(grepl("Simulations *: *1000", po_na),
        "a cleared Simulations box falls back to the box's own default of 1000")

  # The same for a value outside the app's range: clamped, never passed through.
  session$setInputs(n_sims = 5L, run_power = 3)
  check(grepl("Simulations *: *100\\b", output$power_out),
        "a count below the minimum is clamped to 100")
  session$setInputs(n_sims = 300, run_power = 4)

  # The power curve gives each point its own seed, so the points it hands target_n() are
  # independent. Every point used to keep the design's seed.
  session$setInputs(n_sims = 100, run_curve = 1)
  pc <- power_curve_data()
  check(identical(pc$seeds, expected_seeds(2024, 64, pc$grid)) &&
          identical(pc$pw, power_at_points(current_spec(), pc, 100)),
        "the power curve gives each point its own seed, in the order the points are computed")
  session$setInputs(n_sims = 300)

  # build_spec() keeps a seed of 2^31 or more, which it used to turn into NA. The caption
  # formatted the seed with %d, which stops on a double outside the integer range.
  session$setInputs(seed = 3e9, simulate = 2)
  check(identical(nrow(sim()$data), 64L) && grepl("(seed 3000000000)", output$dims, fixed = TRUE),
        "a seed of 3e9 simulates and the caption prints it in full")
  session$setInputs(seed = 2024, simulate = 3)

  # advanced: paste a continuous-predictor spec (continuous predictors + interactions) to override
  spec_txt <- paste(readLines(file.path(here, "..", "..", "..", "spec", "examples",
                                        "reading_time_continuous.json")), collapse = "\n")
  session$setInputs(spec_json_in = spec_txt, simulate = 4)
  di <- sim()$data
  check("SyntaxPC" %in% names(di) && nrow(di) == 4000,
        "advanced paste-spec path simulates a continuous-predictor design")

  # Power runs only where the t-test holds, with one row per subject and no shared cluster. The
  # app writes power_design()'s rule out, since the installed app reaches only pilotr's exports,
  # so the two are held together here. Testing the first factor alone let a pasted crossed design
  # through to a t-test of its correlated rows, and let a three-level design stop the observer.
  base <- build_spec(list(name = "b", seed = 1, design_kind = "between", n_subject = 30,
                          factor_name = "group", lev1 = "a", lev2 = "b", intercept = 0,
                          effect = 0.5, family = "gaussian", resp_name = "y", sigma = 1))
  crossed <- base
  crossed$units$item <- list(n = 20L)
  crossed$random <- list(subject = list(intercept_sd = 1), item = list(intercept_sd = 0.3))
  sites <- base
  sites$random <- list(site = list(intercept_sd = 0.5, over = "subject", n = 6L))
  within <- base
  within$factors[[2]] <- list(name = "block", levels = c("x", "y"),
                              contrasts = list(blk = c(-0.5, 0.5)), vary_within = "subject")
  three <- base
  three$factors[[1]]$levels <- c("a", "b", "c")
  three$factors[[1]]$contrasts <- list(effect = c(-1, 0, 1))
  two_by_two <- base
  two_by_two$factors[[2]] <- list(name = "dose", levels = c("low", "high"),
                                  contrasts = list(dose = c(-0.5, 0.5)), between = "subject")
  by_subject <- base
  by_subject$random <- list(subject = list(intercept_sd = 0.5))
  # The last three reach the clauses the others miss. `lognormal` changes the family, and `both`
  # makes the factor vary within subjects as well. `item_entry` adds an item entry, which groups
  # nothing in a design without an item unit.
  lognormal <- base
  lognormal$response <- list(family = "lognormal", name = "y", sigma = 0.3)
  both <- base
  both$factors[[1]]$vary_within <- "subject"
  item_entry <- base
  item_entry$random <- list(item = list(intercept_sd = 0.3))
  designs <- list(base = base, by_subject = by_subject, crossed = crossed, sites = sites,
                  within = within, three = three, two_by_two = two_by_two,
                  lognormal = lognormal, both = both, item_entry = item_entry)
  agree <- vapply(designs, function(s)
    identical(gaussian_two_group(s), is.null(.two_group_refusal(s))), logical(1))
  check(all(agree), paste("the app's power check agrees with power_design()'s on",
                          paste(names(designs), collapse = ", ")))
  # Each refused design follows a power result, so a message left over from an observer that
  # stopped cannot pass for the refusal.
  session$setInputs(n_sims = 100)
  clicks <- 4
  for (nm in c("three", "by_subject", "crossed")) {
    clicks <- clicks + 1
    session$setInputs(spec_json_in = spec_json(designs[[nm]]), run_power = clicks)
    if (identical(nm, "by_subject"))
      check(grepl("Power *: ", output$power_out),
            "a pasted design with one row per subject and a by-subject intercept runs")
    else
      check(grepl("The in-app power backend covers", output$power_out, fixed = TRUE),
            sprintf("a pasted '%s' design gets the not-supported text", nm))
  }

  routes <- route_designs(build_spec)
  out <- list()
  for (nm in names(routes)) {
    clicks <- clicks + 1
    session$setInputs(spec_json_in = spec_json(routes[[nm]]), run_power = clicks)
    out[[nm]] <- output$power_out
  }
  check_routes(out, "The in-app power backend covers", "installed app")

  # Verify runs the script the R script tab shows, in a clean R session, and compares its data,
  # column by column, with what the current specification produces. It used to simulate from
  # the JSON in that session and compare the sums of the response column with a tolerance, so it
  # certified a script it never ran.
  session$setInputs(spec_json_in = "", verify_code = 1)
  vo <- output$verify_out
  cat("  verify:", gsub("\n", " ", vo), "\n")
  check(identical(vo, sprintf(paste0(
          "Reproduces bit for bit in a clean R session: the script's data equal the data the ",
          "current specification produces (%d rows, all columns identical)."),
          nrow(simulate_design(current_spec())))),
        "verify: the exported script reproduces the data bit for bit in a clean R session")

  # A script that does not reproduce the data is caught, and the verdict names where the data
  # first differ. The app sourced the engine into the global environment, which is where Verify
  # finds generate_r_script(), so each stub is put there and the original restored afterwards.
  # The first stub changes one coefficient of the script's specification. The second reverses the
  # script's rows, which leaves unchanged the sum of the response column, all the old check
  # compared.
  real_script <- generate_r_script
  stub <- function(f) assign("generate_r_script", f, envir = globalenv())
  verdicts <- tryCatch({
    stub(function(spec) {
      spec$fixed$coefficients$effect <- spec$fixed$coefficients$effect + 1
      real_script(spec)
    })
    session$setInputs(verify_code = 2)
    coef <- output$verify_out
    stub(function(spec) paste0(real_script(spec),
                               "data <- data[rev(seq_len(nrow(data))), ]\n",
                               "rownames(data) <- NULL\n"))
    session$setInputs(verify_code = 3)
    list(coef = coef, rows = output$verify_out)
  }, finally = stub(real_script))
  cat("  verify, one coefficient changed:", verdicts$coef, "\n")
  cat("  verify, rows reversed:", verdicts$rows, "\n")
  mismatch <- paste0("Does not reproduce in a clean R session: the script's data differ from the ",
                     "data the current specification produces. The first difference is in ")
  check(identical(verdicts$coef, paste0(mismatch, "column 'score', at row 1.")),
        "verify: a script whose specification changes one coefficient is named at its response column")
  check(identical(verdicts$rows, paste0(mismatch, "column 'subject', at row 1.")),
        "verify: a script whose rows come back in reverse order is caught")

  # A specification the engine refuses is reported in the Verify panel. The reference was
  # simulated unguarded, so a cleared N subjects box ended the session at the click.
  session$setInputs(n_subject = NA, verify_code = 4)
  vo_na <- output$verify_out
  cat("  verify, N cleared:", gsub("\n", " ", vo_na), "\n")
  check(!session$isClosed() && startsWith(vo_na, "error: ") &&
          grepl("'units.subject.n' must be a whole number", vo_na, fixed = TRUE),
        "verify: a specification the engine refuses is reported, and the session stays open")
})

# The checks below start a session of their own each time, from the values the controls start at
# with fewer simulations. An error in an observer closes the session, and a check that followed
# it would read a closed session. tests/test_app_lite_server.R makes the same checks of the
# browser build.
start_inputs <- list(
  name = "t", seed = 2024, n_subject = 64, design_kind = "between", include_items = FALSE,
  n_item = 24, factor_name = "group", lev1 = "control", lev2 = "treatment", intercept = 100,
  effect = 5, family = "gaussian", resp_name = "", sigma = 10, n_sims = 100, spec_json_in = "")

# An output as text, or the error it stops with.
shown <- function(value)
  tryCatch(paste(unlist(value), collapse = ""),
           error = function(e) paste("ERROR:", conditionMessage(e)))
# The levels a plot draws along its x axis, from the coordinate map Shiny keeps for clicks and
# brushes, or NULL when the plot stops. A plot by group puts the factor's levels there. After a
# change of factor name, the plot used to draw the response there, without its grouping.
x_levels <- function(value)
  tryCatch(as.character(unlist(value$coordmap$panels[[1]]$domain$discrete_limits$x)),
           error = function(e) NULL)
# The lines write.csv() gives a data frame, which is how the app writes the data download.
csv_lines <- function(d) {
  tf <- tempfile(fileext = ".csv")
  on.exit(unlink(tf))
  write.csv(d, tf, row.names = FALSE)
  readLines(tf)
}

# Two Gaussian designs between subjects, as JSON to paste, that the power tab cannot analyse. A
# factor with three levels is refused by power_design(), and two factors with two levels each are
# refused by validate_spec(), since pilotr would confound them. The three-level design carries a
# seed of its own, 99. build_spec() is the engine's, which the app put in the global environment.
pasted_designs <- function() {
  base <- build_spec(list(name = "pasted", seed = 99, design_kind = "between", n_subject = 60,
                          factor_name = "group", lev1 = "a", lev2 = "b", intercept = 0,
                          effect = 0.5, family = "gaussian", resp_name = "y", sigma = 1))
  three <- base
  three$factors[[1]]$levels <- c("a", "b", "c")
  three$factors[[1]]$contrasts <- list(effect = c(-1, 0, 1))
  two_by_two <- base
  two_by_two$factors[[2]] <- list(name = "dose", levels = c("low", "high"),
                                  contrasts = list(dose = c(-0.5, 0.5)), between = "subject")
  list(three = spec_json(three), two_by_two = spec_json(two_by_two))
}

# The power buttons keep the session open and say why they cannot run. An N of 2 stopped
# power_design() in t.test() with "not enough observations", and a cleared N reached it as NA.
# Either error ended the session, and with it the design. On the curve, an N of 2 left a single
# grid point. A pasted design that load_spec() refuses did nothing, since the refusal reached the
# observer as a validation error, which Shiny drops without a word.
survival <- list(
  list(what = "an N of 2", set = list(n_subject = 2),
       says = "Set N subjects to at least 4 before running power."),
  list(what = "a cleared N", set = list(n_subject = NA),
       says = "Set N subjects to at least 4 before running power."),
  list(what = "a pasted three-level design", paste = "three",
       says = "The in-app power backend covers"),
  list(what = "a pasted 2 x 2 design", paste = "two_by_two",
       says = "are both between 'subject'"))
buttons <- c(run_power = "Run power", run_curve = "Power curve")
for (case in survival) for (button in names(buttons)) {
  testServer(app = app_dir, {
    do.call(session$setInputs, start_inputs)
    if (!is.null(case$set)) do.call(session$setInputs, case$set)
    if (!is.null(case$paste)) session$setInputs(spec_json_in = pasted_designs()[[case$paste]])
    do.call(session$setInputs, setNames(list(1L), button))
    check(!session$isClosed() && grepl(case$says, shown(output$power_out), fixed = TRUE),
          sprintf("installed app: %s keeps the session open when %s is selected, and says why",
                  case$what, buttons[[button]]))
  })
}

# Data, Summary & plot and the data download show the last simulation, labelled with its own seed,
# and a note says when the controls have changed since. Before, a new family or response name
# stopped the summary and the plot, and a new factor name dropped their grouping. The Data tab
# printed the Seed box, and the download simulated afresh from the controls.
moved_on <- paste0(
  "The controls have changed since the last Simulate: the JSON and the specification download ",
  "follow the controls, while the data, summary, plot and data download show the last ",
  "simulation. Select Simulate to bring them together.")
testServer(app = app_dir, {
  do.call(session$setInputs, start_inputs)
  session$setInputs(simulate = 1)
  simulated <- simulate_design(current_spec())
  check(identical(shown(output$sim_note), ""),
        "installed app: no note while the controls match the last simulation")
  changes <- list(list(family = "bernoulli"), list(resp_name = "rt"), list(factor_name = "arm"))
  for (change in changes) {
    do.call(session$setInputs, change)
    label <- sprintf("%s = \"%s\"", names(change), change[[1]])
    check(grepl("Mean (SD) of score by group", shown(output$summary), fixed = TRUE),
          sprintf("installed app: after %s, the summary describes the last simulation", label))
    check(identical(x_levels(output$plot), c("control", "treatment")),
          sprintf("installed app: after %s, the plot draws the last simulation by group", label))
    do.call(session$setInputs, start_inputs[names(change)])
  }
  session$setInputs(seed = 7)
  check(grepl("(seed 2024)", shown(output$dims), fixed = TRUE),
        "installed app: the Data tab gives the seed of the last simulation, not the Seed box's")
  check(grepl(moved_on, shown(output$sim_note), fixed = TRUE),
        "installed app: a note says that the controls have changed since the last Simulate")
  download <- tryCatch(output$dl_data, error = function(e) "")
  check(identical(basename(download), "t_seed2024.csv") &&
          identical(readLines(download), csv_lines(simulated)),
        "installed app: the data download holds the last simulation and is named with its seed")
  session$setInputs(simulate = 2)
  check(grepl("(seed 7)", shown(output$dims), fixed = TRUE) &&
          identical(shown(output$sim_note), ""),
        "installed app: simulating again brings the data and the controls together")
  session$setInputs(spec_json_in = pasted_designs()$three, simulate = 3)
  check(grepl("(seed 99)", shown(output$dims), fixed = TRUE),
        "installed app: a pasted specification is shown with its own seed")
  check(identical(x_levels(output$plot), c("a", "b", "c")),
        "installed app: a pasted three-level design plots its three groups")
})

# Counterbalanced lists, offered for a within design with items, write the specification 0.4 field.
# A box that a change of design hides keeps its value, so build_spec() ignores it where it cannot
# apply. tests/test_app_lite_server.R makes the same checks of the browser build.
within_inputs <- list(
  design_kind = "within", include_items = TRUE, n_subject = 12, n_item = 8, intercept = 6,
  effect = 0.1, sigma = 0.3, subj_int_sd = 0.1, subj_slope_sd = 0.05, subj_corr = 0,
  item_int_sd = 0.1, item_slope_sd = 0.05, item_corr = 0)
testServer(app = app_dir, {
  do.call(session$setInputs, start_inputs)
  do.call(session$setInputs, within_inputs)
  session$setInputs(counterbalance = TRUE, simulate = 1)
  json <- shown(output$json)
  check(grepl("\"counterbalance\": true", json, fixed = TRUE) &&
          grepl("\"spec_version\": \"0.4\"", json, fixed = TRUE),
        "installed app: Counterbalanced lists writes the field and declares 0.4")
  d <- sim()$data
  check(nrow(d) == 12 * 8 && anyDuplicated(d[c("subject", "item")]) == 0,
        "installed app: a counterbalanced design has one row per subject-item pair")
  session$setInputs(design_kind = "between")
  json <- shown(output$json)
  check(!grepl("counterbalance", json, fixed = TRUE) &&
          grepl("\"spec_version\": \"0.3\"", json, fixed = TRUE),
        "installed app: a between design leaves out the hidden, ticked Counterbalanced lists")
})

# The downloads are named after the specification they hold, with "design" for an empty name, as in
# the browser build. The specification and script downloads took the Design name box, so a pasted
# specification was saved under the name in that box, and an emptied box named the three files
# ".json", ".R" and "_seed2024.csv", which are hidden on Unix.
testServer(app = app_dir, {
  do.call(session$setInputs, start_inputs)
  file_name <- function(f) basename(tryCatch(f(), error = function(e) ""))
  download_names <- function()
    c(file_name(function() output$dl_spec), file_name(function() output$dl_rscript),
      file_name(function() output$dl_data))
  session$setInputs(name = "", simulate = 1)
  got <- download_names()
  check(identical(got, c("design.json", "design.R", "design_seed2024.csv")),
        sprintf("installed app: an emptied Design name gives downloads named design (%s)",
                paste(got, collapse = ", ")))
  session$setInputs(name = "my_design", spec_json_in = pasted_designs()$three, simulate = 2)
  got <- download_names()
  check(identical(got, c("pasted.json", "pasted.R", "pasted_seed99.csv")),
        sprintf("installed app: a pasted specification's downloads carry its own name (%s)",
                paste(got, collapse = ", ")))
})

# A specification file and the data are UTF-8 whatever the locale. In a C locale, the app staged a
# pasted specification and wrote its downloads with '<U+00E1>' for an accented letter.
testServer(app = app_dir, {
  do.call(session$setInputs, start_inputs)
  labels <- c("f\u00e1cil", "dif\u00edcil")
  accented <- jsonlite::fromJSON(pasted_designs()$three, simplifyVector = FALSE)
  accented$factors[[1]]$levels[1:2] <- labels
  accented <- as.character(jsonlite::toJSON(accented, auto_unbox = TRUE, digits = NA))
  locale <- Sys.getlocale("LC_CTYPE")
  suppressWarnings(Sys.setlocale("LC_CTYPE", "C"))
  got <- tryCatch({
    session$setInputs(spec_json_in = accented, simulate = 1)
    list(spec = load_spec(output$dl_spec), data = readLines(output$dl_data, encoding = "UTF-8"))
  }, error = function(e) NULL, finally = suppressWarnings(Sys.setlocale("LC_CTYPE", locale)))
  check(identical(unlist(got$spec$factors[[1]]$levels)[1:2], labels),
        "installed app: a pasted specification keeps its accented labels in a C locale")
  data <- simulate_design(got$spec)
  check(all(labels %in% data[[got$spec$factors[[1]]$name]]) &&
          identical(got$data, enc2utf8(csv_lines(data))),
        "installed app: the data download keeps them too, and is otherwise what write.csv() gives")
})

# The power curve extends its grid until the grid brackets the 0.80 target. The grid used to stop
# at twice N subjects, which for the default design is the target itself, 127.5 subjects by
# power.t.test(), so about half of all runs were refused and those that solved were biased low.
# While the top point's power falls short of 0.80 by more than twice its Monte Carlo error, a point
# half as large again is added above it, up to 8 N subjects. While the bottom point's power exceeds
# 0.80 by more than that, a point two thirds its size is added below it, down to 4 subjects. The
# grid holds 10 points at most. tests/test_app_lite_server.R makes the same checks of the browser
# build, whose cap is lower.
extensions <- list(
  list(what = "a power below the target throughout", power = "below",
       grid = c(32, 48, 64, 96, 128, 192, 288, 432, 512),
       says = "does not reach a power of 0.8"),
  list(what = "a power above the target throughout", power = "above",
       grid = c(4, 6, 9, 14, 21, 32, 48, 64, 96, 128),
       says = "does not reach a power of 0.8"),
  list(what = "a power that crosses the target above twice N", power = "crossing",
       grid = c(32, 48, 64, 96, 128, 192),
       says = "Target power 0.80: N = 126 subjects"))
reference <- sprintf("Analytic reference: N = %.1f subjects", analytic_default)
for (case in extensions) testServer(app = app_dir, {
  do.call(session$setInputs, start_inputs)
  calls <- new.env()
  restore <- stub_power(stand_ins[[case$power]], calls)
  tryCatch(session$setInputs(run_curve = 1), finally = restore())
  pc <- power_curve_data()
  text <- shown(output$power_out)
  check(identical(pc$grid, case$grid) && grepl(case$says, text, fixed = TRUE),
        sprintf("installed app: %s gives the grid %s and the line '%s'", case$what,
                paste(case$grid, collapse = ", "), case$says))
  check(identical(calls$seed, replicate_seeds(2024, 10)[seq_along(calls$n)]) &&
          identical(pc$seeds, expected_seeds(2024, 64, pc$grid)),
        sprintf("installed app: with %s, each point takes the next seed in the order computed",
                case$what))
  check(grepl(reference, text, fixed = TRUE),
        sprintf("installed app: with %s, the default design's analytic sample size is shown",
                case$what))
})

# The analytic sample size is shown only for a plain design, without random effects or continuous
# predictors, since either adds variance that the `sd` of power.t.test() leaves out.
testServer(app = app_dir, {
  do.call(session$setInputs, start_inputs)
  by_subject <- current_spec()
  by_subject$random <- list(subject = list(intercept_sd = 5))
  with_age <- current_spec()
  with_age$predictors <- list(list(name = "age", varies_by = "subject", mean = 0, sd = 1))
  with_age$fixed$coefficients$age <- 1
  designs <- list("a by-subject intercept" = by_subject, "a continuous predictor" = with_age)
  for (i in seq_along(designs)) {
    calls <- new.env()
    restore <- stub_power(stand_ins$crossing, calls)
    tryCatch(session$setInputs(spec_json_in = spec_json(designs[[i]]), run_curve = i),
             finally = restore())
    text <- shown(output$power_out)
    check(grepl("Target power 0.80: N = ", text, fixed = TRUE) &&
            !grepl("Analytic reference", text, fixed = TRUE),
          sprintf("installed app: a design with %s solves its curve without an analytic reference",
                  names(designs)[i]))
  }
})

# With the engine itself, at the 200 simulations a point the browser build runs, the default design
# solves at each of six seeds, and the mean of the six is within 5% of the analytic 127.5 subjects.
# The grid that stopped at twice N refused some of these runs.
solves <- new.env()
for (seed in c(2024, 1:5)) testServer(app = app_dir, {
  do.call(session$setInputs, start_inputs)
  session$setInputs(seed = seed, n_sims = 200, run_curve = 1)
  pc <- power_curve_data()
  solves[[as.character(seed)]] <- if (is.null(pc$solved)) NA_real_ else pc$solved$n
  cat(sprintf("  seed %d: %s\n", seed, gsub("\n", " | ", shown(output$power_out))))
})
solved_n <- unlist(mget(as.character(c(2024, 1:5)), envir = solves))
check(!anyNA(solved_n) && abs(mean(solved_n) / analytic_default - 1) < 0.05,
      sprintf("installed app: the default design solves at seeds 2024 and 1 to 5 (N = %s), to a mean within 5%% of %.1f",
              paste(solved_n, collapse = ", "), analytic_default))

# The browser build writes the same routing out in its own copy of the text. It is staged as
# build_shinylive.R stages it, with the engine files app-lite/engine-files.txt names beside
# app-lite/app.R, and each design is pasted in as a specification.
lite <- file.path(tempdir(), "pilotr-lite")
unlink(lite, recursive = TRUE)
dir.create(lite)
lite_src <- file.path(here, "..", "..", "..", "app-lite")
engine <- trimws(sub("#.*$", "", readLines(file.path(lite_src, "engine-files.txt"))))
engine <- engine[nzchar(engine)]
stopifnot(all(file.copy(file.path(here, "..", "R", engine), lite)),
          file.copy(file.path(lite_src, "app.R"), lite))
testServer(app = lite, {
  routes <- route_designs(build_spec)
  session$setInputs(n_sims = 100, use_pasted = TRUE)
  out <- list()
  for (i in seq_along(routes)) {
    session$setInputs(pasted = spec_json(routes[[i]]), run_power = i)
    out[[names(routes)[i]]] <- output$power_out
  }
  check_routes(out, "runs power only for the two-group Gaussian design", "browser app")

  # The text of a design sent to both packages ends with the command that installs the Python
  # one, which a reader pastes into a shell. An interactive zsh, the default shell on macOS,
  # leaves comments off, so a trailing "# ..." on that line reached pip as a requirement.
  pip_lines <- grep("pip install", strsplit(out$rt, "\n", fixed = TRUE)[[1]], fixed = TRUE,
                    value = TRUE)
  check(length(pip_lines) == 1L && !grepl("#", pip_lines, fixed = TRUE) &&
          trimws(pip_lines) == "pip install \"pilotr[mixed]\"",
        "browser app: the pip install line is the bare command, with its extra in double quotes")

  # A design the browser build can analyse shows every rate with its Monte Carlo error, as the
  # installed app does. Both apps source their engine into the global environment, so the full
  # engine the installed app loaded above is still there. test_app_logic.R is what holds the
  # staged subset to the files power_design() needs.
  two <- build_spec(list(name = "two", seed = 2024, design_kind = "between", n_subject = 64,
                         factor_name = "group", lev1 = "control", lev2 = "treatment",
                         intercept = 100, effect = 5, family = "gaussian", resp_name = "",
                         sigma = 10))
  po <- tryCatch({
    session$setInputs(pasted = spec_json(two), run_power = length(routes) + 1L)
    output$power_out
  }, error = function(e) paste("error:", conditionMessage(e)))
  cat("  browser power output:\n", gsub("\n", "\n    ", po), "\n")
  r <- power_design(two, n_sims = 100)
  check(grepl(sprintf("Power: %.3f (MCSE %.3f; 95%% Wilson [%.3f, %.3f])",
                      r$power, r$power_mcse, r$power_lo, r$power_hi), po, fixed = TRUE),
        "browser app: power is shown with its Monte Carlo standard error and Wilson interval")
  check(grepl(sprintf("Type S: %.4f (95%% Wilson [%.4f, %.4f])",
                      r$type_s, r$type_s_lo, r$type_s_hi), po, fixed = TRUE),
        "browser app: Type S is shown with its Wilson interval")
  check(grepl(sprintf("Type M: %.3f %s %.3f (MCSE)", r$type_m, plus_minus, r$type_m_mcse),
              po, fixed = TRUE),
        "browser app: Type M is shown with its Monte Carlo standard error")
  session$setInputs(run_curve = 1)
  pc <- power_plot()
  check(identical(pc$seeds, expected_seeds(2024, 64, pc$grid)) &&
          identical(pc$pw, power_at_points(current_spec(), pc, 100)),
        "browser app: the power curve gives each point its own seed, in the order the points are computed")
})

cat(if (ok) "TESTSERVER OK\n" else "TESTSERVER FAILED\n")
quit(status = if (ok) 0 else 1)
