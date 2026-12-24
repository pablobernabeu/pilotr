# Tests for the emitted Bayesian design-analysis script. Nothing here fits a model: the whole
# point of generate_design_analysis() is that it templates a script, so what can be checked
# without brms or Stan is that every emitted part is valid R and that the record it writes
# identifies the run that produced it.

# The parts of an array = "slurm" emission, split at the banners. The middle part is bash.
da_parts <- function(script) {
  lines <- strsplit(script, "\n", fixed = TRUE)[[1]]
  at <- grep("^# ===== FILE", lines)
  stopifnot(length(at) == 3L)
  list(analysis = lines[(at[1] + 1L):(at[2] - 1L)],
       slurm = lines[(at[2] + 1L):(at[3] - 1L)],
       aggregate = lines[(at[3] + 1L):length(lines)])
}

# One per-replicate row as the emitted script writes it, so the aggregator can be exercised
# without a sampler.
da_row <- function(rep, rope = 0.05, fingerprint = "0f0f", version = "0.3.0") {
  data.frame(rep = rep, param = "cond", true = 0.05, estimate = 0.052,
             lower = 0.011, upper = 0.093, bf_effect = 12, bf_null = 1 / 12,
             max_rhat = 1.001, p_divergent = 0, verdict = "supported",
             bf_threshold = 10, rope = rope, ci_mass = 0.95,
             max_rhat_limit = 1.01, max_divergent_limit = 0.01,
             spec_fingerprint = fingerprint, pilotr_version = version,
             stringsAsFactors = FALSE)
}

test_that("both emitted R parts are valid R", {
  spec <- load_spec(pilotr_example("crossed_mixed_rt"))
  p <- da_parts(generate_design_analysis(spec, focal = c(cond = 0.05), array = "slurm"))
  expect_type(parse(text = paste(p$analysis, collapse = "\n")), "expression")
  expect_type(parse(text = paste(p$aggregate, collapse = "\n")), "expression")
  expect_true(any(grepl("^#SBATCH --array", p$slurm)))
})

# The wrapper has to be submittable by any user on any SLURM cluster once its two marked
# placeholders are filled in. It previously hard-coded the author's account and cluster
# paths, so no other user's submission could run.
test_that("the slurm wrapper carries placeholders, not the author's cluster", {
  spec <- load_spec(pilotr_example("crossed_mixed_rt"))
  p <- da_parts(generate_design_analysis(spec, focal = c(cond = 0.05), array = "slurm"))
  s <- paste(p$slurm, collapse = "\n")
  expect_false(grepl("educ-intract", s, fixed = TRUE))
  expect_false(grepl("educ1242", s, fixed = TRUE))
  expect_true(grepl("EDIT THESE", s, fixed = TRUE))
  expect_true(any(grepl("^#SBATCH --account=EDIT_ME_ACCOUNT$", p$slurm)))
  expect_true(any(grepl("^PROJECT_DIR=", p$slurm)))
  # The wrapper runs the analysis script saved next to it, not a path fixed at emission.
  expect_true(grepl('"$SCRIPT_DIR/design_analysis.R"', s, fixed = TRUE))
  expect_false(grepl("$HOME/pilotr_toolkit/scripts", s, fixed = TRUE))
})

test_that("a script written to `file` is LF-only with a single trailing newline", {
  spec <- load_spec(pilotr_example("crossed_mixed_rt"))
  f <- tempfile(fileext = ".R"); on.exit(unlink(f))
  out <- generate_design_analysis(spec, focal = c(cond = 0.05), array = "slurm", file = f)
  bytes <- readBin(f, "raw", n = file.size(f) + 16L)
  expect_false(any(bytes == as.raw(0x0D)))            # no CR on any platform
  expect_identical(rawToChar(bytes), out)             # on disk exactly as returned
  expect_true(endsWith(out, "\n"))
  expect_false(endsWith(out, "\n\n"))
})

# The model in the emitted script is brms_bridge()'s, read straight from the object it returns.
# Generation used to divert that function's printing around itself with sink(); the emission has
# to be silent now that there is nothing to divert, and it has to carry the same model as before.
test_that("generation is silent and embeds the bridge's model", {
  spec <- load_spec(pilotr_example("crossed_mixed_rt"))
  expect_silent(script <- generate_design_analysis(spec, focal = c(cond = 0.05)))
  expect_length(capture.output(again <- generate_design_analysis(spec, focal = c(cond = 0.05)),
                               type = "message"), 0L)
  b <- brms_bridge(spec)
  expect_true(grepl(paste0("  ", b$formula, ","), script, fixed = TRUE))
  expect_true(grepl(paste0("  family = ", b$family, ","), script, fixed = TRUE))
  for (p in b$priors) expect_true(grepl(p, script, fixed = TRUE))
})

# brms calls reading_time_continuous's "cond:age" coefficient "age:cond", because age comes
# first in the formula, so the script's draws hold `b_age:cond` and no `b_cond:age`. A focal
# interaction is accepted with its parts in either order and reaches the script as brms names it.
test_that("a focal interaction reaches the script under the name brms gives it", {
  spec <- load_spec(pilotr_example("reading_time_continuous"))
  # A tenth of the subjects and a fifth of the items, which leaves every name as it is and keeps
  # the two emissions quick.
  spec[["units"]][["subject"]][["n"]] <- 5L
  spec[["units"]][["item"]][["n"]] <- 8L
  for (written in c("cond:age", "age:cond")) {
    expect_silent(s <- generate_design_analysis(spec, focal = stats::setNames(0.02, written)))
    expect_true(grepl('focal      <- "age:cond"', s, fixed = TRUE), info = written)
    expect_true(grepl("focal_true <- c(`age:cond` = 0.02)", s, fixed = TRUE), info = written)
    expect_true(grepl('coef = "age:cond"', s, fixed = TRUE), info = written)
  }
  # Both orders name one coefficient, so asking for both asks for it twice.
  expect_error(generate_design_analysis(spec, focal = c("cond:age", "age:cond")),
               "duplicated focal effect")
})

test_that("a design without random effects emits no prior on random-effect SDs", {
  spec <- load_spec(pilotr_example("between_2group_gaussian"))
  s <- generate_design_analysis(spec, focal = c(grp = 5))
  expect_false(grepl('class = "sd"', s, fixed = TRUE))
  expect_false(grepl('class = "Intercept"', s, fixed = TRUE))
  expect_true(grepl('prior(normal(0, 10.23), class = "b", coef = "grp")', s, fixed = TRUE))
})

# The verdict is a pure function of the rule, the gate and the specification, so a record that
# carries only the verdict cannot be told apart from one produced under a different ROPE.
test_that("the emitted record carries the rule, the gate, the spec and the version", {
  spec <- load_spec(pilotr_example("crossed_mixed_rt"))
  script <- generate_design_analysis(spec, focal = c(cond = 0.05), rule = list(rope = 0.02))
  for (col in c("bf_threshold = bf_threshold", "rope = rope", "ci_mass = ci_mass",
                "max_rhat_limit = max_rhat", "max_divergent_limit = max_divergent",
                "spec_fingerprint = spec_fingerprint", "pilotr_version = pilotr_version"))
    expect_true(grepl(col, script, fixed = TRUE))
  # The fingerprint is computed from the embedded specification, not pasted in as a literal.
  expect_true(grepl("tools::md5sum", script, fixed = TRUE))
})

# A true value taken from a fitted pilot, or a threshold computed from others, can need
# seventeen significant digits, or sixteen whose digits exceed 2^53. On a build without long
# doubles, R's parser reads such a decimal one unit in the last place away, as it read these two.
test_that("the design-analysis script carries every number exactly", {
  spec <- load_spec(pilotr_example("crossed_mixed_rt"))
  spec$fixed$coefficients$cond <- 0.09470803828730423
  script <- generate_design_analysis(spec, focal = c(cond = 0.9923772805192401),
                                     rule = list(rope = 0.1 + 0.2))
  for (tok in r_decimal_tokens(script))
    expect_identical(no_long_double(tok), as.numeric(tok), info = tok)
  # A threshold typed as a short decimal stays one.
  expect_true(grepl("ci_mass       <- 0.95\n", script, fixed = TRUE))

  # The assignments that carry numbers need neither brms nor a sampler to evaluate.
  wanted <- c("spec", "bf_threshold", "rope", "ci_mass", "max_rhat", "max_divergent",
              "focal_true")
  env <- new.env(parent = asNamespace("pilotr"))
  for (e in parse(text = script, keep.source = FALSE))
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) &&
        as.character(e[[2]]) %in% wanted) eval(e, env)
  expect_identical(env$spec$fixed$coefficients$cond, 0.09470803828730423)
  # The run's fingerprint is taken from spec_json() of the embedded specification, so reading
  # the specification back must leave that text as it was.
  expect_identical(spec_json(env$spec), spec_json(spec))
  expect_identical(env$focal_true, c(cond = 0.9923772805192401))
  expect_identical(c(env$bf_threshold, env$rope, env$ci_mass, env$max_rhat, env$max_divergent),
                   c(10, 0.1 + 0.2, 0.95, 1.01, 0.01))
})

test_that("the aggregator combines one run and refuses to pool two", {
  spec <- load_spec(pilotr_example("crossed_mixed_rt"))
  agg <- paste(da_parts(generate_design_analysis(spec, focal = c(cond = 0.05),
                                                 array = "slurm"))$aggregate, collapse = "\n")
  dir <- file.path(tempdir(), "da-agg")
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  old <- Sys.getenv("PILOTR_OUTDIR", unset = NA)
  on.exit({
    unlink(dir, recursive = TRUE)
    if (is.na(old)) Sys.unsetenv("PILOTR_OUTDIR") else Sys.setenv(PILOTR_OUTDIR = old)
  }, add = TRUE)
  Sys.setenv(PILOTR_OUTDIR = dir)

  saveRDS(da_row(1), file.path(dir, "design_analysis_rep0001.rds"))
  saveRDS(da_row(2), file.path(dir, "design_analysis_rep0002.rds"))
  out <- capture.output(eval(parse(text = agg), envir = new.env()))
  expect_true(any(grepl("combined 2 replicate file", out, fixed = TRUE)))

  # The same two replicates, but the second was run under a different region of practical
  # equivalence. Binding them would report one decision probability over two rules.
  saveRDS(da_row(2, rope = 0.02), file.path(dir, "design_analysis_rep0002.rds"))
  expect_error(eval(parse(text = agg), envir = new.env()), "come from more than one run")

  # An older per-task file, written before the run identity was recorded.
  saveRDS(da_row(2)[, 1:11], file.path(dir, "design_analysis_rep0002.rds"))
  expect_error(eval(parse(text = agg), envir = new.env()), "do not share a column set")
})

# The Bayes factor for the null is a density estimate at zero. When zero lies far from every draw,
# the estimate is 0 or, from rounding, slightly negative. The script took either for a missing
# value, so the strongest evidence for an effect was scored 'inconclusive'.
test_that("a posterior density of zero at the null is the strongest evidence for the effect", {
  lines <- strsplit(generate_design_analysis(pilotr_example("crossed_mixed_rt"), "cond"),
                    "\n", fixed = TRUE)[[1]]
  from <- grep("^  bf_null +<- ", lines)
  to <- grep('^    else "inconclusive"$', lines)
  expect_length(c(from, to), 2L)
  hdi <- grep("^hdi <- function", lines)
  code <- parse(text = c("{", lines[hdi:(hdi + 7L)], lines[from:to], "}"))
  decide <- function(ratio, post) {
    env <- list2env(list(h = list(hypothesis = list(Evid.Ratio = ratio)), post = post,
                         ci_mass = 0.95, rope = 0.05, bf_threshold = 10, gate_ok = TRUE))
    eval(code, env)
    mget(c("bf_null", "bf_effect", "verdict"), envir = env)
  }
  clear <- seq(0.4, 0.6, length.out = 200)
  for (ratio in c(0, -1e-20))
    expect_identical(decide(ratio, clear),
                     list(bf_null = 0, bf_effect = Inf, verdict = "supported"))
  # The other cases are as they were.
  expect_identical(decide(0.01, clear), list(bf_null = 0.01, bf_effect = 100,
                                             verdict = "supported"))
  expect_identical(decide(20, clear / 100)$verdict, "null")
  expect_identical(decide(0, clear - 0.4)$verdict, "inconclusive")
  expect_identical(decide(NA_real_, clear), list(bf_null = NA_real_, bf_effect = NA_real_,
                                                 verdict = "inconclusive"))
  expect_identical(decide(Inf, clear)$bf_effect, NA_real_)
})

# Run `code` in the C locale, as a batch job often does, and restore the session's own.
in_c_locale <- function(code) {
  old <- Sys.getlocale("LC_CTYPE")
  on.exit(suppressWarnings(Sys.setlocale("LC_CTYPE", old)))
  if (!nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", "C")))) skip("no C locale to set")
  force(code)
}

test_that("a script holds the same letters whatever the locale it is written and run in", {
  # A C locale wrote 'f<U+00E1>cil' for the level 'f\u00e1cil' without a warning, so the saved
  # script simulated other labels, and a correct one was misread when it ran in that locale. The
  # fingerprint of the run then differed too, and such replicates could not be combined.
  spec <- named_spec()
  levels <- c("f\u00e1cil \"1\"", "\u0141atwy \\ \U0001F600")
  spec$factors[[1]]$levels <- levels
  write <- function(spec) {
    f <- tempfile(fileext = ".R")
    on.exit(unlink(f))
    generate_design_analysis(spec, "cond", file = f)
    readBin(f, "raw", file.size(f))
  }
  bytes <- in_c_locale(write(spec))
  if (isTRUE(l10n_info()[["UTF-8"]])) expect_identical(bytes, write(spec))
  # The specification and the fingerprint are read from the script as Rscript would read it.
  run <- function() {
    f <- tempfile(fileext = ".R")
    on.exit(unlink(f))
    writeBin(bytes, f)
    code <- parse(f)
    env <- new.env()
    for (nm in c("spec", "spec_fingerprint"))
      eval(Filter(function(e) is.call(e) && identical(e[[1]], quote(`<-`)) &&
                    identical(e[[2]], as.name(nm)), as.list(code))[[1]], env)
    list(levels = env$spec$factors[[1]]$levels, fingerprint = env$spec_fingerprint)
  }
  in_c <- in_c_locale(run())
  expect_identical(enc2utf8(unlist(in_c$levels)), enc2utf8(levels))
  f <- tempfile()
  con <- file(f, open = "wb")
  writeLines(spec_json(spec), con, sep = "\n", useBytes = TRUE)
  close(con)
  expect_identical(in_c$fingerprint, unname(tools::md5sum(f)))
  expect_identical(run(), in_c)
  # The simulation script embeds the specification in the same way.
  script <- in_c_locale(generate_r_script(spec))
  expect_identical(script, generate_r_script(spec))
  embedded <- eval(parse(text = sub("^.*\nspec <- load_spec\\((r\"-*\\(.*\\)-*\")\\)\n.*$", "\\1",
                                    script)))
  expect_false(grepl("[^ -~\n]", embedded))
  expect_identical(load_spec(embedded)$factors[[1]]$levels, levels)
})

test_that("an accented coefficient is written in full, and the header asks for a UTF-8 locale", {
  accented <- "condici\u00f3n"
  spec <- named_spec(accented)
  key <- paste0(accented, ":freq")
  script <- in_c_locale(generate_design_analysis(spec, stats::setNames(c(0.1, NA), c(accented, key))))
  expect_identical(script, generate_design_analysis(spec, stats::setNames(c(0.1, NA),
                                                                          c(accented, key))))
  lines <- strsplit(script, "\n", fixed = TRUE)[[1]]
  expect_true(sprintf("focal      <- c(\"%s\", \"%s\")", accented, key) %in% lines)
  note <- "# The model holds letters beyond ASCII, so run this script in a UTF-8 locale, for"
  expect_true(note %in% lines)
  # A script without such letters is as it was.
  plain <- strsplit(generate_design_analysis(named_spec(), "cond"), "\n", fixed = TRUE)[[1]]
  expect_false(note %in% plain)
  expect_true('  writeLines(pilotr::spec_json(spec), con, sep = "\\n")' %in% plain)
  expect_true(paste0("spec <- pilotr::load_spec(r\"(\n", spec_json(named_spec()), "\n)\")") ==
                paste(plain[grep("^spec <- ", plain)[1]:grep('^\\)"\\)$', plain)[1]],
                      collapse = "\n"))
})
