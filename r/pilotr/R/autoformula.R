# Auto-derive the analysis model (data and lmer formula) from a design spec, so that design
# analysis and power can run from a spec alone, without a hand-coded formula. Interactions
# "a:b" become product columns named "a_b". Categorical factors become their numeric contrast
# columns. The response is log-transformed for the (shifted_)lognormal families. The same formula
# serves every family: .fit_model() in lmer_fits.R fits it by lmer, or lm() when it has no random
# terms, for the continuous families and, as a linear fallback, for ordinal and beta, and by
# glmer, or glm(), with the binomial or Poisson link, for bernoulli and poisson.

.us <- function(k) gsub(":", "_", k, fixed = TRUE)   # "a:b" -> "a_b"

# Column names as a formula holds them, in backticks unless they are syntactic, which is when
# make.names() returns them unchanged. A specification asks only that its names be non-blank and
# different. Written as it stood, a column named 'I(x^2)' was computed again from x, and one named
# 'log-freq' read as a difference. The Python twin's _quoted() quotes the same names.
.quoted <- function(x) {
  vapply(as.character(x), function(k) deparse(as.name(k), backtick = TRUE), character(1),
         USE.NAMES = FALSE)
}

# The positions of the coefficients `x` among the names `have` of a fit's coefficients, NA for one
# the fit lacks. A fit names a coefficient as its formula writes the column, so a name that is not
# syntactic stands there in backticks.
.coef_at <- function(x, have) {
  at <- match(x, have)
  rest <- is.na(at)
  at[rest] <- match(.quoted(x[rest]), have)
  at
}

# The names of a fit's coefficients as the specification writes them, for a message to list.
.bare_names <- function(have) {
  vapply(have, function(h) {
    if (!grepl("^`.+`$", h)) return(h)
    inner <- gsub("\\\\([\\\\`])", "\\1", substr(h, 2L, nchar(h) - 1L))
    if (.quoted(inner) == h) inner else h
  }, character(1), USE.NAMES = FALSE)
}

# A label that R and pandas both read as a number, in the C locale's notation.
.number_label <- "^[ \t]*[+-]?(([0-9]+[.]?[0-9]*|[.][0-9]+)(e[+-]?[0-9]+)?|inf(inity)?)[ \t]*$"

# The index of each label in `x` among a factor's levels, NA for one that is missing or unknown.
#
# The levels are text, but labels can come back from a CSV file as numbers or booleans. They are
# then matched by one rule in both twins. The label's own text comes first, as match() compares it,
# with up to 15 significant digits or as TRUE and FALSE. Next, a boolean matches a level in any of
# the spellings that R or pandas reads as one, which are T, F and true and false in any case. A
# number matches a level that is the same number, such as "01" for 1, and pandas can read one a
# rounding error off, so two numbers alike to 15 digits match too. Mirrors _level_index() in
# autoformula.py.
.level_index <- function(x, levels) {
  at <- match(x, levels)
  levels <- as.character(levels)
  if (is.logical(x)) {
    for (word in c("TRUE", "FALSE")) {
      spelt <- which(toupper(levels) == word | levels == substr(word, 1L, 1L))
      at[is.na(at) & x %in% as.logical(word)] <- spelt[1L]
    }
  } else if (is.numeric(x)) {
    known <- grep(.number_label, levels, ignore.case = TRUE)
    value <- as.numeric(levels[known])
    left <- which(is.na(at) & !is.na(x))
    at[left] <- known[match(x[left], value)]
    left <- which(is.na(at) & !is.na(x))
    at[left] <- known[match(sprintf("%.15g", x[left]), sprintf("%.15g", value))]
  }
  at
}

#' Build the modelling data frame from a simulated data set and its specification
#'
#' Add the analysis response column `.y` (`log(y)` for `lognormal`, `log(y - shift)` for
#' `shifted_lognormal` and the response itself otherwise), the numeric contrast columns implied by
#' the categorical factors and any interaction product columns (an `a:b` coefficient becomes a
#' column `a_b`).
#'
#' @param spec A design specification (path or list). A path is read with [load_spec()], which
#'   validates it.
#' @param d A simulated data set, as returned by [simulate_design()], or read back from a file.
#'   Labels that `read.csv()` turned into numbers or booleans, such as `1` for `"1"` or `"01"`,
#'   are matched to their levels. A column without a single level of its factor draws a warning,
#'   since the contrast columns are then `NA` in every row. So does a column with missing values
#'   that lacks one of the levels, since `read.csv()` reads a level called `"NA"` as missing.
#'   `read.csv(file, na.strings = "")` keeps it.
#' @return The data frame `d` augmented with the `.y` response column and the contrast and
#'   interaction columns required by the auto-derived model.
#' @examples
#' spec <- build_spec(list(name = "d", seed = 1, design_kind = "between",
#'   factor_name = "group", lev1 = "a", lev2 = "b", n_subject = 20,
#'   intercept = 0, effect = 0.5, family = "gaussian", resp_name = "", sigma = 1))
#' head(model_data(spec, simulate_design(spec)))
#' @export
model_data <- function(spec, d) {
  # A path is read with load_spec(), which validates it. A list is used as given, without
  # .as_spec(), because the replicate loops of the power and precision functions call this once
  # per replicate with a list they have already validated.
  if (is.character(spec)) spec <- load_spec(spec)
  resp <- spec[["response"]]; shift <- .orelse(resp[["shift"]], 0)
  yname <- resp[["name"]]
  d$.y <- if (resp[["family"]] %in% c("lognormal", "shifted_lognormal")) log(d[[yname]] - shift)
          else d[[yname]]
  # Contrast columns from labels. Every factor's level index is taken before any column is
  # written, because a contrast column may carry its own factor's name, and writing it replaced
  # the labels that the factor's later columns are matched against, which left them NA.
  idx <- lapply(spec[["factors"]], function(f) {
    labels <- d[[f[["name"]]]]
    at <- .level_index(labels, f[["levels"]])
    absent <- f[["levels"]][!seq_along(f[["levels"]]) %in% at]
    if (all(is.na(at)) && !all(is.na(labels)))
      warning("model_data(): no value of the column '", f[["name"]], "' is a level of that factor (",
              .name_list(sprintf("'%s'", f[["levels"]])), "), so its contrast columns are missing ",
              "in every row. If the data come from a file, read the column as text.",
              call. = FALSE)
    # read.csv() reads the label 'NA' as a missing value, so a column of missing values alone can hold
    # the rows of that level. A column that lacks a level without holding missing values, as a part of
    # the data can, draws no warning, and neither does one that has missing values and every level.
    else if (length(absent) && anyNA(labels))
      warning("model_data(): the column '", f[["name"]], "' has missing values and lacks the level",
              if (length(absent) > 1L) "s", " ", .name_list(sprintf("'%s'", absent)), " of that ",
              "factor, so its contrast columns are missing in those rows. If the data come from a ",
              "file, the label may have been read as a missing value, which read.csv() does with ",
              "'NA'. Read the file with read.csv(file, na.strings = \"\") to keep it.",
              call. = FALSE)
    at
  })
  for (i in seq_along(spec[["factors"]])) {
    f <- spec[["factors"]][[i]]
    for (col in names(f[["contrasts"]])) d[[col]] <- f[["contrasts"]][[col]][idx[[i]]]
  }
  # Product columns for the union of the fixed-coefficient keys and every random-slope key.
  # Taking only the fixed keys left an interaction random slope with no column to sit on, so
  # the formula from model_formula() referred to a variable the modelling data did not have.
  for (key in .interaction_keys(spec)) {
    parts <- strsplit(key, ":", fixed = TRUE)[[1]]
    d[[.us(key)]] <- Reduce(`*`, lapply(parts, function(p) d[[p]]))
  }
  d
}

# Every interaction key the analysis model needs a product column for: the fixed coefficients
# and the random slopes of every grouping factor, de-duplicated and in first-seen order.
.interaction_keys <- function(spec) {
  keys <- names(spec[["fixed"]][["coefficients"]])
  rs <- spec[["random"]]
  for (g in names(rs)) keys <- c(keys, names(rs[[g]][["slopes"]]))
  unique(keys[grepl(":", keys, fixed = TRUE)])
}

#' Derive the lmer formula implied by a specification
#'
#' Construct the mixed-model formula (with response `.y`, as produced by
#' [model_data()]) from the fixed-effect coefficients and random-effects
#' structure of a specification. Interaction coefficients written `a:b` become
#' formula terms `a_b`. A column whose name is not a syntactic R name, such as
#' `log-freq` or `I(x^2)`, is written in backticks, so that the formula reads the
#' column of that name.
#'
#' @details
#' The three structures are the usual steps of a rule that simplifies a model when its fit is
#' singular or fails to converge (Bates et al., 2015; Matuschek et al., 2017). Barr et al. (2013)
#' recommend the maximal structure and suggest dropping its correlations when it fails to converge.
#' `"maximal"` has every random slope the specification declares, correlated with the intercept
#' where the specification correlates them, and uncorrelated (`||`) where it does not. `"zcp"`, the
#' zero-correlation-parameter model, keeps those slopes and estimates no correlation among them,
#' writing `||` for every grouping factor with a slope. Since [model_data()] supplies numeric
#' contrast columns, `||` does remove the correlations, which it does not for a factor. A grouping
#' factor without slopes keeps `(1 | g)`, since lme4 refuses `(1 || g)`. `"intercepts"` keeps a
#' random intercept for each grouping factor and drops every slope. [power_mixed()] and
#' [precision_design()] take these names as the rungs of such a rule.
#'
#' A specification with neither a fixed coefficient nor a random effect implies no model, and is
#' refused with the same message as in the 'Python' package.
#'
#' @param spec A design specification (path or list). A path is read with [load_spec()], which
#'   validates it.
#' @param structure The random-effects structure: `"maximal"`, the default, `"zcp"` or
#'   `"intercepts"` (see Details).
#' @return A [stats::formula] object suitable for fitting with `lme4` or
#'   `lmerTest`.
#' @references Barr, D. J., Levy, R., Scheepers, C. and Tily, H. J. (2013). Random effects
#'   structure for confirmatory hypothesis testing: Keep it maximal. \emph{Journal of Memory and
#'   Language}, 68(3), 255-278. \doi{10.1016/j.jml.2012.11.001}
#'
#'   Bates, D., Kliegl, R., Vasishth, S. and Baayen, H. (2015). Parsimonious mixed models.
#'   \emph{arXiv}. \doi{10.48550/arXiv.1506.04967}
#'
#'   Matuschek, H., Kliegl, R., Vasishth, S., Baayen, H. and Bates, D. (2017). Balancing
#'   Type I error and power in linear mixed models. \emph{Journal of Memory and Language},
#'   94, 305-315. \doi{10.1016/j.jml.2017.01.001}
#' @examples
#' spec <- build_spec(list(name = "d", seed = 1, design_kind = "within",
#'   include_items = TRUE, n_subject = 10, n_item = 8, factor_name = "cond",
#'   lev1 = "a", lev2 = "b", intercept = 6, effect = 0.05,
#'   subj_int_sd = 0.12, subj_slope_sd = 0.04, subj_corr = 0.2,
#'   item_int_sd = 0.08, item_slope_sd = 0.02, item_corr = -0.1,
#'   family = "shifted_lognormal", resp_name = "", sigma = 0.3, shift = 200))
#' model_formula(spec)
#' model_formula(spec, "zcp")
#' model_formula(spec, "intercepts")
#' @export
model_formula <- function(spec, structure = c("maximal", "zcp", "intercepts")) {
  structure <- match.arg(structure)
  if (is.character(spec)) spec <- load_spec(spec)
  fixed <- .quoted(.us(names(spec[["fixed"]][["coefficients"]])))
  rs <- spec[["random"]]
  # `|` only when the process actually correlates the terms, `||` otherwise. Emitting `|`
  # unconditionally asked lmer to estimate a correlation that the specification had fixed at
  # zero, which spends degrees of freedom on a parameter known to be absent and makes a
  # boundary-singular fit the likely outcome. Since model_data() supplies numeric contrast
  # columns, with no factors among them, `||` does decorrelate here, without the partial-effect
  # caveat that applies to `||` on a factor. The two simpler structures drop the correlations, or
  # the slopes as well, and a group left with its intercept alone takes `|` in each.
  re <- vapply(names(rs), function(g) {
    slopes <- if (structure == "intercepts") character(0)
              else .quoted(.us(names(rs[[g]][["slopes"]])))
    bar <- if (structure == "maximal") .re_bar(rs[[g]])
           else if (length(slopes)) "||" else "|"
    sprintf("(%s %s %s)", paste(c("1", slopes), collapse = " + "), bar, .quoted(g))
  }, character(1))
  # Without a term, the formula would read ".y ~ " and as.formula() stop on it with a parse error.
  # The refusal is the Python twin's, word for word.
  if (!length(c(fixed, re)))
    stop("this specification has no fixed coefficients and no random effects, so it implies no ",
         "model to fit", call. = FALSE)
  # Anchor the formula in the global environment, away from this function's evaluation
  # frame. print.formula omits its `<environment: ...>` line only for the global
  # environment, so any other choice trails a raw memory address that changes on every
  # run, which is noise in the printed result and makes the documented output impossible
  # to reproduce. Nothing is lost by it: every term is a column name that model_data()
  # creates, and those are always resolved from the `data` argument of the fit, never
  # through the formula's environment.
  stats::as.formula(paste(".y ~", paste(c(fixed, re), collapse = " + ")), env = globalenv())
}
