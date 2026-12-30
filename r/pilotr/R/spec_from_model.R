# Read a design specification off a model that has already been fitted.
#
# Choosing plausible random-effect standard deviations with nothing to read them from is the
# steepest step in setting up a simulation-based power analysis, and the one that most often
# stops a user before they reach the analysis itself. The tutorials on the method reach for the
# same remedy, which is to take the variance components from a pilot fit or from a published
# model (Green and MacLeod, 2016; Kumle et al., 2021; DeBruine and Barr, 2021). This file does
# that mechanically, mapping the estimates of a fitted lmer onto the fields of a pilotr
# specification, which can then be scaled up to the sample size being planned.
#
# The fixed effects are mapped too. A pilot's point estimates are a poor basis for planning,
# since they are noisy and, when a pilot is followed up because it looked promising, biased
# upwards (Albers and Lakens, 2018). Every call therefore says which effects it took from the
# fit, and the caller can replace them with safeguard values or a smallest effect size of interest.
#
# The one thing a fitted model cannot report is which of its numeric predictor columns were
# contrast-coded factors and which were continuous covariates, because by the time the model is
# fitted both are columns of numbers. That distinction has to be inferred from the data, and it
# is inferred by a rule stated in full under spec_from_model() and reported back to the user on
# every call, because getting it wrong silently would yield a specification that simulates a
# different design while looking entirely correct.

# Refuse anything that is not a Gaussian linear mixed model, and say what to do instead.
#
# The classes worth naming separately are the ones a user is most likely to arrive with. A glmer
# fit keeps its random effects on the link scale and has no free residual standard deviation, so
# its estimates do not map onto the same fields; a brms fit and an nlme fit are not merMod
# objects at all; and a model with no random effects is missing exactly the part of a
# specification that is hardest to guess, which is the reason this function exists.
.refuse_unless_lmer <- function(fit) {
  if (inherits(fit, "lmerMod")) return(invisible(NULL))
  if (inherits(fit, "glmerMod"))
    stop("spec_from_model() reads a linear mixed model, and this is a generalised linear mixed ",
         "model fitted with glmer(). Its random effects sit on the link scale and its residual ",
         "variability is fixed by the family rather than estimated, so the estimates do not map ",
         "onto the same specification fields. Fit the model with lme4::lmer() on the scale you ",
         "mean to analyse, or write the response block of the specification by hand.",
         call. = FALSE)
  if (inherits(fit, "nlmerMod"))
    stop("spec_from_model() reads a linear mixed model, and this is a nonlinear mixed model ",
         "fitted with nlmer(), whose fixed effects are parameters of a nonlinear function ",
         "rather than coefficients on design columns.", call. = FALSE)
  hint <- if (inherits(fit, "brmsfit"))
    " For a brms fit, read the estimates off summary() and write the specification directly; brms_bridge() goes the other way, from a specification to brms code."
  else if (inherits(fit, c("lme", "nlme", "gls")))
    " For an nlme fit, refit the same model with lme4::lmer() and pass that instead."
  else if (inherits(fit, c("glm", "lm")))
    " A model with no random effects supplies no random-effect standard deviations, which are the part of a specification hardest to guess and the reason for reading one off a fit at all."
  else ""
  stop("spec_from_model() needs a linear mixed model fitted with lme4::lmer() or ",
       "lmerTest::lmer() (an object inheriting from 'lmerMod'), not an object of class ",
       paste(sprintf("'%s'", class(fit)), collapse = ", "), ".", hint, call. = FALSE)
}

# Refuse a fit with prior weights or an offset, for which a specification has no field.
#
# lme4 gives an observation of weight w the residual variance sigma^2 / w, so the residual standard
# deviation of a weighted fit is that of an observation of weight 1. Taken as it stands, it would
# put the wrong noise into every simulated observation. An offset is a part of the response that
# the fixed effects leave out, so the intercept taken from such a fit would be short by it. Weights
# of 1 and an offset of 0 are what lme4 records for a fit with neither. weights() pads a fit made
# with na.exclude with NA, which says nothing about its weights.
.refuse_weights_and_offset <- function(fit) {
  if (any(stats::weights(fit) != 1, na.rm = TRUE))
    stop("spec_from_model() cannot carry the prior weights of this fit, since a specification has ",
         "no field for them. Refit the model without weights, on the single observations if each ",
         "row is a mean of several.", call. = FALSE)
  if (any(lme4::getME(fit, "offset") != 0))
    stop("spec_from_model() cannot carry the offset of this fit, since a specification has no ",
         "field for one. Subtract the offset from the response and refit the model, which gives ",
         "the same estimates.", call. = FALSE)
}

# The random-effects terms of a model formula, which are its `|` and `||` calls. lme4::findbars()
# gives them too, but it warns from lme4 1.1-38, as .has_bars() notes.
.random_terms <- function(x) {
  if (!is.call(x)) return(list())
  if (identical(x[[1L]], as.name("|")) || identical(x[[1L]], as.name("||"))) return(list(x))
  unlist(lapply(as.list(x)[-1L], .random_terms), recursive = FALSE)
}

# The variables of a fit's formula by the part they play, each named as model.frame() names its
# column. `slopes` holds those of the random slopes, `design` those and the variables of the fixed
# effects, and `grouping` those of the grouping factors, such as 'site' and 'subject' for
# (1 | site/subject). A variable can be in several, as 'site' is when it has a fixed effect too.
# `written` gives the variables of `design` as a formula writes them, with backticks where needed
# and parentheses round a comparison such as (cond == "b").
.formula_variables <- function(fit) {
  compares <- lapply(c("==", "!=", "<", ">", "<=", ">=", "!", "&", "&&", "|", "||"), as.name)
  write <- function(v) {
    text <- deparse1(v, backtick = TRUE)
    if (is.call(v) && list(v[[1L]]) %in% compares) paste0("(", text, ")") else text
  }
  vars <- function(side, text = deparse1) {
    tt <- stats::terms(stats::as.formula(call("~", side)), allowDotAsName = TRUE)
    vapply(as.list(attr(tt, "variables"))[-1L], text, character(1))
  }
  random <- .random_terms(stats::formula(fit)[[3L]])
  sides <- function(i, ...) unlist(lapply(random, function(term) vars(term[[i]], ...)))
  slopes <- unique(sides(2L))
  fixed <- stats::formula(fit, fixed.only = TRUE)[[3L]]
  design <- unique(c(vars(fixed), slopes))
  written <- unique(c(vars(fixed, write), sides(2L, write)))
  list(design = design, written = stats::setNames(written, design), slopes = slopes,
       grouping = unique(sides(3L)))
}

# Every way `cn` could be split at its underscores into two or more parts, finest split first.
#
# model_data() writes an interaction key "a:b" as a product column "a_b", so recovering the key
# means splitting the name again. The split is ambiguous, since a column may have an underscore
# in its own name, so all the candidates are generated here and .product_parts() decides between
# them on the data. Finest first, because that is the split model_data() would have produced.
.underscore_splits <- function(cn) {
  tok <- strsplit(cn, "_", fixed = TRUE)[[1]]
  k <- length(tok)
  if (k < 2L) return(list())
  gaps <- k - 1L
  out <- vector("list", 2L^gaps - 1L)
  for (m in seq_len(2L^gaps - 1L)) {
    cut <- bitwAnd(m, bitwShiftL(1L, seq_len(gaps) - 1L)) > 0L
    parts <- character(0)
    start <- 1L
    for (i in seq_len(gaps)) if (cut[i]) {
      parts <- c(parts, paste(tok[start:i], collapse = "_"))
      start <- i + 1L
    }
    out[[m]] <- c(parts, paste(tok[start:k], collapse = "_"))
  }
  out[order(-vapply(out, length, integer(1)))]
}

# The component columns of `cn` if it is an interaction product column, and NULL if not.
#
# The test is the product identity in the data, because a column called "z_freq" may be nothing
# more than a name with an underscore in it, with no "z" and "freq" behind it.
# Verifying the arithmetic also settles the ambiguity of where to split, and it costs one pass
# over a column. The tolerance is relative, since the product of two standardised predictors is
# not reproduced to the last bit by a second multiplication.
.product_parts <- function(cn, mf, cols) {
  v <- mf[[cn]]
  if (!grepl("_", cn, fixed = TRUE) || !is.numeric(v)) return(NULL)
  scale <- max(1, max(abs(v)))
  for (parts in .underscore_splits(cn)) {
    if (!all(parts %in% cols)) next
    if (!all(vapply(parts, function(p) is.numeric(mf[[p]]), logical(1)))) next
    prod <- Reduce(`*`, lapply(parts, function(p) mf[[p]]))
    if (max(abs(prod - v)) <= 1e-8 * scale) return(parts)
  }
  NULL
}

# A fitted-model term name written in the specification's key convention.
#
# lme4 already writes an interaction between two model-frame columns as "a:b", which is what a
# specification uses, so the only work is to expand any product column back into its components,
# to take off the backticks round a column whose name is not syntactic and to rename the
# intercept. `products` holds the replacements for both. The expansion repeats because a product
# column may itself have a product column among its parts.
.spec_key <- function(term, products) {
  if (identical(term, "(Intercept)")) return("intercept")
  parts <- strsplit(term, ":", fixed = TRUE)[[1]]
  for (pass in seq_len(8L)) {
    if (!any(parts %in% names(products))) break
    parts <- unlist(lapply(parts, function(p)
      if (p %in% names(products)) products[[p]] else p), use.names = FALSE)
  }
  paste(parts, collapse = ":")
}

# Whether `v` takes a single value within every level of the grouping factor `g`.
.constant_within <- function(v, g) {
  all(vapply(split(v, g), function(x) length(unique(x)) <= 1L, logical(1)))
}

# The sets of numeric columns that each hold the contrasts of one factor, as the names of their
# columns. `values` is the data frame of the columns to look among.
#
# A factor of k levels held as numeric contrasts is k - 1 columns, as model_data() writes it. They
# take k combinations of values, one per level, and with an intercept their matrix has rank k, so
# that they tell all the levels apart. Other columns miss that rule. Two contrasts of a 2 x 2 design
# take four combinations and have rank 3, unless their interaction joins them, and two covariates
# measured on 12 items take 12 and have rank 3. A column that repeats others, such as the dummy of
# the reference level, changes neither number and joins their set.
#
# The search goes from the smallest sets up. It adds to a column, in each step, the one that leaves
# the fewest combinations beyond the rank, together with every column that these combinations fix.
# It does not stop at the first set that meets the rule, since any two of the three dummies of a
# factor of four levels meet it with two of the levels taken for one. The largest set on the way is
# kept, and its columns are not looked at again. A step that leaves more combinations than all the
# columns could hold leads to no set, and leaving it out keeps the search short.
.coding_sets <- function(values) {
  # The columns of a set take one combination more than there are columns, at most, so a column with
  # more values than that is in none.
  repeat {
    few <- vapply(values, function(v) length(unique(v)), integer(1)) <= length(values) + 1L
    if (all(few)) break
    values <- values[few]
  }
  if (length(values) < 2L) return(list())
  values <- unique(values)
  grow <- function(set) {
    found <- NULL
    while (length(left <- setdiff(names(values), set))) {
      grown <- Filter(length, lapply(left, function(cn) {
        cells <- .row_cells(values[c(set, cn)])
        if (length(unique(cells)) <= length(values) + 1L)
          names(values)[vapply(values, .constant_within, logical(1), g = cells)]
      }))
      if (!length(grown)) break
      beyond <- vapply(grown, function(s)
        length(unique(.row_cells(values[s]))) - .effects_held(values, s), numeric(1))
      set <- grown[[which.min(beyond)]]
      if (min(beyond) == 0) found <- set
    }
    found
  }
  sets <- list()
  for (cn in names(values)) {
    found <- if (cn %in% names(values)) grow(cn)
    if (is.null(found)) next
    sets[[length(sets) + 1L]] <- found
    values <- values[setdiff(names(values), found)]
  }
  sets
}

# The factor whose contrasts are the columns of `values`, with the level of each row as `index`. Its
# levels are the combinations of values, in increasing order with the first column slowest, and
# each label gives the value of every column, as in 'b=0 c=1'.
.coded_factor <- function(values, name) {
  first <- which(!duplicated(values))
  first <- first[do.call(order, unname(lapply(values, `[`, first)))]
  key <- .row_cells(values)
  # Adding 0 turns the -0 of a product such as 0 * -0.5 into 0.
  at <- lapply(values[first, , drop = FALSE], function(v) as.numeric(v) + 0)
  labels <- lapply(names(at), function(cn)
    paste0(cn, "=", vapply(at[[cn]], .level_label, character(1))))
  list(factor = list(name = name, levels = do.call(paste, labels),
                     contrasts = at),
       index = match(key, key[first]))
}

# The columns of the pilot that code the same conditions together although the specification reads
# them as separate terms, with the number of combinations of values that the pilot holds, or NULL.
#
# `read` describes each factor of the specification by the pilot's `columns` behind it, the `index` of
# each row's level, its number of `levels`, where it is `placed` and whether it was `rotated` over
# lists. `values` holds the numeric columns, `placed` says where each column of the design is,
# `predictors` names the numeric columns read as predictors, and `drawn` gives the number of units or
# rows that the pilot has for a predictor of each placement.
#
# A specification crosses its factors, so a combination of their levels that the pilot lacks is a
# condition that the pilot did not have. Three signs show one: a set of contrasts whose columns are
# placed differently and cannot become one factor, factors whose levels do not all occur together,
# and a predictor that the levels of the factors fix, in fewer cells than it has units. With a unit to
# a cell, as in a small pilot with several factors between subjects, the cells fix any covariate. A
# rotated condition is itself fixed by the list of the subject and the set of the item, so a factor of
# each kind is not looked at with it.
.shared_coding <- function(read, values, placed, predictors, drawn) {
  rotated <- vapply(read, function(f) f[["rotated"]], logical(1))
  at <- vapply(read, function(f) f[["placed"]], character(1))
  columns <- function(fs) unlist(lapply(read[fs], function(f) f[["columns"]]), use.names = FALSE)
  for (s in .coding_sets(values))
    if (length(unique(placed[s])) > 1L &&
        !(any(s %in% columns(rotated)) && all(c("subject", "item") %in% placed[s])))
      return(list(columns = s, n = length(unique(.row_cells(values[s])))))
  cells <- function(fs) .row_cells(lapply(read[fs], function(f) f[["index"]]))
  held <- function(fs) length(unique(cells(fs)))
  # The fewest of the factors `fs` that still pass `test`, dropping one at a time.
  fewest <- function(fs, test) {
    for (f in fs) if (test(setdiff(fs, f))) fs <- setdiff(fs, f)
    fs
  }
  lacks <- function(fs) length(fs) > 1L &&
    held(fs) < prod(vapply(read[fs], function(f) f[["levels"]], integer(1)))
  together <- if (any(rotated)) list(!rotated, at != "item", at != "subject") else list(!rotated)
  for (fs in lapply(together, function(k) names(read)[k])) if (lacks(fs)) {
    fs <- fewest(fs, lacks)
    return(list(columns = columns(fs), n = held(fs)))
  }
  for (p in predictors) {
    fixes <- function(fs) length(fs) > 0L && .constant_within(values[[p]], cells(fs))
    if (!fixes(names(read))) next
    fs <- fewest(names(read), fixes)
    if (held(fs) < drawn[[placed[[p]]]]) return(list(columns = c(columns(fs), p), n = held(fs)))
  }
  NULL
}

# The warning for the columns that .shared_coding() found. `mixed` says whether they are placed
# differently and `numeric` whether any of them is a numeric column. One factor can take their place
# only where they are placed alike.
.shared_coding_warning <- function(found, mixed, numeric) {
  paste0("spec_from_model(): the pilot holds only ", found$n, " combinations of the values of ",
         .name_list(sprintf("'%s'", found$columns)), ", but the returned specification treats them ",
         "as separate terms. It therefore simulates conditions that the pilot did not have, and the ",
         "power computed from it is not that of the pilot's design. ",
         if (!mixed)
           paste0("Refit the model with one factor column in place of them, whose levels are those ",
                  "combinations, or with numeric columns that hold all the contrasts of that ",
                  "factor, and call spec_from_model() again.")
         else if (numeric)
           paste0("Refit the model with a factor column for each factor of the design in place of ",
                  "them, crossed with `*` where they interact, and call spec_from_model() again.")
         else "A specification crosses such factors in full, so it cannot hold the pilot's design.")
}

# The specification units within which `v` is constant, in subject-then-item order.
#
# This is what separates a unit-level variable from one that varies inside every unit, and so
# what decides `between` against `vary_within` for a factor and `varies_by` for a continuous
# predictor. Subject comes first so that a variable constant within both units, which happens in
# a nested or partially crossed design, is attributed to the subject.
.constant_units <- function(v, unit_group, flist) {
  names(unit_group)[vapply(unit_group, function(g) .constant_within(v, flist[[g]]), logical(1))]
}

# The `between` or `vary_within` field a factor should carry, given where it is constant.
#
# A factor constant within a unit assigns one level to each of that unit's members, which is
# what `between` means. A factor constant within neither unit takes both levels inside every
# unit, which is what `vary_within` means.
.placement <- function(const, unit_group) {
  if (length(const)) list(between = const[[1]]) else list(vary_within = names(unit_group))
}

# Whether a factor placed within both units was counterbalanced in the pilot, meaning that every
# observed subject-item pair holds one level and every subject and every item holds two or more.
#
# A priming study shows each subject each item once and rotates the levels across lists of
# subjects, the counterbalanced design of Judd, Westfall and Kenny (2017). A `vary_within` factor
# crosses every subject-item pair with every level, so the specification read off such a pilot
# observes each pair at every level, which multiplies the observations and overstates power. A
# crossed pilot keeps both levels in most pairs even when rows are missing, so one pair with two
# levels is enough to rule the rotation out. Requiring two levels in each subject and each item
# keeps a pilot in which some subjects or items met a single level from being described as a
# rotation across lists.
.counterbalanced <- function(v, subj, item) {
  n_levels <- function(g) vapply(split(v, g, drop = TRUE),
                                 function(x) length(unique(x)), integer(1))
  pair <- paste(as.integer(subj), as.integer(item))
  all(n_levels(pair) == 1L) && all(n_levels(subj) >= 2L) && all(n_levels(item) >= 2L)
}

# The cell of the design that each of the pilot's rows falls in, `columns` being the units and the
# factors that vary within them. A specification simulates one row per cell.
.row_cells <- function(columns)
  do.call(paste, lapply(unname(columns), function(v) match(v, unique(v))))

# The message saying how the repeated trials of a pilot without random items were carried over, as
# `trials` in each cell. The counts per cell, `counts`, are reported when they differ, since a
# specification gives every cell as many trials.
.trials_message <- function(per_subject, trials, n_cells, counts) {
  paste0("spec_from_model() found about ", .sig3(per_subject), " observations per subject, so ",
         "units.item carries ", trials, " trials for each",
         if (n_cells > 1) paste0(" of the ", n_cells, " cells of the within factors"),
         if (min(counts) < max(counts))
           paste0(", as many in each, where the pilot's cells held from ", min(counts), " to ",
                  max(counts)),
         ". The pilot's model has no random effects of items, and neither have these trials.")
}

# The warning for repeated trials that the specification does not carry, a warning because the power
# computed from it is too low and nothing downstream would show it. `items` says whether the model
# has items and `taken` whether it uses the name 'item' for something else. Averaging keeps the
# precision of the pilot, since the residual variance of a mean is that of one trial divided by
# their number. It would lose a predictor that changes within a cell (`varying`).
#
# Numeric contrasts that .coding_sets() cannot join, such as a linear and a quadratic trend over five
# conditions, are read as predictors measured on every observation. `coded` names such columns among
# those that change within a cell, and `n_coded` counts their combinations of values. They are then the
# likely reason for the several observations per cell, which are not repeated trials.
.trials_warning <- function(counts, items, taken, varying, coded = character(0), n_coded = 0L) {
  one <- length(coded) == 1L
  paste0("spec_from_model(): the pilot holds several observations per cell of its design (",
         sum(counts), " observations in ", length(counts), " cells), but the returned ",
         "specification simulates one, so the power computed from it is too low.",
         if (length(coded))
           paste0(if (one) " The numeric column " else " The numeric columns ",
                  .name_list(sprintf("'%s'", coded)),
                  if (one) " takes" else " take", " only ", n_coded,
                  if (one) " values, as a contrast of a factor does, and was read as a continuous "
                  else " combinations of values, as the contrasts of a factor do, and were read as continuous ",
                  if (one) "predictor" else "predictors", ". If ",
                  if (one) "it codes" else "they code", " a factor, refit the model with a factor ",
                  "column in ", if (one) "its place" else "their place", ", which can keep the same ",
                  if (one) "contrast" else "contrasts", ", and call spec_from_model() again.")
         else if (items) " A specification has no field for repeated trials of an item.",
         if (length(coded)) NULL
         else if (taken)
           paste0(" A specification holds repeated trials as units named 'item', a name that the ",
                  "pilot's model uses already. To plan them, rename 'item' in the pilot's data, ",
                  "refit the model and call spec_from_model() again.")
         else if (!varying)
           paste0(" To plan the pilot's observations, average those of each cell in its data, so ",
                  "that each row holds a mean, and refit the model."))
}

# One value of `v` per level of `g`, for a unit-level variable whose moments are wanted per
# unit. Averaging over rows would weight a unit by how many rows it contributed,
# which distorts the mean and the standard deviation of an unbalanced design.
.unit_values <- function(v, g) {
  vals <- vapply(split(v, g), function(x) if (length(x)) x[[1L]] else NA_real_, numeric(1))
  unname(vals[!is.na(vals)])
}

# Whether the levels of `inner` each sit inside a single level of `outer`.
.group_nested_in <- function(inner, outer) {
  all(vapply(split(as.integer(outer), inner),
             function(x) length(unique(x)) <= 1L, logical(1)))
}

# Whether two grouping factors cross, meaning that neither is nested in the other. Only a
# crossed second factor can play the part of pilotr's item unit; a nested one is a coarser or
# finer grouping and belongs in an extra `random` entry with its own `over` and `n`.
.groups_crossed <- function(a, b) !.group_nested_in(a, b) && !.group_nested_in(b, a)

# The variables that a grouping factor joins, as 'subject' and 'cond' for 'subject:cond'. The name
# is read as R code, since lme4 writes a variable in backticks when its name is not syntactic, and
# some versions put parentheses round the outer factors, as in 'subject:(class:school)'.
.group_parts <- function(g) {
  parts <- function(x) {
    joined <- is.call(x) && (identical(x[[1L]], as.name(":")) || identical(x[[1L]], as.name("(")))
    if (joined) unlist(lapply(as.list(x)[-1L], parts)) else deparse1(x)
  }
  if (!grepl(":", g, fixed = TRUE)) return(g)
  parts(tryCatch(str2lang(g), error = function(e) as.name(g)))
}

# How many separate effects the columns `cols` of the data frame `values` can hold, the intercept
# included: the rank of their design matrix, for their sum or with all their interactions.
.effects_held <- function(values, cols, crossed = FALSE) {
  x <- unique(values[cols])
  x[] <- lapply(x, function(v) if (is.numeric(v)) (v - mean(v)) / max(abs(v - mean(v))) else v)
  names(x) <- paste0("v", seq_along(x))
  qr(stats::model.matrix(stats::reformulate(paste(names(x), collapse = if (crossed) "*" else "+")),
                         x))$rank
}

# The variables of the grouping factors that stand for variables of the design, each with the
# names of the design's `columns` in the model frame and the random slope that holds as much
# variation as the grouping variable, as a formula writes it (`slope`).
#
# A variable of the design stands for itself. The condition can also be `cond` in the grouping
# factor and its contrast column `effect` or `factor(cond)` in the fixed effects, so a variable
# stands for the design columns that hold one value for each of its values when their effects
# tell all of these values apart. Two contrast columns do so for three conditions, and for the
# four cells of a 2 x 2 design together with their interaction. A trend over five sessions does
# not, and the sessions of each subject are then units like any other. The variable with the most
# values in its grouping factor is what identifies the units, even when a covariate such as their
# age has a value for each of them, and a variable with a random term of its own groups them.
.design_parts <- function(gnames, mf, written) {
  joined <- Filter(function(p) length(p) > 1L, lapply(gnames, .group_parts))
  parts <- unique(unlist(joined))
  own <- intersect(parts, names(written))
  size <- function(p) length(unique(mf[[p]]))
  identifiers <- unlist(lapply(joined, function(p) {
    p <- setdiff(p, own)
    if (all(p %in% names(mf))) p[which.max(vapply(p, size, integer(1)))]
  }))
  # scale() gives a matrix of one column.
  single <- Filter(function(d) NCOL(mf[[d]]) == 1L && length(unique(as.vector(mf[[d]]))) > 1L,
                   intersect(names(written), names(mf)))
  values <- as.data.frame(lapply(stats::setNames(nm = single), function(d) as.vector(mf[[d]])),
                          optional = TRUE)
  slope <- function(p, columns) {
    held <- character(0)
    n <- 1L
    for (d in columns) {
      more <- .effects_held(values, c(held, d))
      if (more > n) held <- c(held, d)
      n <- max(n, more)
      if (n == size(p)) return(list(columns = held, slope = paste(written[held], collapse = " + ")))
    }
    cells <- vapply(values[held], function(v) if (is.numeric(v)) 2 else length(unique(v)),
                    numeric(1))
    if (length(held) > 1L && prod(cells) <= 1000 &&
          .effects_held(values, held, crossed = TRUE) == size(p))
      list(columns = held, slope = paste(written[held], collapse = " * "))
  }
  out <- list()
  for (p in own) {
    found <- if (p %in% single) slope(p, p)
    out[[p]] <- if (is.null(found)) list(columns = p, slope = paste0("factor(", written[[p]], ")"))
                else found
  }
  for (p in setdiff(intersect(parts, names(mf)), c(own, gnames, identifiers)))
    out[[p]] <- slope(p, Filter(function(d) .constant_within(values[[d]], mf[[p]]), single))
  out
}

# The random slope of the design variables `by` over the groups that the variables `id` form, as a
# formula holds it, such as (1 + cond | subject). `by` is a part of what .design_parts() returns.
.slope_term <- function(by, id) {
  slopes <- vapply(by, function(b) b[["slope"]], character(1))
  if (length(by) > 1L) {
    joint <- lengths(lapply(by, function(b) b[["columns"]])) > 1L
    slopes[joint] <- paste0("(", slopes[joint], ")")
  }
  sprintf("(1 + %s | %s)", paste(slopes, collapse = " * "), paste(.quoted(id), collapse = ":"))
}

# The other grouping factors that `g` divides by its remaining variables, as 'subject:cond' divides
# 'subject' by 'cond'.
.divided_groups <- function(g, gnames) {
  parts <- .group_parts(g)
  Filter(function(h) length(.group_parts(h)) < length(parts) && all(.group_parts(h) %in% parts),
         gnames)
}

# Whether `g` only divides other grouping factors, by a variable of the design as 'subject:cond'
# does or by one another as 'subject:item' does. It often has the most levels, but its groups are
# parts of units and not units. 'site:subject' beside 'site' is another matter when 'subject' is
# not in the design, since it is then the one factor that tells the subjects apart.
.divides_only <- function(g, gnames, design) {
  divided <- .divided_groups(g, gnames)
  length(divided) > 0L && all(.group_parts(g) %in% c(.group_parts(paste(divided, collapse = ":")),
                                                     design))
}

# Refuse the random effects of a grouping factor whose groups hold neither whole subjects nor whole
# items. An additional grouping factor sorts subjects or items into groups, so that each unit takes
# one draw on all of its rows. An effect of each subject in each condition was recorded in that
# way, which removed the variation of the condition effect between subjects and overstated power.
# Where the term divides a grouping factor by variables of the design, a random slope of that
# factor holds the same variation and more, so the message proposes it. The factor is one of the
# others, or the one that stands for the unit, as 'subject:site' does beside 'subject:cond'.
.refuse_divided_units <- function(g, gnames, coded, unit_group, flist) {
  slope_over <- function(h) {
    parts <- .group_parts(h)
    by <- setdiff(.group_parts(g), parts)
    if (length(by) && any(parts %in% .group_parts(g)) && all(by %in% names(coded)) &&
          .group_nested_in(flist[[g]], flist[[h]])) .slope_term(coded[by], parts)
  }
  slope <- NULL
  for (h in c(rev(.divided_groups(g, gnames)), unit_group))
    if (is.null(slope)) slope <- slope_over(h)
  stop("spec_from_model() cannot carry the random effects of '", g, "', whose groups ",
       if ("item" %in% names(unit_group)) "hold neither whole subjects nor whole items"
       else "do not hold whole subjects",
       ", since a specification has no field for them. Refit the model ",
       if (is.null(slope)) "without this term."
       else paste0("with a random slope in place of this term, ", slope, "."), call. = FALSE)
}

# The grouping factors that play the subjects and the items, as c(subject = , item = ), the latter
# left out when no factor can. `by_size` lists the candidates, the one with the most levels first.
#
# The factors named 'subject' and 'item' are those units. A nested factor has the name among its
# variables, as 'subject:site' for (1 | site/subject), and it stands for the unit when no factor has
# the name itself. Of several, the one with the fewest groups does, since the others divide it. A
# factor that joins both units, such as 'subject:item', stands for neither by name. Without these
# names, the largest factor is the subjects and the next one that crosses it the items.
#
# A factor with the name of the items stays the items, however many levels it has, as long as
# another one can be the subjects. That is a factor that crosses the items or, failing that, one
# nested in them, as when each subject met one item, also in (1 | item/participant). The first of
# them that leaves every other factor with whole subjects or whole items is taken, since a
# specification can then hold the model. A factor that sorts the items into groups is not a
# candidate. When there is none, as in a by-item model, the items take the subjects' place.
.unit_groups <- function(by_size, flist) {
  holds <- function(unit) vapply(by_size, function(g) unit %in% .group_parts(g), logical(1))
  own <- list(subject = by_size[holds("subject") & !holds("item")],
              item = by_size[holds("item") & !holds("subject")])
  free <- setdiff(by_size, unlist(own))
  named <- function(unit) if (unit %in% by_size) unit else utils::tail(own[[unit]], 1L)
  sorts <- function(g, h) .group_nested_in(flist[[h]], flist[[g]])
  subj <- named("subject")
  itm <- named("item")
  if (!length(subj) && length(itm)) {
    others <- Filter(function(h) !sorts(h, itm), setdiff(by_size, itm))
    nested <- vapply(others, function(h) sorts(itm, h), logical(1))
    others <- c(others[!nested], others[nested])
    fits <- function(h) all(vapply(setdiff(by_size, c(h, itm)),
                                   function(g) sorts(g, h) || sorts(g, itm), logical(1)))
    subj <- c(Filter(fits, others), others, itm)[[1L]]
    itm <- setdiff(itm, subj)
  } else if (!length(subj)) subj <- free[[1L]]
  if (!length(itm) && !subj %in% own$item)
    itm <- utils::head(Filter(function(h) .groups_crossed(flist[[subj]], flist[[h]]), free), 1L)
  c(subject = subj, item = itm)
}

# The warning for a unit that may have been read as several, one for each value of a design
# variable, or NULL. `unit_group` names the grouping factors taken as the units, and `coded` comes
# from .design_parts().
#
# (1 | subject:cond) without (1 | subject) beside it groups the rows as (1 | group:number) does when
# the subjects of each group are numbered from 1, and the fit does not say which was meant. In the
# first case, 24 subjects who each saw both conditions come back as 48 who saw one, which nothing
# downstream would show.
.split_unit_warning <- function(unit, unit_group, flist, mf, coded) {
  g <- unit_group[[unit]]
  parts <- .group_parts(g)
  id <- setdiff(parts, names(coded))
  by <- coded[intersect(parts, names(coded))]
  if (!length(id) || !length(by) || !all(parts %in% names(mf))) return(NULL)
  varying <- function(x, g) x[!vapply(mf[x], .constant_within, logical(1), g = g)]
  each <- interaction(mf[id], drop = TRUE)
  by <- by[names(by) %in% varying(names(by), each)]
  if (!length(by)) return(NULL)
  columns <- unlist(lapply(by, function(b) b[["columns"]]), use.names = FALSE)
  # A variable that holds one value within each subject is placed between the subjects, also when it
  # splits the items.
  between <- if (unit == "subject") columns
             else varying(columns, flist[[unit_group[["subject"]]]])
  units <- paste0(unit, "s")
  listed <- .name_list(sprintf("'%s'", columns))
  paste0("spec_from_model() took the ", nlevels(flist[[g]]), " groups of '", g, "' as the ", units,
         if (length(between))
           paste0(", so ", .name_list(sprintf("'%s'", between)),
                  if (length(between) == 1L) " varies" else " vary", " between ", units,
                  " in the returned specification"),
         ". The same values of '", paste(id, collapse = ":"), "' occur with several values of ",
         listed, ". If they are the same ", units, ", the pilot had ", nlevels(each), " ", units,
         ", and ", listed, " varied within them. The model then needs the random slope ",
         .slope_term(by, id), " in place of this term. If the numbering starts again with each ",
         "value of ", listed, ", the reading is right, and ", units, " numbered without repeats ",
         "avoid this warning.")
}

# A name not already taken by a model-frame column, a grouping factor or an earlier factor.
.unique_name <- function(nm, used) {
  while (nm %in% used) nm <- paste0(nm, "_")
  nm
}

# A level label for one value of a two-valued numeric column.
#
# The values themselves are the only information the fit carries about what the two levels were,
# so they are also the most honest labels. .shortest_double() gives the shortest decimal that
# reads back as the same double, which keeps "-0.5" from becoming "-0.500000".
.level_label <- function(z) {
  s <- .shortest_double(z)
  if (is.null(s)) format(z) else s
}

# Whether the `contrasts` argument of the fit's call named the factor `cn`. The argument is
# evaluated where the formula was written. One that no longer can be may have named the factor, so
# it counts as if it had.
.in_contrasts_argument <- function(cn, fit) {
  arg <- stats::getCall(fit)$contrasts
  !is.null(arg) && cn %in% tryCatch(names(eval(arg, environment(stats::formula(fit)))),
                                    error = function(e) cn)
}

# The contrast matrix of the factor `f`, the model-frame column `cn`, as the fit used it.
#
# The fit keeps the coding of its fixed effects beside their design matrix, as the name of a
# contrast function or as a matrix. The column carries one only when its owner set it there. A
# coding given by the `contrasts` argument, or by the option of that name, is therefore missing
# from it, and the option may have changed since. Read with another coding, the coefficient
# 'primed1' of a 0/1 factor under sum coding came back with half its effect and the opposite sign.
# The stored coding is put back as an attribute, as `contrasts<-` would complete a matrix with
# fewer columns than the factor has degrees of freedom.
#
# lme4 applies the `contrasts` argument to the fixed effects only, and codes a random slope as the
# column is coded. Where the two differ, a specification would need two sets of columns for one
# factor, perhaps under the same names, so the call stops. A factor that the argument does not name
# has one coding in both parts, although the column may show another when the option has changed.
.fitted_contrasts <- function(f, cn, fit, has_slope) {
  stored <- attr(lme4::getME(fit, "X"), "contrasts")[[cn]]
  if (is.null(stored)) return(stats::contrasts(f))
  fixed <- f
  attr(fixed, "contrasts") <- stored
  cm <- stats::contrasts(fixed)
  if (has_slope && .in_contrasts_argument(cn, fit) &&
      !isTRUE(all.equal(cm, stats::contrasts(f))))
    stop("spec_from_model() cannot carry the coding of '", cn, "'. The `contrasts` argument gave ",
         "it to the fixed effects only, and the random slope of '", cn, "' kept the coding of the ",
         "data column. Set the coding on the column, which has to be a factor, as in ",
         "contrasts(data$", .quoted(cn), ") <- ",
         if (is.character(stored)) sprintf("\"%s\"", stored)
         else "m for a matrix m", ", and refit the model without the argument.", call. = FALSE)
  cm
}

# The factors placed between the same unit, merged into a single factor of cells.
#
# Up to specification version 0.3, pilotr assigned the levels of each between factor to blocks of
# its unit on its own, so two factors read as between subjects fell into the same or overlapping
# blocks. A balanced 2 x 2 between-subjects pilot came back as cells of 40, 0, 0 and 40 at 80
# subjects, and its refit dropped the second effect and the interaction. Version 0.4 allocates
# such factors jointly. A factor of cells keeps every cell in the same way, in a specification
# that the releases reading 0.3 read too. Its contrast columns are the components' columns under
# their fitted names, so every coefficient key the fit produced still names a column, an
# interaction such as Aa2:Bb2 included. The cells run in .product_indices() order, the
# first-listed factor varying slowest, and their labels join the components' labels with ".".
.combine_between <- function(factors, used) {
  for (unit in c("subject", "item")) {
    at <- which(vapply(factors, function(f) identical(f[["between"]], unit), logical(1)))
    if (length(at) < 2L) next
    parts <- factors[at]
    nms <- vapply(parts, function(f) f[["name"]], character(1))
    cells <- .product_indices(vapply(parts, function(f) length(f[["levels"]]), integer(1)))
    labels <- vapply(cells, function(ix) paste(vapply(seq_along(parts), function(k)
      parts[[k]][["levels"]][ix[k] + 1L], character(1)), collapse = "."), character(1))
    contr <- list()
    for (k in seq_along(parts)) for (cn in names(parts[[k]][["contrasts"]]))
      contr[[cn]] <- vapply(cells, function(ix) parts[[k]][["contrasts"]][[cn]][ix[k] + 1L],
                            numeric(1))
    name <- .unique_name(paste(nms, collapse = "_"), used)
    used <- c(used, name)
    message("spec_from_model() combined the factors ", .name_list(sprintf("'%s'", nms)), ", ",
            if (length(nms) == 2L) "both" else "all", " constant within ", unit,
            ", into one factor '", name, "' whose levels are their cells. It allocates the ",
            unit, "s as the separate factors would under specification version 0.4, and ",
            "releases that read only version 0.3 read it too.")
    # make.unique() matters only when a label itself contains ".", which could give two cells
    # one label.
    factors[[at[1L]]] <- list(name = name, levels = make.unique(labels), contrasts = contr,
                              between = unit)
    factors <- factors[-at[-1L]]
  }
  factors
}

# Whether two tables of units by group and level, `a` and `b`, allocate the units alike, whatever the
# order of the groups and that of the levels. Each group then has as many levels in the one as in the
# other, and each level as many groups. Where a level is in several groups, as when a site between
# those of two conditions has both, the units of such a group are also split in similar numbers. The
# proportion of the variation in level that lies inside the groups then differs by a fifth at most.
.allocated_alike <- function(a, b) {
  pattern <- function(tab) {
    held <- tab > 0
    of <- function(held) sort(unname(apply(held, 1L, function(h)
      paste(sort(colSums(held)[h]), collapse = " "))))
    list(of(held), of(t(held)))
  }
  inside <- vapply(list(a, b), function(tab) sum(tab - tab^2 / rowSums(tab)) / sum(tab), numeric(1))
  identical(pattern(a), pattern(b)) &&
    (all(colSums(a > 0) == 1) || diff(range(inside)) <= max(inside) / 5)
}

# The factor `f` between the units `unit` ('subject' or 'item'), with its levels nested in the groups
# of a grouping factor over the same units when the pilot varied it inside them.
#
# A specification allocates a between factor and a grouping factor by the same blocks of units, so
# that whole groups fall into one level when their number is a multiple of that of the levels. That is
# the design of a pilot which assigned whole sites to a condition. With another number of groups, a
# block of units at one level ends inside a group, whose two levels are then compared without the
# differences between the groups, so that power is too high for that design. A warning says so. In a
# pilot with every condition at every site, the blocks confound the condition with the sites, and an
# effect with a power of 0.88 came back with one of 0.12 in a simulated example.
# Written with one level for each group and level, the groups varying slowest, the factor gives every
# group all of the pilot's levels, for any number of units, as in the last of the worked encodings
# in SPEC.md. The contrasts repeat from group to group under the same names, so that the keys of the
# coefficients still name columns.
#
# The encoding holds one grouping factor whose groups each have every level in equal numbers. Any
# other pilot that varied the factor inside its groups keeps the plain factor, with a warning. The
# shares are called unequal when the levels are compared, within groups, with less than 80% of the
# precision that equal numbers would give, as with three units at one level for each at another. A
# pilot that the blocks allocate as it was needs no other encoding and no warning.
#
# `n` is the number of units in the specification. `groups` holds the group of each unit of the pilot
# for every grouping factor over the units, and `level` the unit's level of `f` as a number.
.nest_levels <- function(f, unit, n, groups, level) {
  k_level <- length(f[["levels"]])
  tabs <- lapply(groups, function(g) unclass(table(factor(g), factor(level, seq_len(k_level)))))
  block <- function(k) factor(((seq_len(n) - 1) * k) %/% n, seq_len(k) - 1)
  blocks <- lapply(tabs, function(tab) unclass(table(block(nrow(tab)), block(k_level))))
  varied <- function(tab) any(rowSums(tab > 0) > 1)
  within <- vapply(tabs, varied, logical(1))
  units <- paste0(unit, "s")
  what <- paste0("'", f[["name"]], "'")
  if (!any(within)) {
    for (g in names(tabs)[vapply(blocks, varied, logical(1))])
      warning("spec_from_model(): in the pilot, each group of '", g, "' held one level of ", what,
              ", but the returned specification assigns the ", units, " to both in blocks, and ",
              nrow(tabs[[g]]), " groups cannot be shared out equally among ", k_level, " levels. ",
              "At least one group therefore holds more than one level. The comparison inside it is ",
              "free of the differences between the groups, so the power computed from the ",
              "specification is too high for a design that assigns whole groups to a level. To plan ",
              "such a design, set random$", .quoted(g), "$n to a multiple of ", k_level, ".",
              call. = FALSE)
    return(f)
  }
  if (all(mapply(.allocated_alike, tabs, blocks))) return(f)
  tab <- tabs[[1L]]
  k_group <- nrow(tab)
  equal <- sum(k_level^2 / rowSums(1 / tab)) / sum(tab)
  reason <- if (length(tabs) > 1L)
    paste0("the ", units, " are in the groups of ", .name_list(sprintf("'%s'", names(tabs))))
  else if (any(tab == 0))
    paste0("some groups of '", names(tabs), "' lack some of the levels")
  else if (equal < 0.8)
    paste0("the groups of '", names(tabs), "' hold the levels in unequal numbers")
  else if (n < k_group * k_level)
    paste0(n, " ", units, " are too few for ", k_level, " levels in each of ", k_group, " groups")
  if (!is.null(reason)) {
    in_groups <- .name_list(sprintf("'%s'", names(tabs)[within]))
    warning("spec_from_model(): in the pilot, ", what, " varied within the groups of ", in_groups,
            ", but the returned specification assigns the ", units, " to both in blocks, ",
            if (all(vapply(tabs[within], nrow, integer(1)) >= k_level))
              "so that whole groups fall into one level. "
            else "so that a group holds only some of the levels. ",
            "The effect of ", what, " is then confounded with the differences between the groups, ",
            "and the power computed from the specification is not that of the pilot's design. ",
            "Levels nested in the groups avoid that when a single grouping factor has every level ",
            "in every group in similar numbers, but here ", reason, ". The last of the worked ",
            "encodings in SPEC.md shows how to write such levels by hand.", call. = FALSE)
    return(f)
  }
  message("spec_from_model() nested the levels of ", what, " in the groups of '", names(tabs),
          "', since every group of the pilot holds every level. The factor has ",
          k_group * k_level, " levels, ", k_level, " for each of the ", k_group, " groups, which ",
          "gives every group all of the pilot's levels. The levels go with that number of groups, ",
          "so a change to random$", .quoted(names(tabs)), "$n needs them written again (see the ",
          "last of the worked encodings in SPEC.md).")
  group <- paste0(names(tabs), formatC(seq_len(k_group), width = nchar(k_group), flag = "0"))
  f[["levels"]] <- make.unique(paste(rep(group, each = k_level), f[["levels"]], sep = "."))
  f[["contrasts"]] <- lapply(f[["contrasts"]], rep, times = k_group)
  f
}

# One grouping factor's random-effect entry, merged across the VarCorr blocks that belong to it.
#
# A `||` term splits one grouping factor across several VarCorr blocks, named "g", "g.1" and so
# on, and the split is exactly the statement that those terms were not allowed to correlate.
# Merging the blocks and setting `correlated = FALSE` records that. Losing it would let a later
# model_formula() re-estimate a correlation the fit deliberately fixed at zero.
# A correlation is read only from a single undivided block, where one was actually estimated.
.random_entry <- function(vc, blocks, products) {
  sds <- numeric(0)
  cors <- list()
  for (b in blocks) {
    m <- vc[[b]]
    sd_b <- attr(m, "stddev")
    nm <- vapply(names(sd_b), .spec_key, character(1), products = products)
    sds[nm] <- as.numeric(sd_b)
    if (length(blocks) == 1L && length(nm) > 1L) {
      R <- attr(m, "correlation")
      for (i in seq_len(length(nm) - 1L)) for (j in (i + 1L):length(nm)) {
        # A correlation involving a term estimated at zero variance is NaN, and there is no
        # correlation to record in that case. In a singular fit, lme4 can return the double next
        # beyond 1 or -1. That is rounding error, which would fail validation, so it is read as 1
        # or -1.
        if (is.finite(R[i, j]))
          cors[[paste0(nm[i], ",", nm[j])]] <- max(-1, min(1, as.numeric(R[i, j])))
      }
    }
  }
  # A random-effect term absent from the fit, which is what `(0 + x | g)` produces, becomes a
  # standard deviation of zero, since `intercept_sd` is required and
  # zero is how a specification holds a term at no variance while keeping the structure intact.
  entry <- list(intercept_sd = if ("intercept" %in% names(sds)) sds[["intercept"]] else 0)
  slope_names <- setdiff(names(sds), "intercept")
  if (length(slope_names))
    entry$slopes <- stats::setNames(as.list(unname(sds[slope_names])), slope_names)
  if (length(cors)) entry$correlations <- cors
  if (length(blocks) > 1L && length(slope_names)) entry$correlated <- FALSE
  entry
}

# The response block, from the residual standard deviation of the fit and the family asked for.
#
# A lmer fit is Gaussian on the scale it was fitted on, so that is the default. A user who fitted
# log reaction times will want one of the lognormal families instead, and those carry parameters
# that a Gaussian fit knows nothing about, which is why `family` also accepts a list supplying
# them. Anything still missing is named in the error, because a guessed shift or precision would
# change the simulated data without saying so.
.model_response <- function(fit, family, ndp, yname) {
  extra <- list()
  if (is.list(family)) {
    extra <- family[setdiff(names(family), "family")]
    family <- family$family
  }
  fam <- if (is.null(family)) "gaussian" else family
  if (!.is_scalar_string(fam) || !fam %in% names(.family_params))
    stop("`family` must name one of ", paste(names(.family_params), collapse = ", "),
         ", or be a list such as list(family = \"shifted_lognormal\", shift = 200) that also ",
         "supplies that family's parameters.", call. = FALSE)
  resp <- list(family = fam, name = yname)
  needed <- .family_params[[fam]]
  if ("sigma" %in% needed) resp$sigma <- as.numeric(stats::sigma(fit))
  for (k in names(extra)) resp[[k]] <- extra[[k]]
  absent <- setdiff(needed, names(resp))
  if (length(absent))
    stop("the ", fam, " family needs ", paste(sprintf("'%s'", absent), collapse = ", "),
         ", which cannot be read off a linear mixed model. Supply ",
         if (length(absent) > 1) "them" else "it", " with the list form of `family`, as in ",
         "family = list(family = \"", fam, "\", ",
         paste(sprintf("%s = ...", absent), collapse = ", "), ").", call. = FALSE)
  if (!is.null(ndp)) {
    if (!.is_whole(ndp) || ndp < 0)
      stop("`round` must be a single whole number of at least 0, or NULL", call. = FALSE)
    if (!fam %in% .rounding_families)
      stop("`round` has no effect for the ", fam, " family, whose outcome is already an integer",
           call. = FALSE)
    resp$round <- as.integer(ndp)
  }
  resp
}

# Three significant digits, enough for a message to identify a value. The returned specification
# holds the full number.
.sig3 <- function(x) vapply(x, function(v) format(v, digits = 3), character(1), USE.NAMES = FALSE)

# The `sesoi` argument that a refusal suggests for the named effects, each value left as a
# placeholder. A key that is not a syntactic name, such as the interaction "a:b", is quoted with
# backticks, as c() needs it.
.sesoi_example <- function(keys) {
  paste0("sesoi = c(", paste(sprintf("%s = ...", .quoted(keys)), collapse = ", "), ")")
}

# Refuse a `sesoi` that is not a set of named numbers. Whether the names are coefficients of the
# returned specification is settled once the fit's terms have been given the specification's keys.
.check_sesoi <- function(sesoi) {
  if (is.null(sesoi)) return(invisible(NULL))
  nm <- names(sesoi)
  if (!is.numeric(sesoi) || !length(sesoi) || is.null(nm) || anyNA(nm) || !all(nzchar(nm)) ||
      anyDuplicated(nm) > 0L || !all(is.finite(sesoi)))
    stop("`sesoi` must be NULL or a numeric vector of finite values with distinct, non-empty ",
         "names, as in sesoi = c(cond = 0.03)", call. = FALSE)
  invisible(NULL)
}

# The bound nearer zero of each named term's two-sided interval at `level`, which is the safeguard
# value of Perugini, Gallucci and Costantini (2014), with the interval itself and whether its
# quantiles came from a t distribution.
#
# The interval is the estimate plus or minus a quantile times the standard error from vcov(fit).
# For an lme4 fit, the quantile is normal, which treats the standard error as known, so the
# interval is too narrow when the subjects or items are few. A lmerTest fit carries
# Satterthwaite's degrees of freedom for each term, and a t quantile on them allows for the
# uncertainty in the variance components, although only approximately. Unless lmerTest supplies
# them for every term, every term takes the normal quantile, so that one message describes them
# all.
.safeguard_bounds <- function(fit, terms, level) {
  est <- lme4::fixef(fit)[terms]
  se <- sqrt(diag(as.matrix(stats::vcov(fit))))[terms]
  df <- NULL
  if (inherits(fit, "lmerModLmerTest") && requireNamespace("lmerTest", quietly = TRUE)) {
    co <- tryCatch(suppressMessages(summary(fit, ddf = "Satterthwaite"))$coefficients,
                   error = function(e) NULL)
    if (!is.null(co) && "df" %in% colnames(co) && all(terms %in% rownames(co)) &&
        all(is.finite(co[terms, "df"]) & co[terms, "df"] > 0))
      df <- co[terms, "df"]
  }
  p <- (1 + level) / 2
  q <- if (is.null(df)) stats::qnorm(p) else stats::qt(p, df)
  lo <- est - q * se
  hi <- est + q * se
  list(lo = lo, hi = hi, value = ifelse(est > 0, lo, hi), t = !is.null(df))
}

# The message saying where each coefficient of the returned specification came from, whether
# `sesoi`, the fit's estimate or a safeguard value read off the fit. When any is the pilot's own
# estimate, the message also says why that is a poor value to plan a study for.
.effects_message <- function(coefs, estimates, set, method, level, t_dist) {
  listed <- function(k) .name_list(sprintf("'%s' = %s", k, .sig3(unlist(coefs[k]))))
  taken <- setdiff(names(coefs), set)
  one <- length(taken) == 1L
  clauses <- if (length(set)) paste0("set ", listed(set), " from `sesoi`") else character(0)
  if (length(taken))
    clauses <- c(clauses, if (method == "estimate")
      paste0("took ", listed(taken), " from the fit, as the pilot estimated ",
             if (one) "it" else "them")
    else
      paste0("took ", listed(taken), " from the fit as ",
             if (one) "a safeguard value" else "safeguard values", ", the bound nearer zero of ",
             if (one) "its " else "each one's ", format(100 * level), "% interval, computed with ",
             if (t_dist) "the t distribution with Satterthwaite's degrees of freedom"
             else "the normal distribution"))
  msg <- paste0("spec_from_model() ", paste(clauses, collapse = " and "), ".")
  if (!length(taken)) return(msg)
  if (method == "safeguard")
    return(paste0(msg, " The pilot estimated ", if (one) "it" else "them", " at ",
                  .name_list(.sig3(estimates[taken])), "."))
  paste0(msg, " A pilot's estimates are noisy, and a study powered for them tends to be ",
         "underpowered. Set a smallest effect size of interest with `sesoi`, or use ",
         "effects = \"safeguard\" (see ?spec_from_model).")
}

#' Build a design specification from a fitted mixed model
#'
#' Read a design specification off a linear mixed model already fitted with `lme4::lmer()` or
#' `lmerTest::lmer()`. The fixed effects, the random-effect standard deviations and
#' correlations, and the residual standard deviation are taken from the fit, and the numbers of
#' subjects and items may be raised at the same time, so that a pilot study or a published model
#' becomes the starting point of a power analysis. The fixed effects of a pilot are its point
#' estimates, and a study powered for them tends to be underpowered. A message names them on
#' every call, and `sesoi` or `effects = "safeguard"` replaces them (see Details).
#' Requires the `lme4` package.
#'
#' @details
#' Choosing plausible random-effect standard deviations with nothing to read them from is the step
#' that most often stops a simulation-based power analysis before it starts. The tutorials on the
#' method agree on the answer, which is to take the variance components from a pilot fit or from a
#' published model (Green and MacLeod, 2016; Kumle et al., 2021; DeBruine and Barr, 2021). This
#' function takes them from such a fit, and the specification it returns can be enlarged and passed
#' straight to [simulate_design()] or [power_mixed()].
#'
#' The fixed effects are another matter. They are the pilot's point estimates, which a small
#' pilot measures imprecisely, and a pilot followed up because its effect looked promising has
#' on average overestimated that effect. A study powered for such an estimate therefore tends to
#' have less power than planned (Albers and Lakens, 2018). The variance components are the part
#' of a pilot worth carrying over. The effect is better set to a smallest effect size of interest
#' (SESOI), the smallest effect of theoretical or practical importance. For an effect keyed
#' `cond`, as in the `crossed_mixed_rt` example, pass `sesoi = c(cond = 0.03)`, or set
#' `spec$fixed$coefficients$cond <- 0.03` on the returned specification. Every call reports in a
#' message which coefficients it took from the fit, with their values.
#'
#' When no SESOI can be argued for, `effects = "safeguard"` takes safeguard values (Perugini,
#' Gallucci and Costantini, 2014). Each coefficient not named in `sesoi` becomes the bound of its
#' two-sided `safeguard_level` interval nearer zero, by default that of the 60% interval. The
#' interval is the estimate plus or minus a quantile times the standard error from `vcov(fit)`.
#' For an `lme4` fit, the quantile is normal, `qnorm((1 + safeguard_level) / 2)`, which is 0.84 at
#' the default. The normal quantile treats the standard error as known, so the interval is too
#' narrow when the subjects or items are few. For a `lmerTest` fit, the quantile is a t quantile
#' on the Satterthwaite degrees of freedom that `lmerTest` reports, which allow for the
#' uncertainty in the variance components, although only approximately. When `lmerTest` cannot
#' give them for every coefficient, all coefficients take the normal quantile, and the message
#' names the distribution used. An interval that includes zero stops the call with an error
#' naming the effect. The pilot then leaves even the sign of the effect open, and a value of zero
#' would plan a study of no effect at all. Such an effect needs a value in `sesoi`. By default,
#' the conditions that [design_conditions()] builds for [sweep_spec()] include one with every
#' named effect at zero, which shows how often a design declares an effect that is not there.
#'
#' Whatever their source, the coefficients of the specification are the effects its data are
#' simulated with. A named numeric `focal` in [power_mixed()] changes only the true values against
#' which Type S and Type M are computed. The simulated effect stays as it was, so powering a study
#' for another effect means changing the specification.
#'
#' Every number is taken on the scale the model was fitted on, and the returned family is
#' Gaussian by default, because that is what a `lmer` fit is. A model of log reaction times
#' therefore yields an intercept, coefficients and residual standard deviation on the log scale,
#' which is the right thing for the `lognormal` and `shifted_lognormal` families, whose linear
#' predictor is on that scale as well. Ask for one of those with `family`, in the list form
#' when the family needs a parameter the fit cannot supply, as in
#' `family = list(family = "shifted_lognormal", shift = 200)`.
#'
#' A fit with prior weights or an offset is refused, since a specification has no field for either.
#' The residual standard deviation of a weighted fit belongs to an observation of weight 1. Refit
#' the model without the weights, and subtract an offset from the response before fitting.
#'
#' Whether a numeric column of the model frame was a contrast-coded factor or a continuous
#' covariate is not recorded anywhere in a fitted model, so it is inferred here. A column that is
#' a factor, a character vector or a logical vector is treated as categorical. Its contrast coding
#' is the one the model was fitted with, whether that came from the column, the `contrasts` argument
#' or the option of that name, which makes the emitted contrast-column names agree with the
#' coefficient names lme4 produced, without the backticks lme4 puts round a name such as
#' `log-freq`. lme4 applies the `contrasts` argument to the fixed effects
#' only, so a factor whose random slope has another coding is refused. Set the coding on the data
#' column, with `contrasts(data$cond) <- "contr.sum"` for example. A numeric column with exactly two
#' distinct values is also treated as categorical, on the reasoning that a two-valued numeric
#' predictor in a factorial experiment is a coded factor far more often than it is a covariate.
#' Any other numeric column becomes a continuous predictor, with `mean` and `sd` taken from the
#' data, one value per unit for a unit-level variable so that an unbalanced design does not
#' distort them. This is a heuristic, and a message reports it on every call. A genuine two-valued
#' covariate has to be moved from `factors` to `predictors` by hand.
#'
#' A factor of three or more levels can be held in several numeric columns, as 0/1 dummies or as
#' sum, Helmert or nested contrasts, which is how [model_data()] writes one. Such columns are
#' recognised by their values. The contrasts of a factor of `k` levels are `k - 1` columns that take
#' exactly `k` combinations of values and have full rank together with an intercept, which neither
#' the contrasts of separate factors nor ordinary covariates do. When they are all constant within
#' the same units, they become one factor, whose levels are the combinations and whose contrasts
#' keep the names of the columns. The factor is named after them, as `b_c_level` for the columns `b`
#' and `c`. A column that repeats the others, such as a dummy for the reference level, joins them.
#'
#' A warning names columns that code the same conditions but remain separate terms of the
#' specification. They are contrasts that differ in the units within which they are constant, as in
#' a design with one factor between and one within subjects whose interaction has a column named
#' otherwise than `a_b`, factors of which some levels never occurred together, and a numeric column
#' that the levels of the factors fix. The specification crosses such terms, so that it simulates
#' conditions the pilot did not have, and the warning says how to refit the model. A trend over
#' several conditions, coded in fewer columns than the conditions need, is read as a continuous
#' predictor. Where the specification loses observations for that reason, a warning asks for a
#' factor column in its place.
#'
#' A column is placed as `between` a unit when it holds one value within every member of that unit,
#' and as `vary_within` when it takes several values inside every unit. The same test gives a
#' continuous predictor its `varies_by`, which becomes `"observation"` when the predictor varies
#' inside every unit. A model that codes one factor twice, once as a factor for its fixed effect and
#' once as a numeric contrast for a random slope, gives two separate specification terms, because
#' the two columns are separate columns in the model frame and nothing in the fit ties them
#' together. The warning just described then asks for a refit with one coding in both places.
#'
#' Two or more factors placed between the same unit become one factor whose levels are their
#' cells, and a message says so. The first-listed factor varies slowest, and each label joins the
#' components' labels with `"."`. Two between factors over one unit need specification version
#' 0.4, which allocates them jointly. Up to version 0.3, each was assigned to blocks of its unit on
#' its own, which confounded their effects, and [validate_spec()] refuses them in a specification
#' declaring an earlier version. The factor of cells allocates the units as version 0.4 allocates
#' the separate factors, and every release that reads version 0.3 reads it, so the returned
#' specification declares 0.3. The combined factor carries every component's contrast columns
#' under the names the fit gave them, so each coefficient the fit estimated, interactions
#' included, still names a column. Every cell then receives units, in equal numbers whenever the
#' number of units is a multiple of the number of cells.
#'
#' A specification allocates a between factor and an additional grouping factor over the same unit
#' by the same blocks of units, so that whole groups fall into one level when the number of groups
#' is a multiple of the number of levels. That is the design of a pilot that assigned whole groups
#' to a level, such as whole sites to a condition. With another number of groups, such as five
#' sites for two conditions, at least one group holds more than one level. The power is then too
#' high for the design of such a pilot, and a warning asks for a multiple in `random$site$n`.
#'
#' Where every group of the pilot holds every level instead, as in a trial with both conditions at
#' each site or in matched item sets, the returned factor has its levels nested in the groups. It
#' has one level for each group and level of the pilot, such as `site1.control` and
#' `site1.treatment`, and its contrasts repeat from group to group under their own names. Each group
#' then holds every level, in numbers that differ by one unit at most, and a message says so. The
#' levels are tied to the number of groups, so a change to `random$site$n` in the returned
#' specification also means writing the levels and the contrasts for the new number, as in the last
#' of the worked encodings in the specification (`spec/SPEC.md`). `n_subject` and `n_item` change the
#' size of the groups and leave their number as it is.
#'
#' That encoding suits one grouping factor whose groups hold the levels in similar numbers. It
#' cannot hold a pilot in which some groups lacked a level, in which the levels had clearly unequal
#' shares within the groups (three units to one, for example) or whose units two or more additional
#' factors group, and it needs at least one unit for each group and level. In these cases, the
#' factor comes back with the pilot's levels, and unless the blocks allocate the units as the pilot
#' did, a warning says that its effect is confounded with the differences between the groups, so
#' that the power computed from the specification is not that of the pilot's design.
#'
#' Interactions need one further step. lme4 writes the interaction of two model-frame columns as
#' `a:b`, which is already the specification's convention, but [model_data()] gives an
#' interaction its own product column named `a_b`, so a specification built from a fit of
#' pilotr's own modelling data would otherwise acquire a spurious independent term. Such a column
#' is recognised by checking the product identity in the data, which both avoids mistaking a
#' column called `z_freq` for an interaction and settles where to
#' split a name with several underscores. A recognised product column is reported and re-keyed to
#' `a:b`, and it contributes no factor or predictor of its own.
#'
#' Grouping factors named `subject` and `item` are used as they stand. Where a model has no factor
#' of one of these names, a nested factor that holds the name takes its place, such as `item:set`
#' for `(1 | set/item)`, and of several, the one with the fewest groups. Without these names, the
#' grouping factor with the most levels becomes `subject`, and the largest remaining factor that is
#' crossed with it becomes `item`. A model with a factor named `item` and none named `subject` keeps
#' it as the items. Its subjects are then the largest factor crossed with the items or, if there is
#' none, nested in them, as in `(1 | item/participant)`. A factor that leaves another one with
#' neither whole subjects nor whole items is passed over where a different choice avoids that. Every
#' other grouping factor whose groups hold whole subjects or
#' whole items becomes an extra `random` entry with the `over` and `n` fields that pilotr's
#' additional grouping factors take, `over` being decided by which unit the factor partitions. A
#' nested term such as `(1 | site/subject)` therefore gives subjects and an extra entry `site` over
#' them. Any renaming is reported by a message and recorded in the `group_mapping` attribute of the
#' result. When each subject saw only some of the items, the item unit gains a `per_subject` count,
#' so that the recovered design keeps the partial crossing of the original.
#'
#' A term whose groups hold neither whole subjects nor whole items has no counterpart in a
#' specification and is refused. Beside `(1 | subject)`, that is the case of `(1 | subject:item)`,
#' and of `(1 | subject:cond)` for a condition that varies within subjects. A random slope,
#' `(1 + cond | subject)`, holds the variation of the latter, and the message proposes it. Without
#' `(1 | subject)`, the groups of `(1 | subject:cond)` become the subjects and the condition varies
#' between them, which is right when the numbering of the subjects starts again in each condition.
#' A warning reports the reading when the same subject numbers occur in several conditions, since
#' the fit does not show whether they stand for the same subjects. The same applies to items.
#'
#' A specification simulates one observation for each combination of subject, item and level of the
#' within factors. A pilot whose model has no random effects of items, such as
#' `lmer(rt ~ cond + (1 | subject))`, often has many trials per subject and condition, and its
#' residual standard deviation is that of one trial. The returned specification then carries them
#' as an item unit without random effects, whose `n` is the number of trials in each cell, and a
#' message reports it. The simulated data number the trials in a column `item`, and a change to
#' `units$item$n` in the returned specification plans another number. Each cell gets as many
#' trials, which keeps the median subject's number of observations. Where a condition was rarer
#' than another in the pilot, power therefore comes out too high for a study that keeps it rare.
#' Repeated trials are not carried when the model has items, since no field of a specification
#' holds several observations of an item in one cell, or when it uses the name `item` for another
#' term. The power computed from one observation per cell is then too low, and a warning says so,
#' unless the pilot has no more observations than the specification simulates with the pilot's
#' numbers of subjects and items. Averaging the observations of each cell before the model is
#' fitted plans the pilot's design, since the residual standard deviation is then that of the mean.
#'
#' A factor that varies within both units is crossed with every subject-item pair unless it sets
#' `counterbalance`, a field of specification version 0.4. A pilot run in counterbalanced lists,
#' as priming studies usually are, showed each subject each item at one level only. The levels
#' rotated across lists of subjects, so that every item appeared at each level. When every
#' subject-item pair of the pilot holds one level of a factor, and every subject and every item
#' holds two or more, the returned specification sets `counterbalance` to `TRUE` on that factor
#' and declares version 0.4. Each subject then meets each item at one level, the levels rotating
#' over subjects and items as described under Counterbalanced lists in the specification
#' (`spec/SPEC.md`). The simulated data name each subject's list in a column `list`. Factors
#' rotated together, as two two-level factors over four lists, are all counterbalanced, and a
#' message names them. Releases that read no version above 0.3 refuse such a specification.
#'
#' `counterbalance = FALSE` returns the crossed specification instead, with a warning, and releases
#' that read no version above 0.3 accept it. It has twice the pilot's observations per subject for a
#' two-level factor, three times for a three-level one and four times for two two-level factors
#' rotated together. The power computed from it is therefore too high. Take the variance
#' components of the `crossed_mixed_rt` example, with 30 subjects, 24 items and an effect of 0.05
#' on the log scale. By the formulas of Judd, Westfall and Kenny (2017), power is then about 0.80
#' for the crossed design and 0.55 for the counterbalanced one. The counterbalanced study needs
#' about 1.8 times the subjects to match the crossed one. A release that reads no version above 0.3
#' takes a two-level design written with a list factor between subjects and an item-set factor
#' between items, as in the two-list example among the worked encodings of the specification.
#' The crossed specification and the warning also come back, whatever `counterbalance` says, when
#' each subject of the pilot saw only some of the items. The specification then keeps
#' `per_subject`, which version 0.4 does not combine with `counterbalance`, since that field needs
#' every subject to see every item. They come back as well when the pilot's model has a column or
#' grouping factor named `list`, as a model that fits the list beside the condition does. Version
#' 0.4 gives that name to the column holding each subject's list, and no other column may share
#' it. The warning then asks for the term to be renamed in the pilot's data and the model refitted.
#'
#' Alternatively, keep the crossed specification and drop the rows that a counterbalanced study
#' would not observe, through the `prep` argument of [power_mixed()] and [precision_design()].
#' That function receives each simulated data set and returns the modelling data, so it ends by
#' calling [model_data()]. With `workers > 1`, it runs in worker processes that have not attached
#' pilotr and cannot see the caller's variables, so it has to call `pilotr::model_data()` and
#' carry the specification with it. A function made by another function carries it once that
#' function has forced its argument, as in this rotation over two lists for the
#' `crossed_mixed_rt` example, whose factor is `condition`:
#'
#' ```r
#' counterbalance <- function(spec) {
#'   force(spec)
#'   function(d) {
#'     level <- match(d$condition, spec$factors[[1]]$levels) - 1L
#'     pilotr::model_data(spec, d[(d$subject %% 2L + d$item + level) %% 2L == 0L, ])
#'   }
#' }
#' power_mixed(spec, prep = counterbalance(spec), workers = 4)
#' ```
#'
#' A boundary-singular pilot fit is carried across as it stands, with a variance estimated at zero
#' or a correlation estimated at exactly plus or minus one. Those values read the fit faithfully.
#' They also show that the random-effect structure was richer than the pilot could support, and a
#' power analysis built on them inherits that (Bates et al., 2015). To avoid it, enlarge the pilot
#' design, or simplify the structure before refitting.
#'
#' @param fit A fitted linear mixed model, of class `lmerMod` (from `lme4::lmer()`) or
#'   `lmerModLmerTest` (from `lmerTest::lmer()`). Anything else is refused with a message saying
#'   what to pass instead.
#' @param name A label for the returned specification. Defaults to `"from_model"`.
#' @param seed The master seed of the returned specification. Defaults to 1.
#' @param n_subject Number of subjects for the returned specification. Defaults to the number of
#'   levels the fit had, and is normally raised above it, since a specification is read off a pilot
#'   fit to plan a larger study.
#' @param n_item Number of items, treated the same way as `n_subject`. An error when the model
#'   has no second crossed grouping factor to act as items, because there are then no items to
#'   resize. The repeated trials of such a pilot are counted in `units$item$n` of the result (see
#'   Details).
#' @param family The response family of the returned specification. `NULL`, the default, gives
#'   `"gaussian"`, which is what a `lmer` fit is on the scale it was fitted on. A single string
#'   names another family, and a list such as
#'   `list(family = "shifted_lognormal", shift = 200)` also supplies the parameters of that
#'   family which a Gaussian fit cannot provide.
#' @param round Decimal places for the simulated response, passed through to `response.round`.
#'   `NULL`, the default, leaves the response unrounded.
#' @param effects Where the coefficients of the returned specification come from. `"estimate"`,
#'   the default, takes the fit's point estimates. `"safeguard"` takes
#'   the bound of each coefficient's two-sided `safeguard_level` interval nearer zero, and stops
#'   with an error when that interval includes zero (see Details). Either way, a coefficient named
#'   in `sesoi` takes the value given there, and the intercept is the fit's.
#' @param safeguard_level The confidence level of the intervals behind `effects = "safeguard"`, a
#'   single number greater than 0 and less than 1. The default of 0.6 follows Perugini, Gallucci
#'   and Costantini (2014).
#' @param sesoi `NULL`, the default, or a named numeric vector that sets coefficients to a smallest
#'   effect size of interest on the scale of the fit, as in `sesoi = c(cond = 0.03)`. The names
#'   are the returned specification's coefficient keys, which write an interaction as `a:b`, and
#'   a name that is not among them is refused.
#' @param counterbalance Whether a factor that the pilot counterbalanced sets `counterbalance` in
#'   the returned specification, which then declares specification version 0.4 (see Details).
#'   `TRUE`, the default, plans the pilot's design, unless its subjects each saw only some of the
#'   items or its model has a term named `list`. `FALSE` returns a fully crossed specification
#'   that releases reading version 0.3 accept, with a warning that the power computed from it is
#'   too high.
#' @return A design specification as a nested list, carrying the lowest `spec_version` that reads
#'   it, 0.4 when it sets `counterbalance` and 0.3 otherwise, and validated with
#'   [validate_spec()], so it can be passed directly to [simulate_design()],
#'   [power_mixed()] or [spec_json()]. Two attributes record the readings that
#'   the fit did not settle on its own: `group_mapping`, a named character vector giving the
#'   specification unit each of the fit's grouping factors became, and `column_kinds`, a named
#'   character vector giving each model-frame column the classification `"factor"` or
#'   `"predictor"`. A third, `effects`, is a list recording where the coefficients came from. Its
#'   `method` is the value of `effects`, its `level` the `safeguard_level` applied (`NA` with
#'   `"estimate"`) and its `sesoi` the keys of the coefficients set from `sesoi`. All three are
#'   attributes rather than fields so that the specification itself stays within the portable
#'   schema.
#' @references Albers, C. and Lakens, D. (2018). When power analyses based on pilot data are
#'   biased: Inaccurate effect size estimators and follow-up bias. \emph{Journal of Experimental
#'   Social Psychology}, 74, 187-195. \doi{10.1016/j.jesp.2017.09.004}
#'
#'   Bates, D., Kliegl, R., Vasishth, S. and Baayen, H. (2015). Parsimonious mixed
#'   models. \emph{arXiv}. \doi{10.48550/arXiv.1506.04967}
#'
#'   DeBruine, L. M. and Barr, D. J. (2021). Understanding mixed-effects models through data
#'   simulation. \emph{Advances in Methods and Practices in Psychological Science}, 4(1).
#'   \doi{10.1177/2515245920965119}
#'
#'   Green, P. and MacLeod, C. J. (2016). SIMR: An R package for power analysis of generalized
#'   linear mixed models by simulation. \emph{Methods in Ecology and Evolution}, 7(4), 493-498.
#'   \doi{10.1111/2041-210X.12504}
#'
#'   Judd, C. M., Westfall, J. and Kenny, D. A. (2017). Experiments with more than one random
#'   factor: Designs, analytic models, and statistical power. \emph{Annual Review of Psychology},
#'   68, 601-625. \doi{10.1146/annurev-psych-122414-033702}
#'
#'   Kumle, L., \enc{Võ}{Vo}, M. L.-H. and Draschkow, D. (2021). Estimating power in (generalized)
#'   linear mixed models: An open introduction and tutorial in R. \emph{Behavior Research
#'   Methods}, 53(6), 2528-2543. \doi{10.3758/s13428-021-01546-0}
#'
#'   Perugini, M., Gallucci, M. and Costantini, G. (2014). Safeguard power as a protection against
#'   imprecise power estimates. \emph{Perspectives on Psychological Science}, 9(3), 319-332.
#'   \doi{10.1177/1745691614528519}
#' @seealso [simulate_design()] to simulate from the recovered specification,
#'   [power_mixed()] to run the power analysis it was read off the fit for and
#'   [model_formula()] for the analysis model a specification implies.
#' @examples
#' \donttest{
#' if (requireNamespace("lme4", quietly = TRUE)) {
#'   # Stand in for a pilot study: simulate a small design and fit it.
#'   pilot <- build_spec(list(name = "pilot", seed = 1, design_kind = "within",
#'     include_items = TRUE, n_subject = 30, n_item = 20, factor_name = "cond",
#'     lev1 = "a", lev2 = "b", intercept = 6, effect = 0.05,
#'     subj_int_sd = 0.12, subj_slope_sd = 0, subj_corr = 0,
#'     item_int_sd = 0.08, item_slope_sd = 0, item_corr = 0,
#'     family = "shifted_lognormal", resp_name = "", sigma = 0.3, shift = 200))
#'   fit <- lme4::lmer(model_formula(pilot), data = model_data(pilot, simulate_design(pilot)))
#'
#'   # Read the design back off the fit, scaled up to the sample size being planned.
#'   spec <- spec_from_model(fit, n_subject = 60, n_item = 40)
#'   spec$random$subject$intercept_sd
#'   attr(spec, "column_kinds")
#'   head(simulate_design(spec))
#'
#'   # The effect is the pilot's estimate. Plan for a smallest effect size of interest, here 0.03
#'   # on the log scale, or for the bound of the estimate's 60% interval nearer zero.
#'   spec_from_model(fit, n_subject = 60, n_item = 40, sesoi = c(effect = 0.03))$fixed
#'   spec_from_model(fit, n_subject = 60, n_item = 40, effects = "safeguard")$fixed
#' }
#' }
#' @export
spec_from_model <- function(fit, name = NULL, seed = 1, n_subject = NULL, n_item = NULL,
                            family = NULL, round = NULL, effects = c("estimate", "safeguard"),
                            safeguard_level = 0.6, sesoi = NULL, counterbalance = TRUE) {
  if (!requireNamespace("lme4", quietly = TRUE))
    stop("spec_from_model() requires the 'lme4' package; please install it.", call. = FALSE)
  .refuse_unless_lmer(fit)
  .refuse_weights_and_offset(fit)
  if (!is.null(name) && !.is_scalar_string(name))
    stop("`name` must be a single string, or NULL", call. = FALSE)
  if (!.is_whole(seed)) stop("`seed` must be a single whole number", call. = FALSE)
  for (a in list(list("n_subject", n_subject), list("n_item", n_item)))
    if (!is.null(a[[2]]) && (!.is_whole(a[[2]]) || a[[2]] < 1))
      stop("`", a[[1]], "` must be a single whole number of at least 1, or NULL", call. = FALSE)
  effects <- match.arg(effects)
  if (!.is_scalar_number(safeguard_level) || safeguard_level <= 0 || safeguard_level >= 1)
    stop("`safeguard_level` must be a single number greater than 0 and less than 1",
         call. = FALSE)
  .check_sesoi(sesoi)
  if (!isTRUE(counterbalance) && !isFALSE(counterbalance))
    stop("`counterbalance` must be TRUE or FALSE", call. = FALSE)

  mf <- stats::model.frame(fit)
  flist <- lme4::getME(fit, "flist")
  gnames <- unique(names(flist))

  # ---- the response column ----
  # The formula's left-hand side names the column the specification should generate, so that the
  # recovered specification feeds back into model_data() and model_formula() unchanged. A
  # transformed outcome such as log(rt) is not a column name, so its variable is used instead.
  lhs <- stats::formula(fit)[[2]]
  yname <- paste(deparse(lhs), collapse = "")
  if (!grepl("^[.]?[A-Za-z][A-Za-z0-9._]*$", yname)) {
    vars <- all.vars(lhs)
    yname <- if (length(vars)) vars[[1L]] else "outcome"
  }

  # ---- grouping factors mapped onto the specification's units ----
  nlev <- vapply(gnames, function(g) nlevels(flist[[g]]), integer(1))
  by_size <- gnames[order(-nlev)]
  vars <- .formula_variables(fit)
  coded <- .design_parts(gnames, mf, vars$written)
  units_only <- by_size[!vapply(by_size, .divides_only, logical(1), gnames = gnames,
                                design = union(vars$design, names(coded)))]
  unit_group <- .unit_groups(units_only, flist)
  subj <- unit_group[["subject"]]
  itm <- if ("item" %in% names(unit_group)) unit_group[["item"]]
  extras <- setdiff(by_size, c(subj, itm))
  # The unit that each additional grouping factor sorts into groups, its `over`.
  over <- vapply(extras, function(g) {
    if (.group_nested_in(flist[[subj]], flist[[g]])) "subject"
    else if (!is.null(itm) && .group_nested_in(flist[[itm]], flist[[g]])) "item"
    else .refuse_divided_units(g, gnames, coded, unit_group, flist)
  }, character(1))
  fit_groups <- c(subj, itm, extras)
  mapping <- stats::setNames(c("subject", if (!is.null(itm)) "item", extras), fit_groups)
  renamed <- names(mapping)[names(mapping) != mapping]
  if (length(renamed))
    message("spec_from_model() mapped the grouping factor",
            if (length(renamed) > 1L) "s " else " ",
            paste(sprintf("'%s' onto '%s'", renamed, mapping[renamed]), collapse = ", "),
            ", because a specification names its units 'subject' and 'item'.")
  for (unit in names(unit_group)) {
    split <- .split_unit_warning(unit, unit_group, flist, mf, coded)
    if (!is.null(split)) warning(split, call. = FALSE)
  }

  # ---- units ----
  # `items_seen` is the number of items that each subject of the pilot met, or 1 without items.
  units <- list(subject = list(
    n = as.integer(if (is.null(n_subject)) nlev[[subj]] else n_subject)))
  items_seen <- 1L
  if (!is.null(itm)) {
    units$item <- list(n = as.integer(if (is.null(n_item)) nlev[[itm]] else n_item))
    items_seen <- nlev[[itm]]
    # Partial crossing, where each subject saw a subset of the items, changes the number of rows
    # and the precision that follows from it, so it is worth carrying over rather than quietly
    # returning a fully crossed design. The count is clamped to the item total in case the caller
    # asked for fewer items than the pilot had.
    seen <- vapply(split(as.integer(flist[[itm]]), flist[[subj]]),
                   function(x) length(unique(x)), integer(1))
    if (length(seen) && max(seen) < nlev[[itm]]) {
      items_seen <- max(1L, as.integer(stats::median(seen)))
      per <- min(items_seen, units$item$n)
      units$item$per_subject <- per
      message("spec_from_model() found each subject seeing about ", per, " of the ", nlev[[itm]],
              " items, so the item unit carries per_subject = ", per, ".")
    }
  } else if (!is.null(n_item)) {
    stop("`n_item` was supplied, but this model has no second crossed grouping factor to treat ",
         "as items, so there are no items to resize.", call. = FALSE)
  }

  # ---- design columns, and the product columns among them ----
  # The model frame holds more than the design. Its first column is the response as the formula
  # writes it, such as log(rt), and (1 | site/subject) puts 'subject' there beside the grouping
  # factors 'site' and 'subject:site'. An offset of zero, the only one not refused above, has a
  # column too.
  offsets <- names(mf)[attr(attr(mf, "terms"), "offset")]
  drop <- unique(c(yname, names(mf)[1L], all.vars(lhs), gnames, offsets,
                   setdiff(vars$grouping, vars$design)))
  cols <- setdiff(names(mf), drop)
  cols <- cols[!grepl("^[(]", cols)]   # (weights) and (offset) are not design columns
  products <- list()
  for (cn in cols) {
    parts <- .product_parts(cn, mf, cols)
    if (!is.null(parts)) products[[cn]] <- parts
  }
  design_cols <- setdiff(cols, names(products))
  # The fit writes a column whose name is not syntactic in backticks, as in `log-freq`, and those of
  # a factor with the contrast's label behind them. `spelt` gives each such term the column's name.
  odd <- cols[.quoted(cols) != cols]
  spelt <- stats::setNames(as.list(odd), .quoted(odd))

  # ---- factors and continuous predictors ----
  factors <- list()
  predictors <- list()
  kinds <- character(0)
  used <- c(names(mf), gnames)
  # The columns of factors that the pilot counterbalanced, with each factor's number of levels.
  # A crossed specification multiplies the observations per subject by their product.
  # `rotated_factor` gives the factor each column became, which takes another name when the
  # column holds two numbers, as a -0.5/0.5 column `cond` becomes the factor `cond_level`.
  rotated <- integer(0)
  rotated_factor <- character(0)
  # The number of levels of each factor that varies within every unit, whose cells the
  # specification crosses.
  within <- integer(0)
  is_rotated <- function(v, const)
    !length(const) && !is.null(itm) && .counterbalanced(v, flist[[subj]], flist[[itm]])
  # Each factor as .shared_coding() reads it, by its name in the specification.
  read <- list()
  # The unit within which each column is constant, or 'observation', and the sets of numeric columns
  # that hold the contrasts of one factor. The columns of a set are placed alike, so that the
  # factor can be placed as they are.
  const_in <- lapply(stats::setNames(nm = design_cols), function(cn)
    .constant_units(mf[[cn]], unit_group, flist))
  placed <- vapply(const_in, function(const) c(const, "observation")[[1L]], character(1))
  is_number <- vapply(design_cols, function(cn)
    is.numeric(mf[[cn]]) && NCOL(mf[[cn]]) == 1L && length(unique(as.vector(mf[[cn]]))) > 1L,
    logical(1))
  numbers <- as.data.frame(lapply(stats::setNames(nm = design_cols[is_number]),
                                  function(cn) as.vector(mf[[cn]])), optional = TRUE)
  sets <- unlist(lapply(unique(placed[names(numbers)]), function(at)
    .coding_sets(numbers[placed[names(numbers)] == at])), recursive = FALSE)
  set_factor <- character(0)
  for (cn in design_cols) {
    v <- mf[[cn]]
    const <- const_in[[cn]]
    of_set <- vapply(sets, function(s) cn %in% s, logical(1))
    if (any(of_set)) {
      set <- sets[[which(of_set)]]
      kinds[cn] <- "factor"
      if (cn != set[[1L]]) next
      fname <- .unique_name(paste0(paste(set, collapse = "_"), "_level"), used)
      used <- c(used, fname)
      coded <- .coded_factor(numbers[set], fname)
      n_levels <- length(coded$factor$levels)
      factors[[length(factors) + 1L]] <- c(coded$factor, .placement(const, unit_group))
      set_factor[fname] <- paste0(.name_list(sprintf("'%s'", set)), ", which take ", n_levels,
                                  " combinations of values, as the contrasts of one factor of ",
                                  n_levels, " levels, '", fname, "'")
      if (!length(const)) within[fname] <- n_levels
      turned <- is_rotated(coded$index, const)
      if (turned) {
        rotated[fname] <- n_levels
        rotated_factor[fname] <- fname
      }
      read[[fname]] <- list(columns = set, index = coded$index, levels = n_levels,
                            placed = placed[[cn]], rotated = turned)
    } else if (is.factor(v) || is.character(v) || is.logical(v)) {
      f <- if (is.factor(v)) v else factor(v)
      cm <- .fitted_contrasts(f, cn, fit, has_slope = cn %in% vars$slopes)
      lab <- colnames(cm)
      if (is.null(lab) || !all(nzchar(lab))) lab <- as.character(seq_len(ncol(cm)))
      contr <- stats::setNames(
        lapply(seq_len(ncol(cm)), function(j) as.numeric(cm[, j])), paste0(cn, lab))
      factors[[length(factors) + 1L]] <- c(
        list(name = cn, levels = levels(f), contrasts = contr), .placement(const, unit_group))
      used <- c(used, names(contr))
      if (cn %in% odd) spelt[paste0(.quoted(cn), lab)] <- as.list(names(contr))
      kinds[cn] <- "factor"
      if (!length(const)) within[cn] <- nlevels(f)
      turned <- is_rotated(v, const)
      if (turned) {
        rotated[cn] <- nlevels(f)
        rotated_factor[cn] <- cn
      }
      read[[cn]] <- list(columns = cn, index = as.integer(f), levels = nlevels(f),
                         placed = placed[[cn]], rotated = turned)
    } else if (!is.numeric(v)) {
      stop("column '", cn, "' of the model frame is of class '",
           paste(class(v), collapse = "/"), "', which a specification has no field for. ",
           "Recode it as a factor or a numeric column and refit.", call. = FALSE)
    } else if (length(unique(v)) == 2L) {
      vals <- sort(unique(v))
      fname <- .unique_name(paste0(cn, "_level"), used)
      used <- c(used, fname)
      factors[[length(factors) + 1L]] <- c(
        list(name = fname, levels = vapply(vals, .level_label, character(1)),
             contrasts = stats::setNames(list(as.numeric(vals)), cn)),
        .placement(const, unit_group))
      kinds[cn] <- "factor"
      if (!length(const)) within[fname] <- 2L
      turned <- is_rotated(v, const)
      if (turned) {
        rotated[cn] <- 2L
        rotated_factor[cn] <- fname
      }
      read[[fname]] <- list(columns = cn, index = match(v, vals), levels = 2L,
                            placed = placed[[cn]], rotated = turned)
    } else {
      vb <- if (length(const)) const[[1L]] else "observation"
      vals <- if (identical(vb, "observation")) v else .unit_values(v, flist[[unit_group[[vb]]]])
      predictors[[length(predictors) + 1L]] <- list(
        name = cn, varies_by = vb, mean = mean(vals),
        sd = if (length(vals) > 1L) stats::sd(vals) else 0)
      kinds[cn] <- "predictor"
    }
  }
  facs <- setdiff(names(kinds)[kinds == "factor"], unlist(sets))
  preds <- names(kinds)[kinds == "predictor"]
  alone <- c(if (length(facs)) paste0(paste(sprintf("'%s'", facs), collapse = ", "),
                                      " as categorical ",
                                      if (length(facs) > 1L) "factors" else "factor"),
             if (length(preds)) paste0(paste(sprintf("'%s'", preds), collapse = ", "),
                                       " as continuous ",
                                       if (length(preds) > 1L) "predictors" else "predictor"))
  if (length(kinds))
    message("spec_from_model() read ",
            paste(c(if (length(alone)) .name_list(alone), set_factor), collapse = ". It read "),
            ". A fitted model does not record which of its numeric columns were coded factors, ",
            "so please check that reading.")
  if (length(products))
    message("spec_from_model() read ",
            paste(sprintf("'%s' as the interaction '%s'", names(products),
                          vapply(names(products), .spec_key, character(1),
                                 products = products)), collapse = ", "), ".")
  spelt <- c(products, spelt)
  drawn <- c(nlev[unit_group], nrow(mf))
  names(drawn) <- c(names(unit_group), "observation")
  shared <- .shared_coding(read, numbers, placed, intersect(preds, names(numbers)), drawn)
  if (!is.null(shared))
    warning(.shared_coding_warning(shared, mixed = length(unique(placed[shared$columns])) > 1L,
                                   numeric = any(shared$columns %in% names(numbers))),
            call. = FALSE)

  # ---- factors between the same unit ----
  # They become one factor of cells, whose levels are then nested in the groups of an additional
  # grouping factor over the unit where the pilot varied them inside its groups.
  apart <- factors
  factors <- .combine_between(factors, c(used, yname))
  for (unit in unique(over)) {
    here <- function(fs) which(vapply(fs, function(f) identical(f[["between"]], unit), logical(1)))
    if (!length(here(factors))) next
    cell <- 1L
    for (f in apart[here(apart)])
      cell <- (cell - 1L) * length(f[["levels"]]) + read[[f[["name"]]]][["index"]]
    once <- !duplicated(flist[[unit_group[[unit]]]])
    at <- here(factors)
    factors[[at]] <- .nest_levels(factors[[at]], unit, units[[unit]][["n"]],
                                  lapply(flist[names(over)[over == unit]], `[`, once), cell[once])
  }
  # Every name the specification gives to a column besides the units' own.
  taken <- c(mapping, yname, vapply(factors, function(f) f[["name"]], character(1)),
             unlist(lapply(factors, function(f) names(f[["contrasts"]]))),
             vapply(predictors, function(p) p[["name"]], character(1)))

  # ---- counterbalanced factors ----
  # Specification version 0.4 writes the pilot's design with `counterbalance` on each factor the
  # pilot rotated, so that the specification shows each subject each item once, as the pilot did.
  # The field needs every subject to see every item, so a pilot whose subjects each saw some of the
  # items, which keeps per_subject, stays crossed, as does every pilot when the caller asks for a
  # specification that the releases reading 0.3 accept. The field also gives the data a column
  # `list`, which no other column may share. A pilot whose model has a term of that name, as when
  # the list is fitted beside the condition, stays crossed too, since validation would refuse it.
  partial <- !is.null(units[["item"]][["per_subject"]])
  list_taken <- "list" %in% taken
  set_field <- length(rotated) > 0L && counterbalance && !partial && !list_taken
  if (set_field)
    for (k in seq_along(factors))
      if (factors[[k]][["name"]] %in% rotated_factor) factors[[k]][["counterbalance"]] <- TRUE

  # ---- repeated trials ----
  # The specification simulates one row per subject, item and combination of the within factors'
  # levels. A model without random items often comes from a pilot with many trials per cell, whose
  # residual standard deviation is that of one trial, so one row per cell would lose most of the
  # pilot's precision. An item unit without random effects is a count of trials, and it carries
  # them, unless the model gives the name 'item' to something else. Their number keeps the
  # observations of the median subject, over the cells that the specification crosses.
  #
  # Trials that are not carried draw a warning when the pilot has more observations than the
  # specification simulates with the pilot's numbers of units. A pilot with excluded trials can have
  # fewer, although a row or two were entered twice, and power is then not too low. Contrasts that were
  # read as predictors although they code the conditions of other columns have drawn a warning of their
  # own, which gives the reason for the difference.
  cells <- .row_cells(c(list(flist[[subj]]), if (!is.null(itm)) list(flist[[itm]]),
                        lapply(names(within), function(fn) read[[fn]][["index"]])))
  counts <- as.vector(table(cells))
  simulated <- nlev[[subj]] * items_seen * prod(within) / (if (set_field) prod(rotated) else 1)
  if (any(counts > 1L)) {
    per_subject <- stats::median(table(flist[[subj]]))
    trials <- as.integer(floor(per_subject / prod(within) + 0.5))
    named_item <- is.null(itm) && trials > 1L && "item" %in% taken
    if (is.null(itm) && trials > 1L && !named_item) {
      units$item <- list(n = trials)
      factors <- lapply(factors, function(f) {
        if (!is.null(f[["vary_within"]])) f[["vary_within"]] <- c("subject", "item")
        f
      })
      message(.trials_message(per_subject, trials, prod(within), counts))
    } else if (length(cells) > simulated) {
      varying <- preds[!vapply(preds, function(cn) .constant_within(mf[[cn]], cells), logical(1))]
      # Predictors that change within a cell and take no more combinations of values than a cell has
      # observations are contrasts, and the observations are those of their conditions.
      coded <- if (!named_item) Filter(function(cn) length(unique(numbers[[cn]])) <= max(counts),
                                       intersect(varying, names(numbers)))
      n_coded <- if (length(coded)) length(unique(.row_cells(numbers[coded]))) else 0L
      if (n_coded > max(counts)) coded <- NULL
      if (!any(varying %in% shared$columns))
        warning(.trials_warning(counts, items = !is.null(itm), taken = named_item,
                                varying = length(varying) > 0L, coded = coded, n_coded = n_coded),
                call. = FALSE)
    }
  }

  # ---- fixed effects ----
  fe <- lme4::fixef(fit)
  keys <- setdiff(names(fe), "(Intercept)")
  coefs <- stats::setNames(lapply(keys, function(k) as.numeric(fe[[k]])),
                           vapply(keys, .spec_key, character(1), products = spelt))
  # A model fitted without an intercept still needs the field, and zero is what its absence
  # means. Saying so is better than leaving a required field out and failing validation.
  if (!"(Intercept)" %in% names(fe))
    message("spec_from_model() found no intercept in the fit, so fixed.intercept is 0.")
  icept <- if ("(Intercept)" %in% names(fe)) as.numeric(fe[["(Intercept)"]]) else 0

  # ---- where the coefficients come from ----
  # They are the pilot's point estimates unless the caller chose otherwise. `sesoi` is keyed as the
  # returned specification is, so an interaction is "a:b" even when the fit named it after the
  # product column "a_b".
  spec_keys <- as.character(names(coefs))
  unknown <- setdiff(names(sesoi), spec_keys)
  if (length(unknown))
    stop("`sesoi` names ", .name_list(sprintf("'%s'", unknown)),
         if (length(unknown) == 1L) ", which is not a coefficient"
         else ", which are not coefficients", " of the returned specification.",
         if (length(spec_keys)) paste0(" Its coefficients are ",
                                       .name_list(sprintf("'%s'", spec_keys)), ".")
         else " It has none.", call. = FALSE)
  set <- spec_keys[spec_keys %in% names(sesoi)]
  for (k in set) coefs[[k]] <- as.numeric(sesoi[[k]])
  estimates <- stats::setNames(vapply(keys, function(k) as.numeric(fe[[k]]), numeric(1)),
                               spec_keys)
  rest <- setdiff(spec_keys, set)
  t_dist <- FALSE
  if (effects == "safeguard" && length(rest)) {
    b <- .safeguard_bounds(fit, keys[match(rest, spec_keys)], safeguard_level)
    # An interval that holds zero leaves even the sign of the effect open. Its bound nearer zero
    # is zero itself, which would plan a study of no effect at all, so the caller is asked for a
    # value instead.
    open <- !(is.finite(b$lo) & is.finite(b$hi) & (b$lo > 0 | b$hi < 0))
    if (any(open)) {
      ko <- rest[open]
      one <- length(ko) == 1L
      ivals <- sprintf("from %s to %s", .sig3(b$lo[open]), .sig3(b$hi[open]))
      stop("spec_from_model() cannot give ", .name_list(sprintf("'%s'", ko)),
           if (one) " a safeguard value: its " else " safeguard values: their ",
           format(100 * safeguard_level), "% interval",
           if (one) paste0(", ", ivals, ", includes zero")
           else paste0("s include zero (", .name_list(sprintf("%s for '%s'", ivals, ko)), ")"),
           ", so the pilot does not settle ",
           if (one) "the sign of the effect" else "the signs of these effects", ". Give ",
           if (one) "it a smallest effect size" else "them smallest effect sizes",
           " of interest with `sesoi`, as in ", .sesoi_example(ko), ".", call. = FALSE)
    }
    for (i in seq_along(rest)) coefs[[rest[i]]] <- unname(b$value[[i]])
    t_dist <- b$t
  }
  if (length(coefs))
    message(.effects_message(coefs, estimates, set, effects, safeguard_level, t_dist))

  # ---- random effects ----
  vc <- lme4::VarCorr(fit)
  base_of <- function(nm) if (nm %in% gnames) nm else sub("[.][0-9]+$", "", nm)
  vc_base <- vapply(names(vc), base_of, character(1))
  random <- list()
  for (fg in fit_groups) {
    entry <- .random_entry(vc, names(vc)[vc_base == fg], spelt)
    sg <- mapping[[fg]]
    if (!sg %in% c("subject", "item")) {
      entry$over <- over[[fg]]
      entry$n <- as.integer(nlev[[fg]])
    }
    random[[sg]] <- entry
  }

  # ---- assemble ----
  spec <- list(name = if (is.null(name)) "from_model" else name,
               seed = .as_seed(seed),
               units = units)
  if (length(factors)) spec$factors <- factors
  if (length(predictors)) spec$predictors <- predictors
  spec$fixed <- list(intercept = icept, coefficients = coefs)
  spec$random <- random
  spec$response <- .model_response(fit, family, round, yname)
  # The lowest version that reads the specification, first, as spec_json() writes it. The factor
  # of cells built above keeps a factorial between design within 0.3, where two between factors
  # would need 0.4, so the releases that read 0.3 read this specification too, unless it sets
  # counterbalance, a field of 0.4.
  spec <- c(list(spec_version = .required_spec_version(spec)), spec)
  validate_spec(spec)
  # The pilot names its columns, and the specification its factors, which differ for a column of
  # two numbers. Factors rotated together, as over the four lists of a 2 x 2 design, are named
  # once, with the product of their level counts.
  if (length(rotated)) {
    one <- length(rotated) == 1L
    times <- prod(rotated)
    every <- if (one) "level" else "combination"
    on <- .name_list(sprintf("'%s'", rotated_factor))
    seen <- paste0(
      "spec_from_model(): in the pilot each subject saw each item under one ",
      if (one) sprintf("level of '%s'", names(rotated))
      else paste("combination of the levels of", .name_list(sprintf("'%s'", names(rotated)))),
      " (a counterbalanced, Latin-square design)")
    if (set_field) {
      message(seen, ". The returned specification therefore sets counterbalance to true on ", on,
              " and declares spec_version \"0.4\", so that each subject meets each item at one ",
              every, ", as in the pilot (see Counterbalanced lists in SPEC.md). Releases that ",
              "read no version above 0.3 refuse it. With counterbalance = FALSE, ",
              "spec_from_model() returns a crossed specification that they read, but the power ",
              "computed from it is too high.")
    } else {
      # A warning, where the readings above are messages, because this specification would plan
      # a larger study than the pilot ran. The power computed from it would be too high, and
      # nothing downstream would show it. For one factor of two levels, the warning also names the
      # two-list encoding, which releases reading 0.3 take and which allows per_subject. Where the
      # pilot's model takes the name `list`, setting the field by hand would be refused, so the
      # advice is to rename that term, whichever `counterbalance` was asked for.
      two_list <- paste0("list (between subject) x item set (between item), as in SPEC.md's ",
                         "two-list example.")
      warning(seen, ", but the returned specification ",
              if (partial) paste0("crosses the items each subject sees with every ", every)
              else paste0("crosses every subject with every item under every ", every), ", ",
              if (times == 2) "doubling the observations per subject"
              else paste("multiplying the observations per subject by", times),
              " and overstating power.",
              if (partial)
                paste0(" Specification version 0.4 counterbalances a factor only when every ",
                       "subject sees every item, and in the pilot each subject saw some of the ",
                       "items, so the returned specification keeps units.item.per_subject and ",
                       "does not set counterbalance.",
                       if (times == 2) paste0(" Encode the design as ", two_list))
              else if (list_taken)
                paste0(" Specification version 0.4 names each subject's list in a column 'list', ",
                       "a name that the pilot's model uses already, so ",
                       if (counterbalance) "the returned specification does not set counterbalance"
                       else "a specification setting counterbalance would be refused",
                       ". To plan the pilot's design, rename 'list' in the pilot's data, refit ",
                       "the model and call spec_from_model() again",
                       if (!counterbalance) " with counterbalance = TRUE", ".",
                       if (times == 2) paste0(" For a release that reads no version above 0.3, ",
                                              "encode it as ", two_list))
              else
                paste0(" To plan the pilot's design, set counterbalance to true on ", on,
                       " and declare spec_version \"0.4\" (see Counterbalanced lists in SPEC.md).",
                       if (times == 2) paste0(" For a release that reads no version above 0.3, ",
                                              "encode it as ", two_list)),
              call. = FALSE)
    }
  }
  structure(spec, group_mapping = mapping, column_kinds = kinds,
            effects = list(method = effects,
                           level = if (effects == "safeguard") safeguard_level else NA_real_,
                           sesoi = set))
}
