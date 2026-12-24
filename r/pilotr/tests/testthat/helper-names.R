# A crossed design with a contrast, an item-level predictor, their interaction and a grouping factor
# besides the units, under the names given. The data do not depend on the names, so two designs that
# differ in them alone have the same results.
named_spec <- function(cond = "cond", freq = "freq", site = "site", response = "y") {
  key <- paste(cond, freq, sep = ":")
  list(
    spec_version = "0.3", name = "named", seed = 21,
    units = list(subject = list(n = 12L), item = list(n = 8L)),
    factors = list(list(name = "condition", levels = c("a", "b"),
                        contrasts = stats::setNames(list(c(-0.5, 0.5)), cond),
                        vary_within = c("subject", "item"))),
    predictors = list(list(name = freq, varies_by = "item", mean = 0, sd = 1)),
    fixed = list(intercept = 1, coefficients = stats::setNames(list(0.6, 0.3, 0.2),
                                                               c(cond, freq, key))),
    random = stats::setNames(
      list(list(intercept_sd = 0.4, slopes = stats::setNames(list(0.3), cond),
                correlations = stats::setNames(list(0.2), paste0("intercept,", cond))),
           list(intercept_sd = 0.2),
           list(intercept_sd = 0.3, over = "subject", n = 4L)), c("subject", "item", site)),
    response = list(family = "gaussian", name = response, sigma = 1))
}
