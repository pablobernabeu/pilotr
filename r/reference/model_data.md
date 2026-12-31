# Build the modelling data frame from a simulated data set and its specification

Add the analysis response column `.y` (`log(y)` for `lognormal`,
`log(y - shift)` for `shifted_lognormal` and the response itself
otherwise), the numeric contrast columns implied by the categorical
factors and any interaction product columns (an `a:b` coefficient
becomes a column `a_b`).

## Usage

``` r
model_data(spec, d)
```

## Arguments

- spec:

  A design specification (path or list). A path is read with
  [`load_spec()`](https://pablobernabeu.github.io/pilotr/r/reference/load_spec.md),
  which validates it.

- d:

  A simulated data set, as returned by
  [`simulate_design()`](https://pablobernabeu.github.io/pilotr/r/reference/simulate_design.md),
  or read back from a file. Labels that
  [`read.csv()`](https://rdrr.io/r/utils/read.table.html) turned into
  numbers or booleans, such as `1` for `"1"` or `"01"`, are matched to
  their levels. A column without a single level of its factor draws a
  warning, since the contrast columns are then `NA` in every row. So
  does a column with missing values that lacks one of the levels, since
  [`read.csv()`](https://rdrr.io/r/utils/read.table.html) reads a level
  called `"NA"` as missing. `read.csv(file, na.strings = "")` keeps it.

## Value

The data frame `d` augmented with the `.y` response column and the
contrast and interaction columns required by the auto-derived model.

## Examples

``` r
spec <- build_spec(list(name = "d", seed = 1, design_kind = "between",
  factor_name = "group", lev1 = "a", lev2 = "b", n_subject = 20,
  intercept = 0, effect = 0.5, family = "gaussian", resp_name = "", sigma = 1))
head(model_data(spec, simulate_design(spec)))
#>   subject group   score      .y effect
#> 1       1     a  0.4240  0.4240   -0.5
#> 2       2     a -0.8216 -0.8216   -0.5
#> 3       3     a  0.8925  0.8925   -0.5
#> 4       4     a -1.1222 -1.1222   -0.5
#> 5       5     a -1.3471 -1.3471   -0.5
#> 6       6     a -1.0623 -1.0623   -0.5
```
