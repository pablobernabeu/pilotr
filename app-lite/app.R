# pilotr (lite), the serverless (shinylive / webR) build of the light path.
#
# Runs entirely in the browser via WebAssembly, with no server and no limit on the number
# of concurrent users. It covers design building (point-and-click, or pasting a spec),
# simulation, summaries and plots, two-group Gaussian simulation-based power (a point
# estimate, a power curve and the sample size that curve solves to), a reproducible R
# script, and spec/data download. The installed package keeps what the browser cannot
# carry: crossed mixed-effects power through lme4, and precision/ROPE design analysis.
# The engine and spec-builder files that engine-files.txt names are staged next to this app,
# by build_shinylive.R for a local build and by .github/workflows/site.yml for the published site.

library(shiny)
library(bslib)
library(ggplot2)
# Load whatever engine files were staged beside this app rather than naming them, so that
# engine-files.txt, which both staging paths read, stays the only list of them. A copy of the
# list here would drift from it, and leaving out validate.R, which defines the
# .required_spec_version() that build_spec() calls and the validate_spec() that
# simulate_design() calls, would make every Simulate click fail.
local({
  staged <- setdiff(sort(list.files(".", pattern = "[.][Rr]$")), "app.R")
  if (!length(staged)) stop("No engine sources were staged beside app.R.")
  for (f in staged) source(f)
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (is.character(a) && !nzchar(a))) b else a

DOCS <- "https://pablobernabeu.github.io/pilotr/"
GH   <- "https://github.com/pablobernabeu/pilotr"

# The Simulations box: its starting value, and the range a typed value is clamped to. The
# starting value doubles as the fallback for a cleared or unreadable box, so the two cannot
# drift apart.
N_SIMS_DEFAULT <- 300L
N_SIMS_MIN     <- 100L
N_SIMS_MAX     <- 3000L
# The in-browser sweep runs one power analysis per grid point, so it takes the lower of the
# requested count and this, to stay responsive.
N_SIMS_CURVE   <- 200L
# The largest N subjects the curve's grid is extended to, where 8 times N is more, again to stay
# responsive. The installed app stops at 8 times N.
N_CURVE_MAX    <- 2000L

# Favicon embedded as a data URI so the serverless build stays self-contained (no separate asset).
FAVICON <- "data:image/png;base64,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"

# Reasonable intercept/effect (and noise) defaults per family, on each family's own scale.
# Switching family in the controls resets these so the point-and-click design stays valid
# (for example, a Gaussian-scale intercept of 100 would saturate a logit/log family).
FAMILY_DEFAULTS <- list(
  gaussian          = list(intercept = 100, effect = 5,   sigma = 10),
  shifted_lognormal = list(intercept = 6,   effect = 0.1, sigma = 0.3),
  bernoulli         = list(intercept = 0,   effect = 0.5),
  poisson           = list(intercept = 1.5, effect = 0.3),
  ordinal           = list(intercept = 0,   effect = 0.8),
  beta              = list(intercept = 0,   effect = 0.8, phi = 8)
)

PALETTE <- c("#2C6FB0", "#B0402C", "#2E8B57", "#8E6FB0", "#C8922A", "#5A5A5A")
pal <- function(k) if (k <= length(PALETTE)) PALETTE[seq_len(k)] else grDevices::hcl.colors(k, "Dynamic")

# Shown above the tabs while the controls differ from the specification of the last simulation, in
# the words the installed app uses.
CONTROLS_CHANGED <- paste0(
  "The controls have changed since the last Simulate: the JSON and the specification download ",
  "follow the controls, while the data, summary, plot and data download show the last ",
  "simulation. Select Simulate to bring them together.")

theme <- bs_theme(version = 5, primary = "#2C6FB0", "border-radius" = "0.5rem")

copy_btn <- function(target, label = "Copy")
  tags$button(label, class = "btn btn-sm btn-outline-secondary",
              onclick = sprintf("navigator.clipboard.writeText(document.getElementById('%s').innerText)", target))

# Type S and Type M are shown with the Monte Carlo error power_design() reports for each. Type S
# has a Wilson interval and Type M a standard error. A rate whose error is undefined is shown
# bare. That happens to both at a zero true effect, and to Type M when a single
# replicate is significant. The installed app formats them in the same way.
type_s_text <- function(r)
  if (is.na(r$type_s_lo)) sprintf("%.4f", r$type_s) else
    sprintf("%.4f (95%% Wilson [%.4f, %.4f])", r$type_s, r$type_s_lo, r$type_s_hi)
type_m_text <- function(r)
  if (is.na(r$type_m_mcse)) sprintf("%.3f", r$type_m) else
    sprintf("%.3f ± %.3f (MCSE)", r$type_m, r$type_m_mcse)

# The power curve over N subjects, on a grid extended until it brackets the 0.80 target. The grid
# starts at half, three quarters, one, one and a half and twice `n`, at least 4. While the top
# point's power falls short of the target by more than twice its Monte Carlo standard error,
# sqrt(p (1 - p) / n_sims), a point half as large again is added above it, up to `cap` subjects.
# While the bottom point's power exceeds the target by more than that, a point two thirds its
# size is added below it, down to 4. The grid holds one point for each of `seeds`, so 10 at most.
# A grid fixed at twice N would stop, for the default design, at the target itself (127.5
# subjects by power.t.test()). About half of all runs would then be refused, and the rest would
# solve low, since a run would solve only when its top point happened to land above 0.80.
#
# power_at(size, seed) gives the power at `size` subjects. Each point takes the next of `seeds` in
# the order the points are computed, so a point added below the grid never changes the seed, or
# the power, of a point already computed. Returns the grid in increasing order, with the power and
# the seed at each point. The installed app carries the same function, with a higher cap.
power_curve_grid <- function(n, cap, n_sims, seeds, power_at, target = 0.8) {
  grid <- unique(pmax(4, round(n * c(0.5, 0.75, 1, 1.5, 2))))
  pw <- vapply(seq_along(grid), function(k) power_at(grid[k], seeds[k]), numeric(1))
  margin <- function(p) 2 * sqrt(p * (1 - p) / n_sims)
  while (length(grid) < length(seeds)) {
    top <- max(grid)
    p <- pw[which.max(grid)]
    if (top >= cap || p >= target + margin(p)) break
    size <- min(cap, round(top * 1.5))
    pw <- c(pw, power_at(size, seeds[length(grid) + 1L]))
    grid <- c(grid, size)
  }
  while (length(grid) < length(seeds)) {
    bottom <- min(grid)
    p <- pw[which.min(grid)]
    if (bottom <= 4 || p <= target - margin(p)) break
    size <- max(4, round(bottom / 1.5))
    pw <- c(pw, power_at(size, seeds[length(grid) + 1L]))
    grid <- c(grid, size)
  }
  ord <- order(grid)
  list(grid = grid[ord], pw = pw[ord], seeds = seeds[seq_along(grid)][ord])
}

# The total N at which the two-sample t-test that power_design() simulates reaches a power of 0.80,
# by stats::power.t.test(), shown beside the curve's own solve as a check on it. Only for a plain
# design, without random effects or continuous predictors, since either adds variance that the
# `sd` of power.t.test() leaves out. NULL otherwise, and for an effect of zero, which no sample
# size detects. The installed app carries the same function.
t_test_n80 <- function(spec) {
  if (length(spec[["random"]]) || length(spec[["predictors"]])) return(NULL)
  tryCatch({
    f <- Filter(function(x) !is.null(x[["between"]]), spec[["factors"]])[[1]]
    contrast <- names(f[["contrasts"]])[1]
    delta <- abs(spec[["fixed"]][["coefficients"]][[contrast]] *
                   diff(f[["contrasts"]][[contrast]]))
    if (length(delta) != 1L || !is.finite(delta) || delta == 0) NULL
    else 2 * stats::power.t.test(delta = delta, sd = spec[["response"]][["sigma"]],
                                 power = 0.8)$n
  }, error = function(e) NULL)
}

# Immediate client-side feedback. webR runs the server in a worker, so the main thread can
# repaint on click while the computation is still in flight.
computing_js <- tags$script(HTML(
  "document.addEventListener('click', function(e){",
  "  var b = e.target.closest ? e.target.closest('#run_power, #run_curve') : null;",
  "  if (b) { var el = document.getElementById('power_out');",
  "           if (el) el.innerText = 'Computing… This runs in your browser and can take a few seconds.'; }",
  "}, true);"))

# Content-width, left-packed, striped data tables (to avoid the wide gap when a table has
# few columns), together with tighter sidebar rules.
app_css <- tags$style(HTML(
  "table.shiny-table { width: auto !important; align-self: flex-start; margin-bottom: 0; }",
  ".shiny-table th, .shiny-table td { padding: 0.25rem 0.9rem; }",
  ".sidebar hr { margin: 0.5rem 0; }",
  # Buttons: clear, smooth hover feedback (without it, the solid primary does not visibly react).
  ".btn { transition: background-color .15s ease, border-color .15s ease, color .15s ease, box-shadow .15s ease; }",
  ".btn-primary:hover { background-color: #245d93; border-color: #21568a; }",
  ".btn-primary:active { background-color: #1f4f80 !important; border-color: #1f4f80 !important; }",
  ".btn-primary:hover, .btn-outline-primary:hover { box-shadow: 0 2px 7px rgba(44,111,176,.28); }",
  # Guide: section sub-headings and a tidy footer of links.
  ".guide-body h5 { margin-top: 1.6rem; margin-bottom: .55rem; font-size: 1.05rem; font-weight: 600;",
  "  color: #2C6FB0; border-bottom: 1px solid #e7eef5; padding-bottom: .3rem; }",
  ".guide-links { display: flex; flex-wrap: wrap; align-items: center; gap: .4rem .8rem;",
  "  margin-top: 1.6rem; padding-top: .9rem; border-top: 1px solid #e7eef5; font-size: .92rem; }",
  ".guide-links a { text-decoration: none; color: #2C6FB0; font-weight: 500; }",
  ".guide-links a:hover { text-decoration: underline; }",
  ".guide-links .sep { color: #c4ccd4; }",
  # The main area spaces its children apart, so the note's container takes no room while empty.
  "#sim_note:empty { display: none; }"))

# ---------------------------------------------------------------------------------------------
guide <- card(
  card_header("How to use pilotr (lite)"),
  card_body(
    class = "guide-body",
    tags$p(tags$b("pilotr"), " simulates experimental and behavioural data from a portable ",
           "design specification. This browser version runs entirely on your device, with no ",
           "server and nothing uploaded. It covers the light path. You can build a design, ",
           "simulate data and inspect it, and export a reproducible script or the specification ",
           "itself. For a two-group Gaussian design with one row per subject, it also estimates ",
           "power and the sample size its curve solves to."),
    tags$ol(
      tags$li("Describe the design in the left panel. This includes the sample sizes, the ",
              "factor and its two levels, the fixed intercept and effect, and a response ",
              "family. Changing the family resets the intercept and effect to reasonable ",
              "values for that family's scale. For within-subjects and crossed designs, you ",
              "can add random effects. ", tags$b("Counterbalanced lists"), " show each subject ",
              "each item in one condition, rotating the conditions over subjects and items, ",
              "which halves the trials of the crossed design."),
      tags$li("Select ", tags$b("Simulate"), ", then read the tabs. These show the exact JSON ",
              "design specification, the simulated data, a summary and plot, a ",
              "simulation-based power analysis, and a reproducible R script."),
      tags$li("To take the design further, download or copy the specification (", tags$code(".json"),
              ") or the data (", tags$code(".csv"), "). You can also copy the R script and run ",
              "it in the installed package to reproduce the same data.")
    ),
    tags$h5("Field guide"),
    tags$ul(
      tags$li(tags$b("Effect (±0.5)"), ", the difference between the two levels on ",
              "the scale of the model's linear predictor. This is the identity scale for ",
              "Gaussian, the log scale for RT and Poisson, and the logit scale for accuracy, ",
              "ordinal and Beta."),
      tags$li(tags$b("Residual SD / Precision"), ", the Gaussian and shifted-lognormal noise ",
              "(an SD). Beta instead uses a precision (phi)."),
      tags$li(tags$b("Random-effect SDs"), ", the by-subject and by-item intercept and slope ",
              "standard deviations and their correlation, for crossed designs."),
      tags$li(tags$b("Seed"), ", which fixes the pseudo-random draws, so the same specification ",
              "and seed give the same data here, in R and in Python, bit for bit wherever they ",
              "share a maths library, except in a rare Beta case under R 4.6.0 or later. ",
              "Elsewhere, a value that passes through ", tags$code("exp()"),
              ", ", tags$code("log()"), " or ", tags$code("pow()"), " can differ in its last bits, ",
              "as the ", tags$a(href = paste0(DOCS, "r/articles/cross-language.html"),
                               target = "_blank", "cross-language guide"), " explains.")
    ),
    tags$h5("Advanced: paste a spec"),
    tags$p("The point-and-click controls cover common two-level designs across six response ",
           "families. The ", tags$b("Advanced: paste a full JSON spec"), " box in the sidebar ",
           "overrides those controls and gives access to the rest of the engine. This includes ",
           "continuous predictors and interactions, additional grouping factors (nesting), and ",
           "partial crossing. Ready-to-run example specifications, and the format itself, are ",
           "linked under the box."),
    tags$div(
      class = "alert alert-info", role = "alert",
      "This is the lite build, so the heavier analyses stay with the installed packages: ",
      "crossed mixed-effects power in R (", tags$code("lme4"), ", the reference) and in Python (",
      tags$code("statsmodels"), "), and precision/ROPE design analysis in R. The specification ",
      "you build here drives all three interfaces."
    ),
    tags$div(
      class = "guide-links",
      tags$a(href = DOCS, target = "_blank", "Documentation"),
      tags$span(class = "sep", "·"),
      tags$a(href = GH, target = "_blank", "Source and packages (R and Python)"),
      tags$span(class = "sep", "·"),
      tags$a(href = paste0(GH, "/blob/main/spec/SPEC.md"), target = "_blank", "Specification format")
    )
  )
)

ui <- page_sidebar(
  tags$head(tags$link(rel = "icon", type = "image/png", href = FAVICON)),
  title = "pilotr (lite): design and simulate in your browser",
  theme = theme,
  sidebar = sidebar(
    width = 360,
    title = "Design",
    textInput("name", "Design name", "my_design"),
    numericInput("seed", "Seed", 2024, step = 1),
    fluidRow(
      column(7, selectInput("design_kind", "Design",
                            c("Between-subjects" = "between", "Within / crossed" = "within"))),
      column(5, numericInput("n_subject", "N subjects", 64, min = 2))
    ),
    conditionalPanel(
      "input.design_kind == 'within'",
      checkboxInput("include_items", "Crossed with items", TRUE),
      conditionalPanel("input.include_items",
                       numericInput("n_item", "N items", 24, min = 2),
                       checkboxInput("counterbalance",
                                     "Counterbalanced lists (one condition per subject-item pair)",
                                     FALSE)),
      tags$small(tags$b("By-subject random effects")),
      fluidRow(
        column(4, numericInput("subj_int_sd", "Int SD", 0.12, min = 0)),
        column(4, numericInput("subj_slope_sd", "Slope SD", 0.04, min = 0)),
        column(4, numericInput("subj_corr", "corr", 0.2, min = -1, max = 1))
      ),
      conditionalPanel(
        "input.include_items",
        tags$small(tags$b("By-item random effects")),
        fluidRow(
          column(4, numericInput("item_int_sd", "Int SD", 0.08, min = 0)),
          column(4, numericInput("item_slope_sd", "Slope SD", 0.02, min = 0)),
          column(4, numericInput("item_corr", "corr", -0.1, min = -1, max = 1))
        )
      )
    ),
    tags$hr(),
    fluidRow(
      column(4, textInput("factor_name", "Factor", "group")),
      column(4, textInput("lev1", "Level 1", "control")),
      column(4, textInput("lev2", "Level 2", "treatment"))
    ),
    fluidRow(
      column(6, numericInput("intercept", "Intercept", 100)),
      column(6, numericInput("effect", "Effect (±0.5)", 5))
    ),
    selectInput("family", "Response family",
                c("Gaussian" = "gaussian", "Shifted lognormal (RT)" = "shifted_lognormal",
                  "Bernoulli (logit)" = "bernoulli", "Poisson (log)" = "poisson",
                  "Ordinal (Likert)" = "ordinal", "Beta (proportion)" = "beta")),
    textInput("resp_name", "Response name (blank = auto)", ""),
    conditionalPanel("input.family == 'gaussian' || input.family == 'shifted_lognormal'",
                     numericInput("sigma", "Residual SD", 10, min = 0)),
    conditionalPanel("input.family == 'shifted_lognormal'", numericInput("shift", "Shift", 200)),
    conditionalPanel("input.family == 'ordinal'",
                     textInput("thresholds", "Thresholds", "-2, -0.6, 0.6, 2")),
    conditionalPanel("input.family == 'beta'", numericInput("phi", "Precision (phi)", 8, min = 0.1)),
    tags$hr(),
    checkboxInput("use_pasted", tags$b("Advanced: paste a full JSON spec"), FALSE),
    conditionalPanel(
      "input.use_pasted == true",
      tags$small(class = "text-muted", "Overrides the controls above and gives access to the full engine."),
      textAreaInput("pasted", "Design spec (JSON)", "", height = "150px",
                    placeholder = "Paste a pilotr design spec (JSON)..."),
      tags$small(class = "text-muted",
                 "Need a starting point? Ready-to-run example specs are in ",
                 tags$a(href = paste0(GH, "/tree/main/spec/examples"), target = "_blank", "spec/examples"),
                 ", and the format is documented in ",
                 tags$a(href = paste0(GH, "/blob/main/spec/SPEC.md"), target = "_blank", "SPEC.md"), ".")
    ),
    tags$hr(),
    actionButton("simulate", "Simulate", class = "btn-primary w-100"),
    div(class = "mt-2 d-flex gap-2",
        downloadButton("dl_spec", "Spec (.json)", class = "btn-sm btn-outline-secondary"),
        downloadButton("dl_data", "Data (.csv)", class = "btn-sm btn-outline-secondary"))
  ),
  computing_js,
  app_css,
  uiOutput("sim_note"),
  navset_card_tab(
    id = "tabs",
    nav_panel("Guide", guide),
    nav_panel("Design spec",
      card(card_body(
        div(class = "d-flex justify-content-between align-items-center mb-2",
            tags$small("The portable source of truth. Run it unchanged in R or Python for the same data."),
            copy_btn("json", "Copy JSON")),
        verbatimTextOutput("json")))),
    nav_panel("Data",
      card(card_body(textOutput("dims"), tableOutput("head")))),
    nav_panel("Summary & plot",
      card(card_body(verbatimTextOutput("summary"), plotOutput("plot", height = "340px")))),
    nav_panel("Power",
      card(card_body(
        fluidRow(
          column(4, numericInput("n_sims", "Simulations", N_SIMS_DEFAULT,
                                 min = N_SIMS_MIN, max = N_SIMS_MAX, step = 100)),
          column(8, div(class = "mt-4 d-flex gap-2 flex-wrap",
                        actionButton("run_power", "Estimate power", class = "btn-primary"),
                        actionButton("run_curve", "Power curve over N", class = "btn-outline-primary")))
        ),
        tags$small(class = "text-muted", sprintf(
          "Two-group Gaussian, computed in your browser. The curve adds sample sizes until it brackets a power of 0.80, with at most %d simulations a point and %d subjects, to stay responsive.",
          N_SIMS_CURVE, N_CURVE_MAX)),
        verbatimTextOutput("power_out"),
        plotOutput("power_plot", height = "320px")))),
    nav_panel("R script",
      card(card_body(
        div(class = "d-flex justify-content-between align-items-center mb-2",
            tags$small("A self-contained script that reproduces this design with the installed pilotr R package."),
            div(class = "d-flex gap-2",
                copy_btn("rscript", "Copy"),
                downloadButton("dl_script", "Download .R", class = "btn-sm btn-outline-secondary"))),
        verbatimTextOutput("rscript"))))
  )
)

# ---------------------------------------------------------------------------------------------
server <- function(input, output, session) {

  # Reset intercept/effect (and noise) to family-appropriate values when the family changes.
  observeEvent(input$family, {
    d <- FAMILY_DEFAULTS[[input$family]]
    if (is.null(d)) return()
    updateNumericInput(session, "intercept", value = d$intercept)
    updateNumericInput(session, "effect",    value = d$effect)
    if (!is.null(d$sigma)) updateNumericInput(session, "sigma", value = d$sigma)
    if (!is.null(d$phi))   updateNumericInput(session, "phi",   value = d$phi)
  }, ignoreInit = TRUE)

  parse_error <- reactiveVal(NULL)

  # Returns the spec, or NULL if a pasted spec is invalid (with the message in parse_error()).
  current_spec <- reactive({
    if (isTRUE(input$use_pasted) && nzchar(trimws(input$pasted %||% ""))) {
      spec <- tryCatch({
        # As UTF-8, which load_spec() reads, whatever the session's locale.
        tf <- tempfile(fileext = ".json")
        writeLines(enc2utf8(input$pasted), tf, useBytes = TRUE); load_spec(tf)
      }, error = function(e) e)
      if (inherits(spec, "error")) { parse_error(conditionMessage(spec)); return(NULL) }
      parse_error(NULL); spec
    } else {
      parse_error(NULL)
      build_spec(list(
        name = input$name, seed = input$seed, n_subject = input$n_subject,
        include_items = input$include_items, n_item = input$n_item,
        counterbalance = input$counterbalance, design_kind = input$design_kind,
        factor_name = input$factor_name, lev1 = input$lev1, lev2 = input$lev2,
        intercept = input$intercept, effect = input$effect,
        subj_int_sd = input$subj_int_sd, subj_slope_sd = input$subj_slope_sd, subj_corr = input$subj_corr,
        item_int_sd = input$item_int_sd, item_slope_sd = input$item_slope_sd, item_corr = input$item_corr,
        family = input$family, resp_name = input$resp_name, sigma = input$sigma,
        shift = input$shift, thresholds = input$thresholds, phi = input$phi))
    }
  })

  spec_req <- function() {
    s <- current_spec()
    validate(need(!is.null(s), parse_error() %||% "Please enter a valid design specification."))
    s
  }
  # The replicate count to run, read from the Simulations box and clamped to the app's range.
  # A cleared box arrives as NA and a pasted word arrives as NA with a warning, and clamping NA
  # leaves NA, so the fallback is the value the box started at.
  nsims <- function() {
    v <- suppressWarnings(as.integer(input$n_sims))
    if (length(v) != 1L || is.na(v)) N_SIMS_DEFAULT
    else max(N_SIMS_MIN, min(v, N_SIMS_MAX))
  }
  resp_name  <- function(spec) spec$response$name %||% "y"
  group_name <- function(spec) {
    f <- spec$factors
    if (length(f) >= 1 && !is.null(f[[1]]$name)) f[[1]]$name else NA_character_
  }

  # Simulate keeps the specification it ran beside the data it made, and the Data tab, the summary,
  # the plot and the data download read the two together, so that a new family or response name
  # in the controls after a simulation cannot stop the summary or the plot, and the download holds
  # the data shown. The Design spec tab and the specification download follow the controls, and
  # sim_note says when the two have parted.
  sim <- eventReactive(input$simulate, {
    s <- current_spec(); if (is.null(s)) return(NULL)
    list(spec = s, data = simulate_design(s))
  }, ignoreNULL = FALSE)

  sim_req <- function() {
    s <- sim()
    validate(need(!is.null(s), parse_error() %||% "Please correct the specification, then select Simulate."))
    s
  }
  # The last simulation, or NULL when it failed or its pasted specification did not load.
  last_sim <- function() tryCatch(sim(), error = function(e) NULL)

  output$json <- renderText(spec_json(spec_req()))

  output$dims <- renderText({
    s <- sim_req()
    sprintf("Simulated %d rows x %d columns (seed %s).", nrow(s$data), ncol(s$data),
            format(s$spec$seed, scientific = FALSE))
  })
  output$head <- renderTable(head(sim_req()$data, 12), striped = TRUE, hover = TRUE, spacing = "xs")
  # A simulation that failed shows nothing that could be out of date. A specification the controls
  # cannot build counts as a change, since the Design spec tab then gives the reason.
  output$sim_note <- renderUI({
    last <- last_sim()
    if (is.null(last)) return(NULL)
    live <- tryCatch({ s <- current_spec(); if (is.null(s)) NULL else spec_json(s) },
                     error = function(e) NULL)
    if (identical(live, spec_json(last$spec))) return(NULL)
    tags$div(class = "alert alert-warning", role = "status", CONTROLS_CHANGED)
  })

  output$summary <- renderPrint({
    s <- sim_req(); d <- s$data; yn <- resp_name(s$spec); gn <- group_name(s$spec)
    y <- d[[yn]]
    if (is.na(gn) || is.null(d[[gn]])) {
      if (is.numeric(y)) print(round(c(mean = mean(y), sd = sd(y), min = min(y), max = max(y)), 3))
      else print(table(y))
    } else if (is.numeric(y)) {
      agg <- aggregate(y, setNames(list(d[[gn]]), gn),
                       function(x) round(c(mean = mean(x), sd = sd(x), n = length(x)), 3))
      print(data.frame(agg[gn], agg$x, check.names = FALSE), row.names = FALSE)
    } else {
      print(table(d[[gn]], y))
    }
  })

  output$plot <- renderPlot({
    s <- sim_req(); d <- s$data; yn <- resp_name(s$spec); gn <- group_name(s$spec)
    y <- d[[yn]]; base <- theme_minimal(base_size = 14)
    has_grp <- !is.na(gn) && !is.null(d[[gn]])
    # The boxes take as many fill colours as the factor has levels, since two colours would stop
    # the plot of a pasted three-level design with "Insufficient values in manual scale".
    if (has_grp && is.numeric(y)) {
      ggplot(d, aes(.data[[gn]], .data[[yn]], fill = .data[[gn]])) +
        geom_boxplot(alpha = 0.85, outlier.alpha = 0.35) +
        scale_fill_manual(values = pal(length(unique(d[[gn]]))), guide = "none") +
        labs(x = gn, y = yn, title = paste(yn, "by", gn)) + base
    } else if (has_grp) {
      ggplot(d, aes(.data[[yn]], fill = .data[[gn]])) +
        geom_bar(position = "dodge") +
        scale_fill_manual(values = pal(length(unique(d[[gn]]))), name = gn) +
        labs(x = yn, y = "count", title = paste(yn, "by", gn)) + base
    } else if (is.numeric(y)) {
      ggplot(d, aes(.data[[yn]])) +
        geom_histogram(bins = 30, fill = PALETTE[1], colour = "white") +
        labs(x = yn, y = "count", title = paste("Distribution of", yn)) + base
    } else {
      ggplot(d, aes(.data[[yn]])) +
        geom_bar(fill = PALETTE[1]) +
        labs(x = yn, y = "count", title = paste("Distribution of", yn)) + base
    }
  })

  # ---- power (two-group Gaussian) ----
  # power_design() t-tests every row, so it runs only for a Gaussian design with one two-level
  # factor between subjects, one row per subject and no shared cluster. The browser build
  # sources power.R, so the app calls power_design()'s own check, which the installed app has
  # to write out because it reaches only pilotr's exports. A test of the first factor alone would
  # let a pasted crossed design through to a t-test of its correlated rows, and let a three-level
  # or 2 x 2 design stop the observer.
  gaussian_two_group <- function(spec) is.null(.two_group_refusal(spec))
  # What to run instead, chosen by what can fit the design, by the installed app's rule. R's
  # power_mixed() fits every family but two on the scale of its coefficients, by lmer() or
  # glmer(), or lm() and glm() without random effects. The Python suggestion follows
  # power_mixed() in pilotr 0.4.0 on PyPI, released with R 0.4.0, which fits any design that
  # declares a random effect, with or without items and with any number of within factors, and
  # refuses a design that declares none. It fits a linear model on the response's own scale, or on
  # the log scale for lognormal and shifted_lognormal, so the suggestion is made only in the
  # gaussian, lognormal, shifted_lognormal or exgaussian family, whose coefficients are on that
  # scale. Ordinal and Beta outcomes have no frequentist model here and go to the Bayesian design
  # analysis.
  not_supported_msg <- function(spec) {
    family <- spec[["response"]][["family"]]
    opening <- paste0(
      "The in-browser demo runs power only for the two-group Gaussian design with one row\n",
      "per subject. This design needs the installed package. Download the spec with the\n",
      "Spec (.json) button, then run")
    if (family %in% c("ordinal", "beta")) {
      focal <- names(spec[["fixed"]][["coefficients"]])[1]
      if (!length(focal) || is.na(focal)) focal <- "effect"
      return(paste0(opening, " the following in R. pilotr has no frequentist model for\n",
        "ordinal or Beta outcomes yet, so the analysis of this design is Bayesian, on the logit\n",
        "scale its coefficients are written on.\n\n",
        "    library(pilotr)\n",
        "    spec <- load_spec(\"design.json\")\n",
        "    brms_bridge(spec)   # the brms model, as code\n",
        sprintf("    generate_design_analysis(spec, focal = \"%s\", file = \"design_analysis.R\")\n",
                focal),
        "\ngenerate_design_analysis() writes a script that simulates the design, fits that\n",
        "model with brms and decides about the effect, replicate by replicate.\n\n",
        "Install:\n",
        "    install.packages(c(\"pilotr\", \"brms\"))   # R, from CRAN, with brms to run the script"))
    }
    python <- length(spec[["random"]]) > 0L &&
      family %in% c("gaussian", "lognormal", "shifted_lognormal", "exgaussian")
    paste0(opening, if (python) " one of the following.\n\n" else " the following.\n\n",
      "R (mixed-effects power and a power curve, via lme4):\n",
      "    library(pilotr)\n",
      "    spec <- load_spec(\"design.json\")\n",
      "    power_mixed(spec, n_sims = 200)\n",
      "    power_curve_mixed(spec, subject_ns = c(20, 40, 60), n_sims = 200)\n\n",
      if (python) paste0(
        "Python (statsmodels backend):\n",
        "    from pilotr import load_spec, power_mixed\n",
        "    power_mixed(load_spec(\"design.json\"), n_sims=200)\n\n"),
      "Install:\n",
      "    install.packages(c(\"pilotr\", \"lme4\", \"lmerTest\"))   # R, from CRAN, with the lme4 backend",
      # The pip line is pasted into a shell, so its explanation goes on the line before it. An
      # interactive zsh, the default shell on macOS, leaves comments off and would pass a
      # trailing "# ..." on to pip.
      if (python) paste0(
        "\n\nPython, from PyPI, with the statsmodels backend, at a shell prompt:\n",
        "    pip install \"pilotr[mixed]\""))
  }

  power_out  <- reactiveVal("Select “Estimate power” to run a simulation-based power analysis.")
  power_plot <- reactiveVal(NULL)

  # Power needs at least 4 subjects, two to a group. Below that, power_design() refuses the design,
  # and the curve keeps too few grid points of 4 or more for target_n() to solve. A cleared N
  # subjects box reaches the specification as NA.
  n_subject_problem <- function(spec) {
    n <- spec[["units"]][["subject"]][["n"]]
    if (length(n) != 1L || is.na(n) || n < 4) "Set N subjects to at least 4 before running power."
  }
  # An error in an observer closes the session, and the design goes with it, so the power buttons
  # report any error in the Power tab.
  power_failed <- function(e) { power_out(paste("error:", conditionMessage(e))); power_plot(NULL) }

  observeEvent(input$run_power, {
    tryCatch({
      spec <- current_spec()
      if (is.null(spec)) { power_out(parse_error() %||% "Please correct the specification first."); return() }
      problem <- if (gaussian_two_group(spec)) n_subject_problem(spec) else not_supported_msg(spec)
      if (!is.null(problem)) { power_out(problem); power_plot(NULL); return() }
      ns <- nsims(); r <- power_design(spec, n_sims = ns)
      power_out(paste0(
        sprintf("Power: %.3f (MCSE %.3f; 95%% Wilson [%.3f, %.3f])\n",
                r$power, r$power_mcse, r$power_lo, r$power_hi),
        "Type S: ", type_s_text(r), "   |   Type M: ", type_m_text(r), "\n",
        sprintf("True effect: %.3f   |   mean estimate: %.3f   (n_sims = %d)",
                r$true_effect, r$mean_estimate, ns)))
    }, error = power_failed)
  })

  observeEvent(input$run_curve, {
    tryCatch({
      spec <- current_spec()
      if (is.null(spec)) { power_out(parse_error() %||% "Please correct the specification first."); power_plot(NULL); return() }
      problem <- if (gaussian_two_group(spec)) n_subject_problem(spec) else not_supported_msg(spec)
      if (!is.null(problem)) { power_out(problem); power_plot(NULL); return() }
      base_n <- spec$units$subject$n
      ns   <- min(nsims(), N_SIMS_CURVE)
      # Each point takes its own seed, so that target_n() below fits independent points, as it
      # assumes.
      curve <- power_curve_grid(base_n, min(8 * base_n, N_CURVE_MAX), ns,
                                replicate_seeds(spec$seed, 10L), function(size, seed) {
        s <- spec; s$units$subject$n <- as.integer(size); s$seed <- seed
        power_design(s, n_sims = ns)$power
      })
      # A dashed target line leaves the reader to judge the crossing. target_n() estimates
      # it instead, and reports its refusal when the curve does not settle the question,
      # which is more use than a number the sweep cannot support.
      solved <- tryCatch(target_n(data.frame(n_subject = curve$grid, power = curve$pw,
                                             n_sims = ns),
                                  target = 0.8),
                         error = function(e) conditionMessage(e))
      reference <- t_test_n80(spec)
      power_out(paste0(
        sprintf("Power curve at n_sims = %d per point. N subjects = %s.\n",
                ns, paste(curve$grid, collapse = ", ")),
        if (is.character(solved)) paste0("Target power 0.80: ", solved)
        else sprintf("Target power 0.80: N = %d subjects (95%% interval %d to %d).",
                     solved$n, solved$n_lo, solved$n_hi),
        if (!is.null(reference))
          sprintf("\nAnalytic reference: N = %.1f subjects in two equal groups, by stats::power.t.test().",
                  reference)))
      power_plot(c(curve, list(solved = if (is.character(solved)) NULL else solved)))
    }, error = power_failed)
  })

  # The script above shows "Computing…" the instant a power button is clicked. Clearing it
  # needs the server to push a fresh value, but Shiny skips sending an output whose value is
  # unchanged, so a repeated (identical) result would otherwise leave "Computing…" stuck.
  # Toggling an invisible trailing space by the click count makes each value distinct, so the
  # update is always sent. The space does not show in the monospaced output.
  output$power_out <- renderText({
    n <- sum(input$run_power, input$run_curve)
    paste0(power_out(), strrep(" ", n %% 2))
  })
  output$power_plot <- renderPlot({
    pc <- power_plot(); if (is.null(pc)) return(NULL)
    df <- data.frame(n = pc$grid, power = pc$pw)
    p <- ggplot(df, aes(n, power)) +
      geom_hline(yintercept = 0.8, linetype = 2, colour = "#888888") +
      annotate("text", x = min(df$n), y = 0.8, label = "0.80 target",
               hjust = 0, vjust = -0.6, colour = "#888888", size = 3.6)
    if (!is.null(pc$solved))
      p <- p +
        annotate("rect", xmin = pc$solved$lo, xmax = pc$solved$hi,
                 ymin = -Inf, ymax = Inf, fill = "#888888", alpha = .15) +
        geom_vline(xintercept = pc$solved$value, linetype = 2, colour = "#888888")
    p +
      geom_line(colour = PALETTE[1], linewidth = 0.9) +
      geom_point(colour = PALETTE[1], size = 3) +
      scale_y_continuous(limits = c(0, 1)) +
      labs(x = expression(italic(N) ~ "subjects"), y = "Power", title = "Power curve") +
      theme_minimal(base_size = 14)
  })

  # Text downloads go through a binary connection so they carry LF endings and a single
  # trailing newline on every platform; text-mode writeLines() writes CRLF on Windows and
  # appends a second newline to text that already ends in one.
  write_text_download <- function(text, file) {
    con <- base::file(file, open = "wb")
    on.exit(close(con), add = TRUE)
    if (!endsWith(text, "\n")) text <- paste0(text, "\n")
    writeLines(enc2utf8(text), con, sep = "", useBytes = TRUE)
  }

  # The data as write.csv() writes them, in UTF-8 whatever the locale. write.csv() puts text into
  # the session's encoding, where a C locale has only '<U+00E1>' for an accented letter. UTF-8
  # bytes that are not marked as such pass through it unchanged.
  write_data_download <- function(data, file) {
    utf8_bytes <- function(x) {
      x <- enc2utf8(as.character(x))
      Encoding(x) <- "unknown"
      x
    }
    text <- vapply(data, function(v) is.character(v) || is.factor(v), logical(1))
    data[text] <- lapply(data[text], utf8_bytes)
    names(data) <- utf8_bytes(names(data))
    write.csv(data, file, row.names = FALSE)
  }

  # ---- reproducible R script ----
  output$rscript <- renderText(generate_r_script(spec_req()))
  output$dl_script <- downloadHandler(
    function() paste0(current_spec()$name %||% "design", ".R"),
    content = function(file) {
      s <- current_spec()
      write_text_download(if (is.null(s)) "# Invalid specification. Please correct the pasted JSON." else generate_r_script(s), file)
    })

  # ---- downloads (degrade gracefully on an invalid pasted spec) ----
  output$dl_spec <- downloadHandler(
    function() paste0(current_spec()$name %||% "design", ".json"),
    content = function(file) {
      s <- current_spec()
      write_text_download(if (is.null(s)) "{}" else spec_json(s), file)
    })
  # The data the Data tab shows, named after the specification and seed that made them.
  output$dl_data <- downloadHandler(
    function() {
      s <- last_sim()
      if (is.null(s)) "design.csv"
      else paste0(s$spec$name %||% "design", "_seed", format(s$spec$seed, scientific = FALSE),
                  ".csv")
    },
    content = function(file) {
      s <- last_sim()
      if (is.null(s)) writeLines("", file) else write_data_download(s$data, file)
    })

  # Keep the download links live even while their tab is hidden, so a click always works
  # (Shiny suspends hidden outputs by default, which would leave the R-script download href empty).
  for (id in c("dl_script", "dl_spec", "dl_data"))
    outputOptions(output, id, suspendWhenHidden = FALSE)
}

shinyApp(ui, server)
