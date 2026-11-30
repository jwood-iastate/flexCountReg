# Start page: what the app does, a diagram of the workflow (each step links
# to its page), a card per page, and the next step for this session.

# The pages of the app in order, with what each is for and what it needs.
# `page` is the tab title, used to switch tabs.
.app_steps <- function() {
  data.frame(
    page = c("Data", "Build", "Fit", "Diagnose", "Compare", "Predict",
             "Export"),
    short = c("Load and transform", "Specify a model", "Estimate",
              "Check the fit", "Choose among fits", "Scenarios, intervals",
              "Download analysis.R"),
    what = c(
      paste("Load a bundled example dataset or a CSV file, look at the",
            "variables, and create new ones (logs, powers, standardized",
            "values, indicators, products, ratios, categories, factors)."),
      paste("Choose the model type and count distribution, the outcome,",
            "predictors, exposure or offset, weights and panel identifier.",
            "The R code of the draft model is shown as you go."),
      paste("Models are estimated in background R processes, so the app",
            "stays responsive; long fits can be canceled. Inspect the",
            "summary, coefficients, numerical checks and messages."),
      paste("Rootograms, randomized quantile residuals, CURE plots and",
            "smooth effects show where a model fits poorly. Plots can be",
            "saved as JPEG files."),
      paste("Compare fits by log-likelihood, AIC and BIC, with",
            "likelihood-ratio tests where the models are nested (the",
            "reasons are given when fits are not comparable)."),
      paste("Expected counts and probabilities for a table of scenarios or",
            "uploaded new data, with confidence, prediction and tolerance",
            "intervals."),
      paste("Download the session script, which reproduces everything the",
            "app ran without the app, with the settings of each fit and,",
            "optionally, the uploaded data.")),
    needs = c("Nothing", "Data", "A model built on the Build page",
              "A completed fit", "Two completed fits on the same data",
              "A completed fit", "Anything run in the session"),
    stringsAsFactors = FALSE)
}

# The workflow diagram as inline SVG. Each step is a link (mouse or
# keyboard) that sets the input `goto_id` to the page it names. Colors are
# Bootstrap variables, so the diagram follows the app's theme.
start_diagram <- function(goto_id) {
  steps <- .app_steps()
  # column centers, and the vertical center of each step
  cx <- c(Data = 80, Build = 225, Fit = 370, Diagnose = 530,
          Compare = 530, Predict = 690, Export = 850)
  cy <- c(Data = 110, Build = 110, Fit = 110, Diagnose = 66,
          Compare = 154, Predict = 110, Export = 110)
  w <- 128
  h <- 64
  node <- function(i) {
    p <- steps$page[i]
    x <- cx[[p]] - w / 2
    y <- cy[[p]] - h / 2
    js <- sprintf(
      "Shiny.setInputValue('%s', '%s', {priority: 'event'})", goto_id, p)
    sprintf(paste0(
      '<g class="fcr-node" role="link" tabindex="0" ',
      'aria-label="Step %d, %s: %s. Open the %s page." ',
      'onclick="%s" onkeydown="if (event.key === \'Enter\' || ',
      'event.key === \' \') { event.preventDefault(); %s }">',
      '<title>Open the %s page</title>',
      '<rect x="%g" y="%g" width="%g" height="%g" rx="10"/>',
      '<circle class="fcr-badge" cx="%g" cy="%g" r="11"/>',
      '<text class="fcr-badge-text" x="%g" y="%g">%d</text>',
      '<text class="fcr-title" x="%g" y="%g">%s</text>',
      '<text class="fcr-sub" x="%g" y="%g">%s</text></g>'),
      i, p, steps$short[i], p, js, js, p,
      x, y, w, h,
      x + 2, y + 2, x + 2, y + 6, i,
      cx[[p]], y + 28, p,
      cx[[p]], y + 48, steps$short[i])
  }
  arrow <- function(from, to, dy1 = 0, dy2 = 0) {
    sprintf('<line class="fcr-arrow" x1="%g" y1="%g" x2="%g" y2="%g"/>',
            cx[[from]] + w / 2, cy[[from]] + dy1,
            cx[[to]] - w / 2 - 6, cy[[to]] + dy2)
  }
  # dotted drops from each step to the session-script band
  drops <- vapply(steps$page, function(p) {
    sprintf('<line class="fcr-drop" x1="%g" y1="%g" x2="%g" y2="238"/>',
            cx[[p]], cy[[p]] + h / 2, cx[[p]])
  }, character(1))
  svg <- paste0(
    '<svg class="fcr-flow" viewBox="0 0 940 290" ',
    'xmlns="http://www.w3.org/2000/svg" role="group" ',
    'aria-labelledby="fcr-flow-title fcr-flow-desc">',
    '<title id="fcr-flow-title">The flexCountReg app workflow</title>',
    '<desc id="fcr-flow-desc">Data, then Build, then Fit; then Diagnose ',
    'and Compare, which may send you back to Build; then Predict and ',
    'Export. Every step is recorded in the session script. Each step ',
    'opens its page.</desc>',
    '<defs><marker id="fcr-head" viewBox="0 0 10 10" refX="8" refY="5" ',
    'markerWidth="7" markerHeight="7" orient="auto-start-reverse">',
    '<path d="M0,0 L10,5 L0,10 z" class="fcr-head"/></marker></defs>',
    # session-script band (drawn first, under the drops)
    '<rect class="fcr-band" x="16" y="238" width="908" height="42" rx="10"/>',
    '<text class="fcr-band-text" x="470" y="264">Session script: every ',
    'step becomes R code (the R code panel below; Export downloads it ',
    'as analysis.R)</text>',
    paste(drops, collapse = ""),
    arrow("Data", "Build"), arrow("Build", "Fit"),
    arrow("Fit", "Diagnose", -10, 0), arrow("Fit", "Compare", 10, 0),
    sprintf('<line class="fcr-arrow" x1="%g" y1="%g" x2="%g" y2="%g"/>',
            cx[["Diagnose"]] + w / 2, cy[["Diagnose"]],
            cx[["Predict"]] - w / 2 - 6, cy[["Predict"]] - 10),
    sprintf('<line class="fcr-arrow" x1="%g" y1="%g" x2="%g" y2="%g"/>',
            cx[["Compare"]] + w / 2, cy[["Compare"]],
            cx[["Predict"]] - w / 2 - 6, cy[["Predict"]] + 10),
    arrow("Predict", "Export"),
    # revise loop: from Diagnose back to Build, above the row
    sprintf(paste0('<path class="fcr-loop" d="M %g %g C %g 22, %g 22, %g %g"/>',
                   '<text class="fcr-loop-text" x="%g" y="14">revise the ',
                   'model</text>'),
            cx[["Diagnose"]], cy[["Diagnose"]] - h / 2,
            cx[["Diagnose"]] - 40, cx[["Build"]] + 40,
            cx[["Build"]], cy[["Build"]] - h / 2 - 6,
            (cx[["Diagnose"]] + cx[["Build"]]) / 2),
    paste(vapply(seq_len(nrow(steps)), node, character(1)), collapse = ""),
    '</svg>')
  shiny::HTML(svg)
}

start_css <- function() {
  shiny::tags$style(shiny::HTML("
    .fcr-flow-wrap { overflow-x: auto; }
    .fcr-flow { width: 100%; min-width: 620px; max-width: 980px;
                height: auto; display: block; margin: 0 auto;
                font-family: inherit; }
    .fcr-flow .fcr-node { cursor: pointer; outline: none; }
    .fcr-flow .fcr-node rect { fill: var(--bs-tertiary-bg, #f8f9fa);
      stroke: var(--bs-primary, #0d6efd); stroke-width: 2; }
    .fcr-flow .fcr-node:hover rect, .fcr-flow .fcr-node:focus rect {
      fill: var(--bs-primary-bg-subtle, #cfe2ff); stroke-width: 3; }
    .fcr-flow .fcr-node:focus-visible rect { stroke-dasharray: 5 3; }
    .fcr-flow .fcr-badge { fill: var(--bs-primary, #0d6efd); }
    .fcr-flow text { fill: var(--bs-body-color, #212529);
      text-anchor: middle; }
    .fcr-flow .fcr-badge-text { fill: #fff; font-size: 12px;
      font-weight: 700; }
    .fcr-flow .fcr-title { font-size: 17px; font-weight: 600; }
    .fcr-flow .fcr-sub { font-size: 11.5px;
      fill: var(--bs-secondary-color, #6c757d); }
    .fcr-flow .fcr-arrow, .fcr-flow .fcr-loop {
      stroke: var(--bs-secondary-color, #6c757d); stroke-width: 2;
      fill: none; marker-end: url(#fcr-head); }
    .fcr-flow .fcr-loop { stroke-dasharray: 6 4; }
    .fcr-flow .fcr-head { fill: var(--bs-secondary-color, #6c757d); }
    .fcr-flow .fcr-loop-text { font-size: 12px; font-style: italic;
      fill: var(--bs-secondary-color, #6c757d); }
    .fcr-flow .fcr-drop { stroke: var(--bs-border-color, #dee2e6);
      stroke-width: 1.5; stroke-dasharray: 2 4; }
    .fcr-flow .fcr-band { fill: var(--bs-secondary-bg, #e9ecef);
      stroke: var(--bs-border-color, #dee2e6); }
    .fcr-flow .fcr-band-text { font-size: 13px; }
  "))
}

mod_start_ui <- function(id) {
  ns <- shiny::NS(id)
  steps <- .app_steps()
  step_card <- function(i) {
    bslib::card(
      fill = FALSE,
      bslib::card_header(
        class = "d-flex justify-content-between align-items-center",
        shiny::span(shiny::strong(paste0(i, ". ", steps$page[i]))),
        shiny::actionLink(ns(paste0("open_", steps$page[i])), "Open",
                          `aria-label` = paste("Open the", steps$page[i],
                                               "page"))),
      shiny::p(class = "small mb-1", steps$what[i]),
      shiny::p(class = "small text-muted mb-0",
               shiny::strong("Needs: "), steps$needs[i]))
  }
  shiny::tagList(
    start_css(),
    shiny::div(
      class = "mt-3",
      shiny::h3("Count regression, step by step"),
      shiny::p(
        class = "lead",
        "This app fits, checks and compares regression models for count ",
        "outcomes (numbers of crashes, visits, species, defects, ...) and ",
        "uses them for predictions. Work moves from left to right across ",
        "the tabs above; select a step in the diagram to open its page.")),
    bslib::card(
      fill = FALSE, class = "mb-3",
      bslib::card_body(shiny::div(class = "fcr-flow-wrap",
                                  start_diagram(ns("goto"))))),
    bslib::layout_columns(
      col_widths = c(7, 5),
      bslib::card(
        fill = FALSE,
        bslib::card_header("Next step"),
        shiny::uiOutput(ns("next_step"))),
      bslib::card(
        fill = FALSE,
        bslib::card_header("Good to know"),
        shiny::tags$ul(
          class = "small mb-0",
          shiny::tags$li(
            "Everything you do is written as R code that calls ",
            "flexCountReg; the session script reproduces the analysis ",
            "without the app."),
          shiny::tags$li(
            "Models are estimated in the background: you can keep working, ",
            "fit several models, and cancel a long fit."),
          shiny::tags$li(
            "Your data stay on your computer and belong to this browser ",
            "session; they are removed when it ends."),
          shiny::tags$li(
            "In R, ", shiny::code("vignette(\"getting-started\", ",
                                  "package = \"flexCountReg\")"),
            " walks through a first analysis, and ",
            shiny::code("?launch_app"), " describes the app.")))),
    shiny::h5("The pages", class = "mt-2"),
    do.call(bslib::layout_column_wrap,
            c(list(width = "260px", fill = FALSE, class = "mb-3"),
              lapply(seq_len(nrow(steps)), step_card))))
}

# The suggested next step for the session's progress: list(text, page)
start_next_step <- function(has_data, n_fits, n_outputs) {
  if (!has_data) {
    list(text = paste("Start by loading data: try a bundled example such",
                      "as washington_roads, or upload a CSV file."),
         page = "Data")
  } else if (n_fits == 0) {
    list(text = paste("Your data are loaded. Specify a first model, for",
                      "example a negative binomial (NB2) regression, and",
                      "estimate it."),
         page = "Build")
  } else if (n_outputs == 0) {
    list(text = paste0("You have ", n_fits, " completed fit",
                       if (n_fits > 1) "s", ". Check how well ",
                       if (n_fits > 1) "they fit" else "it fits",
                       " with a rootogram or residuals before using ",
                       if (n_fits > 1) "them" else "it", "."),
         page = "Diagnose")
  } else {
    list(text = paste("Use your fits for predictions with intervals, or",
                      "download the session script to keep the analysis."),
         page = "Predict")
  }
}

mod_start_server <- function(id, state) {
  shiny::moduleServer(id, function(input, output, session) {
    pages <- .app_steps()$page
    shiny::observeEvent(input$goto, {
      if (isTRUE(input$goto %in% pages)) app_go_to(session, input$goto)
    })
    lapply(pages, function(p) {
      shiny::observeEvent(input[[paste0("open_", p)]], app_go_to(session, p),
                          ignoreInit = TRUE)
    })
    nxt <- shiny::reactive({
      start_next_step(!is.null(state$data), length(state$fits),
                      length(state$outputs))
    })
    output$next_step <- shiny::renderUI({
      n <- nxt()
      shiny::tagList(
        shiny::p(n$text),
        shiny::div(shiny::actionButton(session$ns("next_go"),
                                       paste("Go to", n$page),
                                       class = "btn-primary")))
    })
    shiny::observeEvent(input$next_go, app_go_to(session, nxt()$page))
  })
}
