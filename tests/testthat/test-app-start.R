# App: the Start page (orientation, workflow diagram, next step).

skip_if_not_installed("shiny")
skip_if_not_installed("bslib")
skip_if_not_installed("DT")
skip_if_not_installed("callr")
skip_if_not_installed("jsonlite")
skip_if_not_installed("zip")

test_that("the Start page is the first tab and names every page", {
  skip_on_cran() # slow: keeps R CMD check short on CRAN
  ui <- as.character(app_ui())
  # the top tab bar (the tabs inside the pages are not page tabs)
  bar <- regmatches(ui, regexpr('<ul[^>]*id="page"[^>]*>.*?</ul>', ui))
  tabs <- regmatches(bar, gregexpr('data-value="[A-Za-z]+"', bar))[[1]]
  tabs <- sub('data-value="(.*)"', "\\1", tabs)
  steps <- .app_steps()
  expect_identical(steps$page, c("Data", "Build", "Fit", "Diagnose",
                                 "Compare", "Predict", "Export"))
  # Start comes first, followed by the steps in order
  expect_identical(tabs, c("Start", steps$page))
})

test_that("the workflow diagram links every step and is accessible", {
  svg <- as.character(start_diagram("start-goto"))
  for (p in .app_steps()$page) {
    expect_match(svg, sprintf("Shiny.setInputValue('start-goto', '%s'", p),
                 fixed = TRUE)
    expect_match(svg, sprintf("Open the %s page.", p), fixed = TRUE)
  }
  # one keyboard-focusable link per step, with a title and description
  expect_equal(lengths(regmatches(svg, gregexpr('role="link" tabindex="0"',
                                                 svg))), 7)
  expect_match(svg, "<title id=\"fcr-flow-title\">", fixed = TRUE)
  expect_match(svg, "<desc id=\"fcr-flow-desc\">", fixed = TRUE)
})

test_that("the next step follows the session's progress", {
  expect_identical(start_next_step(FALSE, 0, 0)$page, "Data")
  expect_identical(start_next_step(TRUE, 0, 0)$page, "Build")
  one <- start_next_step(TRUE, 1, 0)
  expect_identical(one$page, "Diagnose")
  expect_match(one$text, "1 completed fit. Check how well it fits",
               fixed = TRUE)
  expect_match(start_next_step(TRUE, 2, 0)$text, "2 completed fits")
  expect_identical(start_next_step(TRUE, 2, 3)$page, "Predict")
})

test_that("the diagram and links switch pages; the next step updates", {
  state <- new_app_state()
  # record the pages the module switches to (not `pages`: inside
  # testServer() that name is the module's own list of pages)
  visited <- character(0)
  local_mocked_bindings(app_go_to = function(session, page) {
    visited <<- c(visited, page)
  })
  shiny::testServer(mod_start_server, args = list(state = state), {
    session$setInputs(goto = "Fit")
    session$setInputs(open_Export = 1)
    session$setInputs(goto = "Not a page")
    expect_identical(visited, c("Fit", "Export"))
    expect_match(output$next_step$html, "Go to Data")
    shiny::isolate(app_load_data(state, "bundled", "abalone_rings",
                                 response = "rings"))
    session$flushReact()
    expect_match(output$next_step$html, "Go to Build")
    session$setInputs(next_go = 1)
    expect_identical(visited[length(visited)], "Build")
  })
})
