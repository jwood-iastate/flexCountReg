# App: browser workflow in a real headless browser (shinytest2): data ->
# new variable -> two fits -> diagnostic -> predictions -> comparison ->
# download, and the downloaded script reproduces the session.

skip_if_not_installed("shiny")
skip_if_not_installed("bslib")
skip_if_not_installed("DT")
skip_if_not_installed("callr")
skip_if_not_installed("jsonlite")
skip_if_not_installed("zip")

test_that("a user can run an analysis and download a working script", {
  skip_on_cran()
  skip_if_not_installed("shinytest2")
  skip_if(is.null(tryCatch(chromote::find_chrome(), error = function(e) NULL)),
          "no Chrome")
  # Chrome leaves a profile folder in the temporary directory (R CMD check
  # reports it) and keeps running after the app stops (a test worker then
  # does not exit): close it and remove the folders it created
  tmp <- Sys.getenv("TMPDIR", tempdir())
  chrome_dirs <- function() {
    Sys.glob(file.path(c(tmp, tempdir()), "com.google.Chrome.*"))
  }
  before <- chrome_dirs()
  on.exit({
    try(chromote::default_chromote_object()$close(), silent = TRUE)
    unlink(setdiff(chrome_dirs(), before), recursive = TRUE)
  }, add = TRUE)
  app <- shinytest2::AppDriver$new(app_object(), name = "workflow",
                                   load_timeout = 60000, timeout = 60000)
  on.exit(app$stop(), add = TRUE, after = FALSE)
  status <- function() app$get_value(output = "status_bar")
  wait_for_result <- function(text) {
    app$wait_for_js(paste0(
      "document.getElementById('predict-res_title').innerText",
      ".includes('", text, "')"), timeout = 120000)
  }
  wait_for_fit <- function(label) {
    app$wait_for_js(paste0(
      "document.getElementById('status_bar').innerText",
      ".includes('Selected fit: ", label, "')"), timeout = 120000)
  }

  # The app opens on the Start page; its next step leads to the Data page
  active_page <- function() {
    app$get_js("document.querySelector('#page .nav-link.active').innerText")
  }
  expect_identical(active_page(), "Start")
  # the next-step button is rendered by the server after the page loads
  app$wait_for_js("document.querySelector('#start-next_go') !== null",
                  timeout = 30000)
  app$wait_for_idle()
  app$click("start-next_go")
  app$wait_for_idle()
  expect_identical(active_page(), "Data")

  app$set_inputs(`data-source` = "bundled",
                 `data-bundled` = "washington_roads")
  app$click("data-use")
  app$wait_for_idle()
  expect_match(status(), "washington_roads \\(data_1\\)")

  # A new variable
  app$set_inputs(`data-tf_type` = "indicator", `data-tf_x` = "AADT")
  app$set_inputs(`data-tf_op` = ">", `data-tf_value` = "10000",
                 `data-tf_name` = "aadt10k")
  app$click("data-tf_add")
  app$wait_for_idle()

  # Two fits, one after the other
  app$set_inputs(page = "Build")
  app$set_inputs(`build-response` = "Total_crashes")
  app$set_inputs(`build-predictors` = c("lnaadt", "aadt10k"))
  app$set_inputs(`build-exposure` = "Length")
  app$set_inputs(`build-label` = "NB2 A")
  app$click("build-estimate")
  wait_for_fit("NB2 A")
  app$set_inputs(page = "Build")
  app$set_inputs(`build-family` = "POISSON", `build-label` = "Poisson B")
  app$click("build-estimate")
  wait_for_fit("Poisson B")
  app$wait_for_idle()
  expect_match(app$get_value(output = "fit-summary"), "Poisson B")

  # A diagnostic of the first fit (not the latest), saved as JPEG
  app$set_inputs(page = "Diagnose")
  app$wait_for_idle()
  first <- app$get_js(paste0(
    "Object.values($('#diagnose-fit')[0].selectize.options)",
    ".find(o => o.label === 'NB2 A').value"))
  app$set_inputs(`diagnose-fit` = first, wait_ = FALSE)
  app$set_inputs(`diagnose-diag` = "cure", wait_ = FALSE)
  app$click("diagnose-go")
  app$wait_for_idle()
  expect_match(app$get_value(output = "diagnose-title"), "cure_1")
  expect_match(app$get_value(output = "diagnose-title"), "NB2 A")
  app$set_inputs(`diagnose-jpg_res` = "150", wait_ = FALSE)
  jpg <- app$get_download("diagnose-download_jpg")
  expect_identical(readBin(jpg, "raw", 2), as.raw(c(0xFF, 0xD8)))
  app$set_inputs(page = "Predict")
  app$wait_for_idle()
  app$set_inputs(`predict-interval` = "confidence", wait_ = FALSE)
  app$click("predict-go")
  app$wait_for_idle()
  wait_for_result("pred_1")
  expect_match(app$get_value(output = "predict-res_title"), "pred_1")
  app$click("predict-go_tol")
  app$wait_for_idle()
  wait_for_result("tol_1")
  expect_match(app$get_value(output = "predict-res_title"), "tol_1")
  # Predictions for uploaded new data (aadt10k is created from AADT)
  nd <- load_bundled_data("washington_roads")[1:5, c("lnaadt", "AADT",
                                                     "Length")]
  nd_file <- tempfile(fileext = ".csv")
  utils::write.csv(nd, nd_file, row.names = FALSE)
  app$set_inputs(`predict-rows` = "newdata")
  app$upload_file(`predict-nd_file` = nd_file)
  app$click("predict-nd_load")
  app$wait_for_idle()
  app$click("predict-go")
  app$wait_for_idle()
  wait_for_result("pred_2")
  expect_match(app$get_value(output = "predict-res_title"), "pred_2")

  # A comparison of the two fits
  app$set_inputs(page = "Compare")
  app$wait_for_idle()
  app$run_js(paste0(
    "document.querySelectorAll('#compare-fits input').forEach(",
    "e => { e.checked = true; $(e).trigger('change'); });"))
  app$wait_for_idle()
  app$click("compare-go")
  app$wait_for_idle()
  expect_match(app$get_value(output = "compare-title"), "comparison_1")

  # Everything that ran is in the session script
  script <- app$get_value(output = "session_code")
  for (pat in c("data_1 <- local", "data_1[[\"aadt10k\"]] <-",
                "cure_1 <- flexCountReg::cureplot(fit_1",
                "plot_file <- \"cure_1.jpg\"",
                "fit_1 <- flexCountReg::countreg", "fit_2 <-",
                "cure_1 <-", "pred_1 <-", "tol_1 <-", "newdata_1 <-",
                "pred_2_data[[\"aadt10k\"]] <-", "comparison_1 <-")) {
    expect_match(script, pat, fixed = TRUE)
  }

  # The download reproduces it without the app
  app$set_inputs(page = "Export")
  app$set_inputs(`export-include_data` = TRUE)
  app$wait_for_idle()
  zipfile <- app$get_download("export-download")
  dir <- tempfile("dl-")
  utils::unzip(zipfile, exdir = dir)
  expect_true(all(c("analysis.R", "settings.json", "manifest.txt") %in%
                    list.files(dir)))
  out <- callr::r(function(dir) {
    setwd(dir)
    env <- new.env()
    grDevices::pdf(NULL)
    sys.source("analysis.R", envir = env)
    c(as.numeric(stats::logLik(env$fit_1)),
      as.numeric(stats::logLik(env$fit_2)), nrow(env$comparison_1))
  }, args = list(dir), libpath = .libPaths())
  d <- load_bundled_data("washington_roads")
  d$aadt10k <- as.integer(d$AADT > 10000)
  ref <- countreg(Total_crashes ~ lnaadt + aadt10k + offset(log(Length)),
                  data = d, family = "NB2", method = "BFGS")
  expect_equal(out[1], as.numeric(logLik(ref)), tolerance = 1e-8)
  expect_equal(out[3], 2)
})
