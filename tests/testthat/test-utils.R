test_that("timer returns values and lists stages in order", {
  timer <- combatrefql:::new_timer()
  expect_identical(timer$run("first", 1:3), 1:3)
  expect_identical(timer$run("second", "done"), "done")
  expect_identical(timer$table()$stage, c("first", "second"))
})

test_that("the timer reports each step, and only when asked to", {
  shown <- function(code)
    paste(testthat::capture_messages(code), collapse = "\n")
  old <- options(cli.dynamic = FALSE)
  on.exit(options(old))
  calls <- 0
  step <- function(timer) timer$run("first", calls <<- calls + 1, "Working",
    function(value) sprintf("Did {%s}", value))

  expect_silent(step(combatrefql:::new_timer()))
  output <- shown(step(combatrefql:::new_timer(TRUE)))
  expect_match(output, "Did \\{2\\} \\[[0-9.]+s\\]")
  expect_no_match(output, "Working")
  expect_identical(calls, 2)

  options(cli.dynamic = TRUE)
  expect_match(shown(step(combatrefql:::new_timer(TRUE))),
    "(?s)Working.*Did \\{3\\}", perl = TRUE)
  output <- shown(expect_error(combatrefql:::new_timer(TRUE)$run("first",
    stop("boom"), "Working", identity), "boom"))
  expect_match(output, "Working ... failed", fixed = TRUE)
})

test_that("a failed step is marked once, before its error", {
  old <- options(cli.dynamic = TRUE)
  on.exit(options(old))
  seen <- at_error <- NULL
  run <- function(expr) tryCatch(withCallingHandlers(
    combatrefql:::new_timer(TRUE)$run("first", expr, "Working", function(x) "Done"),
    message = function(m) {
      seen <<- c(seen, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    error = function(e) at_error <<- seen), error = identity)

  error <- run(combatrefql:::input_error("boom {1 + 1}"))
  expect_match(paste(at_error, collapse = ""), "Working ... failed", fixed = TRUE)
  expect_length(grep("failed", seen), 1L)
  expect_s3_class(error, "combatrefql_input_error")
  expect_match(conditionMessage(error), "boom 2", fixed = TRUE)

  seen <- NULL
  run(tryCatch(stop("inner"), error = function(e) "caught"))
  expect_no_match(paste(seen, collapse = ""), "failed")
  expect_match(paste(seen, collapse = ""), "Done", fixed = TRUE)
})
