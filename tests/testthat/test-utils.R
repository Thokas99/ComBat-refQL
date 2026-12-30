test_that("timer returns values and lists stages in order with total last", {
  timer <- combatrefql:::new_timer()
  expect_identical(timer$run("first", 1:3), 1:3)
  expect_identical(timer$run("second", "done"), "done")
  expect_identical(timer$table()$stage, c("first", "second", "total"))
})
