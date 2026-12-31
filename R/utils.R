`%||%` <- function(x, y) if (is.null(x)) y else x

empty_warnings <- function() data.frame(stage = character(), class = character(), message = character())

new_timer <- function() {
  timings <- NULL
  list(
    run = function(stage, expr) {
      start <- proc.time()[["elapsed"]]
      value <- expr
      timings <<- rbind(timings, data.frame(stage = stage,
        seconds = proc.time()[["elapsed"]] - start))
      value
    },
    table = function() timings
  )
}
