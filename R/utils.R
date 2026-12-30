`%||%` <- function(x, y) if (is.null(x)) y else x

empty_warnings <- function() data.frame(stage = character(), class = character(), message = character())

new_timer <- function() {
  started <- proc.time()[["elapsed"]]
  timings <- NULL
  stage_row <- function(stage, since) data.frame(stage = stage, seconds = proc.time()[["elapsed"]] - since)
  list(
    run = function(stage, expr) {
      start <- proc.time()[["elapsed"]]
      value <- expr
      timings <<- rbind(timings, stage_row(stage, start))
      value
    },
    table = function() rbind(timings, stage_row("total", started))
  )
}
