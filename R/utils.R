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
