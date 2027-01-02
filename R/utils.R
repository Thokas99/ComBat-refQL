# Times each step and, when `verbose`, reports it. `done` turns the value of the step
# into the line shown when it has finished.
new_timer <- function(verbose = FALSE) {
  timings <- NULL
  list(
    run = function(stage, expr, running, done) {
      # Each step shows while it runs, and is replaced by its result. Logs, which
      # cannot replace a line, get only the result.
      live <- verbose && cli::is_dynamic_tty()
      if (live) cli::cli_process_start("{running}", on_exit = "failed")
      start <- proc.time()[["elapsed"]]
      value <- expr
      seconds <- proc.time()[["elapsed"]] - start
      timings <<- rbind(timings, data.frame(stage = stage, seconds = seconds))
      if (verbose) {
        text <- done(value)
        line <- "{text} {.timestamp {sprintf('%.1fs', seconds)}}"
        if (live) cli::cli_process_done(msg_done = line) else
          cli::cli_alert_success(line)
      }
      value
    },
    table = function() timings
  )
}
