abort_combatrefql <- function(class, message, ..., stage) {
  dots <- list(...)
  bullet <- names(dots) %in% c("*", "i", "!", "v")
  messages <- c("x" = message, "i" = sprintf("Stage: %s.", stage),
                unlist(dots[bullet], use.names = TRUE))
  args <- c(list(message = messages, class = c(class, "combatrefql_error"),
                 stage = stage, .envir = parent.frame()), dots[!bullet])
  do.call(cli::cli_abort, args)
}

# Messages go through cli, which would evaluate braces in user-supplied names.
literal <- function(x) gsub("([{}])", "\\1\\1", x)

input_error <- function(message, ..., stage = "input") {
  abort_combatrefql("combatrefql_input_error", message, ..., stage = stage)
}

warn_combatrefql <- function(class, message, ..., stage) {
  cli::cli_warn(c("!" = message, "i" = sprintf("Stage: %s.", stage)),
    class = c(class, "combatrefql_warning"), ...)
}
