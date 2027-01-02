abort_combatrefql <- function(class, message, ..., stage) {
  dots <- list(...)
  bullet <- names(dots) %in% c("*", "i", "!", "v")
  messages <- c("x" = message, unlist(dots[bullet], use.names = TRUE))
  args <- c(list(message = messages, class = c(class, "combatrefql_error"),
                 stage = stage, call = NULL, .envir = parent.frame()), dots[!bullet])
  do.call(cli::cli_abort, args)
}

# Messages go through cli, which would evaluate braces in user-supplied names.
literal <- function(x) gsub("([{}])", "\\1\\1", x)

input_error <- function(message, ..., stage = "input") {
  abort_combatrefql("combatrefql_input_error", message, ..., stage = stage)
}

warn_combatrefql <- function(class, message, ..., stage) {
  cli::cli_warn(c("!" = message), class = c(class, "combatrefql_warning"),
    stage = stage, call = NULL, ...)
}

# Warnings that are both raised and kept in the result.
warning_table <- function(stage, message) data.frame(
  stage = rep(stage, length(message)),
  class = rep(sprintf("combatrefql_%s_warning", stage), length(message)),
  message = message, stringsAsFactors = FALSE)

raise_warnings <- function(warnings, ...) for (i in seq_len(nrow(warnings)))
  warn_combatrefql(warnings$class[i], literal(warnings$message[i]),
    stage = warnings$stage[i], ...)
