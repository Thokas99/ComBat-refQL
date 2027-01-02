.onLoad <- function(...) {
  S7::methods_register()
}

.onAttach <- function(libname, pkgname)
  packageStartupMessage(startup_message(utils::packageVersion(pkgname),
    drawn = interactive() && cli::console_width() >= 72))

# One line in scripts and reports, and a drawing for people.
startup_message <- function(version, drawn) {
  if (!drawn) return(sprintf(
    "ComBat-refQL %s \u2014 reference-batch adjustment for bulk RNA-seq counts",
    version))
  # As on the sticker: two batches and, in blue, the reference between them.
  curve <- function(centre) cli::spark_bar(exp(-(seq_len(13) - centre)^2 / 4.5))
  paste(c(startup_art, "", paste0(" ", cli::col_yellow(curve(4)), " ",
    cli::col_green(curve(10)), " ", cli::col_blue(curve(7)), "  version ", version),
    " Reference-batch adjustment for bulk RNA-seq counts"), collapse = "\n")
}

startup_art <- r"(
  ___           ___       _                __  ___  _
 / __|___ _ __ | _ ) __ _| |_ ___ _ _ ___ / _|/ _ \| |
| (__/ _ \ '  \| _ \/ _` |  _|___| '_/ -_)  _| (_) | |__
 \___\___/_|_|_|___/\__,_|\__|   |_| \___|_|  \__\_\____|)"
