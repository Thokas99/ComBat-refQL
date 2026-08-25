.onLoad <- function(...) {
  S7::methods_register()
}

.onAttach <- function(libname, pkgname) {
  version <- utils::packageVersion(pkgname)
  packageStartupMessage(sprintf(
    "ComBat-refQL %s \u2014 reference-batch adjustment for bulk RNA-seq counts",
    version
  ))
}
