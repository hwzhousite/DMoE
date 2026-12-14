# Helpers kept from src_R/load_src.R so that experiment/ and realData/ can still
# load their own .Rmd helper files (data_simulation.Rmd, evaluation.Rmd, ...)
# from plain R.

#' Extract the R code chunks of an R Markdown file
#'
#' Chunks with \code{purl = FALSE} or \code{eval = FALSE} are skipped.
#'
#' @param path Path to an \code{.Rmd} file.
#' @return Character vector of code lines.
#' @export
rmd_code <- function(path) {
  L <- readLines(path, warn = FALSE, encoding = "UTF-8")
  out <- character(0); inside <- FALSE; keep <- FALSE
  for (l in L) {
    if (!inside && grepl("^```\\{r[ ,}]", l)) {
      opts <- sub("^```\\{r(.*)\\}\\s*$", "\\1", l)
      keep <- !grepl("purl\\s*=\\s*FALSE|eval\\s*=\\s*FALSE", opts)
      inside <- TRUE
    } else if (inside && grepl("^```\\s*$", l)) {
      inside <- FALSE
    } else if (inside && keep) out <- c(out, l)
  }
  out
}

#' Source the R chunks of an R Markdown file
#'
#' @param path Path to an \code{.Rmd} file.
#' @param envir Environment to evaluate the code in (default: global).
#' @param quiet If \code{FALSE}, print a message after loading.
#' @return \code{path}, invisibly.
#' @export
source_rmd <- function(path, envir = globalenv(), quiet = TRUE) {
  if (!file.exists(path)) stop("source_rmd: file not found: ", path)
  tmp <- tempfile(fileext = ".R"); on.exit(unlink(tmp), add = TRUE)
  writeLines(rmd_code(path), tmp, useBytes = TRUE)
  sys.source(tmp, envir = envir, keep.source = FALSE)
  if (!quiet) message("[DMOEtools] loaded ", basename(path))
  invisible(path)
}
