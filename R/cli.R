# Shared command-line and file utilities. No estimation is performed here.
parse_options <- function(defaults, args = commandArgs(TRUE), overrides = list()) {
  for (arg in args) {
    if (!grepl("^--[^=]+=.+$", arg)) stop("Use --name=value options.")
    key <- sub("^--([^=]+)=.*$", "\\1", arg)
    if (!key %in% names(defaults)) stop("Unknown option: ", key)
    defaults[[key]] <- sub("^--[^=]+=", "", arg)
  }
  keys <- names(overrides)
  if (length(overrides) && (is.null(keys) || any(!keys %in% names(defaults)) || anyDuplicated(keys))) {
    stop("Supply each option by its full name, at most once.")
  }
  for (key in keys) {
    value <- overrides[[key]]
    defaults[key] <- list(if (is.null(value)) NULL else paste(value, collapse = ","))
  }
  defaults
}

number_list <- function(value, integer = FALSE) {
  x <- suppressWarnings(as.numeric(strsplit(value, ",", fixed = TRUE)[[1L]]))
  if (any(!is.finite(x)) || integer && any(x != trunc(x) | abs(x) > .Machine$integer.max)) {
    stop("Invalid numeric option: ", value)
  }
  if (integer) as.integer(x) else x
}

integer_option <- function(value, minimum = 1L) {
  x <- number_list(value, integer = TRUE)
  if (length(x) != 1L || x < minimum) stop("Invalid integer option: ", value)
  x
}

write_atomic_csv <- function(x, path) {
  staging <- tempfile(".table-", tmpdir = dirname(path))
  on.exit(unlink(staging), add = TRUE)
  utils::write.csv(x, staging, row.names = FALSE, na = "")
  if (file.rename(staging, path)) return(invisible(path))
  # Some Windows filesystems refuse to rename over an existing report.
  backup <- tempfile(".previous-", tmpdir = dirname(path))
  if (!file.exists(path) || !file.rename(path, backup)) stop("Cannot write ", path)
  if (!file.rename(staging, path)) {
    restored <- file.rename(backup, path)
    stop("Cannot write ", path, if (!restored) paste(". Previous table:", backup) else "")
  }
  unlink(backup)
  invisible(path)
}

load_common <- function(root) {
  for (f in c("network.R", "inference.R", "fit.R")) source(file.path(root, "R", f), local = .GlobalEnv)
}
