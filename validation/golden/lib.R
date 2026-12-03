# Shared by the scripts that build the answer key: writing inputs whose text and bits agree,
# running an original with its warnings and errors caught, and writing every number returned
# with all its bits (C99 hexadecimal, as sprintf("%a") gives it).
suppressMessages({library(TwoSampleMR); library(MRPRESSO); library(data.table)})
if (!exists("GOLDEN_DIR")) GOLDEN_DIR <- normalizePath(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))

hex <- function(x) if (is.double(x)) sprintf("%a", x) else as.character(x)
dump_lines <- function(tag, x) {
  if (is.null(x)) return(paste(tag, "NULL"))
  if (is.function(x) || is.environment(x) || is.language(x)) return(character(0))
  if (is.data.frame(x) || is.list(x)) {
    if (length(x) == 0) return(paste(tag, "EMPTY"))
    nm <- names(x); if (is.null(nm)) nm <- seq_along(x)
    if (is.data.frame(x) && !is.null(rn <- attr(x, "row.names")) && is.character(rn))
      return(c(paste0(tag, "$.rownames ", paste(rn, collapse = " ")),
               unlist(lapply(seq_along(x), function(i) dump_lines(paste0(tag, "$", nm[i]), x[[i]])))))
    return(unlist(lapply(seq_along(x), function(i) dump_lines(paste0(tag, "$", nm[i]), x[[i]]))))
  }
  if (is.factor(x)) x <- as.character(x)
  d <- dim(x); v <- as.vector(x)
  paste0(tag, if (!is.null(d)) paste0(" [", paste(d, collapse = "x"), "]"), " ",
         paste(ifelse(is.na(v) & !is.nan(v), "NA", hex(v)), collapse = " "))
}

# Run an original. Returns the lines of the answer key: warnings, the error if it stopped,
# and the value.
run_original <- function(tag, expr) {
  warns <- character(0)
  val <- withCallingHandlers(
    tryCatch(suppressMessages(expr), error = function(e) structure(conditionMessage(e), class = "golden_error")),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  one <- function(s) gsub("\n", "\\\\n", s)
  c(if (length(warns)) paste0(tag, " WARNING ", one(warns)),
    if (inherits(val, "golden_error")) paste0(tag, " ERROR ", one(unclass(val))) else dump_lines(tag, val))
}

# Numbers of the inputs have 6 significant digits. They are written as text and read back,
# and the originals run on what was read back, so the text is the input and the same file
# feeds the port. R has two parsers (as.numeric and fread) and neither always returns the
# double nearest to the decimal text; a value on which they disagree is moved by one unit of
# its sixth digit until they agree. The doubles the originals saw are stored with their bits
# next to the results (expected/input.<file>.txt). parse_exact.py is the referee here, and
# check_inputs.py verifies the finished key in the same way.
r6 <- function(x) { y <- suppressWarnings(as.numeric(sprintf("%.6g", x))); y[is.na(x)] <- NA; y }
nudge <- function(x) r6(x + sign(x) * 10^(floor(log10(abs(x))) - 5))   # one unit of the sixth digit
write_input <- function(d, path) {
  cls <- vapply(d, function(v) if (is.double(v)) "numeric" else if (is.logical(v)) "logical"
                else if (is.integer(v)) "integer" else "character", "")
  repeat {
    fwrite(d, path, sep = "\t", na = "NA", quote = FALSE)
    back <- as.data.frame(fread(path, sep = "\t", na.strings = "NA", colClasses = unname(cls)), stringsAsFactors = FALSE)
    txt <- as.data.frame(fread(path, sep = "\t", na.strings = "NA", colClasses = "character"), stringsAsFactors = FALSE)
    moved <- FALSE
    for (nm in names(d)) if (is.double(d[[nm]])) {
      bad <- which(!is.na(back[[nm]]) & back[[nm]] != as.numeric(txt[[nm]]))
      if (length(bad)) { d[[nm]][bad] <- nudge(d[[nm]][bad]); moved <- TRUE }
    }
    numcols <- names(d)[vapply(d, is.double, TRUE)]
    if (!moved && length(numcols) && nrow(d)) {      # the referee: a correctly rounding parser
      ref <- system2("python3", c(file.path(GOLDEN_DIR, "parse_exact.py"), shQuote(path), shQuote(numcols)), stdout = TRUE)
      stopifnot(length(ref) == length(numcols))
      for (j in seq_along(numcols)) {
        v <- strsplit(ref[j], " ", fixed = TRUE)[[1]]; r <- suppressWarnings(as.numeric(v)); nm <- numcols[j]
        bad <- which(v != "NA" & !(back[[nm]] == r | (is.infinite(back[[nm]]) & v %in% c("inf", "-inf"))))
        if (length(bad)) { d[[nm]][bad] <- nudge(d[[nm]][bad]); moved <- TRUE }
      }
    }
    if (!moved) break
  }
  for (nm in names(d)) if (!is.double(d[[nm]]))
    stopifnot(identical(as.character(back[[nm]]), as.character(d[[nm]])) || all(is.na(d[[nm]])))
  num <- back[vapply(back, is.double, TRUE)]
  if (length(num)) writeLines(dump_lines("input", num),
    file.path(dirname(path), "expected", paste0("input.", basename(path), ".txt")))
  back
}
# For real data, which is not to be altered: read a table so that every number is the double
# nearest to its text (parse_exact.py), whatever R's parsers would have made of it.
read_exact <- function(path, numeric = character(0)) {
  d <- as.data.frame(fread(path, sep = "\t", na.strings = "NA"), stringsAsFactors = FALSE)
  cols <- union(names(d)[vapply(d, is.double, TRUE)], intersect(numeric, names(d)))
  if (length(cols) && nrow(d)) {
    ref <- system2("python3", c(file.path(GOLDEN_DIR, "parse_exact.py"), shQuote(path), shQuote(cols)), stdout = TRUE)
    stopifnot(length(ref) == length(cols))
    for (j in seq_along(cols)) d[[cols[j]]] <- suppressWarnings(as.numeric(strsplit(ref[j], " ", fixed = TRUE)[[1]]))
  } else for (nm in cols) d[[nm]] <- as.numeric(d[[nm]])
  d
}
new_case <- function(root, name) {
  d <- file.path(root, name); unlink(d, recursive = TRUE)
  dir.create(file.path(d, "expected"), recursive = TRUE); d
}
save_calls <- function(dir, calls) {
  tab <- rbindlist(lapply(names(calls), function(nm) data.frame(call = nm, fn = calls[[nm]]$fn,
    seed = if (is.null(calls[[nm]]$seed)) NA else calls[[nm]]$seed, args = calls[[nm]]$args)))
  fwrite(tab, file.path(dir, "calls.tsv"), sep = "\t", quote = FALSE)
}
par_of <- function(...) utils::modifyList(default_parameters(), list(...))
ALL_METHODS <- setdiff(mr_method_list()$obj, c("mr_raps", "mr_ivw_radial"))   # these two call other packages
