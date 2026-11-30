# Reproduces every number, table and figure from the PhysioNet source files.
# Usage: Rscript run_all.R --mimic <mimic-iv-3.1 dir> --eicu <eicu-crd-2.0 dir> --private <dir> --output <dir> [--reuse]
a <- commandArgs(trailingOnly = TRUE)
get <- function(k) { i <- match(paste0("--", k), a); if (is.na(i)) stop("Missing --", k); a[i + 1] }
reuse <- "--reuse" %in% a
priv <- get("private"); outd <- get("output")
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
if (startsWith(normalizePath(priv, mustWork = FALSE), here) || startsWith(normalizePath(outd, mustWork = FALSE), here))
  stop("Keep the private and output folders outside the code folder.")
run <- function(...) { status <- system2("Rscript", c(...)); if (status != 0) stop("Step failed: ", paste(..., collapse = " ")) }
for (s in c("mimic", "eicu")) {
  if (!reuse || !file.exists(file.path(priv, paste0(s, "_extract.rds"))))
    run(file.path(here, "R", "01_extract.R"), s, shQuote(get(s)), shQuote(priv))
}
run(file.path(here, "R", "02_analysis.R"), shQuote(priv), shQuote(outd))
if (!file.exists(file.path(outd, "estimates.csv"))) { message("Stopped after the primary analysis."); quit(save = "no") }
run(file.path(here, "R", "03_tables.R"), shQuote(outd))
run(file.path(here, "R", "04_figures.R"), shQuote(outd))
message("Done. Results in ", outd)
