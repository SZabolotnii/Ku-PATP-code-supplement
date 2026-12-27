#!/usr/bin/env Rscript
# fetch_fred.R -- reproducible loader for the FRED series used by the §6.6
# real-data panel (07b_real_data_panel.R). Each series is resolved in this order, and its SHA-256 is verified
# either way, so the public code-supplement reproduces the exact bytes:
#   1. local cache   R/data/<ID>.csv                       (created on first run)
#   2. dataset lake  $RESEARCH_DATA_ROOT/store/<slug>/data/<ID>.csv
#   3. download      https://fred.stlouisfed.org/graph/fredgraph.csv?id=<ID>
# FRED data are U.S. public domain.

# id -> (lake slug, expected sha256 of the canonical CSV)
.FRED_REGISTRY <- list(
  DEXCAUS  = list(slug = "dexcaus-cadusd",
                  sha  = "b40ff0a4d4c6c22182b3d1d3d6b18ac6a55f5c831a9de4c4385678d498d743de"),
  DTWEXBGS = list(slug = "dtwexbgs-usdollar",
                  sha  = "7554317ac1df99e7a81b9563fe376110431be3208078663ad7c1d2312876c531")
)

# Portable SHA-256 of a file: digest pkg -> openssl pkg -> system shasum/sha256sum.
.sha256_file <- function(path) {
  if (requireNamespace("digest", quietly = TRUE))
    return(digest::digest(file = path, algo = "sha256"))
  if (requireNamespace("openssl", quietly = TRUE))
    return(as.character(openssl::sha256(file(path))))
  for (cmd in c("shasum -a 256", "sha256sum")) {
    bin <- strsplit(cmd, " ")[[1]][1]
    if (nzchar(Sys.which(bin)))
      return(sub("\\s.*$", "", system(paste(cmd, shQuote(path)), intern = TRUE)[1]))
  }
  stop("No SHA-256 backend (install 'digest' or 'openssl', or provide shasum/sha256sum).")
}

.lake_root <- function() {
  r <- Sys.getenv("RESEARCH_DATA_ROOT", unset = NA)
  cand <- if (!is.na(r)) r
  for (p in cand) if (dir.exists(file.path(path.expand(p), "store"))) return(path.expand(p))
  NA_character_
}

#' Resolve a FRED series to a local CSV path, verifying its SHA-256.
#' @param id FRED series id (e.g. "DEXCAUS"); must be in .FRED_REGISTRY.
#' @param cache_dir local cache directory (default R/data/).
#' @return path to a SHA-verified local CSV.
fetch_fred <- function(id, cache_dir = file.path(if (file.exists("fetch_fred.R")) "." else "R", "data")) {
  reg <- .FRED_REGISTRY[[id]]
  if (is.null(reg)) stop("Unknown FRED id: ", id)
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  dest <- file.path(cache_dir, paste0(id, ".csv"))

  ok <- function(p) file.exists(p) && identical(.sha256_file(p), reg$sha)

  if (ok(dest)) return(dest)                                   # 1. cache

  lake <- .lake_root()                                          # 2. lake
  if (!is.na(lake)) {
    lp <- file.path(lake, "store", reg$slug, "data", paste0(id, ".csv"))
    if (ok(lp)) { file.copy(lp, dest, overwrite = TRUE); return(dest) }
  }

  url <- sprintf("https://fred.stlouisfed.org/graph/fredgraph.csv?id=%s", id)  # 3. download
  message("fetch_fred: downloading ", id, " from FRED ...")
  utils::download.file(url, dest, quiet = TRUE, mode = "wb")
  got <- .sha256_file(dest)
  if (!identical(got, reg$sha))
    stop(sprintf("SHA-256 mismatch for %s\n  expected %s\n  got      %s\n(FRED may have revised the series; update .FRED_REGISTRY after review.)",
                 id, reg$sha, got))
  dest
}

#' Read a FRED series as a clean (date, value) data frame, numeric value, NAs dropped.
read_fred <- function(id, ...) {
  d <- utils::read.csv(fetch_fred(id, ...), stringsAsFactors = FALSE)
  names(d) <- c("date", "value")
  d$value <- suppressWarnings(as.numeric(d$value))
  d[is.finite(d$value), ]
}
