download_geo_counts <- function() {
  filename <- "GSE289042_raw_counts.txt.gz"
  destination <- file.path("data", filename)
  expected <- "637e842f4e66157d6d18e72566ca5b8bf993d884e09de1fcff3777cfabb7af85"
  url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289042/suppl/", filename)
  if (!dir.exists("data")) stop("Run this script from the repository root.")

  verify_sha256 <- function(path) {
    actual <- unname(tools::sha256sum(path))
    if (!identical(actual, expected)) {
      stop("SHA256 mismatch for ", filename, ". Expected ", expected, "; got ", actual,
           ". Remove any invalid local file before retrying.")
    }
  }

  if (!file.exists(destination)) {
    partial <- tempfile(pattern = paste0(filename, "-"), tmpdir = "data", fileext = ".part")
    on.exit(unlink(partial), add = TRUE)
    previous <- options(timeout = max(600, getOption("timeout")))
    on.exit(options(previous), add = TRUE)
    status <- utils::download.file(url, partial, mode = "wb", method = "libcurl")
    if (status != 0L) stop("GEO download failed (status ", status, ").")
    verify_sha256(partial)
    if (!file.rename(partial, destination)) stop("Could not save ", destination, ".")
  } else {
    verify_sha256(destination)
  }
  message("SHA256 verified: ", destination)
  invisible(destination)
}

if (sys.nframe() == 0L) download_geo_counts()
