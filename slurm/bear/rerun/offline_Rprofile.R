# Ada's compute nodes have no usable outbound link, and GenomeInfoDb::getChromInfoFromUCSC() downloads
# <goldenPath.url>/<genome>/database/chromInfo.txt.gz. Signac's standard preamble
# (GetGRangesFromEnsDb -> seqlevelsStyle<- -> genome<-) reaches it, so every method script would die there.
# The base URL is an option, and download.file() handles file:// URLs, so point it at the chromInfo tables
# mirrored under ref/ucsc/. GenomeInfoDb sets this option in its own .onLoad, so set it from a load hook
# (which runs afterwards) rather than up front.
local({
  d <- file.path(path.expand("~"), "bear_rerun", "ref", "ucsc")
  if (!dir.exists(d)) return(invisible(NULL))
  set <- function(...) options(UCSC.goldenPath.url = paste0("file://", d))
  if ("GenomeInfoDb" %in% loadedNamespaces()) set()
  setHook(packageEvent("GenomeInfoDb", "onLoad"), set)
})

# Second offline fetch path: seqlevelsStyle<- on an NCBI-style GRanges downloads an assembly report from
# ftp.ncbi.nlm.nih.gov (TRIPOD's script reaches this). The URL is built by .form_assembly_report_url() with no
# option to redirect, so wrap the fetch and serve the mirrored report under ref/ncbi/ when we have it.
local({
  d <- file.path(path.expand("~"), "bear_rerun", "ref", "ncbi")
  if (!dir.exists(d)) return(invisible(NULL))
  patch <- function(...) {
    ns <- asNamespace("GenomeInfoDb")
    nm <- ".fetch_assembly_report_from_url"
    if (!exists(nm, envir = ns, inherits = FALSE)) return(invisible(NULL))
    orig <- get(nm, envir = ns)
    if (isTRUE(attr(orig, "bear_patched"))) return(invisible(NULL))
    new <- function(url) {
      local <- file.path(d, basename(url))
      if (file.exists(local)) url <- paste0("file://", local)
      orig(url)
    }
    attr(new, "bear_patched") <- TRUE
    try(utils::assignInNamespace(nm, new, ns = "GenomeInfoDb"), silent = TRUE)
  }
  if ("GenomeInfoDb" %in% loadedNamespaces()) patch()
  setHook(packageEvent("GenomeInfoDb", "onLoad"), patch)
})
