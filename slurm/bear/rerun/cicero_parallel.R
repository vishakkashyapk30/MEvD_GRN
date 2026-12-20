# Drop-in replacement for cicero::run_cicero() that runs the model-fitting stage in parallel.
#
# cicero::generate_cicero_models() hard-codes `parallel::mclapply(..., mc.cores = 1)` over genomic windows, so a
# CellOracle preprocessing run uses one core for hours (28 h on Macrophage S1, 4 h on K562) while the rest of the
# allocation idles. Each window is fitted independently (get_genomic_range() -> glasso on that window only), so
# fitting each chromosome's windows in its own worker gives the same set of models.
#
# Everything else is the body of run_cicero() unchanged (same estimate_distance_parameter() call, same defaults,
# same assemble_connections()). The only difference is that generate_cicero_models() is called once per
# chromosome on that chromosome's row of `genomic_coords`, and the per-chromosome model lists are concatenated.
run_cicero_par <- function(cds, genomic_coords, window = 5e+05, silent = FALSE, sample_num = 100, cores = 1) {
  if (!is.data.frame(genomic_coords)) genomic_coords <- read.table(genomic_coords)
  if (!silent) print("Starting Cicero (parallel model fitting)")
  if (!silent) print("Calculating distance_parameter value")
  distance_parameters <- cicero::estimate_distance_parameter(cds, window = window, maxit = 100,
    sample_num = sample_num, distance_constraint = 250000, distance_parameter_convergence = 1e-22,
    genomic_coords = genomic_coords)
  mean_distance_parameter <- mean(unlist(distance_parameters))
  if (!silent) print(paste0("Running models on ", cores, " cores"))
  chrs <- as.character(genomic_coords[[1]])
  # Largest chromosomes first so the long ones start immediately; mc.preschedule = FALSE hands out one at a time.
  chrs <- chrs[order(-genomic_coords[[2]][match(chrs, as.character(genomic_coords[[1]]))])]
  # Windows never span chromosomes and assemble_connections() groups by peak pair, so each chromosome can be fitted
  # *and assembled* in its worker (assembly melts every window's 200 x 200 correlation matrix and is as costly as
  # the fitting). A chromosome with no fitted window (chrM, chrY on sparse data) would make assemble_connections()
  # fail on an empty table, so such chromosomes contribute nothing, exactly as they do in the all-genome call.
  per_chr <- parallel::mclapply(chrs, mc.cores = cores, mc.preschedule = FALSE, function(ch) {
    m <- cicero::generate_cicero_models(cds, distance_parameter = mean_distance_parameter, window = window,
      genomic_coords = genomic_coords[as.character(genomic_coords[[1]]) == ch, , drop = FALSE])
    if (!any(vapply(m, function(x) identical(class(x), "list"), logical(1)))) return(NULL)
    cicero::assemble_connections(m, silent = TRUE)
  })
  bad <- vapply(per_chr, function(x) !(is.null(x) || is.data.frame(x)), logical(1))
  if (any(bad)) stop("cicero worker failed on: ", paste(chrs[bad], collapse = ", "))
  if (!silent) print("Assembling connections")
  all_cons <- do.call(rbind, per_chr[!vapply(per_chr, is.null, logical(1))])
  # run_cicero() returns rows keyed by (Peak1, Peak2) in data.table's C-locale order; reproduce it exactly.
  all_cons <- all_cons[order(all_cons$Peak1, all_cons$Peak2, method = "radix"), ]
  if (!silent) print("Done")
  all_cons
}
