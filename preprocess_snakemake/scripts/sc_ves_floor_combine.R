# VES floor (single cell), step 3: per cell type, floors (pooled 95th percentile of the simulated
# VES) and check M3b.1 (range of ves_p95 across residual deciles). One floor per cell type;
# the floor is not split by decile.

GENES <- unlist(snakemake@input[["GENES"]])
SIMS  <- unlist(snakemake@input[["SIMS"]])
stopifnot(length(GENES) == length(SIMS))

floors <- list(); sims_all <- list(); check <- character(0)
for (i in seq_along(GENES)) {
  g   <- readRDS(GENES[i])
  sel <- g$selection
  s   <- readRDS(SIMS[i])
  ct  <- g$celltype
  stopifnot("simulation and selection are for different cell types" = identical(attr(s, "celltype"), ct),
            "genes do not match the selection" = identical(rownames(s), sel$feature))
  sims_all[[ct]] <- s

  per_gene <- data.frame(sel, ves_p95 = apply(s, 1, quantile, probs = 0.95, na.rm = TRUE))
  pooled   <- unname(quantile(s, 0.95, na.rm = TRUE))
  floors[[ct]] <- rbind(per_gene, data.frame(celltype = ct, feature = "pooled", residual_decile = NA,
                                             ves_p95 = pooled))
  by_dec <- tapply(per_gene$ves_p95, per_gene$residual_decile, median)
  check <- c(check, "",
    sprintf("== %s ==", ct),
    sprintf("Samples: %d; children: %d; weights: %s", nrow(g$meta), nlevels(factor(g$meta$matched.individual)),
            g$weight_mode),
    sprintf("Simulation rounds: %d (genes: %d)", ncol(s), nrow(s)),
    sprintf("Pooled VES floor (p95): %.4f", pooled),
    sprintf("ves_p95 across genes: %.4f to %.4f", min(per_gene$ves_p95, na.rm = TRUE), max(per_gene$ves_p95, na.rm = TRUE)),
    sprintf("Median ves_p95 by decile: %.4f (decile %s) to %.4f (decile %s)",
            min(by_dec, na.rm = TRUE), names(which.min(by_dec)), max(by_dec, na.rm = TRUE), names(which.max(by_dec))),
    sprintf("Share of simulated VES exactly 0 (singular fits): %.3f", mean(s == 0, na.rm = TRUE)),
    sprintf("Missing simulated VES (failed refits): %d", sum(is.na(s))),
    sprintf("Fit time for %d rounds: %.0f s", ncol(s), attr(s, "fit_seconds")))
}

write.csv(do.call(rbind, floors), snakemake@output[["FLOORS"]], row.names = FALSE)
saveRDS(sims_all, snakemake@output[["SIMS"]])
summ <- do.call(rbind, lapply(floors, function(f) f[f$feature == "pooled", c("celltype", "ves_p95")]))
writeLines(c("VES floor per cell type (pooled 95th percentile of VES simulated with no subject effect)",
             capture.output(print(summ, row.names = FALSE, digits = 3)),
             check), snakemake@output[["CHECK"]])
