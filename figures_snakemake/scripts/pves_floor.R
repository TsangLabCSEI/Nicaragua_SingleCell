library(lme4)
library(lmerTest)
library(variancePartition)

# pVES floor: null simulation for the proteomics VES of nulisa_proteomics.R.
# Every protein is refitted exactly as in fit_gene_wise() there (lmerTest::lmer, default REML,
# the protein's own rows). As there, calcVarPart() runs inside tryCatch, so a protein whose fit
# errors or fails variancePartition's convergence check is dropped (as in the reported table).
# For 100 proteins (10 per decile of the Residuals fraction), 100 null datasets are simulated on
# the protein's own design with the subject SD set to 0 and the plate SD, fixed effects and sigma
# at their fitted values (lme4 simulate(), plate effects and residuals redrawn), then refitted
# with refit(), which keeps formula, data and REML.
# pVES = Subject.ID / (Sex + Age + Subject.ID + Residuals). Floor = pooled 95th percentile.

dfm    <- readRDS(snakemake@input[["dfm"]])       # data/output/proteomics_dfm.rds
raw    <- readRDS(snakemake@input[["raw"]])       # proteomics_variance_partition_raw.rds
renorm <- readRDS(snakemake@input[["renorm"]])    # proteomics_variance_partition_renorm.rds
N_PROT <- 100
N_SIM  <- as.integer(snakemake@params[["n_sim"]]) # 100
SEED   <- 20261129

# Same data preparation and model as fit_gene_wise() in nulisa_proteomics.R
myformula <- as.formula("NPQ ~ Age + Sex + Sample_QC_Detectability + Sample_QC_ICReads + Sample_QC_NumReads + (1|Subject.ID) + (1|PlateID)")
fit_protein <- function(dge) {
  data <- dge[c("NPQ","Sex","Age","Subject.ID","PlateID","Sample_QC_Detectability","Sample_QC_ICReads","Sample_QC_NumReads")]
  data$Sex <- as.numeric(as.factor(data$Sex))
  # As fit_gene_wise(): calcVarPart() inside tryCatch, so a protein whose fit fails
  # variancePartition's convergence check is dropped, as in the reported table
  tryCatch({
    fit <- lmer(myformula, data = data)
    calcVarPart(fit)
    fit
  }, error = function(e) NULL)
}
pves <- function(v) unname(v["Subject.ID"] / (v["Sex"] + v["Age"] + v["Subject.ID"] + v["Residuals"]))

proteins <- unique(dfm$Target)
fits <- setNames(lapply(proteins, function(p) fit_protein(dfm[dfm$Target == p, ])), proteins)
ok   <- !vapply(fits, is.null, logical(1))
fits <- fits[ok]
vp   <- as.data.frame(do.call(rbind, lapply(fits, calcVarPart)))

# Checks: the refits reproduce the reported variance partition and pVES ----------------------
raw <- as.data.frame(raw)
stopifnot("the proteins that fit differ from the reported table" = setequal(rownames(vp), rownames(raw)),
          "refits do not reproduce proteomics_variance_partition_raw.rds" =
            isTRUE(all.equal(as.matrix(vp[rownames(raw), colnames(raw)]), as.matrix(raw),
                             tolerance = 1e-6, check.attributes = FALSE)))
ves_full <- setNames(apply(vp, 1, pves), rownames(vp))
stopifnot("pVES definition does not match proteomics_variance_partition_renorm.rds" =
            isTRUE(all.equal(unname(ves_full[rownames(renorm)]), renorm$Subject, tolerance = 1e-8)))

# Proteins: 10 per decile of the Residuals fraction (all proteins if fewer than 100) ----------
res <- setNames(vp$Residuals, rownames(vp))
dec <- setNames(dplyr::ntile(res, 10), names(res))
if (length(res) >= N_PROT) {
  pick <- unlist(lapply(1:10, function(d) {
    g <- names(sort(res[dec == d]))
    g[round(seq(1, length(g), length.out = N_PROT / 10))]
  }))
} else pick <- names(sort(res))
stopifnot(!anyDuplicated(pick))

# Simulate and refit --------------------------------------------------------------------------
t0 <- Sys.time()
n_singular <- 0L
sim_ves <- t(vapply(seq_along(pick), function(i) {
  fit <- fits[[pick[i]]]
  th  <- getME(fit, "theta")
  stopifnot("unexpected random effects" = length(th) == 2, any(grepl("^Subject.ID", names(th))))
  th[grepl("^Subject.ID", names(th))] <- 0                  # null: no subject effect
  set.seed(SEED + i)
  Y <- simulate(fit, nsim = N_SIM, newparams = list(theta = th, beta = fixef(fit), sigma = sigma(fit)))
  vapply(Y, function(y) {
    # A refit that variancePartition rejects (e.g. its convergence check) is NA, as the
    # original loop drops a protein whose fit errors.
    suppressWarnings(suppressMessages(tryCatch({
      f <- refit(fit, newresp = y)
      if (isSingular(f)) n_singular <<- n_singular + 1L
      pves(calcVarPart(f))
    }, error = function(e) NA_real_)))
  }, numeric(1))
}, numeric(N_SIM)))
dimnames(sim_ves) <- list(pick, paste0("sim", seq_len(N_SIM) - 1))
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
saveRDS(sim_ves, snakemake@output[["SIMS"]])

# Floors and check M3b.1 ---------------------------------------------------------------------
per_prot <- data.frame(feature = pick, residual_decile = dec[pick],
                       ves_p95 = apply(sim_ves, 1, quantile, probs = 0.95, na.rm = TRUE))
pooled   <- unname(quantile(sim_ves, 0.95, na.rm = TRUE))
write.csv(rbind(per_prot, data.frame(feature = "pooled", residual_decile = NA, ves_p95 = pooled)),
          snakemake@output[["FLOORS"]], row.names = FALSE)

n_rows <- vapply(fits[pick], function(f) nrow(model.frame(f)), numeric(1))
n_kids <- vapply(fits[pick], function(f) length(unique(model.frame(f)$Subject.ID)), numeric(1))
by_dec <- tapply(per_prot$ves_p95, per_prot$residual_decile, median)
writeLines(c(
  "pVES floor (proteomics, nulisa_proteomics.R model; lmerTest::lmer, REML as in the original fit)",
  sprintf("Proteins with a fit that passes calcVarPart's convergence check (as in the reported table): %d of %d; simulated: %d%s",
          length(fits), length(proteins), length(pick),
          if (length(res) < N_PROT) " (all proteins: fewer than 100)" else " (10 per decile of the Residuals fraction)"),
  sprintf("Samples per protein: median %.0f (range %.0f-%.0f); children: median %.0f (range %.0f-%.0f)",
          median(n_rows), min(n_rows), max(n_rows), median(n_kids), min(n_kids), max(n_kids)),
  sprintf("Simulation rounds per protein: %d", N_SIM),
  sprintf("Pooled pVES floor (p95): %.4f", pooled),
  sprintf("ves_p95 across proteins: %.4f to %.4f", min(per_prot$ves_p95), max(per_prot$ves_p95)),
  sprintf("Median ves_p95 by decile: %.4f (decile %s) to %.4f (decile %s)",
          min(by_dec), names(which.min(by_dec)), max(by_dec), names(which.max(by_dec))),
  sprintf("Share of simulated pVES exactly 0: %.3f; refits with any variance at the boundary (subject or plate; isSingular): %d of %d",
          mean(sim_ves == 0, na.rm = TRUE), n_singular, length(sim_ves)),
  sprintf("Missing simulated pVES (refit failed or rejected by calcVarPart's convergence check): %d of %d",
          sum(is.na(sim_ves)), length(sim_ves)),
  sprintf("Run time of the simulation: %.0f s", secs)
), snakemake@output[["CHECK"]])
