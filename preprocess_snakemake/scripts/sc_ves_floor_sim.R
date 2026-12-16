library(variancePartition)
library(BiocParallel)

register(SerialParam())

# VES floor (single cell), step 2, one cell type: 100 simulation rounds. In each round, one null
# dataset per gene (no subject effect; batch, fixed effects and residual at the fitted values,
# on the real design), refit with the same model, metadata and weights, and VES as in
# enrich_and_renorm_vpar_results.R.

g      <- readRDS(snakemake@input[["GENES"]])
CT_IDX <- as.integer(snakemake@params[["ct_index"]])   # position of the cell type in CELLTYPES
N_SIM  <- as.integer(snakemake@params[["n_sim"]])      # 100
OUT    <- snakemake@output[[1]]
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)

SEED  <- 20261129
meta  <- g$meta
genes <- g$selection$feature
re_groups <- sub("\\.\\(Intercept\\)$", "", colnames(g$theta))   # matched.individual, batch
stopifnot("unexpected random effects" = setequal(re_groups, c("matched.individual", "batch")))
W <- g$weights[genes, , drop = FALSE]                            # weights as lmer used them

compute_ves <- function(vp) {
  vp  <- as.data.frame(vp)
  age <- rowSums(vp[, grep("^X[0-9]+$", colnames(vp)), drop = FALSE])
  setNames(vp$matched.individual / (vp$matched.individual + vp$gender + age + vp$Residuals),
           rownames(vp))
}

one_round <- function(sim) {
  set.seed(SEED + 1000 * CT_IDX + sim)       # one seed per cell type and round
  # expression = fixed effects + fresh batch effects + noise sd sigma/sqrt(w); no subject effect
  Y <- t(sapply(genes, function(gn) {
    sigma <- g$sigma[[gn]]
    sd_re <- g$theta[gn, ] * sigma
    y <- drop(g$X %*% g$beta[gn, ])
    for (k in seq_along(re_groups)) {
      if (re_groups[k] == "matched.individual") next
      f <- factor(meta[[re_groups[k]]])
      y <- y + rnorm(nlevels(f), 0, sd_re[k])[as.integer(f)]
    }
    y + rnorm(length(y), 0, sigma / sqrt(W[gn, ]))
  }))
  dimnames(Y) <- dimnames(W)
  vp <- tryCatch(fitExtractVarPartModel(Y, g$form, meta, weights = W, BPPARAM = SerialParam()),
                 error = function(e) { message("Round ", sim, " failed: ", conditionMessage(e)); NULL })
  if (is.null(vp)) return(rep(NA_real_, length(genes)))
  unname(compute_ves(vp)[genes])             # failed refits are NA
}

t0  <- Sys.time()
out <- sapply(seq_len(N_SIM) - 1, one_round)  # 100 genes x 100 rounds
dimnames(out) <- list(genes, paste0("sim", seq_len(N_SIM) - 1))
attr(out, "fit_seconds") <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
attr(out, "celltype")    <- g$celltype
saveRDS(out, OUT)
