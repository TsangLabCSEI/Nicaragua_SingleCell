library(lme4)

# VES floor (single cell), step 1, one cell type: pick 100 genes (10 per decile of the Residuals
# fraction, evenly spaced within each decile) and keep only what the simulation needs. Checks
# run here, before any simulation.

p      <- readRDS(snakemake@input[["PARAMS"]])
vpars  <- readRDS(snakemake@input[["VPARS"]])     # vpars_out of fit_linear_models_pseudobulk.R
renorm <- readRDS(snakemake@input[["RENORM"]])    # vpars_object_renorm of enrich_and_renorm_vpar_results.R
OUT    <- snakemake@output[["GENES"]]
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)

N.GENES <- 100
ct   <- p$celltype
meta <- p$meta
form <- p$form

# VES as in enrich_and_renorm_vpar_results.R: subject / (subject + sex + age + residual)
compute_ves <- function(vp) {
  vp  <- as.data.frame(vp)
  age <- rowSums(vp[, grep("^X[0-9]+$", colnames(vp)), drop = FALSE])
  setNames(vp$matched.individual / (vp$matched.individual + vp$gender + age + vp$Residuals),
           rownames(vp))
}

# 10 genes per decile of the Residuals fraction
res  <- setNames(p$varpart[, "Residuals"], rownames(p$varpart))
stopifnot("fewer than 100 genes in this cell type" = length(res) >= N.GENES)
dec  <- dplyr::ntile(res, 10)
names(dec) <- names(res)
pick <- unlist(lapply(1:10, function(d) {
  g <- names(sort(res[dec == d]))
  g[round(seq(1, length(g), length.out = N.GENES / 10))]
}))

# Checks ----------------------------------------------------------------------------------
old  <- as.data.frame(vpars[[ct]])
cols <- colnames(p$varpart)
stopifnot("export is not the same model as the existing vpars_out table" =
  all(cols %in% colnames(old)) && all(pick %in% rownames(old)) &&
  isTRUE(all.equal(as.matrix(p$varpart[pick, cols]), as.matrix(old[pick, cols]),
                   tolerance = 1e-6, check.attributes = FALSE)))
# renorm rows of this cell type are in the same order as the rows of vpars[[ct]]
ren <- renorm[renorm$celltype == ct, ]
stopifnot("renorm table does not line up with vpars_out" = nrow(ren) == nrow(old))
ves_reported <- setNames(ren$subject_variance_explained, rownames(old))
stopifnot("VES definition does not match the reported VES" =
  isTRUE(all.equal(unname(compute_ves(p$varpart[pick, ])), unname(ves_reported[pick]), tolerance = 1e-8)))

# Weights as lmer used them. Older variancePartition scales each gene's weights to mean 1 before
# lmer; newer versions may not. Decide from the mean lmer weight saved in the export.
W_raw <- p$weights[pick, , drop = FALSE]
if (isTRUE(all.equal(unname(p$w_mean[pick]), rep(1, length(pick)), tolerance = 1e-6))) {
  W <- W_raw / rowMeans(W_raw); weight_mode <- "dream weights scaled to mean 1 per gene"
} else if (isTRUE(all.equal(unname(p$w_mean[pick]), unname(rowMeans(W_raw)), tolerance = 1e-6))) {
  W <- W_raw; weight_mode <- "dream weights as they are"
} else stop("lmer weights are neither the dream weights nor the dream weights scaled to mean 1")

stopifnot("Missing values: lmer would have dropped samples" =
  all(complete.cases(meta[, all.vars(form)])))
stopifnot("weights and metadata are not in the same sample order" =
  identical(rownames(meta), colnames(p$weights)))

# Fixed-effect design exactly as lme4 builds it, aligned with the saved beta
X <- lFormula(update(form, .y ~ .), data = cbind(meta, .y = rnorm(nrow(meta))))$X
stopifnot("fixed-effect design does not match the saved beta" =
  identical(colnames(X), colnames(p$beta)))

saveRDS(list(celltype = ct, weight_mode = weight_mode,
             selection = data.frame(celltype = ct, feature = pick, residual_decile = dec[pick],
                                    stringsAsFactors = FALSE),
             theta   = p$theta[pick, , drop = FALSE],
             beta    = p$beta[pick, , drop = FALSE],
             sigma   = p$sigma[pick],
             weights = W,
             X = X, meta = meta, form = form),
        OUT)
