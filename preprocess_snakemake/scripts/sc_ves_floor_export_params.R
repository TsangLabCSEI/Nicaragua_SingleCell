library(edgeR)
library(lme4)
library(lspline)
library(variancePartition)
library(BiocParallel)
library(stringr)

register(SerialParam())

# VES floor (single cell), step 0, one cell type: same data, filters, model and dream weights as
# fit_linear_models_pseudobulk.R. Per gene it keeps the variance fractions plus theta, beta,
# sigma and the mean lmer weight, for the null simulation. fit_linear_models_pseudobulk.R itself
# is not changed, so nothing downstream of it reruns.

PBULK <- snakemake@input[["pbulk_obj"]]
CT    <- snakemake@wildcards[["celltype"]]     # safe name: non-alphanumerics replaced by "_"
OUT   <- snakemake@output[[1]]
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)

safe_name <- function(x) gsub("[^A-Za-z0-9]+", "_", x)

# Read in data ----------------------------------------------------
dge_a <- readRDS(PBULK)
ct    <- names(dge_a)[safe_name(names(dge_a)) == CT]
stopifnot("cell type not found (or not unique) in the pseudobulk object" = length(ct) == 1)
dge <- dge_a[[ct]]
rm(dge_a)

# remove controls (as in fit_linear_models_pseudobulk.R) ----------
dge <- dge[, !is.na(dge$samples$matched.timepoint.age)]
dge <- dge[, dge$samples$matched.timepoint.age!=1]
dge <- dge[, as.numeric(as.character(dge$samples$matched.timepoint.age))<=14]
dge <- dge[, !is.na(dge$samples$matched.timepoint.age)]   # drops the all-NA columns created by non-numeric ages

# make things factors ---------------------------------------------
meta <- dge$samples
meta$matched.individual <- factor(meta$matched.individual)
meta$gender[which(meta$gender=="M")]<-1
meta$gender[which(meta$gender=="F")]<-2
meta$gender <- as.numeric(meta$gender)
meta$age.months <- as.numeric(as.character(meta$matched.timepoint.age))*12
meta$batch <- factor(meta$batch)

X <- elspline(meta$age.months, n = 4)
for(i in 1:4){
  meta[[paste0("X", i)]] <- X[,i]
}

form <- ~ (1|matched.individual) + X1 + X2 + X3 + X4 + (1 | batch) + gender

# Dream weights, as in fit_linear_models_pseudobulk.R
vobjDream <- voomWithDreamWeights(dge, form, meta, suppressWarnings = TRUE)

# Fit: one pass, compact parameters per gene ----------------------
fits <- fitVarPartModel(vobjDream, form, meta, BPPARAM = SerialParam(), fxn = function(fit) list(
  varpart = calcVarPart(fit),            # what fitExtractVarPartModel computes per gene
  theta   = getME(fit, "theta"),         # random-effect SDs relative to sigma
  beta    = fixef(fit),
  sigma   = sigma(fit),
  w_mean  = mean(weights(fit))           # to check the weights lmer used against the dream weights
))
if (is.null(names(fits))) {
  stopifnot("cannot match fits to genes" = length(fits) == nrow(vobjDream))
  names(fits) <- rownames(vobjDream)
}
grab <- function(x) do.call(rbind, lapply(fits, `[[`, x))
num  <- function(x) vapply(fits, `[[`, numeric(1), x)

W <- vobjDream$weights
dimnames(W) <- dimnames(vobjDream$E)

saveRDS(list(celltype = ct,
             varpart  = as.data.frame(grab("varpart")),
             theta    = grab("theta"),
             beta     = grab("beta"),
             sigma    = num("sigma"),
             w_mean   = num("w_mean"),
             weights  = W,               # dream weights, genes x samples
             meta     = meta,
             form     = form),
        OUT)
