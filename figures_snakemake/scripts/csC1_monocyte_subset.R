## csC1 monocyte-specific subset (174 genes) and the plots that evaluate it.
## Shortened from notebooks/mixture_vs_celltype_module_scores.Rmd (Part A) and fig5_partD_adjusted.Rmd,
## fig5_partE_checks.Rmd, fig5_partF_genelists.Rmd (Parts D-F); same inputs, samples, seeds and tests,
## but gene-set scores are mean z-scores instead of GSVA.
##  1. samples, age/sex adjustment, cell-type fractions
##  2. csC1 subset: genes whose all-cells counts come for at least half from classical monocytes
##     (share_source >= 0.5); gene list and gene-set table
##  3. mean z-scores of the real gene sets; random gene sets matched on expression (and, for the subset, on share_source)
##  4. state / abundance rankings of the all-cells genes, signed fgsea, percentile among the random sets, split halves
##  5. outputs: results table and five plots (each PDF with a csv of the same name)
## Random gene sets enter only as gene lists for fgsea, so they are not scored.

suppressPackageStartupMessages({
  library(edgeR); library(limma); library(fgsea); library(splines)
  library(dplyr); library(ggplot2)
})

## ---- settings (Snakemake params override these defaults) ----
P <- list(child_col = "matched.individual", ncell_col = "n_barcodes", exclude_children = "Control",
          age_col = "matched.timepoint.age", sex_col = "gender", age_df = 2,
          mixture_element = NULL, unsorted_col = NULL, unsorted_values = NULL,
          n_random = 200, random_seed = 1, n_expr_bins = 10, n_splits = 20, n_random_split = 200,
          split_random_seed = 1000, fgsea_seed = 123, fgsea_min_size = 15, fgsea_max_size = 1000,
          subset_share = 0.5, share_window = 0.1, subset_seed = 1,
          expected_full = 243, expected_subset = 174,
          nk_types = c("NK_CD16hi", "NK_CD56hiCD16lo", "NK_proliferating"),
          mono_types = c("Mono_Classical", "Mono_NonClassical"), dc_types = c("cDC", "pDC"),
          not_cells = c("Platelet", "Platelets", "unlabeled", "doublets"), kir_pattern = "^KIR[23]D")
P <- modifyList(P, as.list(snakemake@params))
IN <- snakemake@input; OUT <- snakemake@output
SOURCE_CT <- list(csC1 = "Mono_Classical", csC2 = c("B_Naive", "B_Mem"),
                  csC3 = c("CD8_EM", "CD4_CM", "NK_CD16hi"), csC4 = c("CD8_Naive", "CD4_Naive", "NK_CD16hi"))

## ---- helpers ----
normalize_like_fig3 <- function(eset) {
  si <- eset$samples
  keep <- filterByExpr(eset, group = si$gender, min.count = 2, min.prop = 0.5)
  eset <- calcNormFactors(eset[keep, , keep.lib.sizes = FALSE])
  si$gender <- ifelse(is.na(si$gender), "Control", as.character(si$gender))
  design <- model.matrix(~ 0 + gender, si)
  E <- voom(eset, design = design, plot = FALSE)$E
  eset$normalizedExpr <- removeBatchEffect(E, batch = eset$samples$batch, covariates = eset$samples[[P$ncell_col]], design = design)
  eset
}
## mean z-score: each gene standardised across the samples of expr, averaged over the set's genes
## (genes without variation are left out; sets with fewer than 2 genes are dropped)
mean_z_scores <- function(expr, sets) {
  sets <- lapply(sets, intersect, rownames(expr)); sets <- sets[lengths(sets) >= 2]
  g <- unique(unlist(sets)); E <- expr[g, , drop = FALSE]
  sdv <- apply(E, 1, sd); Z <- (E - rowMeans(E)) / sdv; Z[sdv == 0, ] <- NA
  sc <- do.call(rbind, lapply(sets, function(s) colMeans(Z[s, , drop = FALSE], na.rm = TRUE)))
  dimnames(sc) <- list(names(sets), colnames(expr)); sc
}
child_means <- function(E, s) {
  kid <- factor(child_of[s], levels = unique(child_of[s]))
  sweep(t(rowsum(t(E[, s, drop = FALSE]), kid, reorder = TRUE)), 2, as.numeric(table(kid)), "/")
}
keep_var <- function(M) M[apply(M, 1, function(x) sd(x) > 0), , drop = FALSE]
cmv <- function(v, kf) as.numeric(tapply(v, kf, mean))
## moderated t of v given covariates W, on child means
rank_stat <- function(M, v, W = NULL) {
  X <- if (is.null(W)) model.matrix(~ v) else model.matrix(~ v + W)
  t <- eBayes(lmFit(M, X))$t[, 2]; t[is.finite(t)]
}
## signed fgsea (settings of Fig. 5D/5F) of the real set with its random sets -> NES, percentile among the random sets
test_in <- function(t, real, rand) {
  set.seed(P$fgsea_seed)
  r <- as.data.frame(fgsea(c(list(.real = real), rand), t + runif(length(t), -1e-8, 1e-8), minSize = P$fgsea_min_size,
                           maxSize = P$fgsea_max_size, scoreType = "std", eps = 0))
  re <- r$NES[r$pathway == ".real"]; rn <- r$NES[r$pathway != ".real"]
  data.frame(nes = if (length(re)) re else NA_real_,
             random_set_percentile = if (length(re) && length(rn)) mean(rn < re) else NA_real_, n_random_tested = length(rn))
}

## ---- 1. data, samples, age/sex adjustment ----
sigs <- readRDS(IN$signatures)[names(SOURCE_CT)]
ct_list <- readRDS(IN$celltype_pbulk)
mix <- readRDS(IN$mixture_pbulk)
if (!inherits(mix, "DGEList")) mix <- if (is.null(P$mixture_element)) mix[[1]] else mix[[P$mixture_element]]
if (is.null(mix$normalizedExpr)) mix <- normalize_like_fig3(mix)
ms <- mix$samples
keep <- !(as.character(ms[[P$child_col]]) %in% P$exclude_children) & !is.na(ms[[P$child_col]])
if (!is.null(P$unsorted_col)) keep <- keep & as.character(ms[[P$unsorted_col]]) %in% as.character(P$unsorted_values)
samples <- rownames(ms)[keep]
mixE <- mix$normalizedExpr[, samples, drop = FALSE]
child_of <- setNames(as.character(ms[samples, P$child_col]), samples)
total_cells <- setNames(ms[samples, P$ncell_col], samples)
ct_expr <- function(ct) { e <- ct_list[[ct]]$normalizedExpr; e[, intersect(samples, colnames(e)), drop = FALSE] }
ct_ncells <- function(ct) { si <- ct_list[[ct]]$samples; setNames(si[[P$ncell_col]], rownames(si)) }

cov_tab <- data.frame(age = suppressWarnings(as.numeric(as.character(ms[samples, P$age_col]))),
                      sex = as.character(ms[samples, P$sex_col]), row.names = samples)
if (anyNA(cov_tab$age) || anyNA(cov_tab$sex)) stop("age or sex missing for some analysis samples")
adj_X <- function(s) {
  cv <- cov_tab[s, , drop = FALSE]; X <- cbind(1, ns(cv$age, df = P$age_df))
  if (length(unique(cv$sex)) > 1) X <- cbind(X, model.matrix(~ factor(sex), cv)[, -1, drop = FALSE])
  X
}
resid_mat <- function(M, s = colnames(M)) { M <- M[, s, drop = FALSE]; R <- t(qr.resid(qr(adj_X(s)), t(M))); dimnames(R) <- dimnames(M); R }
resid_vec <- function(v, s) setNames(as.numeric(qr.resid(qr(adj_X(s)), as.numeric(v))), s)
mixE_adj <- resid_mat(mixE)

## cell-type fractions (absent cell type = 0 cells)
ct_names <- names(ct_list)
GROUPS <- list(nk = intersect(P$nk_types, ct_names), mono = intersect(P$mono_types, ct_names),
               lymph = setdiff(ct_names, c(P$mono_types, P$dc_types, P$not_cells)))
ct_counts <- sapply(ct_names, function(ct) { n <- ct_ncells(ct)[samples]; n[is.na(n)] <- 0; as.numeric(n) })
rownames(ct_counts) <- samples
grp_frac <- function(cts) setNames(rowSums(ct_counts[, cts, drop = FALSE]) / total_cells[samples], samples)

## signature / source cell type pairs, genes analysed per pair, expression bins
pairs <- do.call(rbind, lapply(names(SOURCE_CT), function(s) data.frame(signature = s, source = SOURCE_CT[[s]])))
pairs$pair <- paste(pairs$signature, pairs$source, sep = "|")
all_sig_genes <- unique(unlist(sigs))
expr_cache <- setNames(lapply(unique(pairs$source), ct_expr), unique(pairs$source))
pair_sets <- setNames(lapply(seq_len(nrow(pairs)), function(i)
  intersect(sigs[[pairs$signature[i]]], intersect(rownames(expr_cache[[pairs$source[i]]]), rownames(mixE)))), pairs$pair)
bin_by_pair <- list(); mu_by_pair <- list()
for (i in seq_len(nrow(pairs))) {
  ctE <- expr_cache[[pairs$source[i]]]; universe <- intersect(rownames(ctE), rownames(mixE))
  mu <- rowMeans(ctE[universe, , drop = FALSE])
  br <- unique(quantile(mu, seq(0, 1, length.out = P$n_expr_bins + 1)))
  bin_by_pair[[pairs$pair[i]]] <- setNames(cut(mu, br, include.lowest = TRUE, labels = FALSE), universe)
  mu_by_pair[[pairs$pair[i]]] <- mu
}

## ---- 2. csC1 subset: share of each gene's counts from classical monocytes ----
pr1 <- "csC1|Mono_Classical"
s1 <- intersect(colnames(expr_cache$Mono_Classical), colnames(mixE))
u1 <- names(bin_by_pair[[pr1]])
u1 <- u1[u1 %in% rownames(mix$counts) & u1 %in% rownames(ct_list$Mono_Classical$counts)]
sh <- ct_list$Mono_Classical$counts[u1, s1, drop = FALSE] / mix$counts[u1, s1, drop = FALSE]
sh[!is.finite(sh)] <- NA
shr1 <- rowMeans(sh, na.rm = TRUE)
full1 <- pair_sets[[pr1]]
sub1 <- full1[!is.na(shr1[full1]) & shr1[full1] >= P$subset_share]          # signature order (for the random draws)
if (length(full1) != P$expected_full || length(sub1) != P$expected_subset)
  stop(sprintf("csC1: %d genes analysed (expected %d), subset %d (expected %d)", length(full1), P$expected_full, length(sub1), P$expected_subset))
sub_label <- sprintf("%d-gene subset", length(sub1))

gs_tab <- bind_rows(lapply(names(sigs), function(g) {
  d <- data.frame(gene_set = g, gene = sigs[[g]],
                  in_analysis = sigs[[g]] %in% unique(unlist(pair_sets[pairs$pair[pairs$signature == g]])))
  if (g == "csC1") mutate(d, in_analysis = gene %in% full1, share_source = unname(shr1[gene]), in_subset = gene %in% sub1)
  else mutate(d, share_source = NA_real_, in_subset = NA)
}))
write.csv(gs_tab, OUT$gene_sets, row.names = FALSE)
writeLines(sort(sub1), OUT$subset_genes)

## ---- 3. scores of the real gene sets; random gene sets ----
## Control 2: per signature gene one random non-signature gene of the same expression bin
draw_control2 <- function(pr, genes) {
  bin <- bin_by_pair[[pr]]; pool <- split(setdiff(names(bin), all_sig_genes), bin[setdiff(names(bin), all_sig_genes)])
  need <- table(bin[genes]); set.seed(P$random_seed)
  setNames(lapply(seq_len(P$n_random), function(k) unlist(lapply(names(need), function(b) sample(pool[[b]], need[[b]])), use.names = FALSE)),
           sprintf("%s#rand%03d", pr, seq_len(P$n_random)))
}
random_sets <- setNames(lapply(pairs$pair, function(pr) draw_control2(pr, pair_sets[[pr]])), pairs$pair)
score_ct_adj <- lapply(setNames(names(expr_cache), names(expr_cache)), function(ct) resid_mat(mean_z_scores(expr_cache[[ct]], pair_sets)))
mix_s <- colnames(mixE)

## random sets of the subset: per gene one gene of the same expression bin with share_source within share_window
bin1 <- bin_by_pair[[pr1]]; mu1 <- mu_by_pair[[pr1]]; pool1 <- setdiff(names(bin1), all_sig_genes)
cands1 <- setNames(lapply(sub1, function(g) {
  cc <- intersect(pool1[bin1[pool1] == bin1[[g]]], inwin <- pool1[!is.na(shr1[pool1]) & abs(shr1[pool1] - shr1[[g]]) <= P$share_window])
  if (length(cc)) cc else if (length(inwin)) inwin[order(abs(mu1[inwin] - mu1[[g]]))][seq_len(min(10, length(inwin)))] else
    pool1[order(abs(shr1[pool1] - shr1[[g]]))][1:10]
}), sub1)
set.seed(P$subset_seed)
rs1 <- setNames(lapply(seq_len(P$n_random), function(k) {
  chosen <- character(0)
  for (g in sub1) { cc <- setdiff(cands1[[g]], chosen); if (!length(cc)) cc <- cands1[[g]]; chosen <- c(chosen, cc[sample.int(length(cc), 1)]) }
  chosen
}), sprintf("rand%03d", seq_len(P$n_random)))

## per pair: samples, child means of the all-cells data, state score, covariates (all age/sex-adjusted)
make_ctx <- function(pr, st_scores = score_ct_adj[[pairs$source[match(pr, pairs$pair)]]], set = pr) {
  i <- match(pr, pairs$pair); src <- pairs$source[i]
  s <- intersect(colnames(st_scores), mix_s); kf <- factor(child_of[s], levels = unique(child_of[s]))
  fr <- function(v) cmv(resid_vec(v[s], s), kf)
  list(pr = pr, i = i, src = src, s = s, kf = kf, M = keep_var(child_means(mixE_adj, s)), x = cmv(st_scores[set, s], kf),
       cov = list(`source fraction` = fr(ct_ncells(src)[s] / total_cells[s]), `NK fraction` = fr(grp_frac(GROUPS$nk)),
                  `total monocytes` = fr(grp_frac(GROUPS$mono)), lymphocytes = fr(grp_frac(GROUPS$lymph))))
}
CTX <- setNames(lapply(pairs$pair, make_ctx), pairs$pair)
ctx1 <- CTX[[pr1]]
W_of <- function(ctx, covs) if (!length(covs)) NULL else do.call(cbind, ctx$cov[covs])

## ---- 4. tests ----
rank_test <- function(ctx, genes, rand, covs, stand_in = "state", st = ctx$x) {
  W <- W_of(ctx, covs)
  t <- if (stand_in == "state") rank_stat(ctx$M, st, W) else rank_stat(ctx$M, ctx$cov$`source fraction`, W)
  test_in(t, genes, rand)
}
## split halves: score half a, test half b; random halves per expression bin ("bin") or the matched genes ("pos")
split_test <- function(ctx, genes, rand, covs, rand_mode = "bin") {
  halves <- lapply(seq_len(P$n_splits), function(j) { set.seed(j); a <- sample(genes, floor(length(genes) / 2)); list(a = a, b = setdiff(genes, a)) })
  sc_adj <- resid_mat(mean_z_scores(expr_cache[[ctx$src]], setNames(lapply(halves, `[[`, "a"), sprintf("split%02d", seq_len(P$n_splits)))))
  r <- do.call(rbind, lapply(seq_len(P$n_splits), function(j) {
    b <- halves[[j]]$b
    rh <- if (rand_mode == "bin") {
      bin <- bin_by_pair[[ctx$pr]]; need <- table(bin[b]); set.seed(P$split_random_seed + j)
      setNames(lapply(rand, function(r) unlist(lapply(names(need), function(k) { g <- r[bin[r] == k]; g[sample.int(length(g), need[[k]])] }),
                                               use.names = FALSE)), sprintf("rhalf%03d", seq_along(rand)))
    } else lapply(rand[seq_len(min(P$n_random_split, length(rand)))], function(x) unique(x[match(b, genes)]))
    rank_test(ctx, b, rh, covs, "state", st = cmv(sc_adj[sprintf("split%02d", j), ctx$s], ctx$kf))
  }))
  data.frame(nes = median(r$nes, na.rm = TRUE), random_set_percentile = median(r$random_set_percentile, na.rm = TRUE),
             n_random_tested = median(r$n_random_tested), n_genes = length(halves[[1]]$b))
}
RES <- list()
add <- function(panel, ctx, gene_set, covs, test, r) RES[[length(RES) + 1]] <<- cbind(data.frame(
  panel = panel, signature = pairs$signature[ctx$i], cell_type = ctx$src, gene_set = gene_set,
  covariates = if (!length(covs)) "none" else paste(covs, collapse = " + "), test = test), r)
run_state <- function(panel, ctx, gene_set, genes, rand, covs, rand_mode = "bin") {
  add(panel, ctx, gene_set, covs, "state ranking", cbind(rank_test(ctx, genes, rand, covs), n_genes = length(genes)))
  add(panel, ctx, paste0(gene_set, ", split half"), covs, "state ranking", split_test(ctx, genes, rand, covs, rand_mode))
}

## (b) all pairs: state ranking given the source fraction (all genes, split halves), abundance ranking
for (pr in pairs$pair) {
  ctx <- CTX[[pr]]
  run_state("b", ctx, "full set", pair_sets[[pr]], random_sets[[pr]], "source fraction")
  add("b", ctx, "full set", character(0), "abundance ranking", cbind(rank_test(ctx, pair_sets[[pr]], random_sets[[pr]], character(0), "abundance"),
                                                                       n_genes = length(pair_sets[[pr]])))
}
## (d) csC1 full set and subset; the subset's all-genes test uses the full set's state ranking
for (cv in list("source fraction", "total monocytes", c("lymphocytes", "total monocytes"))) {
  if (!identical(cv, "source fraction")) run_state("d", ctx1, "full set", full1, random_sets[[pr1]], cv)
  add("d", ctx1, sub_label, cv, "state ranking", cbind(rank_test(ctx1, sub1, lapply(rs1, unique), cv), n_genes = length(sub1)))
  add("d", ctx1, paste0(sub_label, ", split half"), cv, "state ranking", split_test(ctx1, sub1, rs1, cv, "pos"))
}
## (e) csC3 in CD8_EM and CD4_CM: full set with five covariate choices; without KIR genes, none and source fraction
E_PAIRS <- c("csC3|CD8_EM", "csC3|CD4_CM")
kir <- grep(P$kir_pattern, sigs$csC3, value = TRUE)
for (pr in E_PAIRS) {
  ctx <- CTX[[pr]]
  for (cv in list(character(0), "NK fraction", c("NK fraction", "source fraction"), c("lymphocytes", "total monocytes")))
    run_state("e", ctx, "full csC3", pair_sets[[pr]], random_sets[[pr]], cv)
  red <- setdiff(pair_sets[[pr]], kir); red_rand <- draw_control2(pr, red)
  ctx_red <- make_ctx(pr, resid_mat(mean_z_scores(expr_cache[[ctx$src]], setNames(list(red), "noKIR"))), "noKIR")
  for (cv in list(character(0), "source fraction")) run_state("e", ctx_red, "csC3 without KIR", red, red_rand, cv)
}
res <- bind_rows(RES)
## the source-fraction rows of (b) are also part of (d) and (e)
res <- bind_rows(res, res %>%
  filter(panel == "b", test == "state ranking", signature == "csC1" | paste(signature, cell_type, sep = "|") %in% E_PAIRS) %>%
  mutate(panel = ifelse(signature == "csC1", "d", "e"), gene_set = ifelse(signature == "csC1", gene_set, sub("full set", "full csC3", gene_set))))

## (f) per-child scores: csC3 in CD8_EM; csC1 subset with the total monocyte fraction removed from both scores
mix_f <- resid_mat(mean_z_scores(mixE, list(csC3 = pair_sets[["csC3|CD8_EM"]], sub = sub1)))
c8 <- CTX[["csC3|CD8_EM"]]
sub_mono <- resid_mat(mean_z_scores(expr_cache$Mono_Classical, list(sub = sub1)))
q <- qr(cbind(1, ctx1$cov$`total monocytes`))
dfp <- rbind(
  data.frame(panel = "csC3 | CD8_EM", child = levels(c8$kf), celltype_score = c8$x, mixture_score = cmv(mix_f["csC3", c8$s], c8$kf)),
  data.frame(panel = sprintf("csC1 %d genes | Mono_Classical, total monocyte fraction removed", length(sub1)), child = levels(ctx1$kf),
             celltype_score = qr.resid(q, cmv(sub_mono["sub", ctx1$s], ctx1$kf)), mixture_score = qr.resid(q, cmv(mix_f["sub", ctx1$s], ctx1$kf))))
lab <- dfp %>% group_by(panel) %>% summarise(r = cor(celltype_score, mixture_score), n = n(), .groups = "drop")
res <- bind_rows(res, lab %>% transmute(gene_set = panel, signature = ifelse(grepl("^csC3", panel), "csC3", "csC1"),
                                        cell_type = ifelse(grepl("^csC3", panel), "CD8_EM", "Mono_Classical"),
                                        covariates = ifelse(grepl("^csC3", panel), "none", "total monocytes"),
                                        test = "between-children r", r = r, panel = "f"))
write.csv(res, OUT$results, row.names = FALSE)

## ---- 5. plots ----
pct_plot <- function(d, x, colour, facet = NULL, title = "") {
  g <- ggplot(d, aes(x = .data[[x]], y = random_set_percentile, colour = .data[[colour]])) +
    geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey60") +
    geom_point(position = position_dodge(width = 0.5), size = 2.5) + scale_y_continuous(limits = c(0, 1)) +
    labs(y = "percentile among the random sets", x = NULL, colour = NULL, title = title) +
    theme_bw() + theme(axis.text.x = element_text(angle = 30, hjust = 1), plot.margin = margin(5.5, 5.5, 5.5, 30))
  if (!is.null(facet)) g <- g + facet_wrap(facet)
  g
}
save_panel <- function(g, d, f, w, h) { ggsave(f, g, width = w, height = h); write.csv(d, sub("\\.pdf$", ".csv", f), row.names = FALSE) }

db <- res %>% filter(panel == "b") %>%
  mutate(pair = paste(signature, cell_type, sep = " | "),
         ranking = ifelse(test == "state ranking", "state ranking, given the fraction", "abundance ranking"),
         test_set = ifelse(grepl("split half", gene_set), "split half", "all genes"))
db$pair <- factor(db$pair, unique(db$pair))
save_panel(pct_plot(db, "pair", "test_set", facet = "ranking", title = "All gene sets, age- and sex-adjusted (mean z-scores)"),
           db, OUT$panel_b, 10, 5)

dc <- gs_tab %>% filter(gene_set == "csC1", in_analysis) %>% select(gene, share_source, in_subset)
gc_ <- ggplot(dc, aes(share_source)) + geom_histogram(binwidth = 0.025, boundary = 0, fill = "grey55", colour = "white") +
  geom_vline(xintercept = P$subset_share, colour = "firebrick") +
  labs(x = "share of the gene's counts in the all-cells pseudobulk from classical monocytes", y = "genes",
       title = sprintf("csC1, %d genes; %d at or above %s", nrow(dc), sum(dc$in_subset), P$subset_share)) + theme_bw()
save_panel(gc_, dc, OUT$panel_c, 6, 4)

COVLAB_D <- c(`source fraction` = "classical monocyte fraction", `total monocytes` = "total monocyte fraction",
              `lymphocytes + total monocytes` = "lymphocyte + total monocyte fractions")
D_X <- c("full set, all genes", "full set, split half", "subset, all genes", "subset, split half")
dd <- res %>% filter(panel == "d") %>%
  mutate(covariate = factor(COVLAB_D[covariates], COVLAB_D),
         x = factor(paste(ifelse(grepl("subset", gene_set), "subset", "full set"),
                          ifelse(grepl("split half", gene_set), "split half", "all genes"), sep = ", "), D_X))
save_panel(pct_plot(dd, "x", "covariate", title = "csC1 state ranking (mean z-scores)"), dd, OUT$panel_d, 8, 4.5)

E_COV <- c("none", "source fraction", "NK fraction", "NK fraction + source fraction", "lymphocytes + total monocytes")
E_X <- c("full csC3, all genes", "full csC3, split half", "csC3 without KIR, all genes", "csC3 without KIR, split half")
de <- res %>% filter(panel == "e") %>%
  mutate(covariate = factor(covariates, E_COV),
         x = factor(paste(ifelse(grepl("without KIR", gene_set), "csC3 without KIR", "full csC3"),
                          ifelse(grepl("split half", gene_set), "split half", "all genes"), sep = ", "), E_X))
save_panel(pct_plot(de, "x", "covariate", facet = "cell_type", title = "csC3 state ranking (mean z-scores)"), de, OUT$panel_e, 10, 5)

gf <- ggplot(dfp, aes(celltype_score, mixture_score)) + geom_point(size = 2) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey40", linewidth = 0.5) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = sprintf("r = %.2f, n = %d children", r, n)), hjust = -0.1, vjust = 1.5, inherit.aes = FALSE) +
  facet_wrap(~ panel, scales = "free") + labs(x = "cell-type score (mean z)", y = "all-cells score (mean z)") + theme_bw()
save_panel(gf, dfp, OUT$panel_f, 10, 4.5)
sessionInfo()
