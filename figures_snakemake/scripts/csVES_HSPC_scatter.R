library(dplyr)
library(ggplot2)
library(ggrepel)

# csVES of five cell types (x) against csVES of sorted HSPCs (y), one facet per cell type.
# Points are coloured by category (csC1-C4 genes, high csVES genes in HSPCs, mutual high csVES);
# the regression line and R^2 / p use the genes above both VES floors.

cts <- c("CD8_EM", "NK_CD16hi", "Mono_Classical", "B_Mem", "CD4_Naive")

HSPC_MAX_X <- as.numeric(snakemake@params[["hspc_max_x"]])   # HSPC genes shown where cell-type csVES < this
MUTUAL_MIN <- as.numeric(snakemake@params[["mutual_min"]])   # mutual high: both csVES > this
N_MUTUAL   <- as.integer(snakemake@params[["n_mutual"]])     # mutual genes labelled per facet (closest to diagonal)

# --- variance partition: cell types (x) and sorted HSPC (y) ---
df_varp <- readRDS(snakemake@input[["vpars_renorm"]])
df_varp <- df_varp[df_varp$celltype %in% cts, ]

df_varp_srt <- readRDS(snakemake@input[["vpars_sort_renorm"]])
df_varp_srt <- df_varp_srt[df_varp_srt$celltype == "sorted-HSPC", ]
colnames(df_varp_srt) <- c("HSPC_subject_variance_explained", "HSPC_sex_variance_explained",
                           "HSPC_age_variance_explained", "HSPC_residual_variance_explained",
                           "celltype", "gene")
df_varp_srt$celltype <- NULL

df_varp_merged_filt <- merge(df_varp, df_varp_srt, by = "gene")

# --- stable gene sets ---
stable_genes <- readRDS(snakemake@input[["ultrastab_sc"]])

# category 1: cell-type-specific sets, matched to their facet
set_to_ct <- c("csC3-CD8_EM"    = "CD8_EM",
               "csC3-NK"        = "NK_CD16hi",
               "csC1-Mono"      = "Mono_Classical",
               "csC2-B_Mem"     = "B_Mem",
               "csC4-CD4_Naive" = "CD4_Naive")
stopifnot(setequal(set_to_ct, cts),
          all(c(names(set_to_ct), "all-HSPC") %in% names(stable_genes)))

ct_sets   <- stable_genes[names(set_to_ct)]
stable_df <- data.frame(
  celltype = rep(unname(set_to_ct[names(ct_sets)]), lengths(ct_sets)),
  gene     = unlist(ct_sets, use.names = FALSE)
) %>% dplyr::distinct()

# category 2: one HSPC set, shown per facet only where that cell type's csVES < HSPC_MAX_X
hspc_genes <- unique(stable_genes[["all-HSPC"]])

# --- VES floors (pooled p95 of the null simulation, one per cell type) ---
floors <- read.csv(snakemake@input[["ves_floors"]]) %>%
  dplyr::filter(feature == "pooled") %>%
  dplyr::select(celltype, floor = ves_p95)

hspc_floor <- floors$floor[floors$celltype == "sorted-HSPC"]
ct_floors  <- dplyr::filter(floors, celltype %in% cts)          # one x floor per facet
stopifnot(length(hspc_floor) == 1, setequal(ct_floors$celltype, cts))

# --- categories (all require above both floors) ---
CAT_MUTUAL <- "Mutual high csVES genes"
CAT_HSPC   <- "High csVES genes in HSPCs"
CAT_CSC    <- "csC1-C4 genes"
CAT_LEVELS <- c("other", CAT_MUTUAL, CAT_HSPC, CAT_CSC)        # later levels drawn on top

df_plot <- df_varp_merged_filt %>%
  dplyr::left_join(dplyr::mutate(stable_df, stable = TRUE), by = c("celltype", "gene")) %>%
  dplyr::left_join(ct_floors, by = "celltype") %>%
  dplyr::mutate(
    stable      = !is.na(stable),
    hspc_set    = gene %in% hspc_genes,
    above_floor = subject_variance_explained      > floor &
                  HSPC_subject_variance_explained > hspc_floor,
    category = dplyr::case_when(
      above_floor & stable                                              ~ CAT_CSC,
      above_floor & hspc_set & subject_variance_explained < HSPC_MAX_X  ~ CAT_HSPC,
      subject_variance_explained      > MUTUAL_MIN &
        HSPC_subject_variance_explained > MUTUAL_MIN                    ~ CAT_MUTUAL,
      TRUE                                                              ~ "other"),
    category = factor(category, levels = CAT_LEVELS),
    diag_dist = abs(subject_variance_explained - HSPC_subject_variance_explained)
  ) %>%
  dplyr::group_by(celltype) %>%
  dplyr::mutate(
    mutual_rank = ifelse(category == CAT_MUTUAL,
                         rank(ifelse(category == CAT_MUTUAL, diag_dist, Inf), ties.method = "first"),
                         NA_integer_),
    label_gene  = category %in% c(CAT_CSC, CAT_HSPC) |
                  (category == CAT_MUTUAL & mutual_rank <= N_MUTUAL)
  ) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(category)                                      # coloured points on top

# --- regression per facet (genes above both floors), same fit as geom_smooth ---
df_fit <- dplyr::filter(df_plot, above_floor)

# p-value as a plotmath string: decimal, a %*% 10^b, or < 2.2 %*% 10^-16
fmt_p <- function(p) {
  if (p < .Machine$double.eps) return("italic(p) < 2.2 %*% 10^-16")
  if (p >= 0.001)              return(sprintf("italic(p) == %.3f", p))
  e <- floor(log10(p)); m <- p / 10^e
  sprintf("italic(p) == %.1f %%*%% 10^%d", m, e)
}

reg_stats <- df_fit %>%
  dplyr::group_by(celltype) %>%
  dplyr::group_modify(~ {
    fit <- summary(lm(HSPC_subject_variance_explained ~ subject_variance_explained, data = .x))
    data.frame(slope = fit$coefficients[2, "Estimate"],
               r2    = fit$r.squared,
               p     = fit$coefficients[2, "Pr(>|t|)"],
               n     = nrow(.x))
  }) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(label = sprintf("italic(R)^2 == %.2f*','~~%s", r2, vapply(p, fmt_p, "")))

X_MID <- mean(range(df_plot$subject_variance_explained))        # top-centre position (shared x axis)

# --- tables ---
write.csv(dplyr::left_join(dplyr::select(reg_stats, -label), ct_floors, by = "celltype") %>%
            dplyr::mutate(hspc_floor = hspc_floor),
          snakemake@output[["regression"]], row.names = FALSE)
write.csv(dplyr::select(df_plot, celltype, gene, subject_variance_explained, HSPC_subject_variance_explained,
                        floor, above_floor, stable, hspc_set, category, label_gene),
          snakemake@output[["genes"]], row.names = FALSE)

show <- function(x) capture.output(print(as.data.frame(x), row.names = FALSE))
writeLines(c(
  sprintf("Settings: HSPC_MAX_X = %s, MUTUAL_MIN = %s, N_MUTUAL = %d", HSPC_MAX_X, MUTUAL_MIN, N_MUTUAL),
  sprintf("HSPC floor: %.4f", hspc_floor),
  "", "Regression per cell type (genes above both floors):", show(dplyr::select(reg_stats, -label)),
  "", "Genes per cell-type set:", show(dplyr::count(stable_df, celltype)),
  "", sprintf("all-HSPC set: %d genes, %d found in the data", length(hspc_genes),
              sum(hspc_genes %in% df_varp_merged_filt$gene)),
  "", "Genes per category and cell type:", show(dplyr::count(df_plot, celltype, category)),
  "", "Labelled genes per cell type:", show(dplyr::count(df_plot, celltype, label_gene))
), snakemake@output[["summary"]])

# --- plot ---
LINE_W    <- 0.4
CAT_COL   <- setNames(c("grey55", "darkorange", "steelblue", "black"), CAT_LEVELS)
CAT_SIZE  <- setNames(c(0.6, 1.6, 1.6, 1.6), CAT_LEVELS)
CAT_ALPHA <- setNames(c(0.4, 1,   1,   1  ), CAT_LEVELS)

g <- ggplot(df_plot, aes(x = subject_variance_explained,
                         y = HSPC_subject_variance_explained)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey30", linewidth = LINE_W, linetype = "dashed") +  # identity line
  geom_point(aes(colour = category, size = category, alpha = category)) +
  geom_smooth(data = df_fit,
              method = "lm", formula = y ~ x, se = TRUE,
              colour = "grey20", fill = "grey70", linewidth = 0.6) +
  geom_vline(data = ct_floors, aes(xintercept = floor),
             colour = "red", linewidth = LINE_W, linetype = "dashed") +
  geom_hline(yintercept = hspc_floor,
             colour = "red", linewidth = LINE_W, linetype = "dashed") +
  geom_text(data = ct_floors, aes(x = floor, y = Inf, label = sprintf("floor %.3f", floor)),
            angle = 90, hjust = 1.1, vjust = -0.4, colour = "red", size = 2.5) +
  annotate("text", x = Inf, y = hspc_floor, label = sprintf("HSPC floor %.3f", hspc_floor),
           hjust = 1.05, vjust = -0.5, colour = "red", size = 2.5) +
  geom_text(data = reg_stats, aes(x = X_MID, y = Inf, label = label),
            parse = TRUE, hjust = 0.5, vjust = 1.5, size = 2.8, colour = "grey20") +
  ggrepel::geom_text_repel(data = dplyr::filter(df_plot, label_gene),
                           aes(label = gene, colour = category),
                           size = 2.5, max.overlaps = Inf,
                           min.segment.length = 0, show.legend = FALSE) +
  scale_colour_manual(values = CAT_COL, breaks = rev(CAT_LEVELS), name = NULL) +
  scale_size_manual(values = CAT_SIZE, guide = "none") +
  scale_alpha_manual(values = CAT_ALPHA, guide = "none") +
  facet_wrap(~celltype, nrow = 1) +
  labs(x = "csVES", y = "csVES (HSPCs)") +
  theme_bw() +
  theme(legend.position = "bottom")

set.seed(1)                                                     # ggrepel label placement
ggsave(snakemake@output[["pdf"]], g,
       width = as.numeric(snakemake@params[["width"]]), height = as.numeric(snakemake@params[["height"]]))
