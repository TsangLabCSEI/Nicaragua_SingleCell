library(reshape2)
library(ggplot2)
library(tibble)
library(limma)
library(stringr)
library(dplyr)
library(tidyr)
library(ggpubr)
library(ggrepel)
library(gt)

### VES correlation
VESgenes<-readRDS(snakemake@input[["ves_genes"]])
scvpars<-readRDS(snakemake@input[["vpars"]])
scvpars<-scvpars %>% filter(celltype %in% names(which(table(scvpars$celltype)>10000)))
scvpars<-scvpars %>% group_by(gene) %>% summarise(celltype_max = celltype[which.max(subject_variance_explained)], scVESmax=max(subject_variance_explained),scVESmedian=median(subject_variance_explained),scVESmean=mean(subject_variance_explained)) %>% as.data.frame()
rownames(scvpars)<-scvpars$gene

vpars_bulk<-read.csv(snakemake@input[["bulk_ves"]])
rownames(vpars_bulk)<-vpars_bulk$Gene
scvpars$bulkVES<-vpars_bulk[scvpars$gene,]$Subject.ID
scvpars<-scvpars[!is.na(scvpars$bulkVES),]
scvpars$VES<-""
scvpars$VES[scvpars$gene %in% VESgenes$persistent]<-"persistent"
ggplot(data = scvpars, aes(x = bulkVES, y = scVESmax,label=gene, colour=VES)) +
  geom_point() +
  geom_abline(intercept = 0, slope = 1, color = "blue", lwd = 1) +
  geom_density_2d(bins = 25) +
  theme_bw()+
  stat_cor(method = "spearman")+
  geom_label_repel(data=scvpars[(scvpars$scVESmax<0.2)&(scvpars$bulkVES>0.2),],max.overlaps = 100,show.legend = F)

ggsave("data/output/bulk_vs_sc_VES_correlation.pdf",width=7,height=6)

scvpars$VES_level<-"VES < 0.1"
scvpars$VES_level[scvpars$bulkVES>0.1]<-"0.1 < VES <= 0.25"
scvpars$VES_level[scvpars$bulkVES>0.25]<-"0.25 < VES <= 0.5"
scvpars$VES_level[scvpars$bulkVES>0.5]<-"VES > 0.5"

ggplot(data = scvpars, aes(x = bulkVES, y = scVESmax,label=gene, colour=VES_level)) +
  geom_point() +
  geom_abline(intercept = 0, slope = 1, color = "blue", lwd = 1) +
  theme_bw()+
  stat_cor(method = "spearman")

ggsave("data/output/bulk_vs_sc_VES_correlation_segmented.pdf",width=7,height=6)


### bulk and sc age-trend agreement
age_gene_df_bulk<-read.csv(snakemake@input[["age_gene_df_bulk"]])
age_gene_df_bulk<-age_gene_df_bulk[age_gene_df_bulk$adj.P.Val<=0.05,]
age_gene_df_bulk$age_mean_coeff <- apply(age_gene_df_bulk[paste0("X",seq(1,4))], 1, function(x) x[which.max(abs(x))])
#age_gene_df_bulk$age_mean_coeff<-rowMeans(age_gene_df_bulk[paste0("X",seq(1,8))])
age_gene_df<-age_gene_df_bulk
age_gene_df$bulk_age_trend<-"Up"
age_gene_df$bulk_age_trend[age_gene_df$age_mean_coeff<0]<-"Down"

age_summary<-c(sum(table(age_gene_df$bulk_age_trend)),table(age_gene_df$bulk_age_trend)["Up"],table(age_gene_df$bulk_age_trend)["Down"])
names(age_summary)<-c("Age-associated genes","Age-increasing genes","Age-decreasing genes")


sc_gene_fit_list<-readRDS(snakemake@input[["sc_gene_fit_list"]])
toptab_list <- lapply(sc_gene_fit_list, function(fit){
		topTable(fit, coef = "age", number = Inf) %>%
		rownames_to_column("gene")})
toptab_list_df<-do.call(rbind,toptab_list)
toptab_list_df$celltype<-sapply(rownames(toptab_list_df),function(x){str_split_i(x,"\\.",1)})
toptab_list_df$sc_age_trend<-"Up"
toptab_list_df$sc_age_trend[toptab_list_df$t<0]<-"Down"
toptab_list_df<-toptab_list_df[toptab_list_df$adj.P.Val<=0.05,]
age_gene_df_sc<-toptab_list_df[c("gene","sc_age_trend")] %>% group_by(gene) %>% summarize(majority_age_trend = names(sort(table(sc_age_trend), decreasing = TRUE))[1]) %>% ungroup()

age_summary_sc<-c(sum(table(age_gene_df_sc$majority_age_trend)),table(age_gene_df_sc$majority_age_trend)["Up"],table(age_gene_df_sc$majority_age_trend)["Down"])
names(age_summary_sc)<-c("Age-associated genes","Age-increasing genes","Age-decreasing genes")

age_gene_df_merged<-merge(toptab_list_df,age_gene_df[c("gene","bulk_age_trend")],all = TRUE)
age_gene_df_merged<-na.omit(age_gene_df_merged)
ups<-length(unique(age_gene_df_merged$gene[(age_gene_df_merged$sc_age_trend=="Up")&(age_gene_df_merged$bulk_age_trend=="Up")]))
dns<-length(unique(age_gene_df_merged$gene[(age_gene_df_merged$sc_age_trend=="Down")&(age_gene_df_merged$bulk_age_trend=="Down")]))
disc<-unique(age_gene_df_merged$gene[age_gene_df_merged$sc_age_trend!=age_gene_df_merged$bulk_age_trend])
conc<-unique(age_gene_df_merged$gene[age_gene_df_merged$sc_age_trend==age_gene_df_merged$bulk_age_trend])
disc<-setdiff(disc,conc)

age_summary_merged_any<-c(length(unique(age_gene_df_merged$gene)),"-","-")
names(age_summary_merged_any)<-c("Age-associated genes","Age-increasing genes","Age-decreasing genes")

age_summary_merged<-c(paste0(as.character(ups+dns)," (",as.character(round((ups+dns)/length(unique(age_gene_df_merged$gene)),2)*100)," %)"),as.character(ups),as.character(dns))
names(age_summary_merged)<-c("Age-associated genes","Age-increasing genes","Age-decreasing genes")

merged_disc=length(intersect(disc,names(which(table(age_gene_df_merged$gene[age_gene_df_merged$sc_age_trend!=age_gene_df_merged$bulk_age_trend])==1))))
age_summary_merged_disc<-c(paste0(merged_disc," (",as.character(round(merged_disc/length(unique(age_gene_df_merged$gene)),2)*100)," %)"),"-","-")
names(age_summary_merged_disc)<-c("Age-associated genes","Age-increasing genes","Age-decreasing genes")

merged_disc_ct=length(intersect(disc,names(which(table(age_gene_df_merged$gene[age_gene_df_merged$sc_age_trend!=age_gene_df_merged$bulk_age_trend])>1))))
age_summary_merged_disc_ct<-c(paste0(merged_disc_ct," (",as.character(round(merged_disc_ct/length(unique(age_gene_df_merged$gene)),2)*100)," %)"),"-","-")
names(age_summary_merged_disc_ct)<-c("Age-associated genes","Age-increasing genes","Age-decreasing genes")

age_summary_all<-rbind(age_summary,age_summary_sc,age_summary_merged_any,age_summary_merged,age_summary_merged_disc,age_summary_merged_disc_ct)
rownames(age_summary_all)<-c("Bulk","Single Cell (any celltype)","Both any direction (any celltype)","Both same direction (any celltype)","Conflicting direction (one celltype)","Conflicting direction (multiple celltypes)")

tab<-gt(as.data.frame(age_summary_all),rownames_to_stub=T)
gtsave(tab,"data/output/table_bulk_sc_age_trend_agreement.html")
