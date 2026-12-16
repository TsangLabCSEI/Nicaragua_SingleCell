library(stats)
library(stringr)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(lme4)
library(lmerTest)
library(variancePartition)
library(matrixStats)
library(dplyr)
library(tidyr)
library(edgeR)
library(circlize)
library(ComplexHeatmap)
library(ggcorrplot)
library(patchwork)
library(viridis)

### read input
df_rq<-read.csv(snakemake@input[["RQ_data"]])
df_aq<-read.csv(snakemake@input[["AQ_data"]])
metadata<-read.csv(snakemake@input[["meta_data"]])
tech_meta<-read.csv(snakemake@input[["tech_data"]])

science_data<-read.csv(snakemake@input[["science_data"]])
science_data_age<-read.csv(snakemake@input[["science_age_data"]])
science_data_age<-science_data_age[science_data_age$term=="Age",]
AGEgenes_up<-science_data_age$Protein[(science_data_age$p.value<=0.001)&(science_data_age$statistic>0)] # GZMA, FGF21, VEGFD, (slightly FGF19,PGF) + NGF/ contrary EGF (VEGFA non-sig),PDGFA,PDGFB,TGFB1
AGEgenes_dn<-science_data_age$Protein[(science_data_age$p.value<=0.001)&(science_data_age$statistic<0)] # intersect and agree eg. IL2RA, IL22, CXCL8
prot_herit_data<-read.csv(snakemake@input[["prot_herit"]])

bulkVES<-read.csv(snakemake@input[["supp9_data"]])
rownames(bulkVES)<-bulkVES$Gene
dge_bulk<-readRDS(snakemake@input[["bulk"]])
dge_sc<-readRDS(snakemake@input[["sc"]])
ultrastab_genes_sc<-readRDS(snakemake@input[["sc_stab_genes"]])

### reformat
df<-df_rq
df$SampleName_short<-str_split_i(df$SampleName,"P01_",-1)
df$SampleName_short<-as.vector(sapply(df$SampleName_short,function(x){gsub("[ATCDBVPX]+$", "", x)}))
df$SampleName_short<-as.vector(sapply(df$SampleName_short,function(x){str_replace(x,"_",".")}))
metadata$SampleName_short<-as.vector(sapply(toupper(metadata$Original.ID),function(x){gsub("[ATCDBVPX]+$", "", x)}))
#metadata$SampleName_short<-metadata$Sample_ID
metadata$Sex<-str_replace(metadata$Sex,"Male","M")
metadata$Sex<-str_replace(metadata$Sex,"Female","F")
dfm<-merge(df,metadata)
dfm$Subject.ID<-paste0("nica",dfm$Subject.ID)
dfm_grp<-as.data.frame(dfm %>% group_by(Subject.ID) %>% summarize(length(unique(Age))))
subjts<-dfm_grp$Subject.ID[dfm_grp$`length(unique(Age))`!=1]
dfm<-dfm[dfm$Subject.ID %in% subjts,]

overlap_genes_science<-intersect(unique(science_data$Protein),unique(df$Target))
science_data<-science_data[science_data$Protein %in% overlap_genes_science,]
science_data<-science_data[str_detect(science_data$Component,"subject"),]

dfm$Target_Sample<-paste0(dfm$Target,"_",dfm$SampleName)
dfm_tech<-merge(dfm,tech_meta,by = "Target_Sample")
dfm<-dfm_tech


### cohort overview
age_df<-dfm[c("Sample_ID","Subject.ID","Age","Sex")]
age_df<-age_df %>% group_by(Subject.ID) %>% mutate(min=min(Age),max=max(Age)) %>% ungroup()
age_df<-age_df[!duplicated(age_df$Sample_ID),]
age_df<-age_df[order(age_df$Age,age_df$max-age_df$min, decreasing = F),]
age_df$idx<-as.numeric(factor(age_df$Subject.ID,levels=unique(age_df$Subject.ID)))
age_df %>%
ggplot(aes(x=Age, y = idx, col=Sex, group=idx)) +
  geom_point() +
  geom_line() +
  theme_bw() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),panel.background = element_blank()) +
  scale_x_continuous(breaks = seq(1,20,1)) +
  xlab("Followed age range")
ggsave("data/output/proteomics_cohort_overview.pdf",width = 5.25, height = 6.5, units = "in")

age_df$CMV<-"positive"
age_df$CMV[(age_df$Sample_ID=="4763.12")]<-"negative"
age_df %>%
ggplot(aes(x=Age, y = idx, col=CMV, group=idx)) +
	geom_point() +
	geom_line() +
	theme_bw() +
	theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),panel.background = element_blank()) +
	scale_x_continuous(breaks = seq(1,20,1)) +
	xlab("Followed age range")
ggsave("data/output/proteomics_cohort_overview_CMV.pdf",width = 5, height = 5, units = "in")

age_df$EBV<-"positive"
age_df$EBV[(age_df$Sample_ID %in% c("7799.1","7524.12","7524.13","7260.14"))]<-"negative" 
age_df %>% 
	ggplot(aes(x=Age, y = idx, col=EBV, group=idx)) +
	geom_point() +
	geom_line() +
	theme_bw() +
	theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),panel.background = element_blank()) +
	scale_x_continuous(breaks = seq(1,20,1)) +
	xlab("Followed age range")
ggsave("data/output/proteomics_cohort_overview_EBV.pdf",width = 5, height = 5, units = "in")                       


### visualize age correlated proteins
fit_gene_wise <- function(dge){
	        	result<-list()
			data<-dge[c("NPQ","Sex","Age","Subject.ID","PlateID")]
	        	data$Sex<-as.numeric(as.factor(data$Sex))
	        	myformula <- as.formula("NPQ ~ Age + Sex + (1|Subject.ID) + (1|PlateID)")
			tryCatch(expr = {
				fit <- lmer(myformula, data = data)
				data$NPQ_fitted<-predict(fit,data)
				res <- summary(fit)
				result[["pval"]] <- as.vector(res$coefficients["Age",][5])
				result[["prdxns"]] <- data
				return(result)
			},error = function(e) {
				return(NA)})
}

gene_list<-list()
gene_list_fitted_expr<-list()
for (gene in unique(dfm$Target)){
	        varpart_result<-fit_gene_wise(dfm[dfm$Target==gene,])
        gene_list[[gene]]<-varpart_result[["pval"]]
	        gene_list_fitted_expr[[gene]]<-varpart_result[["prdxns"]]
	        gene_list_fitted_expr[[gene]]$gene<-gene
}
df_varp<-do.call(rbind,gene_list)
df_varp<-as.data.frame(df_varp)
df_varp$gene<-rownames(df_varp)
df_varp<-df_varp[order(df_varp$V1),]
df_varp$padj<-p.adjust(df_varp$V1, method = "fdr")
age_corr_genes<-df_varp$gene[df_varp$padj<=0.05]


dfm_sel<-do.call(rbind,gene_list_fitted_expr[age_corr_genes])
dfm_sel <- dfm_sel %>%
	        group_by(gene) %>%
	        mutate(scaled_NPQ = scale(NPQ_fitted))

my_matrix<-as.data.frame(pivot_wider(dfm_sel, id_cols = c("Age"), names_from = gene, values_from = "scaled_NPQ",values_fn = mean))
rownames(my_matrix)<-my_matrix$Age
my_matrix$Age<-NULL
my_matrix<-t(my_matrix)

row_cluster <- hclust(dist(my_matrix))
row_order <- row_cluster$order
#2. Reorder factor levels in long data
dfm_sel$Target <- factor(dfm_sel$gene, levels = rownames(my_matrix)[row_order])

ggplot(dfm_sel,aes(x=Age,y=Target,fill=scaled_NPQ))+geom_tile()+theme_bw()+scale_fill_viridis()+ggtitle("Age-associated serum proteome")+ylab("Proteins") #+scale_fill_gradient2(low = "blue",mid = "white",high = "red")
ggsave("data/output/proteomics_age_associated_proteins.pdf") 

### variance partition
saveRDS(dfm,"data/output/proteomics_dfm.rds")
fit_gene_wise <- function(dge){
			data<-dge[c("NPQ","Sex","Age","Subject.ID","PlateID","Sample_QC_Detectability","Sample_QC_ICReads","Sample_QC_NumReads")]
			data$Sex<-as.numeric(as.factor(data$Sex))
    			myformula <- as.formula("NPQ ~ Age + Sex + Sample_QC_Detectability + Sample_QC_ICReads + Sample_QC_NumReads + (1|Subject.ID) + (1|PlateID)")
    		 tryCatch(expr = {
		 	fit <- lmer(myformula, data = data)
		 	re <- ranef(fit)$Subject.ID
		 	list(varpart = calcVarPart(fit), subject_int = setNames(re[, "(Intercept)"], rownames(re)))
		 },error = function(e) {
			return(NA)})
}

gene_list<-list()
for (gene in unique(dfm$Target)){
	varpart_result<-fit_gene_wise(dfm[dfm$Target==gene,])
	if (length(varpart_result)>1){
    gene_list[[gene]]<-varpart_result$varpart
}}
df_varp<-do.call(rbind,gene_list)
df_varp<-as.data.frame(df_varp)


intrcpt_list<-list()
for (gene in unique(dfm$Target)){
  varpart_result<-fit_gene_wise(dfm[dfm$Target==gene,])
  if (length(varpart_result)>1){
    intrcpt_list[[gene]]<-varpart_result$subject_int
  }}
df_intrcpt<-do.call(rbind,intrcpt_list)
df_intrcpt<-as.data.frame(df_intrcpt)


### visualize variance partition
saveRDS(df_varp,"data/output/proteomics_variance_partition_raw.rds")
df_varp_mltd<-reshape2::melt(df_varp)
ggplot(df_varp_mltd,aes(x=variable,y=value,fill=variable))+geom_violin(scale = "width")+theme_bw()+
        theme(axis.text.x = element_text(angle = 30, vjust = 1, hjust=1))
ggsave("data/output/proteomics_variance_partition_allcovar.pdf",width = 8, height = 6, units = "in")

df_varp <- df_varp %>% mutate(var_bio_sum = Sex + Age + Subject.ID + Residuals) %>% mutate(ves_renorm = Subject.ID / var_bio_sum, vex_renorm= Sex / var_bio_sum,vea_renorm= Age / var_bio_sum, res_renorm=Residuals / var_bio_sum)
df_varp<-df_varp[,c("ves_renorm","vea_renorm","vex_renorm","res_renorm")]
colnames(df_varp)<-c("Subject","Age","Sex","Residuals")
saveRDS(df_varp,"data/output/proteomics_variance_partition_renorm.rds")
df_varp_mltd<-reshape2::melt(df_varp)

df_varp_mltd<-df_varp_mltd[df_varp_mltd$variable %in% c("Subject","Age","Sex"),]
df_varp_mltd$variable <- factor(df_varp_mltd$variable,levels=c("Subject","Age","Sex"))
ggplot(df_varp_mltd,aes(x=variable,y=value,fill=variable))+geom_violin(scale = "width")+theme_bw()+ scale_fill_manual(values=c("#F8766D","#619CFF","#00BA38"))+ylab("Variance Explained")+ggtitle("Nulisa Proteomics")
ggsave("data/output/proteomics_variance_partition.pdf",width = 4, height = 4, units = "in")

### VES confidence intervals
set.seed(99)
print("start bootstraps")
N_DRAWS<-10   # number of subsamples; the 2.5%/97.5% quantiles need roughly 200 or more
ci_ves_list<-list()
for (i in seq(1,N_DRAWS)){
   print(i)
   inds<-sample(unique(dfm$Subject.ID),15)
   dfm_i<-dfm[dfm$Subject.ID %in% inds,]
   gene_list_i<-list()
   for (gene in unique(dfm_i$Target)){
      varpart_result<-fit_gene_wise(dfm_i[dfm_i$Target==gene,])
      if (length(varpart_result)>1){
         gene_list_i[[gene]]<-varpart_result$varpart
      }
   }
   df_varp_i<-do.call(rbind,gene_list_i)
   df_varp_i<-as.data.frame(df_varp_i)
   df_varp_i$gene <- names(gene_list_i)
   df_varp_i$iter <- i
   ci_ves_list[[as.character(i)]]<-df_varp_i
}
print(names(ci_ves_list))
#print(head(ci_ves_list))
ci_ves_df<-do.call(rbind,ci_ves_list)
print("group bootstraps")

ci_ves_df_grp<-ci_ves_df %>% group_by(gene) %>% summarise(med_vexp = median(Subject.ID), mean_vexp= mean(Subject.ID), conf_int_lower = quantile(Subject.ID, 0.025), conf_int_upper = quantile(Subject.ID, 0.975), conf_size = conf_int_upper - conf_int_lower)

print("done grouping")
ci_ves_df_grp$VES_level<-"VES < 0.25"
ci_ves_df_grp$VES_level[ci_ves_df_grp$mean_vexp>=0.25]<-"0.25 <= VES < 0.5"
ci_ves_df_grp$VES_level[ci_ves_df_grp$mean_vexp>=0.5]<-"0.5 <= VES < 0.75"
ci_ves_df_grp$VES_level[ci_ves_df_grp$mean_vexp>=0.75]<-"VES >= 0.75"

print("plot")
ci_ves_df_grp$Confidence_interval<-as.numeric(ci_ves_df_grp$conf_size)
ci_ves_df_grp$VES_level<-factor(ci_ves_df_grp$VES_level,levels=c("VES < 0.25","0.25 <= VES < 0.5","0.5 <= VES < 0.75","VES >= 0.75"))
ggplot(ci_ves_df_grp,aes(y=VES_level,x=conf_size/2))+geom_boxplot()+theme_bw()
ggsave("data/output/proteomics_pVES_CIs.pdf",width=3,height=3)


### correlate with science paper

print(colnames(df_varp))

df_varp_science<-as.data.frame(df_varp[overlap_genes_science,])
df_varp_science$varExp_subj_science<-science_data$Variance
colnames(df_varp_science)<-c("varExp_subj_nica","Age","Sex","Residuals","varExp_subj_science") #"Plate", #,"Sample_QC_Detectability","Sample_QC_ICReads","Sample_QC_NumReads"
df_varp_science$GeneID<-rownames(df_varp_science)
#coeff<-cor.test(df_varp_science$varExp_subj_nica,df_varp_science$varExp_subj_science,exact=TRUE,method="spearman")$p.value
ggplot(df_varp_science,aes(x=varExp_subj_nica,y=varExp_subj_science,label=GeneID))+geom_point()+ geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "black")+geom_smooth(method="lm")+ geom_label_repel(data=df_varp_science[(df_varp_science$varExp_subj_nica>0.5)&(df_varp_science$varExp_subj_science>0.25),])+ stat_cor(method = "spearman") +theme_bw() +xlab("pVES (Nicaragua)")+ylab("pVES (Sweden)")
ggsave("data/output/proteomics_science_correlation.pdf",width=5.5,height=4.5)

### correlation matrices
dfm_sub <- dfm[dfm$Target=="TLR3",]
dfm_sub <- dfm_sub %>% group_by(Subject.ID) %>% mutate(year_start=min(Year_Drawn)) %>% ungroup()
dfm_sub$year_idx<-paste0("Year",dfm_sub$Year_Drawn-dfm_sub$year_start+1)
wide <- dfm_sub %>%
	pivot_wider(id_cols = Subject.ID,
		names_from = year_idx,
		values_from = NPQ)

cor_mat <- as.data.frame(cor(select(wide, -Subject.ID), use = "pairwise.complete.obs"))
ggcorrplot(cor_mat, type='upper', hc.order = FALSE, lab = TRUE) + 
	scale_fill_gradient2(limits = c(-1,1),low = "blue",  high = "red") +
	theme_void() + ggtitle("TLR3") +
	theme(axis.text.x = element_text()) +
	theme(axis.text.y = element_text(), plot.margin = margin(.3, .3, .3,.3, "cm"))
ggsave("data/output/proteomics_science_correlation_TLR3.pdf",width = 3, height = 3)

dfm_sub <- dfm[dfm$Target=="IL6",]
dfm_sub <- dfm_sub %>% group_by(Subject.ID) %>% mutate(year_start=min(Year_Drawn)) %>% ungroup()
dfm_sub$year_idx<-paste0("Year",dfm_sub$Year_Drawn-dfm_sub$year_start+1)
wide <- dfm_sub %>%
		pivot_wider(id_cols = Subject.ID,
		names_from = year_idx,
		values_from = NPQ)

cor_mat <- as.data.frame(cor(select(wide, -Subject.ID), use = "pairwise.complete.obs"))
ggcorrplot(cor_mat, type='upper', hc.order = FALSE, lab = TRUE) +
	scale_fill_gradient2(limits = c(-1,1),low = "blue",  high = "red") +
	theme_void() + ggtitle("IL6") +
	theme(axis.text.x = element_text()) +
	theme(axis.text.y = element_text(), plot.margin = margin(.3, .3, .3,.3, "cm"))
ggsave("data/output/proteomics_science_correlation_IL6.pdf",width = 3, height = 3)

dfm_sub <- dfm[dfm$Target=="MPO",]
dfm_sub <- dfm_sub %>% group_by(Subject.ID) %>% mutate(year_start=min(Year_Drawn)) %>% ungroup()
dfm_sub$year_idx<-paste0("Year",dfm_sub$Year_Drawn-dfm_sub$year_start+1)
wide <- dfm_sub %>%
	pivot_wider(id_cols = Subject.ID,
	names_from = year_idx,
	values_from = NPQ)

cor_mat <- as.data.frame(cor(select(wide, -Subject.ID), use = "pairwise.complete.obs"))
ggcorrplot(cor_mat, type='upper', hc.order = FALSE, lab = TRUE) +
	scale_fill_gradient2(limits = c(-1,1),low = "blue",  high = "red") +
	theme_void() + ggtitle("MPO") +
	theme(axis.text.x = element_text()) +
	theme(axis.text.y = element_text(), plot.margin = margin(.3, .3, .3,.3, "cm"))
ggsave("data/output/proteomics_science_correlation_MPO.pdf",width = 3, height = 3)

### heritability

prot_herit_data<-prot_herit_data[!duplicated(prot_herit_data$UniProt.ID),]
rownames(prot_herit_data)<-prot_herit_data$UniProt.ID

uniprot_map<-dfm[c("Target","UniProtID.x")]
uniprot_map<-uniprot_map[!duplicated(uniprot_map),]
rownames(uniprot_map)<-uniprot_map$Target
uniprot_map$Target<-NULL

df_varp<-do.call(rbind,gene_list)
df_varp<-as.data.frame(df_varp)
df_varp$gene<-rownames(df_varp)
df_varp <- df_varp %>% mutate(var_bio_sum = Sex + Age + Subject.ID + Residuals) %>% mutate(ves_renorm = Subject.ID / var_bio_sum, vex_renorm= Sex / var_bio_sum, vea_renorm= Age / var_bio_sum, res_renorm=Residuals / var_bio_sum)
df_varp<-df_varp[,c("ves_renorm","vea_renorm","vex_renorm","res_renorm","gene")]
colnames(df_varp)<-c("Subject","Age","Sex","Residuals","gene")
df_varp$uniprot<-as.vector(uniprot_map[df_varp$gene,])
df_varp$heritability<-prot_herit_data[df_varp$uniprot,]$Twin.based.h2
ggplot(df_varp,aes(x=Subject, y=heritability))+geom_point()+geom_smooth(method="lm")+geom_hline(yintercept = 0.7, linetype = "dashed", color = "red", linewidth = 1) +stat_cor(method = "spearman")+theme_bw()
ggsave("data/output/proteomics_heritability.pdf",width = 4, height = 4)

### visualize top proteins with highest variance explained by subject
df_varp<-do.call(rbind,gene_list)
df_varp<-as.data.frame(df_varp)
df_varp$gene<-rownames(df_varp)
df_varp <- df_varp %>% mutate(var_bio_sum = Sex + Age + Subject.ID + Residuals) %>% mutate(ves_renorm = Subject.ID / var_bio_sum, vex_renorm= Sex / var_bio_sum, vea_renorm= Age / var_bio_sum, res_renorm=Residuals / var_bio_sum)
df_varp<-df_varp[,c("ves_renorm","vea_renorm","vex_renorm","res_renorm","gene")]
genes<-unique(head(df_varp[order(df_varp$ves_renorm, decreasing = T),]$gene,30))
df_varp<-df_varp[(df_varp$gene %in% genes),]
colnames(df_varp)<-c("Subject","Age","Sex","Residuals","gene")
df_varp<-reshape2::melt(df_varp,id.vars="gene")
df_varp_subj<-df_varp[df_varp$variable=="Subject",]
df_varp_subj<-df_varp_subj[order(df_varp_subj$value, decreasing = T),]
df_varp<-rbind(df_varp_subj,df_varp[df_varp$variable!="Subject",])
df_varp$variable<-factor(df_varp$variable,levels=c("Residuals","Age","Sex","Subject"))

stable_nulisa_genes<-df_varp_subj$gene
df_varp$uniprot<-as.vector(uniprot_map[df_varp$gene,])
df_varp$heritability<-prot_herit_data[df_varp$uniprot,]$Twin.based.h2
df_varp$highly_heritable<-0
df_varp$highly_heritable[which(df_varp$heritability <0.7)]<-1
df_varp$highly_heritable[which(df_varp$heritability >=0.7)]<-2

p2 <- ggplot(data=df_varp,aes(y=gene,x=value,group=variable,fill=variable))+geom_bar(stat='identity',colour="black",size=0.25)+scale_y_discrete(limits = rev(stable_nulisa_genes))+ theme_classic() + labs(title="Sorted by proteomic var.exp.subject(pVES)") + scale_fill_manual(values=c("white","#619CFF","#00BA38","#F8766D"))
p1 <- ggplot(df_varp, aes(x = 0,  y = gene, shape=factor(highly_heritable))) + geom_point(aes(colour=factor(highly_heritable)))+scale_color_manual(values=c("black","white","#F8766D"))+scale_y_discrete(limits = rev(stable_nulisa_genes)) +theme_minimal() + theme(axis.text = element_blank(), axis.title = element_blank(),panel.grid = element_blank()) + scale_shape_manual(values=c(4,25,19))
pp3<-(p2 + theme(legend.position="none") | p1) + plot_layout(widths = c(10, 1))

pdf("data/output/proteomics_variance_partition_genes.pdf")
pp3
dev.off()


### assess high and low VES proteome gene expression correlations
df_varp<-do.call(rbind,gene_list)
df_varp<-as.data.frame(df_varp)
df_varp$gene<-rownames(df_varp)
df_varp$pVES<-df_varp$Subject.ID/(df_varp$Sex+df_varp$Age+df_varp$Subject.ID+df_varp$Residuals)   # renormalized pVES

stratified_match_sample <- function(x, x_bin, target_prop, total_n, redistribute = TRUE) {
	target_n <- round(total_n * target_prop)
	bins <- names(target_prop)
	pools <- lapply(bins, function(b) which(x_bin == b))
	names(pools) <- bins
	taken <- setNames(rep(0, length(bins)), bins)
	sampled_idx <- integer(0)
        # first pass: take as much as available up to target
        for (b in bins) {
		n_take <- min(target_n[[b]], length(pools[[b]]))
		if (n_take > 0) {
			idx <- sample(pools[[b]], n_take)
			sampled_idx <- c(sampled_idx, idx)
			pools[[b]] <- setdiff(pools[[b]], idx)
			taken[b] <- n_take
		}
	}
        # optional: redistribute shortfall proportionally among bins that still have capacity
        shortfall <- sum(target_n) - sum(taken)
	if (redistribute && shortfall > 0) {
		remaining_capacity <- sapply(pools, length)
		while (shortfall > 0 && sum(remaining_capacity) > 0) {
			eligible <- names(remaining_capacity)[remaining_capacity > 0]
			realloc_prop <- target_prop[eligible] / sum(target_prop[eligible])
			b <- sample(eligible, 1, prob = realloc_prop)
			idx <- sample(pools[[b]], 1)
			sampled_idx <- c(sampled_idx, idx)
			pools[[b]] <- setdiff(pools[[b]], idx)
			remaining_capacity[b] <- remaining_capacity[b] - 1
			shortfall <- shortfall - 1
		}
	}
	x[sampled_idx]
}

corr_list<-list()
for (i in seq(1,100)){
	dge_cpm<-cpm(dge_bulk$counts, log = T)
	colnames(dge_cpm)<-paste0(str_split_i(toupper(rownames(dge_bulk$samples)),"PX_",1),"PX")

	dfm_wide <- dfm %>%
		  select(Original.ID, Target, NPQ) %>%   # select only the variables you want
		  pivot_wider(
		   names_from  = Target,                # column whose values become new column names
		   values_from = NPQ                    # column whose values fill the new columns
		  )
	dfm_wide$Original.ID<-paste0(as.vector(sapply(toupper(dfm_wide$Original.ID),function(x){gsub("[ATCDBVPX]+$", "", x)})),"PX")
	dfm_wide$Original.ID<-str_replace(dfm_wide$Original.ID,"\\.","_")
	dge_cpm<-dge_cpm[,intersect(dfm_wide$Original.ID,colnames(dge_cpm))]
	dfm_wide<-dfm_wide[dfm_wide$Original.ID %in% intersect(dfm_wide$Original.ID,colnames(dge_cpm)),]
	dfm_wide<-as.data.frame(dfm_wide[!duplicated(dfm_wide$Original.ID),])
	rownames(dfm_wide)<-dfm_wide$Original.ID
	dfm_wide$Original.ID<-NULL
	dge_cpm<-dge_cpm[,rownames(dfm_wide)]


	ultrastab_prot<-as.vector(na.omit(rownames(df_varp)[df_varp$pVES>=0.5]))
	ultrastab_genes<-intersect(bulkVES$Gene[bulkVES$Subject.ID>0.5],rownames(dge_cpm))
	breaks <- c(-Inf, 0.75, 2.75, 4.35, 5.75, 8, Inf)
	bin_labels <- c("vlow","low", "mid", "high","vhigh","vvhigh")
	ref_strata<-rowMeans(dge_cpm)

	ultrastab_bin <- cut(ref_strata[intersect(ultrastab_genes,rownames(dge_cpm))], breaks = breaks, labels = bin_labels)
	ultrastab_prop <- prop.table(table(ultrastab_bin))
	ultrastab_genes<-sample(ultrastab_genes,500)

	#nonstab_prot<-sample(na.omit(rownames(df_varp)[df_varp$pVES<0.1]),length(ultrastab_prot))
	nonstab_prot<-head(rownames(df_varp)[order(df_varp$pVES)],length(ultrastab_prot))
	nonstab_bin <- cut(ref_strata[intersect(bulkVES$Gene[bulkVES$Subject.ID<0.1],rownames(dge_cpm))], breaks = breaks, labels = bin_labels)
	nonstab_genes <- stratified_match_sample(intersect(bulkVES$Gene[bulkVES$Subject.ID<0.1],rownames(dge_cpm)), nonstab_bin, ultrastab_prop, total_n = length(ultrastab_genes))

	ultrastab_prot<-sample(ultrastab_prot,30)
	nonstab_prot<-sample(nonstab_prot,30)

	random_prot<-sample(na.omit(rownames(df_varp)),length(ultrastab_prot))
	random_bin <- cut(ref_strata[intersect(bulkVES$Gene,rownames(dge_cpm))], breaks = breaks, labels = bin_labels)
	random_genes <- stratified_match_sample(intersect(bulkVES$Gene,rownames(dge_cpm)), random_bin, ultrastab_prop, total_n = length(ultrastab_genes))

	dfm_wide_filt<-dfm_wide[,ultrastab_prot]
	dge_cpm_filt<-dge_cpm[intersect(ultrastab_genes,rownames(dge_cpm)),]
	corrmat<-cor(dfm_wide_filt,t(dge_cpm_filt),method = "spearman")
	corrs_highVES<-reshape2::melt(corrmat)
	corrs_highVES$value<-abs(corrs_highVES$value)
	corrs_highVES$group<-"HighVES-pairs"
	corrs_highVES <- corrs_highVES %>% group_by(Var2) %>% slice_max(value,n=1)

	dfm_wide_filt<-dfm_wide[,random_prot]
	dge_cpm_filt<-dge_cpm[intersect(random_genes,rownames(dge_cpm)),]
	corrmat<-cor(dfm_wide_filt,t(dge_cpm_filt),method = "spearman")
	corrs_R_R<-reshape2::melt(corrmat)
	corrs_R_R$value<-abs(corrs_R_R$value)
	corrs_R_R$group<-"Random-pairs"
	corrs_R_R <- corrs_R_R %>% group_by(Var2) %>% slice_max(value,n=1)

	dfm_wide_filt<-dfm_wide[,nonstab_prot]
	dge_cpm_filt<-dge_cpm[intersect(nonstab_genes,rownames(dge_cpm)),]
	corrmat<-cor(dfm_wide_filt,t(dge_cpm_filt),method = "spearman")
	corrs_lowVES<-reshape2::melt(corrmat)
	corrs_lowVES$value<-abs(corrs_lowVES$value)
	corrs_lowVES$group<-"LowVES-pairs"
	corrs_lowVES <- corrs_lowVES %>% group_by(Var2) %>% slice_max(value,n=1)

	corrs<-rbind(corrs_highVES,corrs_lowVES,corrs_R_R)
	corrs$iter<-i
	corr_list[[i]]<-corrs
}
corrs_bulk<-do.call(rbind,corr_list)
corrs_bulk$celltype<-"bulk"

print("bulk")

#ggplot(corrs,aes(x=group,y=value))+geom_boxplot()+ stat_compare_means(comparisons = list(c("HighVES-pairs","Random_Prot-Random_Gene"),c("HighVES-pairs","LowVES-pairs")),label = "p.signif")+theme_bw()+ylab("Expression-Proteom Correlation")+ggtitle("bulk")
#ggsave("data/output/proteomics_bulk_gex_correlation_assessment.pdf")


# best-matching high-pVES protein per high-VES gene, from the full sets (not the subsampled draws)
ultrastab_prot_all<-as.vector(na.omit(rownames(df_varp)[df_varp$pVES>=0.5]))
ultrastab_genes_all<-intersect(bulkVES$Gene[bulkVES$Subject.ID>0.5],rownames(dge_cpm))
corrs_nd<-reshape2::melt(cor(dfm_wide[,ultrastab_prot_all],t(dge_cpm[ultrastab_genes_all,]),method = "spearman"))
corrs_nd$value<-abs(corrs_nd$value)
corrs_nd<-corrs_nd %>% group_by(Var2) %>% slice_max(value,n=1) %>% ungroup()
corrs_nd<-corrs_nd[order(corrs_nd$value,decreasing = T),]
top_prots<-unique(head(corrs_nd$Var1,50))
top_genes<-unique(head(corrs_nd$Var2,50))
dfm_wide_filt<-dfm_wide[,as.vector(top_prots)]
dge_cpm_filt<-dge_cpm[intersect(top_genes,rownames(dge_cpm)),]
corrmat<-cor(dfm_wide_filt,t(dge_cpm_filt),method = "spearman")
mat = corrmat
pdf("data/output/proteomics_blk_gex_correlation.pdf",width=8,height=4)
Heatmap(mat, name = "Spearman Correlation", col = colorRamp2(c(-1, 0, 1), c("blue", "white", "red")), cluster_columns=T, cluster_rows=T,show_column_names=T, column_title = "Bulk - High VES Genes", row_title = "High pVES Proteins", row_title_side = "left", row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8))
dev.off()


corrmat<-cor(dfm_wide,t(dge_cpm),method = "spearman")
top_prots<-unique(head(corrs_nd$Var1,300))
top_genes<-c("HEBP2","PTPRN2","DEFA3","FADS2","COL9A3","RNASE2","BTNL8","KRT23","SULT1A1","PILRB","PADI2","IL32","SLC12A1","CFD","UTS2","CYP27A1","COL18A1","FOLR3","FCGR2C","S100P","TMEM176A","CYP26B1","DSP","IGHV3-9","TMEM176B","GSTT1","CLEC12A","SIGLEC14","LILRA3","RPS26","GSTM1")
dfm_wide_filt<-dfm_wide[,as.vector(top_prots)]
dge_cpm_filt<-dge_cpm[intersect(top_genes,rownames(dge_cpm)),]
corrmat<-cor(dfm_wide_filt,t(dge_cpm_filt),method = "spearman")
mat = corrmat

group=rep("A",dim(mat)[2])
group[which(colnames(mat) %in% c("DEFA3", "RNASE2", "S100P", "FOLR3", "PADI2", "CFD", "HEBP2"))]<-"B"
group[which(colnames(mat) %in% c("FCGR2C", "CLEC12A", "SIGLEC14", "LILRA3", "PILRB", "BTNL8", "TMEM176A", "TMEM176B", "IL32", "IGHV3-9"))]<-"C"
group[which(colnames(mat) %in% c("FADS2", "CYP27A1", "CYP26B1", "SULT1A1", "GSTM1", "GSTT1"))]<-"D"
   
pdf("data/output/proteomics_blk_gex_correlation_selected.pdf",width=7,height=4)
Heatmap(mat, name = "Spearman \nCorrelation", col = colorRamp2(c(-1, 0, 1), c("blue", "white", "red")), cluster_columns=T, cluster_rows=T,show_column_names=T, column_title = "Bulk - High VES Genes", row_title = "High pVES Proteins", row_title_side = "left", row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8),column_split = group,top_annotation = HeatmapAnnotation(foo = anno_block(gp = gpar(fill = 2:5), labels = c("Immune receptors, \nimmunomodulators","Lipid, retinoid, \nsterol, xenobiotic \nmetabolism","Structural, \nvarious","Neutrophil, \ngranulocyte, \nantimicrobial"), labels_gp = gpar(col = "white", fontsize = 8))))
dev.off()


corrmat<-cor(dfm_wide,t(dge_cpm),method = "spearman")
top_prots<-unique(head(corrs_nd$Var1,300))
top_genes<-c("DEFA3", "RNASE2", "S100P", "FOLR3", "PADI2", "CFD", "HEBP2", "FCGR2C", "CLEC12A", "SIGLEC14", "LILRA3", "PILRB", "BTNL8", "TMEM176A", "TMEM176B", "IL32", "IGHV3-9","FADS2", "CYP27A1", "CYP26B1", "SULT1A1", "GSTM1", "GSTT1")
dfm_wide_filt<-dfm_wide[,as.vector(top_prots)]
dge_cpm_filt<-dge_cpm[intersect(top_genes,rownames(dge_cpm)),]
corrmat<-cor(dfm_wide_filt,t(dge_cpm_filt),method = "spearman")
mat = corrmat

group=rep("A",dim(mat)[2])
group[which(colnames(mat) %in% c("DEFA3", "RNASE2", "S100P", "FOLR3", "PADI2", "CFD", "HEBP2"))]<-"B"
group[which(colnames(mat) %in% c("FADS2", "CYP27A1", "CYP26B1", "SULT1A1", "GSTM1", "GSTT1"))]<-"C"

pdf("data/output/proteomics_blk_gex_correlation_selected2.pdf",width=5.5,height=4)
Heatmap(mat, name = "Spearman \nCorrelation", col = colorRamp2(c(-1, 0, 1), c("blue", "white", "red")), cluster_columns=T, cluster_rows=T,show_column_names=T, column_title = "Bulk - High VES Genes", row_title = "High pVES Proteins", row_title_side = "left", row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8),column_split = group,top_annotation = HeatmapAnnotation(foo = anno_block(gp = gpar(fill = 2:5), labels = c("Neutrophil, \ngranulocyte, \nantimicrobial","Lipid, retinoid, \nsterol, xenobiotic \nmetabolism","Immune receptors, \nimmunomodulators"), labels_gp = gpar(col = "white", fontsize = 8))))
dev.off()

df_comb<-as.data.frame(cbind(dfm_wide_filt[["CSF2RB"]],as.data.frame(t(dge_cpm_filt))[["FCGR2C"]]))
colnames(df_comb)<-c("prot_CSF2RB","gene_FCGR2C")
ggplot(df_comb,aes(x=rank(gene_FCGR2C),y=rank(prot_CSF2RB)))+geom_point()+geom_smooth(method="lm")+ stat_cor(method = "spearman")+theme_bw()
ggsave("data/output/proteomics_blk_gex_correlation_CSF2RB-FCGR2C.pdf",width = 5, height = 5)

df_comb<-as.data.frame(cbind(dfm_wide_filt[["CD200"]],as.data.frame(t(dge_cpm_filt))[["FCGR2C"]]))
colnames(df_comb)<-c("prot_CD200","gene_FCGR2C")
ggplot(df_comb,aes(x=rank(gene_FCGR2C),y=rank(prot_CD200)))+geom_point()+geom_smooth(method="lm")+ stat_cor(method = "spearman")+theme_bw()
ggsave("data/output/proteomics_blk_gex_correlation_CD200-FCGR2C.pdf",width = 3.5, height = 3.5)

df_comb<-as.data.frame(cbind(dfm_wide_filt[["CCL16"]],as.data.frame(t(dge_cpm_filt))[["DEFA3"]]))
colnames(df_comb)<-c("prot_CCL16","gene_DEFA3")
ggplot(df_comb,aes(x=rank(gene_DEFA3),y=rank(prot_CCL16)))+geom_point()+geom_smooth(method="lm")+ stat_cor(method = "spearman")+theme_bw()
ggsave("data/output/proteomics_blk_gex_correlation_CCL16-DEFA3.pdf",width = 3.5, height = 3.5)

df_comb<-as.data.frame(cbind(dfm_wide_filt[["MPO"]],as.data.frame(t(dge_cpm_filt))[["DEFA3"]]))
colnames(df_comb)<-c("prot_MPO","gene_DEFA3")
ggplot(df_comb,aes(x=rank(gene_DEFA3),y=rank(prot_MPO)))+geom_point()+geom_smooth(method="lm")+ stat_cor(method = "spearman")+theme_bw()
ggsave("data/output/proteomics_blk_gex_correlation_MPO-DEFA3.pdf",width = 5, height = 5)


### single cell correlation

corr_list_II<-list()
dge_list<-list()
dfm_list<-list()
for (celltype in c("CD8_EM","Mono_Classical","NK_CD16hi")){
   print(celltype)
   corr_list<-list()
   for (i in seq(1,100)){
	dge_cpm<-dge_sc[[celltype]]$normalizedExpr
	colnames(dge_cpm)<-str_split_i(colnames(dge_cpm),"_Batch",1)
	dfm$subject_age<-paste0(dfm$Subject.ID,"_",dfm$Age)

	dfm_wide <- dfm %>%
		  select(subject_age, Original.ID, Target, NPQ) %>%   # select only the variables you want
		  pivot_wider(
		    names_from  = Target,                # column whose values become new column names
		    values_from = NPQ                    # column whose values fill the new columns
		  )
	dge_cpm<-dge_cpm[,intersect(dfm_wide$subject_age,colnames(dge_cpm))]
	dfm_wide<-dfm_wide[dfm_wide$subject_age %in% intersect(dfm_wide$subject_age,colnames(dge_cpm)),]
	dfm_wide<-as.data.frame(dfm_wide[!duplicated(dfm_wide$subject_age),])
	rownames(dfm_wide)<-dfm_wide$subject_age
	dfm_wide$subject_age<-NULL
	dfm_wide$Original.ID<-NULL
	dge_cpm<-dge_cpm[,rownames(dfm_wide)]

	ultrastab_prot<-as.vector(na.omit(rownames(df_varp)[df_varp$pVES>=0.5]))
	breaks <- c(-Inf, 0.75, 2.75, 4.35, 5.75, 8, Inf)
	bin_labels <- c("vlow","low", "mid", "high","vhigh","vvhigh")
	ref_strata<-rowMeans(dge_cpm)

	if (celltype=="B_Mem"){
	ultrastab_gene_pool<-ultrastab_genes_sc$`csC2-B_Mem`
	} else if (celltype=="Mono_Classical"){
	ultrastab_gene_pool<-ultrastab_genes_sc$`csC1-Mono`
	} else if (celltype=="CD8_EM"){
	ultrastab_gene_pool<-ultrastab_genes_sc$`csC3-CD8_EM`
	} else if (celltype=="NK_CD16hi"){
	ultrastab_gene_pool<-ultrastab_genes_sc$`csC3-NK`
	}
	ultrastab_bin <- cut(ref_strata[intersect(ultrastab_gene_pool,rownames(dge_cpm))], breaks = breaks, labels = bin_labels)
	ultrastab_prop <- prop.table(table(ultrastab_bin))
	ultrastab_genes<-sample(ultrastab_gene_pool,20)

	#nonstab_prot<-sample(na.omit(rownames(df_varp)[df_varp$pVES<0.1]),length(ultrastab_prot))
	nonstab_prot<-head(rownames(df_varp)[order(df_varp$pVES)],length(ultrastab_prot))   # the n lowest-pVES proteins (fewer than n have pVES < 0.1)
	nonstab_bin <- cut(ref_strata[intersect(bulkVES$Gene[bulkVES$Subject.ID<0.1],rownames(dge_cpm))], breaks = breaks, labels = bin_labels)
	nonstab_genes <- stratified_match_sample(intersect(bulkVES$Gene[bulkVES$Subject.ID<0.1],rownames(dge_cpm)), nonstab_bin, ultrastab_prop, total_n = length(ultrastab_genes))

	ultrastab_prot<-sample(ultrastab_prot,30)
	nonstab_prot<-sample(nonstab_prot,30)

	random_prot<-sample(na.omit(rownames(df_varp)),length(ultrastab_prot))
	random_bin <- cut(ref_strata[intersect(bulkVES$Gene,rownames(dge_cpm))], breaks = breaks, labels = bin_labels)
	random_genes <- stratified_match_sample(intersect(bulkVES$Gene,rownames(dge_cpm)), random_bin, ultrastab_prop, total_n = length(ultrastab_genes))

	dfm_wide_filt<-dfm_wide[,ultrastab_prot]
	dge_cpm_filt<-dge_cpm[intersect(ultrastab_genes,rownames(dge_cpm)),]
	dge_list[[celltype]]<-dge_cpm[intersect(ultrastab_gene_pool,rownames(dge_cpm)),]
	dfm_list[[celltype]]<-dfm_wide[,as.vector(na.omit(rownames(df_varp)[df_varp$pVES>=0.5]))]
	corrmat<-cor(dfm_wide_filt,t(dge_cpm_filt),method = "spearman")
	corrs_highVES<-reshape2::melt(corrmat)
	corrs_highVES$value<-abs(corrs_highVES$value)
	corrs_highVES$group<-"HighVES-pairs"
	corrs_highVES <- corrs_highVES %>% group_by(Var2) %>% slice_max(value,n=1)

	dfm_wide_filt<-dfm_wide[,random_prot]
	dge_cpm_filt<-dge_cpm[intersect(random_genes,rownames(dge_cpm)),]
	corrmat<-cor(dfm_wide_filt,t(dge_cpm_filt),method = "spearman")
	corrs_R_R<-reshape2::melt(corrmat)
	corrs_R_R$value<-abs(corrs_R_R$value)
	corrs_R_R$group<-"Random-pairs"
	corrs_R_R <- corrs_R_R %>% group_by(Var2) %>% slice_max(value,n=1)

	dfm_wide_filt<-dfm_wide[,nonstab_prot]
	dge_cpm_filt<-dge_cpm[intersect(nonstab_genes,rownames(dge_cpm)),]
	corrmat<-cor(dfm_wide_filt,t(dge_cpm_filt),method = "spearman")
	corrs_lowVES<-reshape2::melt(corrmat)
	corrs_lowVES$value<-abs(corrs_lowVES$value)
	corrs_lowVES$group<-"LowVES-pairs"
	corrs_lowVES <- corrs_lowVES %>% group_by(Var2) %>% slice_max(value,n=1)

	corrs<-rbind(corrs_highVES,corrs_lowVES,corrs_R_R)
	corrs$iter<-i
	corr_list[[i]]<-corrs
   }
   corrs<-do.call(rbind,corr_list)
   corrs$celltype<-celltype
   corr_list_II[[celltype]]<-corrs
}
corrs<-do.call(rbind,corr_list_II)
corrs<-rbind(corrs,corrs_bulk)

### Subsampling robustness per layer (bulk and each cell type)
# All three groups are redrawn in every iteration, so each iteration gives one median per group.
# Per iteration: difference high - low and high - random; summarised as median, 2.5-97.5% interval
# and the share of iterations where high > other. This is a robustness measure, not a p-value.
iter_medians <- corrs %>%
	group_by(celltype, group, iter) %>%
	summarise(med = median(value), .groups = "drop") %>%
	pivot_wider(names_from = group, values_from = med) %>%
	mutate(d_low = `HighVES-pairs` - `LowVES-pairs`,
	       d_random = `HighVES-pairs` - `Random-pairs`)

resampling_summary <- iter_medians %>%
	group_by(celltype) %>%
	summarise(
		n_draws = n(),
		high_median = median(`HighVES-pairs`),
		diff_low = median(d_low), diff_low_lo = quantile(d_low, 0.025), diff_low_hi = quantile(d_low, 0.975),
		frac_high_gt_low = mean(d_low > 0),
		diff_random = median(d_random), diff_random_lo = quantile(d_random, 0.025), diff_random_hi = quantile(d_random, 0.975),
		frac_high_gt_random = mean(d_random > 0),
		.groups = "drop")
print(resampling_summary)
write.csv(resampling_summary, "data/output/proteomics_blksc_gex_correlation_resampling_test.csv", row.names = FALSE)

labs_df <- resampling_summary %>%
	mutate(label = sprintf("diff vs random: %.2f [%.2f, %.2f]\ndiff vs low: %.2f [%.2f, %.2f]",
	                       diff_random, diff_random_lo, diff_random_hi, diff_low, diff_low_lo, diff_low_hi))

ggplot(corrs,aes(x=group,y=value))+geom_boxplot()+
	geom_text(data = labs_df, aes(x = 2, y = 0.97, label = label), inherit.aes = FALSE, size = 2.5)+
	theme_bw()+theme(axis.text.x = element_text(angle = 30, hjust = 1))+ylim(0,1)+
	ylab("Expression-Proteom Correlation")+facet_wrap(vars(celltype))
ggsave("data/output/proteomics_blksc_gex_correlation_assessment.pdf")

#ggplot(corrs,aes(x=group,y=value))+geom_boxplot()+ stat_compare_means(comparisons = list(c("HighVES-pairs","Random-pairs"),c("HighVES-pairs","LowVES-pairs")),label = "p.signif")+theme_bw()+theme(axis.text.x = element_text(angle = 30, hjust = 1))+ylim(0,1)+ylab("Expression-Proteom Correlation")+facet_wrap(vars(celltype))
#ggsave("data/output/proteomics_blksc_gex_correlation_assessment.pdf")

dfm_wide<-dfm_list[["Mono_Classical"]]
dge_cpm<-dge_list[["Mono_Classical"]]
corrmat<-cor(dfm_wide,t(dge_cpm),method = "spearman")
corrs_highVES<-reshape2::melt(corrmat)
corrs_highVES$value<-abs(corrs_highVES$value)
corrs_highVES<-corrs_highVES[order(corrs_highVES$value,decreasing = T),]
top_prots<-unique(head(corrs_highVES$Var1,300))
top_genes<-unique(head(corrs_highVES$Var2,300))
dfm_wide_filt<-dfm_wide[,as.vector(top_prots)]
dge_cpm_filt<-dge_cpm[intersect(top_genes,rownames(dge_cpm)),]
corrmat<-cor(dfm_wide_filt,t(dge_cpm_filt),method = "spearman")
mat = corrmat

group=rep("A",dim(mat)[2])
group[which(colnames(mat) %in% c("MARCO", "LYZ", "ASGR2", "APOBEC3A", "PSAP", "SIGLEC5", "SIRPB1", "ANPEP", "CTSS", "TNFSF13"))]<-"B"
group[which(colnames(mat) %in% c("RNASE2", "CST3", "LGALS2", "F13A1", "CLEC12A", "CFD", "CLEC12A"))]<-"C"
group[which(colnames(mat) %in% c("FCN1", "FCER1G", "LILRA2", "OSCAR", "VSTM1", "PADI2", "CDA", "CD52", "STEAP4"))]<-"D"

pdf("data/output/proteomics_scMono_gex_correlation.pdf",width=8,height=4)
Heatmap(mat, name = "Spearman \nCorrelation", col = colorRamp2(c(-1, 0, 1), c("blue", "white", "red")), cluster_columns=T, cluster_rows=T,show_column_names=T, column_title = "Mono_Classical - csC1 High VES Genes", row_title = "High pVES Proteins", row_title_side = "left", row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8),column_split = group,top_annotation = HeatmapAnnotation(foo = anno_block(gp = gpar(fill = 2:5), labels = c("Scavenging, \npattern recognition", "Complement, \nlysosomal, \nregulatory", "FcR and ITAM-\nmediated activation","NLRP3 inflammasome, inhibitory (ITIM), \ncomplement, heme scavenging"), labels_gp = gpar(col = "white", fontsize = 8))))
dev.off()

df_comb<-as.data.frame(cbind(dfm_wide_filt[["VSTM1"]],as.data.frame(t(dge_cpm_filt))[["OSCAR"]]))
colnames(df_comb)<-c("prot_VSTM1","gene_OSCAR")
ggplot(df_comb,aes(x=rank(gene_OSCAR),y=rank(prot_VSTM1)))+geom_point()+geom_smooth(method="lm")+ stat_cor(method = "spearman")+theme_bw()
ggsave("data/output/proteomics_scMono_gex_correlation_OSCAR-VSTM1.pdf",width = 3.5, height = 3.5)

dfm_wide<-dfm_list[["CD8_EM"]]
dge_cpm<-dge_list[["CD8_EM"]]
corrmat<-cor(dfm_wide,t(dge_cpm),method = "spearman")
corrs_highVES<-reshape2::melt(corrmat)
corrs_highVES$value<-abs(corrs_highVES$value)
corrs_highVES<-corrs_highVES[order(corrs_highVES$value,decreasing = T),]
top_prots<-unique(head(corrs_highVES$Var1,300))
top_genes<-unique(head(corrs_highVES$Var2,300))
dfm_wide_filt<-dfm_wide[,as.vector(top_prots)]
dge_cpm_filt<-dge_cpm[intersect(top_genes,rownames(dge_cpm)),]
corrmat<-cor(dfm_wide_filt,t(dge_cpm_filt),method = "spearman")
mat = corrmat

group=rep("A",dim(mat)[2])
group[which(colnames(mat) %in% c("IL32","CARD9","HLA-DPB1","XCL1","CHI3L2","FGL2","ITM2A","AOAH","XCL2","FCRL3","CTSW"))]<-"B"
group[which(colnames(mat) %in% c("GZMB","GZMM","GZMH","NKG7","FGFBP2","TGFB1","TGFBR3","CST7","CD3G"))]<-"C"
group[which(colnames(mat) %in% c("KIR3DL1","CD7","CCR7","TXK","KLRC1","KLRK1","HLA-G","HOPX","MYO1F"))]<-"D"

pdf("data/output/proteomics_scCD8EM_gex_correlation.pdf",width=8,height=4)
Heatmap(mat, name = "Spearman \nCorrelation", col = colorRamp2(c(-1, 0, 1), c("blue", "white", "red")), cluster_columns=T, cluster_rows=T,show_column_names=T, column_title = "CD8_EM - csC3 High VES Genes", row_title = "High pVES Proteins", row_title_side = "left", row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8),column_split = group,top_annotation = HeatmapAnnotation(foo = anno_block(gp = gpar(fill = 2:5), labels = c("Immunoregulatory, \nNK-like", "Effector cytotoxic, \nKIR inhibitory, structural", "Core \ncytotoxic", "Differentiation \nstate"), labels_gp = gpar(col = "white", fontsize = 8))))
dev.off()

df_comb<-as.data.frame(cbind(dfm_wide_filt[["IL12B"]],as.data.frame(t(dge_cpm_filt))[["CD7"]]))
colnames(df_comb)<-c("prot_IL12B","gene_CD7")
ggplot(df_comb,aes(x=rank(gene_CD7),y=rank(prot_IL12B)))+geom_point()+geom_smooth(method="lm")+ stat_cor(method = "spearman")+theme_bw()
ggsave("data/output/proteomics_scCD8EM_gex_correlation_IL12B-CD7.pdf",width = 3.5, height = 3.5)
