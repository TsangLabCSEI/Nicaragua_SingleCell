# set seed
set.seed(4)

# load libraries
library(Seurat)
library(pheatmap)
library(stringr)
library(patchwork)
library(viridis)
library(circlize)
library(dplyr)
library(ggplot2)
library(reshape2)
library(fmsb)
library(scales)

# load data
nrchd_gene_df<-read.csv(snakemake@input[["nrchd_gene_df"]])
enrichment_df_all<-readRDS(snakemake@input[["enrichment_df"]]) 
enrichment_df<-enrichment_df_all[str_detect(enrichment_df_all$pathway,"btm"),]
vpars<-readRDS(snakemake@input[["vpars_renorm"]])
vpars_sort_coarse=readRDS(snakemake@input[["vpars_sort_renorm"]])
vpars<-vpars[c("subject_variance_explained","sex_variance_explained","residual_variance_explained","age_variance_explained","celltype","gene")]
vpars_sort_coarse<-vpars_sort_coarse[c("subject_variance_explained","sex_variance_explained","residual_variance_explained","age_variance_explained","celltype","gene")]
vpars<-rbind(vpars,vpars_sort_coarse)
inh<-read.csv(snakemake@input[["heritp"]]) # hertability data of gene expression (Wright et al 2014, Nat Genet.)
inh777<-read.csv(snakemake@input[["herithh"]]) 
inh777<-inh777$X
inh777<-inh[which(inh$probe.id %in% inh777),]$gene.symbol
inh_grouped<-inh %>% group_by(gene.symbol) %>% summarize(h2_max=max(h2))
inh_grouped <- as.data.frame(inh_grouped)
rownames(inh_grouped) <- inh_grouped$gene.symbol


# adapt loaded geneset list
genesetl<-list()
for (i in seq(1,nrow(nrchd_gene_df))){
  gset<-unlist(str_split(nrchd_gene_df$leadingEdge[i]," "))
  genesetl[[paste(str_split(nrchd_gene_df$pathway[i],"_")[[1]][2:3],collapse="_")]]<-gset
}


# reformat subject variance data
ledge<-unique(unlist(enrichment_df$leadingEdge))
vpars_h<-vpars[c("subject_variance_explained","celltype","gene")]
vpars_h<-vpars_h[which(!(vpars_h$celltype %in% c("ILC","doublets","T_Platelet_bind","T_DN","NKT_like","CD8_SCM_like","B_Mem_CD11c"))),]
vpars_h<-reshape(vpars_h, idvar = "gene", timevar = "celltype", direction = "wide")
vpars_h[is.na(vpars_h)]<-0
genes<-vpars_h$gene
vpars_h<-vpars_h[which(colnames(vpars_h)!="gene")]
vpars_h<-sapply(vpars_h, as.numeric)
row.names(vpars_h)<-genes
colnames(vpars_h)<-as.vector(sapply(colnames(vpars_h),function(x){str_split_i(x,"\\.",2)}))
vpars_h<-vpars_h[which(rownames(vpars_h) %in% unlist(ledge)),]


# collect and reformat heatmap annotations
ledge_list<-list()
for (pway in unique(enrichment_df$pathway)){ 
  ledge<-unique(unlist(enrichment_df[which(enrichment_df$pathway==pway),]$leadingEdge))
  pway<-str_split_i(pway,"btm_",2)
  ledge_list[[pway]]<-ledge
}

#leading edge genes from bulk enriched pathways
p_annot_l<-list()
for (p in names(ledge_list)){
    p_annot<-as.numeric(rownames(vpars_h) %in% ledge_list[[p]])
    if(str_detect(p,"M61") | str_detect(p,"M7.2")){
      p_annot<-as.numeric(rownames(vpars_h) %in% ledge_list[["M61.0_enriched in NK cells (II)"]] | rownames(vpars_h) %in% ledge_list[["M7.2_enriched in NK cells (I)"]])
      p="M7.2_M61_enriched in NK cells (I/II)"
    }
    if(str_detect(p,"M11") | str_detect(p,"M118") | str_detect(p,"M81")){
	          p_annot<-as.numeric(rownames(vpars_h) %in% ledge_list[["M11.0_enriched in monocytes (II)"]] | rownames(vpars_h) %in% ledge_list[["M118.0_enriched in monocytes (IV)"]])
          p="M11_M81_M118_enriched in monocytes (II/IV)"
    }
    if(str_detect(p,"M69") | str_detect(p,"M47") | str_detect(p,"M47.2")){
      p_annot<-as.numeric(rownames(vpars_h) %in% ledge_list[["M47.0_enriched in B cells (I)"]] | rownames(vpars_h) %in% ledge_list[["M47.2_enriched in B cells (III)"]] | rownames(vpars_h) %in% ledge_list[["M69_enriched in B cells (VI)"]])
      p="M47_M47.2_M69_enriched in B cells (I/III/VI)"
    }
    if(str_detect(p,"M2.0") | str_detect(p,"M2.1")){
      p_annot<-as.numeric(rownames(vpars_h) %in% ledge_list[["M2.0_extracellular matrix (I)"]] | rownames(vpars_h) %in% ledge_list[["M2.1_extracellular matrix (II)"]])
      p="M2.0_M2.1_extracellular matrix (I/II)"
    }
    if(!(str_detect(p,"M51"))){
      p_annot_l[[p]]<-p_annot
    }
}
p_annot_l<-as.data.frame(do.call(cbind,p_annot_l))
rownames(p_annot_l)<-rownames(vpars_h)

#inheritable gens
p_annot<-as.numeric(rownames(vpars_h) %in% inh777)
p_annot_l$"HERITABILITY (Wright et al.,Nature Genetics 2014)"<-p_annot
p_annot_l$"HERITABILITY (continuous h2 value)"<-inh_grouped[rownames(p_annot_l),]$h2_max #

#clusterID
p<-pheatmap(t(vpars_h), scale="none", clustering_distance_cols="correlation", cutree_cols = 4, silent = T)

# cut heatmap tree
p_annot_l$clusterid<-cutree(p$tree_col, k = 4)

#output ultrastable BTM genes
ultrastab<-list()
vpars_h<-as.data.frame(vpars_h)
ultrastab$B_Naive<-rownames(vpars_h[(vpars_h$B_Naive>=0.5),])
ultrastab$CD8_Naive<-rownames(vpars_h[(vpars_h$CD8_Naive>=0.5),])
ultrastab$CD4_Naive<-rownames(vpars_h[(vpars_h$CD4_Naive>=0.5),])
ultrastab$NK_CD16hi<-rownames(vpars_h[(vpars_h$NK_CD16hi>=0.5),])
ultrastab$Mono_Classical<-rownames(vpars_h[(vpars_h$Mono_Classical>=0.5),])
ultrastab$B_Mem<-rownames(vpars_h[(vpars_h$B_Mem>=0.5),])
ultrastab$CD8_EM<-rownames(vpars_h[(vpars_h$CD8_EM>=0.5),])
ultrastab$CD8_TEMRA<-rownames(vpars_h[(vpars_h$CD8_TEMRA>=0.5),])
ultrastab$CD4_CM<-rownames(vpars_h[(vpars_h$CD4_CM>=0.5),])
ultrastab$CD4_Treg<-rownames(vpars_h[(vpars_h$CD4_Treg>=0.5),])
ultrastab$NK_CD56hiCD16lo<-rownames(vpars_h[(vpars_h$NK_CD56hiCD16lo>=0.5),])
ultrastab$Mono_NonClassical<-rownames(vpars_h[(vpars_h$Mono_NonClassical>=0.5),])
ultrastab$pDC<-rownames(vpars_h[(vpars_h$pDC>=0.5),])
ultrastab$cDC<-rownames(vpars_h[(vpars_h$cDC>=0.5),])

ultrastab$B_Naive_top50<-head(rownames(vpars_h[order(vpars_h$B_Naive,decreasing = T),]),50)
ultrastab$CD8_Naive_top50<-head(rownames(vpars_h[order(vpars_h$CD8_Naive,decreasing = T),]),50)
ultrastab$CD4_Naive_top50<-head(rownames(vpars_h[order(vpars_h$CD4_Naive,decreasing = T),]),50)
ultrastab$NK_CD16hi_top50<-head(rownames(vpars_h[order(vpars_h$NK_CD16hi,decreasing = T),]),50)
ultrastab$Mono_Classical_top50<-head(rownames(vpars_h[order(vpars_h$Mono_Classical,decreasing = T),]),50)
ultrastab$B_Mem_top50<-head(rownames(vpars_h[order(vpars_h$B_Mem,decreasing = T),]),50)
ultrastab$CD8_EM_top50<-head(rownames(vpars_h[order(vpars_h$CD8_EM,decreasing = T),]),50)
ultrastab$CD8_TEMRA_top50<-head(rownames(vpars_h[order(vpars_h$CD8_TEMRA,decreasing = T),]),50)
ultrastab$CD4_CM_top50<-head(rownames(vpars_h[order(vpars_h$CD4_CM,decreasing = T),]),50)
ultrastab$CD4_Treg_top50<-head(rownames(vpars_h[order(vpars_h$CD4_Treg,decreasing = T),]),50)
ultrastab$NK_CD56hiCD16lo_top50<-head(rownames(vpars_h[order(vpars_h$NK_CD56hiCD16lo,decreasing = T),]),50)
ultrastab$Mono_NonClassical_top50<-head(rownames(vpars_h[order(vpars_h$Mono_NonClassical,decreasing = T),]),50)
ultrastab$pDC_top50<-head(rownames(vpars_h[order(vpars_h$pDC,decreasing = T),]),50)
ultrastab$cDC_top50<-head(rownames(vpars_h[order(vpars_h$cDC,decreasing = T),]),50)
saveRDS(ultrastab,"data/output/age_subject_variance_ultrastab.RDS")


library(ComplexHeatmap)
col_fun = colorRamp2(c(-0.5, 0, 1), c("blue", "#EBEBEB", "red"))
col_fun1 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "red"))
col_fun2 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "green"))
col_fun3 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "violet"))
col_fun4 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "purple"))
col_fun5 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "turquoise"))
col_fun6 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "orange"))
col_fun7 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "magenta"))
col_fun8 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "brown"))
col_fun9 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "coral"))
col_fun10 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "darkgreen"))
col_fun11 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "lightblue"))
col_fun12 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "salmon"))
col_fun13 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "gold"))
col_fun14 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "burlywood"))
col_fun15 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "aquamarine"))
col_fun16 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "darkorange"))
col_fun17 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "blue"))
col_fun18 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "black"))
col_fun19 = colorRamp2(c(-0.5, 0, 1), c("black", "#EBEBEB", "darksalmon"))

col_list<-list("HERITABILITY (continuous h2 value)"=col_fun,"HERITABILITY (Wright et al.,Nature Genetics 2014)"=col_fun1,"M146_MHC-TLR7-TLR8 cluster"=col_fun2,"M47_M47.2_M69_enriched in B cells (I/III/VI)"=col_fun3,"S2_B cell surface signature"=col_fun4,"M5.0_regulation of antigen presentation and immune response"=col_fun5,"M37.0_immune activation - generic cluster"=col_fun6,"M7.2_M61_enriched in NK cells (I/II)"=col_fun7,"M37.1_enriched in neutrophils (I)"=col_fun8,"M7.0_enriched in T cells (I)"=col_fun9,"M7.1_T cell activation (I)"=col_fun10,"M16_TLR and inflammatory signaling"=col_fun11,"M32.1_platelet activation (II)"=col_fun12,"M5.1_T cell activation and signaling"=col_fun13,"M11_M81_M118_enriched in monocytes (II/IV)"=col_fun14,"S4_Monocyte surface signature"=col_fun15,"M4.3_myeloid cell enriched receptors and transporters"=col_fun16,"M2.0_M2.1_extracellular matrix (I/II)"=col_fun17,"M4.0_cell cycle and transcription"=col_fun18,"M49_transcription regulation in cell development"=col_fun19)

n_sorted<-length(unique(vpars_sort_coarse$celltype))
split<-factor(c(rep("Unsorted",dim(vpars_h)[2]-n_sorted),rep("Sorted",n_sorted)),levels=c("Unsorted","Sorted"))

vpars_h_c1<-vpars_h[p_annot_l$clusterid==1,]
p_annot_l_c1<-p_annot_l[p_annot_l$clusterid==1,]
vpars_h_c1<-vpars_h_c1[order(p_annot_l_c1$"HERITABILITY (continuous h2 value)", decreasing = T),]
p_annot_l_c1<-p_annot_l_c1[order(p_annot_l_c1$"HERITABILITY (continuous h2 value)", decreasing = T),]
p_annot_l_c1$clusterid<-NULL
mat = t(vpars_h_c1)
column_ha = HeatmapAnnotation(df = p_annot_l_c1, col = col_list, na_col = "black", show_legend = F, show_annotation_name=F)
h1<-Heatmap(mat, name = "scVES", top_annotation = column_ha, col = magma(100), cluster_columns=F, cluster_rows=F,show_column_names=F,row_split = split, column_title = "C1")

vpars_h_c1<-vpars_h[p_annot_l$clusterid==2,]
p_annot_l_c1<-p_annot_l[p_annot_l$clusterid==2,]
vpars_h_c1<-vpars_h_c1[order(p_annot_l_c1$"HERITABILITY (continuous h2 value)", decreasing = T),]
p_annot_l_c1<-p_annot_l_c1[order(p_annot_l_c1$"HERITABILITY (continuous h2 value)", decreasing = T),]
p_annot_l_c1$clusterid<-NULL
mat = t(vpars_h_c1)
column_ha = HeatmapAnnotation(df = p_annot_l_c1, col = col_list, na_col = "black", show_legend = F, show_annotation_name=F)
h2<-Heatmap(mat, name = "scVES", top_annotation = column_ha, col = magma(100), cluster_columns=F, cluster_rows=F,show_column_names=F,row_split = split, column_title = "C2")

vpars_h_c1<-vpars_h[p_annot_l$clusterid==3,]
p_annot_l_c1<-p_annot_l[p_annot_l$clusterid==3,]
vpars_h_c1<-vpars_h_c1[order(p_annot_l_c1$"HERITABILITY (continuous h2 value)", decreasing = T),]
p_annot_l_c1<-p_annot_l_c1[order(p_annot_l_c1$"HERITABILITY (continuous h2 value)", decreasing = T),]
p_annot_l_c1$clusterid<-NULL
mat = t(vpars_h_c1)
column_ha = HeatmapAnnotation(df = p_annot_l_c1, col = col_list, na_col = "black", show_legend = F, show_annotation_name=F)
h3<-Heatmap(mat, name = "scVES", top_annotation = column_ha, col = magma(100), cluster_columns=F, cluster_rows=F,show_column_names=F,row_split = split, column_title = "C3")

vpars_h_c1<-vpars_h[p_annot_l$clusterid==4,]
p_annot_l_c1<-p_annot_l[p_annot_l$clusterid==4,]
vpars_h_c1<-vpars_h_c1[order(p_annot_l_c1$"HERITABILITY (continuous h2 value)", decreasing = T),]
p_annot_l_c1<-p_annot_l_c1[order(p_annot_l_c1$"HERITABILITY (continuous h2 value)", decreasing = T),]
p_annot_l_c1$clusterid<-NULL
mat = t(vpars_h_c1)
column_ha = HeatmapAnnotation(df = p_annot_l_c1, col = col_list, na_col = "black", show_legend = F)
h4<-Heatmap(mat, name = "scVES", top_annotation = column_ha, col = magma(100), cluster_columns=F, cluster_rows=F,show_column_names=F,row_split = split, column_title = "C4")

pdf("data/output/VES_Heatmap.pdf",width=12,height=9)
h1+h2+h3+h4
dev.off()

ultrastab_sc<-list()
ultrastab_sc[["csC1"]]<-rownames(p_annot_l)[p_annot_l$clusterid==1]
ultrastab_sc[["csC2"]]<-rownames(p_annot_l)[p_annot_l$clusterid==2]
ultrastab_sc[["csC3"]]<-rownames(p_annot_l)[p_annot_l$clusterid==3]
ultrastab_sc[["csC4"]]<-rownames(p_annot_l)[p_annot_l$clusterid==4]

#visualize variance partitioning for top40 genes per main cluster
p_annot_l$clusterid<-cutree(p$tree_col, k = 4)[rownames(vpars_h)]

vpars<-readRDS(snakemake@input[["vpars"]])
vpars_sort_coarse=readRDS(snakemake@input[["vpars_sort"]])

vpars<-vpars[c("batch_variance_explained","subject_variance_explained","sex_variance_explained","residual_variance_explained","age_variance_explained","celltype","gene")]
vpars_sort_coarse<-vpars_sort_coarse[c("batch_variance_explained","subject_variance_explained","sex_variance_explained","residual_variance_explained","age_variance_explained","celltype","gene")]

#var_b (Bcell dominated cluster)
var_b<-vpars[vpars$gene %in% row.names(p_annot_l[which(p_annot_l$clusterid==3),]),]
var_b<-var_b[var_b$celltype=="CD8_EM",]
var_b<-var_b %>% group_by(gene) %>% dplyr::slice(which.max(subject_variance_explained)) %>% as.data.frame()
var_b<-head(var_b[order(var_b$subject_variance_explained, decreasing = T),],40)
colnames(var_b)<-c("batch","Subject","Sex","Residuals","Age","celltype","gene")
var_b<-reshape2::melt(var_b[c("Subject","Sex","Residuals","Age","gene")])
scale_df<-as.data.frame(var_b %>% group_by(gene) %>% summarize(scalefactor=1/sum(value)))
var_b<-merge(var_b,scale_df,)
var_b$value<-var_b$value*var_b$scalefactor
var_b_subj<-var_b[var_b$variable=="Subject",]
var_b_subj<-var_b_subj[order(var_b_subj$value, decreasing = T),]
var_b<-rbind(var_b_subj,var_b[var_b$variable!="Subject",])
var_b$variable<-factor(var_b$variable,levels=c("Residuals","Age","Sex","Subject"))
var_b$celltype<-"CD8_EM"
p2<-ggplot(data=var_b,aes(y=gene,x=value,group=variable,fill=variable))+geom_bar(stat='identity',colour="black",size=0.25)+scale_y_discrete(limits = rev(head(var_b,40)$gene)) + theme_classic() + labs(title="sc-C3") + scale_fill_manual(values=c("white","#619CFF","#00BA38","#F8766D")) +facet_wrap(vars(celltype))

var_b$heritability<-0
var_b$heritability[which(var_b$gene %in% inh_grouped$gene.symbol)]<-1
var_b$heritability[which(var_b$gene %in% inh777)]<-2
p1 <- ggplot(var_b, aes(x = 0,  y = gene, shape=factor(heritability))) + geom_point(aes(colour=factor(heritability)))+scale_color_manual(values=c("black","white","#F8766D"))+scale_y_discrete(limits = rev(head(var_b,40)$gene)) +theme_minimal() + theme(axis.text = element_blank(), axis.title = element_blank(),panel.grid = element_blank()) + scale_shape_manual(values=c(4,26,19))
pp1<-(p2 + theme(legend.position="none") | p1 + theme(legend.position="none")) + plot_layout(widths = c(10, 1))

ultrastab_sc[["csC3-CD8_EM"]]<-unique(var_b$gene)
	

#var_t (NKcell dominated cluster)
var_t<-vpars[vpars$gene %in% row.names(p_annot_l[which(p_annot_l$clusterid==2),]),]
var_t<-var_t[var_t$celltype=="B_Mem",]
var_t<-var_t %>% group_by(gene) %>% dplyr::slice(which.max(subject_variance_explained)) %>% as.data.frame()
var_t<-head(var_t[order(var_t$subject_variance_explained, decreasing = T),],40)
colnames(var_t)<-c("batch","Subject","Sex","Residuals","Age","celltype","gene")
var_t<-reshape2::melt(var_t[c("Subject","Sex","Residuals","Age","gene")])
scale_df<-as.data.frame(var_t %>% group_by(gene) %>% summarize(scalefactor=1/sum(value)))
var_t<-merge(var_t,scale_df,)
var_t$value<-var_t$value*var_t$scalefactor
var_t_subj<-var_t[var_t$variable=="Subject",]
var_t_subj<-var_t_subj[order(var_t_subj$value, decreasing = T),]
var_t<-rbind(var_t_subj,var_t[var_t$variable!="Subject",])
var_t$variable<-factor(var_t$variable,levels=c("Residuals","Age","Sex","Subject"))
var_t$celltype<-"B_Mem"
p2<-ggplot(data=var_t,aes(y=gene,x=value,group=variable,fill=variable))+geom_bar(stat='identity',colour="black",size=0.25)+scale_y_discrete(limits = rev(head(var_t,40)$gene)) + theme_classic() + labs(title="sc-C2") + scale_fill_manual(values=c("white","#619CFF","#00BA38","#F8766D")) +facet_wrap(vars(celltype))

var_t$heritability<-0
var_t$heritability[which(var_t$gene %in% inh_grouped$gene.symbol)]<-1
var_t$heritability[which(var_t$gene %in% inh777)]<-2
p1 <- ggplot(var_t, aes(x = 0,  y = gene, shape=factor(heritability))) + geom_point(aes(colour=factor(heritability)))+scale_color_manual(values=c("black","white","#F8766D"))+scale_y_discrete(limits = rev(head(var_t,40)$gene)) +theme_minimal() + theme(axis.text = element_blank(), axis.title = element_blank(),panel.grid = element_blank()) + scale_shape_manual(values=c(4,26,19))
pp2<-(p2 + theme(legend.position="none") | p1 + theme(legend.position="none")) + plot_layout(widths = c(10, 1))

ultrastab_sc[["csC2-B_Mem"]]<-unique(var_t$gene)


#var_n (Tcell dominated cluster)
var_n<-vpars[vpars$gene %in% row.names(p_annot_l[which(p_annot_l$clusterid==4),]),]
var_n<-var_n[var_n$celltype=="CD4_Naive",]
var_n<-var_n %>% group_by(gene) %>% dplyr::slice(which.max(subject_variance_explained)) %>% as.data.frame()
var_n<-head(var_n[order(var_n$subject_variance_explained, decreasing = T),],40)
colnames(var_n)<-c("batch","Subject","Sex","Residuals","Age","celltype","gene")
var_n<-reshape2::melt(var_n[c("Subject","Sex","Residuals","Age","gene")])
scale_df<-as.data.frame(var_n %>% group_by(gene) %>% summarize(scalefactor=1/sum(value)))
var_n<-merge(var_n,scale_df,)
var_n$value<-var_n$value*var_n$scalefactor
var_n_subj<-var_n[var_n$variable=="Subject",]
var_n_subj<-var_n_subj[order(var_n_subj$value, decreasing = T),]
var_n<-rbind(var_n_subj,var_n[var_n$variable!="Subject",])
var_n$variable<-factor(var_n$variable,levels=c("Residuals","Age","Sex","Subject"))
var_n$celltype<-"CD4_Naive"
p2<-ggplot(data=var_n,aes(y=gene,x=value,group=variable,fill=variable))+geom_bar(stat='identity',colour="black",size=0.25)+scale_y_discrete(limits = rev(head(var_n,40)$gene)) + theme_classic() + labs(title="sc-C4") + scale_fill_manual(values=c("white","#619CFF","#00BA38","#F8766D")) +facet_wrap(vars(celltype))

var_n$heritability<-0
var_n$heritability[which(var_n$gene %in% inh_grouped$gene.symbol)]<-1
var_n$heritability[which(var_n$gene %in% inh777)]<-2
p1 <- ggplot(var_n, aes(x = 0,  y = gene, shape=factor(heritability))) + geom_point(aes(colour=factor(heritability)))+scale_color_manual(values=c("black","white","#F8766D"))+scale_y_discrete(limits = rev(head(var_n,40)$gene)) +theme_minimal() + theme(axis.text = element_blank(), axis.title = element_blank(),panel.grid = element_blank()) + scale_shape_manual(values=c(4,26,19))
pp3<-(p2 + theme(legend.position="none") | p1 + theme(legend.position="none")) + plot_layout(widths = c(10, 1))

ultrastab_sc[["csC4-CD4_Naive"]]<-unique(var_n$gene)


#var_m (Monocyte dominated cluster)
var_m<-vpars[vpars$gene %in% row.names(p_annot_l[which(p_annot_l$clusterid==1),]),]
var_m<-var_m[var_m$celltype=="Mono_Classical",]
var_m<-var_m %>% group_by(gene) %>% dplyr::slice(which.max(subject_variance_explained)) %>% as.data.frame()
var_m<-head(var_m[order(var_m$subject_variance_explained, decreasing = T),],40)
colnames(var_m)<-c("batch","Subject","Sex","Residuals","Age","celltype","gene")
var_m<-reshape2::melt(var_m[c("Subject","Sex","Residuals","Age","gene")])
scale_df<-as.data.frame(var_m %>% group_by(gene) %>% summarize(scalefactor=1/sum(value)))
var_m<-merge(var_m,scale_df,)
var_m$value<-var_m$value*var_m$scalefactor
var_m_subj<-var_m[var_m$variable=="Subject",]
var_m_subj<-var_m_subj[order(var_m_subj$value, decreasing = T),]
var_m<-rbind(var_m_subj,var_m[var_m$variable!="Subject",])
var_m$variable<-factor(var_m$variable,levels=c("Residuals","Age","Sex","Subject"))
var_m$celltype<-"Mono_Classical"
p2<-ggplot(data=var_m,aes(y=gene,x=value,group=variable,fill=variable))+geom_bar(stat='identity',colour="black",size=0.25)+scale_y_discrete(limits = rev(head(var_m,40)$gene)) + theme_classic() + labs(title="sc-C1") + scale_fill_manual(values=c("white","#619CFF","#00BA38","#F8766D"))+facet_wrap(vars(celltype)) 

var_m$heritability<-0
var_m$heritability[which(var_m$gene %in% inh_grouped$gene.symbol)]<-1
var_m$heritability[which(var_m$gene %in% inh777)]<-2
p1 <- ggplot(var_m, aes(x = 0,  y = gene, shape=factor(heritability))) + geom_point(aes(colour=factor(heritability)))+scale_color_manual(values=c("black","white","#F8766D"))+scale_y_discrete(limits = rev(head(var_m,40)$gene)) +theme_minimal() + theme(axis.text = element_blank(), axis.title = element_blank(),panel.grid = element_blank()) + scale_shape_manual(values=c(4,26,19))
pp4<-(p2 + theme(legend.position="none") | p1 + theme(legend.position="none")) + plot_layout(widths = c(10, 1))

ultrastab_sc[["csC1-Mono"]]<-unique(var_m$gene)


#var_m (NK dominated cluster)
var_m<-vpars[vpars$gene %in% row.names(p_annot_l[which(p_annot_l$clusterid==3),]),]
var_m<-var_m[var_m$celltype=="NK_CD16hi",]
var_m<-var_m %>% group_by(gene) %>% dplyr::slice(which.max(subject_variance_explained)) %>% as.data.frame()
var_m<-head(var_m[order(var_m$subject_variance_explained, decreasing = T),],40)
colnames(var_m)<-c("batch","Subject","Sex","Residuals","Age","celltype","gene")
var_m<-reshape2::melt(var_m[c("Subject","Sex","Residuals","Age","gene")])
scale_df<-as.data.frame(var_m %>% group_by(gene) %>% summarize(scalefactor=1/sum(value)))
var_m<-merge(var_m,scale_df,)
var_m$value<-var_m$value*var_m$scalefactor
var_m_subj<-var_m[var_m$variable=="Subject",]
var_m_subj<-var_m_subj[order(var_m_subj$value, decreasing = T),]
var_m<-rbind(var_m_subj,var_m[var_m$variable!="Subject",])
var_m$variable<-factor(var_m$variable,levels=c("Residuals","Age","Sex","Subject"))
var_m$celltype<-"NK_CD16hi"
p2<-ggplot(data=var_m,aes(y=gene,x=value,group=variable,fill=variable))+geom_bar(stat='identity',colour="black",size=0.25)+scale_y_discrete(limits = rev(head(var_m,40)$gene)) + theme_classic() + labs(title="sc-C4") + scale_fill_manual(values=c("white","#619CFF","#00BA38","#F8766D"))+facet_wrap(vars(celltype))

var_m$heritability<-0
var_m$heritability[which(var_m$gene %in% inh_grouped$gene.symbol)]<-1
var_m$heritability[which(var_m$gene %in% inh777)]<-2
p1 <- ggplot(var_m, aes(x = 0,  y = gene, shape=factor(heritability))) + geom_point(aes(colour=factor(heritability)))+scale_color_manual(values=c("black","white","#F8766D"))+scale_y_discrete(limits = rev(head(var_m,40)$gene)) +theme_minimal() + theme(axis.text = element_blank(), axis.title = element_blank(),panel.grid = element_blank()) + scale_shape_manual(values=c(4,26,19))
pp5<-(p2 + theme(legend.position="none") | p1 + theme(legend.position="none")) + plot_layout(widths = c(10, 1))

ultrastab_sc[["csC3-NK"]]<-unique(var_m$gene)


var_m<-vpars_sort_coarse[vpars_sort_coarse$celltype=="sorted-HSPC",]
var_m<-var_m[var_m$gene %in% unique(unlist(enrichment_df_all$leadingEdge)),]
var_m<-var_m %>% group_by(gene) %>% dplyr::slice(which.max(subject_variance_explained)) %>% as.data.frame()
var_m<-head(var_m[order(var_m$subject_variance_explained, decreasing = T),],40)
colnames(var_m)<-c("batch","Subject","Sex","Residuals","Age","celltype","gene")
var_m<-reshape2::melt(var_m[c("Subject","Sex","Residuals","Age","gene")])
scale_df<-as.data.frame(var_m %>% group_by(gene) %>% summarize(scalefactor=1/sum(value)))
var_m<-merge(var_m,scale_df,)
var_m$value<-var_m$value*var_m$scalefactor
var_m_subj<-var_m[var_m$variable=="Subject",]
var_m_subj<-var_m_subj[order(var_m_subj$value, decreasing = T),]
var_m<-rbind(var_m_subj,var_m[var_m$variable!="Subject",])
var_m$variable<-factor(var_m$variable,levels=c("Residuals","Age","Sex","Subject"))
var_m$celltype<-"sorted-HSPC"
p2<-ggplot(data=var_m,aes(y=gene,x=value,group=variable,fill=variable))+geom_bar(stat='identity',colour="black",size=0.25)+scale_y_discrete(limits = rev(head(var_m,40)$gene)) + theme_classic() + labs(title="all") + scale_fill_manual(values=c("white","#619CFF","#00BA38","#F8766D"))+facet_wrap(vars(celltype))

var_m$heritability<-0
var_m$heritability[which(var_m$gene %in% inh_grouped$gene.symbol)]<-1
var_m$heritability[which(var_m$gene %in% inh777)]<-2
p1 <- ggplot(var_m, aes(x = 0,  y = gene, shape=factor(heritability))) + geom_point(aes(colour=factor(heritability)))+scale_color_manual(values=c("black","white","#F8766D"))+scale_y_discrete(limits = rev(head(var_m,40)$gene)) +theme_minimal() + theme(axis.text = element_blank(), axis.title = element_blank(),panel.grid = element_blank()) + scale_shape_manual(values=c(4,26,19))
pp6<-(p2 + theme(legend.position="none") | p1 + theme(legend.position="none")) + plot_layout(widths = c(10, 1))


ultrastab_sc[["all-HSPC"]]<-unique(var_m$gene)
saveRDS(ultrastab_sc,"data/output/age_subject_variance_ultrastab_sc.RDS")


pdf("data/output/sc-C3_cluster_top40.pdf",width=2.5,height=8)
pp1
dev.off()
pdf("data/output/sc-C2_cluster_top40.pdf",width=2.5,height=8)
pp2
dev.off()
pdf("data/output/sc-C4_cluster_top40.pdf",width=2.5,height=8)
pp3
dev.off()
pdf("data/output/sc-C1_cluster_top40.pdf",width=2.5,height=8)
pp4
dev.off()
pdf("data/output/sc-C3NK_cluster_top40.pdf",width=2.5,height=8)
pp5
dev.off()
pdf("data/output/all-HSPC_cluster_top40.pdf",width=2.5,height=8)
pp6
dev.off()

detach("package:ComplexHeatmap", unload = TRUE)



### Progenitor Heatmap

vpars=readRDS(snakemake@input[["vpars_fine"]])
enrichment_df_fine<-readRDS(snakemake@input[["enrichment_df_fine"]])
#ledge_list<-gene_sets$go.bp
ledge_list<-list()
for (pway in unique(enrichment_df_fine$pathway)){
	ledge<-unique(unlist(enrichment_df_fine[which(enrichment_df_fine$pathway==pway),]$leadingEdge))
	ledge_list[[pway]]<-ledge
}

ledge<-unique(unlist(enrichment_df_fine$leadingEdge))
vpars_h<-vpars[c("subject_variance_explained","celltype","gene")]
vpars_h<-reshape(vpars_h, idvar = "gene", timevar = "celltype", direction = "wide")
vpars_h[is.na(vpars_h)]<-0
genes<-vpars_h$gene
vpars_h<-vpars_h[which(colnames(vpars_h)!="gene")]
vpars_h<-sapply(vpars_h, as.numeric)
row.names(vpars_h)<-genes
colnames(vpars_h)<-as.vector(sapply(colnames(vpars_h),function(x){str_split_i(x,"\\.",2)}))
vpars_h<-vpars_h[which(rownames(vpars_h) %in% unlist(ledge)),]

#pways<-c("GO_HEMATOPOIETIC_PROGENITOR_CELL_DIFFERENTIATION","GO_REGULATION_OF_HEMATOPOIETIC_PROGENITOR_CELL_DIFFERENTIATION","GO_NEGATIVE_REGULATION_OF_HEMATOPOIETIC_PROGENITOR_CELL_DIFFERENTIATION","GO_LYMPHOCYTE_DIFFERENTIATION","GO_REGULATION_OF_LYMPHOCYTE_DIFFERENTIATION","GO_POSITIVE_REGULATION_OF_LYMPHOCYTE_DIFFERENTIATION","GO_LYMPHOID_PROGENITOR_CELL_DIFFERENTIATION","GO_NEGATIVE_REGULATION_OF_LYMPHOCYTE_DIFFERENTIATION","GO_POSITIVE_REGULATION_OF_MYELOID_LEUKOCYTE_DIFFERENTIATION","GO_REGULATION_OF_MYELOID_LEUKOCYTE_DIFFERENTIATION","GO_MYELOID_LEUKOCYTE_DIFFERENTIATION","GO_MYELOID_CELL_DIFFERENTIATION","GO_REGULATION_OF_MYELOID_CELL_DIFFERENTIATION","GO_NEGATIVE_REGULATION_OF_MYELOID_LEUKOCYTE_DIFFERENTIATION","GO_POSITIVE_REGULATION_OF_MYELOID_CELL_DIFFERENTIATION","GO_NEGATIVE_REGULATION_OF_MYELOID_CELL_DIFFERENTIATION")
#pways<-c("btm_M4.3_myeloid cell enriched receptors and transporters","GO_LEUKOCYTE_DIFFERENTIATION","GO_POSITIVE_REGULATION_OF_LEUKOCYTE_DIFFERENTIATION","GO_REGULATION_OF_LEUKOCYTE_DIFFERENTIATION","reactome_Immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell","GO_LYMPHOCYTE_MEDIATED_IMMUNITY","GO_IMMUNE_SYSTEM_DEVELOPMENT","GO_IMMUNE_EFFECTOR_PROCESS","GO_POSITIVE_REGULATION_OF_LEUKOCYTE_MEDIATED_IMMUNITY","GO_NEGATIVE_REGULATION_OF_IMMUNE_SYSTEM_PROCESS","KEGG_NATURAL_KILLER_CELL_MEDIATED_CYTOTOXICITY","GO_REGULATION_OF_NATURAL_KILLER_CELL_MEDIATED_IMMUNITY","GO_INNATE_IMMUNE_RESPONSE","GO_LEUKOCYTE_ACTIVATION")
pways<-c("GO_ACTIVATION_OF_IMMUNE_RESPONSE","GO_IMMUNE_EFFECTOR_PROCESS","GO_B_CELL_MEDIATED_IMMUNITY","GO_IMMUNE_RESPONSE_REGULATING_CELL_SURFACE_RECEPTOR_SIGNALING_PATHWAY","GO_CYTOKINE_MEDIATED_SIGNALING_PATHWAY","GO_POSITIVE_REGULATION_OF_IMMUNE_RESPONSE","GO_HUMORAL_IMMUNE_RESPONSE","GO_INNATE_IMMUNE_RESPONSE","reactome_Immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell","KEGG_NATURAL_KILLER_CELL_MEDIATED_CYTOTOXICITY","KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION","reactome_Neutrophil degranulation")

p_annot_l<-list()
for (p in intersect(names(ledge_list),pways)){
	p_annot<-as.numeric(rownames(vpars_h) %in% ledge_list[[p]])
	p_annot_l[[p]]<-p_annot
}
p_annot_l<-as.data.frame(do.call(cbind,p_annot_l))
rownames(p_annot_l)<-rownames(vpars_h)

###inheritable gens
p_annot<-as.numeric(rownames(vpars_h) %in% inh777)
p_annot_l$"HERITABILITY (Wright et al.,Nature Genetics 2014)"<-p_annot
p_annot_l$"HERITABILITY (continuous h2 value)"<-inh_grouped[rownames(p_annot_l),]$h2_max #
p_annot_l<-p_annot_l[which(rowSums(vpars_h)>0),]
vpars_h<-vpars_h[which(rowSums(vpars_h)>0),]
p<-pheatmap(t(vpars_h), scale="none", clustering_distance_cols="correlation", cutree_cols = 2, silent = T)
p_annot_l$clusterid<-cutree(p$tree_col, k = 2)

library(ComplexHeatmap)
col_list<-list("HERITABILITY (continuous h2 value)"=col_fun,
	       "HERITABILITY (Wright et al.,Nature Genetics 2014)"=col_fun1,
	       "reactome_Immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell"=col_fun2,
	       "reactome_Neutrophil degranulation"=col_fun3,
	       "GO_HUMORAL_IMMUNE_RESPONSE"=col_fun8,
	       "GO_INNATE_IMMUNE_RESPONSE"=col_fun9,
	       "KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION"=col_fun10,
	       "KEGG_NATURAL_KILLER_CELL_MEDIATED_CYTOTOXICITY"=col_fun11,
	       "GO_IMMUNE_EFFECTOR_PROCESS"=col_fun12,
	       "GO_B_CELL_MEDIATED_IMMUNITY"=col_fun13,
	       "GO_IMMUNE_RESPONSE_REGULATING_CELL_SURFACE_RECEPTOR_SIGNALING_PATHWAY"=col_fun14,
               "GO_CYTOKINE_MEDIATED_SIGNALING_PATHWAY"=col_fun15,
	       "GO_POSITIVE_REGULATION_OF_IMMUNE_RESPONSE"=col_fun16,
	       "GO_ACTIVATION_OF_IMMUNE_RESPONSE"=col_fun17)
#col_list<-list("HERITABILITY (continuous h2 value)"=col_fun,
#               "HERITABILITY (Wright et al.,Nature Genetics 2014)"=col_fun1,
#               "GO_HEMATOPOIETIC_PROGENITOR_CELL_DIFFERENTIATION"=col_fun2,
#               "GO_REGULATION_OF_HEMATOPOIETIC_PROGENITOR_CELL_DIFFERENTIATION"=col_fun3,
#               "GO_NEGATIVE_REGULATION_OF_HEMATOPOIETIC_PROGENITOR_CELL_DIFFERENTIATION"=col_fun4,
#               "GO_LYMPHOCYTE_DIFFERENTIATION"=col_fun5,
#               "GO_REGULATION_OF_LYMPHOCYTE_DIFFERENTIATION"=col_fun6,
#               "GO_POSITIVE_REGULATION_OF_LYMPHOCYTE_DIFFERENTIATION"=col_fun7,
#               "GO_LYMPHOID_PROGENITOR_CELL_DIFFERENTIATION"=col_fun8,
#               "GO_NEGATIVE_REGULATION_OF_LYMPHOCYTE_DIFFERENTIATION"=col_fun9,
#               "GO_POSITIVE_REGULATION_OF_MYELOID_LEUKOCYTE_DIFFERENTIATION"=col_fun10,
#               "GO_REGULATION_OF_MYELOID_LEUKOCYTE_DIFFERENTIATION"=col_fun11,
#               "GO_MYELOID_LEUKOCYTE_DIFFERENTIATION"=col_fun12,
#               "GO_MYELOID_CELL_DIFFERENTIATION"=col_fun13,
#               "GO_REGULATION_OF_MYELOID_CELL_DIFFERENTIATION"=col_fun14,
#               "GO_NEGATIVE_REGULATION_OF_MYELOID_LEUKOCYTE_DIFFERENTIATION"=col_fun15,
#               "GO_POSITIVE_REGULATION_OF_MYELOID_CELL_DIFFERENTIATION"=col_fun16,
#               "GO_NEGATIVE_REGULATION_OF_MYELOID_CELL_DIFFERENTIATION"=col_fun17)

vpars_h_c1<-vpars_h[p_annot_l$clusterid==1,]
p_annot_l_c1<-p_annot_l[p_annot_l$clusterid==1,]
vpars_h_c1<-vpars_h_c1[order(p_annot_l_c1$"HERITABILITY (continuous h2 value)", decreasing = T),]
p_annot_l_c1<-p_annot_l_c1[order(p_annot_l_c1$"HERITABILITY (continuous h2 value)", decreasing = T),]
p_annot_l_c1$clusterid<-NULL
mat = t(vpars_h_c1)
column_ha = HeatmapAnnotation(df = p_annot_l_c1, col = col_list, na_col = "black", show_legend = F, show_annotation_name=F)
h1<-Heatmap(mat, name = "scVES", top_annotation = column_ha, col = magma(100), cluster_columns=F, cluster_rows=F,show_column_names=F, column_title = "psC1")
h1

vpars_h_c1<-vpars_h[p_annot_l$clusterid==2,]
p_annot_l_c1<-p_annot_l[p_annot_l$clusterid==2,]
vpars_h_c1<-vpars_h_c1[order(p_annot_l_c1$"HERITABILITY (continuous h2 value)", decreasing = T),]
p_annot_l_c1<-p_annot_l_c1[order(p_annot_l_c1$"HERITABILITY (continuous h2 value)", decreasing = T),]
p_annot_l_c1$clusterid<-NULL
mat = t(vpars_h_c1)
column_ha = HeatmapAnnotation(df = p_annot_l_c1, col = col_list, na_col = "black", show_legend = F)
h2<-Heatmap(mat, name = "scVES", top_annotation = column_ha, col = magma(100), cluster_columns=F, cluster_rows=F,show_column_names=F, column_title = "psC2")
ledge_list<-list()


pdf("data/output/VES_Heatmap_sorted.pdf",width=15,height=6)
h1+h2
dev.off()
