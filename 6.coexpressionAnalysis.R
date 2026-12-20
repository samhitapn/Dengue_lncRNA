'''@Title: R script to build and analyse the correlation profile between deifferentially expressed lncRNAs and mRNAs
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Normalised expression counts of differnetially expressed lncRNAs and mRNAs 
   @Output: Correlation profile and analysis plots
'''
######### LIBRARIES
library(data.table)
library(reshape2)
library(ggplot2)
library(dplyr)


######## FUNCTION - Get per contrast DEGs
lnc_mrna_cor <- lapply(unique(deResults_10S_10R$Results[,contrast]), function(x){
  print(x)
  c1 <- paste0("*",strsplit(x,"_")[[1]][2],"*")
  c2 <- paste0("*",strsplit(x,"_")[[1]][4],"*")
  filter <- paste0(c1,"|",c2)
  
  ######## DE lncRNA and counts
  listDEGs_lncRNA <- unique(deResults_10S_10R$Results[DiffExpression != "NoChange" & contrast == x,GeneName])
  normCounts_lncRNA <- counts(deResults_10S_10R$DE,normalized = TRUE)
  dim(normCounts_lncRNA)
  
  # Filter contrast specific DEGs
  normCounts_lncRNA <- normCounts_lncRNA[row.names(normCounts_lncRNA) %in% listDEGs_lncRNA,]
  dim(normCounts_lncRNA)
  
  # Filter contrast specific samples
  normCounts_lncRNA <- normCounts_lncRNA[,which(grepl(filter,colnames(normCounts_lncRNA)))]
  dim(normCounts_lncRNA)
  
  ######## All mRNA and counts
  normCounts_mRNA <- counts(deResults_10S_10R_mRNA$DE,normalized = TRUE)
  dim(normCounts_mRNA)
  
  ######## mRNA DE list
  listDEGs_mRNA <- unique(deResults_10S_10R_mRNA$Results[DiffExpression != "NoChange" & contrast == x,GeneName])
  normCounts_mRNA <- normCounts_mRNA[row.names(normCounts_mRNA) %in% listDEGs_mRNA,]
  dim(normCounts_mRNA)
  
  # Filter contrast specific samples
  normCounts_mRNA <- normCounts_mRNA[,which(grepl(filter,colnames(normCounts_mRNA)))]
  dim(normCounts_mRNA)
  
  ######## Correlation
  library(Hmisc)
  cor_res <- rcorr(t(normCounts_lncRNA), t(normCounts_mRNA), type="pearson")
  
  cor <- as.data.table(as.table(cor_res$r[1:dim(normCounts_lncRNA)[1],(dim(normCounts_lncRNA)[1]+1):dim(cor_res$r)[1]]))   
  p <- as.data.table(as.table(cor_res$P[1:dim(normCounts_lncRNA)[1],(dim(normCounts_lncRNA)[1]+1):dim(cor_res$r)[1]]))   
  
  names(cor) <- c("lncRNA","mRNA","R")
  names(p) <- c("lncRNA","mRNA","pValue")
  
  corRes <- merge(cor,p,by = c("lncRNA","mRNA"))
  corRes <- corRes[,Contrast := x]
  rm(cor)
  rm(p)
  
  return(corRes)
})
lnc_mrna_cor_all <- rbindlist(lnc_mrna_cor)

fwrite(lnc_mrna_cor_all,
       "lncDEG_mRNADEG_perContrast_all_batchVersion.tsv",
       sep = "\t",quote = FALSE, row.names = FALSE)

####### PLOTS
########## Data
coexp <- fread("lncDEG_mRNADEG_perContrast_all_batchVersion.tsv",
               header = TRUE, stringsAsFactors = FALSE)
coexp_fdr <- coexp[,padj := p.adjust(
  coexp[,pValue],
  method = "BH"
)]

coexp_filtered <- coexp_fdr[padj <= 0.05 & R >= 0.75 & Contrast == "Severity_Severe_vs_Mild"]
lnc <- unique(coexp_filtered[,lncRNA])
pc <- unique(coexp_filtered[,mRNA])
#pc <- unique(dt_spli1[,genes])
coexp_reqd <- dcast.data.table(coexp[pValue <= 0.05 & lncRNA %in% lnc & mRNA %in% pc & Contrast == "Severity_Severe_vs_Mild",
                                     c(1,2,3)],lncRNA ~ mRNA)
coexp_reqd[is.na(coexp_reqd)] <- 0
coexp_reqd_mat <- as.matrix(coexp_reqd[,-1])
row.names(coexp_reqd_mat) <- unlist(coexp_reqd[,lncRNA])
row.names(coexp_reqd_mat) <- ifelse(rownames(coexp_reqd_mat) %in% lnc,
                                    rownames(coexp_reqd_mat),
                                    "")

colnames(coexp_reqd_mat) <- ifelse(colnames(coexp_reqd_mat) %in% pc,
                                   colnames(coexp_reqd_mat),
                                   "-")

coexp_fdr[padj <= 0.05] %>%
  ggplot(aes(x = R,fill = Contrast)) +
  geom_density(alpha = 1,colour = NA) +
  geom_vline(xintercept = c(0.75),linetype = "dotted",linewidth = 1) +
  facet_grid(factor(Contrast,
                    levels = c("Severity_Moderate_vs_Mild","Severity_Severe_vs_Mild"),
                    labels = c("Moderate vs\nMild","Severe vs\nMild"))~.) +
  labs(x = "Pearson Correlation (R)",
       y = "Density",
       title = "lncRNA-mRNA Correlation\n(padj <= 0.05)") +
  theme_test() +
  scale_fill_manual(values = c("Severity_Moderate_vs_Mild" = "#7c916fff",
                               "Severity_Severe_vs_Mild" = "#d38d5fff")) +
  theme(legend.position = "none",
        legend.text = element_text(size = 15,colour = "black"),
        #axis.line = element_line(colour = "black",linewidth = 0),
        axis.line = element_blank(),
        plot.title = element_text(size = 18,hjust = 0.5),
        plot.background = element_blank(),
        #axis.ticks = element_blank(),
        #axis.text.x = element_blank(),
        #strip.placement = "outside",
        strip.text = element_text(size = 15,colour = "black"),
        strip.background = element_rect(fill = "white"),
        axis.text = element_text(size = 12,colour = "black"),
        axis.text.x = element_text(size = 15,colour = "black",angle = 45,hjust = 0.5,vjust = 0.5),
        panel.spacing = unit(0, "lines"),
        #panel.border = element_blank(),
        axis.title = element_text(size = 15)) +
  #axis.title.y = element_blank()) + 
  scale_x_continuous(breaks = c(-0.5,0,0.25,0.50,0.75,1),
                     limits = c(0,1)) +
  guides(fill = guide_legend(nrow = 1),
         shape = guide_legend(nrow = 1))


col_fun <- circlize::colorRamp2(
  c(0,0.74,0.75,1),
  #c("#83C0DF","#018FC7","#2a348e","#FD8A8A")
  #c("white","#ffe699","#fcae7c","#fa9189")
  c("white","grey85","turquoise3","turquoise4")
  #431c52 cdb4db
)


library(ComplexHeatmap)
set.seed(123)
pc_lnc <- Heatmap(
  t(coexp_reqd_mat),
  name = "expression",          # legend title
  col = col_fun,
  cluster_rows = TRUE,          # cluster genes
  cluster_columns = TRUE,      # keep sample order (set TRUE if you also want sample clustering)
  show_row_names = TRUE,       # hide gene names if too many
  show_column_names = FALSE,     # show sample IDs
  row_dend_side = "left",       # gene clustering tree
  column_dend_side = "top",     # sample dendrogram (if enabled)
  #column_split = 3,
  #row_split = 4,
  column_km = 3,
  row_km = 3,
  column_title = "Cluster %s",
  row_title = "Cluster %s",
  row_gap = unit(1, "mm"),
  column_gap = unit(1, "mm"),
  border_gp = gpar(col = "black", lwd = 0.6),
  #bottom_annotation = col_ha,
  #right_annotation = row_ha,
  #width = unit(ncol(unique_mRNA_jtSignificant_mat) * 1.7,"cm"),
  row_names_gp = gpar(fontsize = 3),
  column_names_gp = gpar(fontsize = 10),
  row_title_gp = gpar(fontsize = 13),
  column_title_gp = gpar(fontsize = 13),
  column_title_side = c("bottom"),
  heatmap_legend_param = list(
    title = "Pearson\nCorrelation",
    legend_height = unit(4, "cm"),
    legend_position = "bottom"
  )
)
#pc_lnc <- draw(pc_lnc)
set.seed(123)
draw(pc_lnc)

