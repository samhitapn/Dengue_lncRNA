'''@Title: R script to perform differential expression analysis for mRNA
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Sample-wise transcipt level quant files of mRNA
   @Output: Differential expressed lncRNAs (DEmRNA) per contrast
'''

######### LIBRARIES
library(data.table)
library(ggplot2)
library(reshape2)
library(ggrepel)
library(ComplexUpset)
library(writexl)

####### FUNCTIONS
getSalmonAbundance_data <- function(path,replace, lncRNA, t_In, t_Out, countsAbundance,pn = FALSE){
  pathList <- fread(path,
                    header = FALSE,
                    stringsAsFactors = FALSE)
  names(pathList) <- c("Sample","Path")
  if(!pn){
    pathList <- pathList[,Path := sub("^\\.",replace,Path)]
  }
  
  paths <- setNames(as.character(pathList$Path), pathList$Sample)
  
  txiOutput <- tximport(paths, 
                        type = "salmon", 
                        tx2gene = lncRNA,
                        txIn = t_In,
                        txOut = t_Out,
                        countsFromAbundance = "no")  
  
  return(txiOutput)
}

getDEResults <- function(dds,
                         minSamples,
                         minReads,
                         contrasts,
                         ref,
                         biotype){
  #### Data filter ###
  keep <- rowSums(counts(dds) >= minReads) >= minSamples 
  dds <- dds[keep, ]
  print(dim(counts(dds)))
  
  #### Change ref level ###
  #dds$condition <- relevel(dds$condition, ref = ref)
  
  #### DESEq
  dds <- DESeq(dds)
  
  #### Results per contrasts
  contrastsDEResults <- lapply(contrasts, function(x){
    contrastDefine <- c(strsplit(x,"_")[[1]][-3])
    print(contrastDefine)
    results <- results(dds,contrast = contrastDefine)
    results <- data.table("Biotype" = biotype,
                          "Min Samples" = minSamples,
                          "Min Reads" = minReads,
                          "GeneName" = row.names(results),
                          as.data.table(results))
    results <- results[,contrast := x][,`-log10(padj)` := -log10(padj)]                                 
    return(results)
  })
  res_contrast <- rbindlist(contrastsDEResults)
  #res_contrast <- res_contrast[!is.na(padj),]
  res_contrast <- res_contrast[, significance := ifelse(padj <= 0.05, "Significant", "Not Significant")]
  return(list("DE" = dds,
              "Results" = res_contrast))
}

############ mRNA
pc_ids <- fread("protein_coding_ids.txt",
                header = TRUE,
                stringsAsFactors = FALSE)

pc_ids <- unique(pc_ids)

dengue112_mRNA <- getSalmonAbundance_data("salmonMapPaths_112_mRNA.txt",
                                          "salmon_map_dengue112_mRNA/",
                                          pc_ids[,c(1,4)], 
                                          t_In = TRUE, 
                                          t_Out = FALSE, 
                                          countsAbundance = "no",
                                          pn = FALSE)
metadata_mRNA <- data.table("ID" = colnames(dengue112_mRNA$counts),
                            "Severity" =  sapply(strsplit(colnames(dengue112_mRNA$counts), "_"), `[`, 2),
                            "Gender" =  sapply(strsplit(colnames(dengue112_mRNA$counts), "_"), `[`, 3))
metadata_mRNA <- metadata_mRNA[,Gender := ifelse(Gender == "FEMALE","F",
                                                 ifelse(Gender == "MALE","M",Gender))]

all(metadata_mRNA[,ID] %in% colnames(dengue112_mRNA$counts))
all(metadata_mRNA[,ID] == colnames(dengue112_mRNA$counts))


metadata_mRNA <- metadata_mRNA[,c("Sample") := tstrsplit(ID,"_",keep = 1,fixed = TRUE)]

metadata_mRNA <- merge(metadata_mRNA,batch)
metadata_mRNA <- metadata_mRNA[,-1]
metadata_mRNA <- metadata_mRNA[,Batch := as.factor(Batch)]
metadata_mRNA <- metadata_mRNA[order(match(metadata_mRNA$ID, colnames(dengue112_mRNA$counts)))]
all(metadata_mRNA[,ID] == colnames(dengue112_mRNA$counts))

condition <- " ~ Batch + Severity"
#condition1 <- "~ Severity"
dengue112_ddsData_mRNA <- DESeqDataSetFromTximport(dengue112_mRNA,
                                                   colData = metadata_mRNA,
                                                   design = formula(condition))
deResults_10S_10R_mRNA <- getDEResults(dds = dengue112_ddsData_mRNA,
                                       minSamples = 10,
                                       minReads = 10,
                                       contrasts = c("Severity_Moderate_vs_Mild",
                                                     "Severity_Severe_vs_Mild",
                                                     "Severity_Severe_vs_Moderate"),
                                       ref = "Mild",
                                       biotype = "mRNA")

cooksData_10S_10R_mRNA <- assays(deResults_10S_10R_mRNA$DE)[["cooks"]]
boxplot(log10(cooksData_10S_10R_mRNA), range=0, las=2)

deResults_10S_10R_mRNA$Results <- deResults_10S_10R_mRNA$Results[,DiffExpression := ifelse((log2FoldChange >= 1.5 & padj <= 0.05),"Upregulated",
                                                                                           ifelse((log2FoldChange <= -1.5 & padj <= 0.05), "Downregulated",
                                                                                                  ifelse(between(log2FoldChange,-1.5,1.5),"NoChange","NoChange")))]


write_xlsx(deResults_10S_10R_mRNA$Results,
           "D:/dengue112_results_stats_New/manuscript/MANUSCRIPT_ALL/Supplementary/Supplementary Table 4.xlsx")

dcast.data.table(deResults_10S_10R_mRNA$Results[,.(count = .N),by = .(contrast,DiffExpression)],contrast ~ DiffExpression)


top_genes_mRNA <- deResults_10S_10R_mRNA$Results[DiffExpression %in% c("Upregulated","Downregulated")][order(padj),head(.SD,10),by = .(contrast)]

mRNAVolcano <- deResults_10S_10R_mRNA$Results[
  , contrast1 := gsub("Severity_","",contrast)
][
  , contrast1 := gsub("_vs_"," vs ",contrast1)
][contrast1 != "Severe vs Moderate"] %>%
  ggplot(aes(x = log2FoldChange,
             y = -log10(padj))) +
  geom_point(aes(fill = DiffExpression,
                 colour = DiffExpression),
             size = 2.5,
             stroke = 0,
             shape = 21,
             position = position_jitter(width = 0, height = 0,seed = 4)) +
  geom_text_repel(data = top_genes_mRNA[, contrast1 := gsub("Severity_","",contrast)][, contrast1 := gsub("_vs_"," vs ",contrast1)],
                  aes(label = GeneName),
                  size = 4, max.overlaps = 12, box.padding = 0.4,
                  segment.color = "grey50", show.legend = FALSE) +
  facet_grid(.~contrast1) +
  geom_vline(xintercept = c(-1.5,1.5),linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05),linetype = "dashed") + 
  scale_fill_manual(values = c("Downregulated" = "#79addc",
                               "Upregulated" = "#ff686b",
                               "NoChange" = "grey70"),
                    breaks = c("Downregulated","Upregulated","No Change")) +
  scale_colour_manual(values = c("Downregulated" = "#79addc",
                                 "Upregulated" = "#ff686b",
                                 "NoChange" = "grey70"),
                      breaks = c("Downregulated","Upregulated","No Change")) +
  labs(fill = NULL,
       colour = NULL) +
  theme_test() +
  #scale_y_break(c(5,20)) +
  theme(legend.position = "top",
        legend.text = element_text(size = 15,colour = "black"),
        axis.line = element_line(colour = "black",linewidth = 0),
        #axis.line = element_blank(),
        plot.background = element_blank(),
        axis.ticks = element_blank(),
        #axis.text.x = element_blank(),
        #strip.placement = "outside",
        strip.text = element_text(size = 15,colour = "black"),
        strip.background = element_rect(fill = "white"),
        axis.text = element_text(size = 15,colour = "black"),
        panel.spacing = unit(0.5, "lines"),
        #panel.border = element_blank(),
        axis.title = element_text(size = 15,colour = "black")) + 
  #panel.border = element_blank()) +
  guides(fill = guide_legend(nrow = 1),
         shape = guide_legend(nrow = 1))
mRNAVolcano


########## PCA anlaysis
# Variance stabilizing transformation (VST)
vsd_mRNA <- vst(deResults_10S_10R_mRNA$DE, blind = TRUE)  # Use blind=TRUE for exploratory PCA


# Use limma::removeBatchEffect for visualization purposes

assay(vsd_mRNA) <- limma::removeBatchEffect(assay(vsd_mRNA), batch = metadata_mRNA$Batch) 


#PCA
pca_mRNA = plotPCA(vsd_mRNA, intgroup = c("Severity"),returnData = TRUE)

# percentVar <- round(100 * attr(pca_1, "percentVar"))
# #setting severity as factor
# pca_1$Gender <- factor(pca_1$Gender, 
#                        levels = c("M","F"))
sampleOrder_mrna <- metadata_mRNA[order(Severity)]
vsd_mRNA_dt <- as.data.table(assay(vsd_mRNA),keep.rownames = TRUE)
setcolorder(vsd_mRNA_dt,c("rn",sampleOrder_mrna$ID))
pca_mrna <- prcomp(t(vsd_mRNA_dt[,-1]))
pca_df_mrna <- data.table(pca_mrna$x[, 1:3],keep.rownames = TRUE)
pca_df_mrna <- pca_df_mrna[,c("ID","Severity","Gender") := tstrsplit(rn,"_",keep = c(1,2,3))]

# Percentage of variance explained
percentVar_mrna <- 100 * (pca_mrna$sdev^2 / sum(pca_mrna$sdev^2))

pcaPlot_mRNA <- ggplot(pca_df_mrna, aes(PC1, PC2, fill = Severity,color = Severity)) +
  geom_point(size = 2.5) +
  stat_ellipse(
    geom = "polygon",
    type = "norm",
    level = 0.95,
    alpha = 0.3,
    fill = NA
  ) +
  labs(title = "mRNA") +
  scale_colour_manual(values = c("Mild" = "#67c0ac",
                                 "Moderate" = "#fed144",
                                 "Severe" = "red")) +
  scale_fill_manual(values = c("Mild" = "#67c0ac",
                               "Moderate" = "#fed144",
                               "Severe" = "red")) +
  labs(x = "PC1 (70.86%)",
       y = "PC2 (4.07%)") +
  theme_test() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15,colour = "black"),
        plot.title = element_text(size = 18),
        axis.line = element_line(colour = "black",linewidth = 0.5),
        plot.background = element_blank(),
        #axis.ticks = element_blank(),
        #strip.placement = "outside",
        strip.background = element_rect(fill = "white"),
        strip.text = element_text(size = 15),
        axis.text = element_text(size = 15,colour = "black"),
        axis.title = element_text(size = 15,colour = "black")) 
pcaPlot_mRNA

ggExtra::ggMarginal(
  p = pcaPlot_mRNA,
  type = "histogram",
  groupColour = TRUE,
  groupFill = TRUE,
  alpha = 0.4
)

