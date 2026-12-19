'''@Title: R script to perform differential expression analysis for lncRNA
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Sample-wise transcipt level quant files
   @Output: Differential expressed lncRNAs (DElncRNA) per contrast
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

############ METADATA
batch <- fread("batch.txt",
               header = TRUE, stringsAsFactors = FALSE,sep = "\t")

############ Differential Expression Analysis
lncRNA_ids_lncipedia <- fread("lncipedia_transcript_geneMap.txt",
                              header = TRUE,
                              stringsAsFactors = FALSE)
dengue112_lncipedia_lncRNA <- getSalmonAbundance_data("salmonMapPaths_112_lncipedia.txt",
                                                      "salmon_map_dengue112_lncipedia/",
                                                      lncRNA_ids_lncipedia, 
                                                      t_In = TRUE, 
                                                      t_Out = FALSE, 
                                                      countsAbundance = "no",
                                                      pn = FALSE)

metadata_lncRNA <- data.table("ID" = colnames(dengue112_lncipedia_lncRNA$counts),
                              "Severity" =  sapply(strsplit(colnames(dengue112_lncipedia_lncRNA$counts), "_"), `[`, 2),
                              "Gender" =  sapply(strsplit(colnames(dengue112_lncipedia_lncRNA$counts), "_"), `[`, 3))
metadata_lncRNA <- metadata_lncRNA[,Gender := ifelse(Gender == "FEMALE","F",
                                                     ifelse(Gender == "MALE","M",Gender))]

##### Checks to ensure metadata and data sample order
all(metadata_lncRNA[,ID] %in% colnames(dengue112_lncipedia_lncRNA$counts))
all(metadata_lncRNA[,ID] == colnames(dengue112_lncipedia_lncRNA$counts))
metadata_lncRNA <- metadata_lncRNA[,c("Sample") := tstrsplit(ID,"_",keep = 1,fixed = TRUE)]

metadata_lncRNA <- merge(metadata_lncRNA,batch)
metadata_lncRNA <- metadata_lncRNA[,-1]
metadata_lncRNA <- metadata_lncRNA[,Batch := as.factor(Batch)]
metadata_lncRNA <- metadata_lncRNA[order(match(metadata_lncRNA$ID, colnames(dengue112_lncipedia_lncRNA$counts)))]
all(metadata_lncRNA[,ID] == colnames(dengue112_lncipedia_lncRNA$counts))

condition <- " ~ Batch + Severity"
dengue112_ddsData_lncRNA <- DESeqDataSetFromTximport(dengue112_lncipedia_lncRNA,
                                                     colData = metadata_lncRNA,
                                                     design = formula(condition))

deResults_10S_10R_lncRNA <- getDEResults(dds = dengue112_ddsData_lncRNA,
                                         minSamples = 10,
                                         minReads = 10,
                                         contrasts = c("Severity_Moderate_vs_Mild",
                                                       "Severity_Severe_vs_Mild",
                                                       "Severity_Severe_vs_Moderate"),
                                         ref = "Mild",
                                         biotype = "lncRNA")

#######
cooksData_10S_10R_lncRNA <- assays(deResults_10S_10R_lncRNA$DE)[["cooks"]]
boxplot(log10(cooksData_10S_10R_lncRNA), range=0, las=2)

########## PCA anlaysis
# Variance stabilizing transformation (VST)
vsd_lncRNA <- vst(deResults_10S_10R_lncRNA$DE, blind = TRUE)  # Use blind=TRUE for exploratory PCA

# Use limma::removeBatchEffect for visualization purposes

assay(vsd_lncRNA) <- limma::removeBatchEffect(assay(vsd_lncRNA), batch = metadata_lncRNA$Batch) 

sampleOrder <- metadata_lncRNA[order(Severity)]
vsd_lncRNA_dt <- as.data.table(assay(vsd_lncRNA),keep.rownames = TRUE)
setcolorder(vsd_lncRNA_dt,c("rn",sampleOrder$ID))

#PCA
pca_lncRNA = plotPCA(vsd_lncRNA, intgroup = c("Severity"),ntop = 5000,
                     returnData = TRUE)

pca_manual <- prcomp(t(vsd_lncRNA_dt[,-1]))

# Percentage of variance explained
percentVar <- 100 * (pca_manual$sdev^2 / sum(pca_manual$sdev^2))

pcaPlot_lncRNA <- ggplot(pca_lncRNA, aes(PC1, PC2, fill = Severity,color = Severity)) +
  geom_point(size = 2.5) +
  #geom_text(aes(x = -80,y = 75),label = "P-value=0.047",colour = "black") +
  stat_ellipse(
    geom = "polygon",
    type = "norm",
    level = 0.95,
    alpha = 0.3,
    fill = NA
  ) +
  labs(title = "lncRNA") +
  labs(x = "PC1 (35.09%)",
       y = "PC2 (11.1%)") +
  scale_colour_manual(values = c("Mild" = "#67c0ac",
                                 "Moderate" = "#fed144",
                                 "Severe" = "red")) +
  scale_fill_manual(values = c("Mild" = "#67c0ac",
                               "Moderate" = "#fed144",
                               "Severe" = "red")) +
  theme_test() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15,colour = "black"),
        plot.title = element_text(size = 18),
        plot.title.position = "plot",
        axis.line = element_line(colour = "black",linewidth = 0.5),
        plot.background = element_blank(),
        #axis.ticks = element_blank(),
        #strip.placement = "outside",
        strip.background = element_rect(fill = "white"),
        strip.text = element_text(size = 15),
        axis.text = element_text(size = 15,colour = "black"),
        axis.title = element_text(size = 15,colour = "black")) 
pcaPlot_lncRNA

pcaPlot_lncRNA <- ggExtra::ggMarginal(
  p = pcaPlot_lncRNA,
  type = "histogram",
  groupColour = TRUE,
  groupFill = TRUE,
  alpha = 0.4
)
pcaPlot_lncRNA

# Results analysis
deResults_10S_10R_lncRNA$Results <- deResults_10S_10R_lncRNA$Results[
  ,DiffExpression := ifelse((log2FoldChange >= 1.5 & padj <= 0.05),"Upregulated",
                          ifelse((log2FoldChange <= -1.5 & padj <= 0.05), "Downregulated",
                                 ifelse(between(log2FoldChange,-1.5,1.5),"NoChange","NoChange")))
  ]


##### Save DElncRNA results - all contrasts
fwrite(deResults_10S_10R_lncRNA$Results,
       "D:/dengue112_results_stats_New/manuscript/MANUSCRIPT_ALL/data_supplementary/SUpplementary1_lncRNA_deseq2.tsv",
       sep = "\t",quote = FALSE, row.names = FALSE)
write_xlsx(deResults_10S_10R_lncRNA$Results,
       "D:/dengue112_results_stats_New/manuscript/MANUSCRIPT_ALL/Supplementary/Supplementary Table 1.xlsx")

# Top DElncRNAs and manual additions of lncRNAs of interest
top_genes <- rbind(deResults_10S_10R_lncRNA$Results[DiffExpression %in% c("Downregulated","Upregulated")][order(padj),head(.SD,5),by = .(contrast)],
                   deResults_10S_10R_lncRNA$Results[contrast == "Severity_Moderate_vs_Mild" & GeneName %in% c("TAPT1-AS1","GHET1","PIK3CD-AS2")],
                   deResults_10S_10R_lncRNA$Results[contrast == "Severity_Severe_vs_Moderate" & GeneName %in% c("SLC26A4-AS1","SND-IT1")],
                   deResults_10S_10R_lncRNA$Results[contrast == "Severity_Severe_vs_Mild" & GeneName %in% c("GATA-AS1","HDAC2-AS2","MIR122HG","NARB","PAVPAR","RPL34-AS1","CYP1B1","DNM30S","CHKB-DT")])

##### Volcano plot
lncVolcano <- deResults_10S_10R_lncRNA$Results[, contrast1 := gsub("Severity_","",contrast)][, contrast1 := gsub("_vs_"," vs ",contrast1)] %>%
  ggplot(aes(x = log2FoldChange,
             y = -log10(padj))) +
  geom_point(aes(fill = DiffExpression,
                 colour = DiffExpression),
             size = 2.5,
             stroke = 0,
             shape = 21,
             position = position_jitter(width = 0, height = 0,seed = 4)) +
  geom_text_repel(data = top_genes[, contrast1 := gsub("Severity_","",contrast)][, contrast1 := gsub("_vs_"," vs ",contrast1)],
                  aes(label = GeneName),
                  inherit.aes = TRUE,
                  size = 3.5, max.overlaps = 20, box.padding = 0.4,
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
  theme_test() +
  theme(legend.position = "bottom",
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
lncVolcano

#### UPSET plot of DEGs
deResults_10S_10R_lncRNA$Results <- deResults_10S_10R_lncRNA$Results[
  , contrast1 := gsub("Severity_","",contrast)
][
  , contrast1 := gsub("_vs_"," vs ",contrast1)
]
allDegs_lncRNA <- unique(c(deResults_10S_10R_lncRNA$Results[contrast1 == "Moderate vs Mild" & DiffExpression != "NoChange",GeneName],
                           deResults_10S_10R_lncRNA$Results[contrast1 == "Severe vs Mild" & DiffExpression != "NoChange",GeneName],
                           deResults_10S_10R_lncRNA$Results[contrast1 == "Severe vs Moderate" & DiffExpression != "NoChange",GeneName]))


upsetData_lncRNA <- data.table(
  Genes = allDegs_lncRNA,
  "Moderate_vs_Mild" = allDegs_lncRNA %in% deResults_10S_10R_lncRNA$Results[contrast1 == "Moderate vs Mild" & DiffExpression != "NoChange",GeneName],
  "Severe_vs_Mild" = allDegs_lncRNA %in% deResults_10S_10R_lncRNA$Results[contrast1 == "Severe vs Mild" & DiffExpression != "NoChange",GeneName],
  "Severe_vs_Moderate" = allDegs_lncRNA %in% deResults_10S_10R_lncRNA$Results[contrast1 == "Severe vs Moderate" & DiffExpression != "NoChange",GeneName]
)
upsetData_lncRNA <- upsetData_lncRNA[unique(deResults_10S_10R_lncRNA$Results[
  GeneName %in% allDegs_lncRNA & DiffExpression != "NoChange"
  ,.(GeneName,DiffExpression)])
  ,on = .(Genes = GeneName)]

upset(
  upsetData_lncRNA,
  intersect = names(upsetData_lncRNA)[2:4],
  sort_sets = FALSE,
  name = "Genes",
  width_ratio = 0.2,
  base_annotations = list(
    'Intersection Size' = intersection_size() +
      scale_fill_manual(values = c("Downregulated" = "#79addc",
                                   "Upregulated" = "#ff686b",
                                   "NoChange" = "grey70"),
                        breaks = c("Downregulated","Upregulated","No Change")) +
      scale_colour_manual(values = c("Downregulated" = "#79addc",
                                     "Upregulated" = "#ff686b",
                                     "NoChange" = "grey70"),
                          breaks = c("Downregulated","Upregulated","No Change")) +
      labs(fill = NULL) +
      theme_test() + 
      theme(
        plot.background = element_rect(fill = "white"),
        legend.position = "right",
        legend.title = element_text(size = 15, colour = "black"),
        legend.text = element_text(size = 15),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.text.y = element_text(size = 15, colour = "black"),
        axis.title.y = element_text(size = 15, colour = "black"),
        axis.line = element_line(linewidth = 0.2)
      )
  ),
  set_sizes=(
    upset_set_size(
      geom=geom_bar(),
      position='right'
    ) + 
      geom_text(
        stat = "count",
        size = 4,
        aes(label = after_stat(count),
            y = after_stat(count) + 30),
        hjust = 0.78   # move text slightly right of bars
      ) +
      #labs(fill = "Biotype") +
      scale_fill_manual(values = c("Downregulated" = "#79addc",
                                   "Upregulated" = "#ff686b",
                                   "NoChange" = "grey70"),
                        breaks = c("Downregulated","Upregulated","No Change")) +
      scale_colour_manual(values = c("Downregulated" = "#79addc",
                                     "Upregulated" = "#ff686b",
                                     "NoChange" = "grey70"),
                          breaks = c("Downregulated","Upregulated","No Change")) +
      theme_void() +
      theme(legend.position = "none",
            #plot.background = element_rect(fill = "khaki3"),
            legend.text = element_text(size = 15),
            axis.text.x = element_text(size = 15,colour = "black",angle = 90),
            axis.title.x = element_text(size = 15,colour = "black"),
            axis.line.x = element_line(linewidth = 0.2)) +
      guides(fill = guide_legend(nrow = 3, byrow = TRUE))
  ),
  matrix=(
    intersection_matrix(
      geom=geom_point(
        shape='circle',
        size=4
      ),
      segment=geom_segment(
        linetype='dotted',
        linewidth = 1
      ),
    ) +
      theme(legend.position = "none",
            #plot.background = element_rect(fill = "khaki3"),
            legend.text = element_text(size = 15),
            axis.text.y = element_text(size = 20,colour = "black",angle = 90),
            axis.title.y = element_text(size = 20,colour = "black"),
            axis.line.y = element_line(linewidth = 0.2))
  ),
  guides='over',
  stripes=c('#7c916fff', '#d38d5fff', '#87cddeff'),
  themes=upset_modify_themes(
    list(
      'intersections_matrix'=theme(text=element_text(size=15,colour = "black")),
      'overall_sizes'=theme(axis.text.x=element_text(angle=90))
    )
  )
)




# 
# 
# library(vegan)
# pca_df <- pca_lncRNA$x[,1:4]
# set.seed(4)
# pc_df_wout <- vegan::adonis2(
#   pca_df ~Severity,
#   data = metadata_lncRNA,
#   permutations = 999,
#   method = "euclidean"
# )
# 
# dist_mat_wout <- dist(pc_df_wout, method = "euclidean")
# bd_wout <- betadisper(dist_mat_wout, metadata_lncRNA$Severity)
# anova(bd_wout)
# permutest(bd_wout, pairwise = TRUE)
# plot(bd_wout)
