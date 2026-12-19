'''@Title: R script to perform K-means clustering on the significant co-expression profile
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Co-expression mRNA * lncRNA matrix
   @Output: PCA plot, clustering results and summarisation
'''

######### LIBRARIES
library(data.table)
library(reshape2)
library(ggplot2)
library(dplyr)
library(cluster)
library(mclust)
library(writexl)

######### KM clustering function
run_kmeans <- function(x, k, n_runs = 100, seed = 123) {
  set.seed(seed)
  
  fits <- lapply(seq_len(n_runs), function(i) {
    km <- kmeans(x, centers = k, nstart = 1, iter.max = 100)
    
    ######## Silhuotte scores
    sil <- silhouette(
      km$cluster,
      dist(x)
    )
    
    perClusterSil <- data.table(dcast(aggregate(
      sil[, "sil_width"],
      by = list(cluster = km$cluster),
      FUN = mean
    ),.~cluster))[,-1] #### Per cluster
    names(perClusterSil) <- paste0("sil_cluster_",names(perClusterSil))
    
    numClust <- as.data.table(
      as.list(table(factor(km$cluster, levels = seq_len(k))))
    )
    setnames(numClust, paste0("num_", seq_len(k)))
    
    summaryStats <- data.table("k" = k,
                               "run" = i,
                               "wss" = km$tot.withinss,
                               "bt" = km$betweenss,
                               "var" = km$betweenss/km$totss,
                               
                               "sil_overall" = mean(sil[, "sil_width"]))
    
    summaryStats <- cbind(summaryStats,perClusterSil,numClust)
    
    return(list("km" = km,
                "summaryStats" = summaryStats))
  })
  
  ####### ARI - checking for stability of cluster assignment
  ari_matrix <- matrix(NA_real_, n_runs, n_runs)
  
  for (i in seq_len(n_runs)) {
    for (j in seq_len(n_runs)) {
      ari_matrix[i, j] <- adjustedRandIndex(
        fits[[i]]$km$cluster,
        fits[[j]]$km$cluster
      )
    }
  }
  
  # Exclude the diagonal (each run compared with itself)
  mean_ari <- mean(ari_matrix[upper.tri(ari_matrix)])
  median_ari <- median(ari_matrix[upper.tri(ari_matrix)])
  sd_ari <- sd(ari_matrix[upper.tri(ari_matrix)])
  mad_ari <- mad(ari_matrix[upper.tri(ari_matrix)])
  
  # Summarised stats
  allStats <- Reduce(
    rbind,
    lapply(fits, `[[`, "summaryStats")
  )[, `:=`(
    meanARI = mean_ari,
    medianARI = median_ari,
    sdARI = sd_ari,
    madARI = mad_ari
  )]
  setorder(allStats,wss)
  
  run_stability <- rowMeans(ari_matrix)
  allStats[, runMeanARI := run_stability[match(run, seq_len(n_runs))]]
  
  # pairwise ARI
  pwARI <- data.table(ari_matrix)[,k := k]
  
  return(list("FITS" = fits,
              "SUMMARY" = allStats,
              "PAIRWISE_ARI" = pwARI))
}      

########### mRNA clusters
res_pc_ks <- setNames(lapply(seq(2,8,1), function(x){
  print(x)
  kmRes <- run_kmeans(t(coexp_reqd_mat), k = x, n_runs = 100)
  return(kmRes)
}),
paste0("k_",seq(2,8,1)))

pcSummary_kmeans <- rbindlist(lapply(res_pc_ks,function(res){
  return(res$SUMMARY[1,.(k,run,wss,bt,var,sil_overall,meanARI,medianARI,sdARI,madARI,runMeanARI)])
}))

####### SUpplementary figure for cluster selection
pc_clusterCheck <- melt.data.table(pcSummary_kmeans,id.vars = c("k","run"))[
  variable %in% c("runMeanARI","wss","sil_overall","var")
] %>%
  ggplot(aes(x = k,y = value)) +
  geom_point() +
  geom_line() +
  facet_grid(factor(variable,
                    levels = c("wss","var","sil_overall","runMeanARI"),
                    labels = c("WSS","Variance","Silhuoette","Mean ARI"))~.,
             scales = "free") +
  labs(title = "mRNA",x = "Number of clusters (K)") +
  theme_test() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 15,colour = "black"),
        legend.title = element_text(size = 15,colour = "black"),
        axis.line = element_line(colour = "black",linewidth = 0),
        #axis.line = element_blank(),
        plot.background = element_blank(),
        #axis.ticks = element_blank(),
        #axis.text.x = element_blank(),
        #strip.placement = "outside",
        strip.text = element_text(size = 13,colour = "black"),
        strip.background = element_rect(fill = "white"),
        axis.text = element_text(size = 13,colour = "black"),
        panel.spacing = unit(0.5, "lines"),
        #panel.border = element_blank(),
        axis.title = element_text(size = 15)) + 
  #panel.border = element_blank()) +
  guides(fill = guide_legend(nrow = 2),
         colour = guide_legend(nrow = 2),
         shape = guide_legend(nrow = 1))

lnc_clusterCheck + pc_clusterCheck

lnc_clusters <- setNames(
  res_lnc_ks$k_3$FITS[[5]]$km$cluster,
  rownames(coexp_reqd_mat)
)

###### selecting run 1 of 3 clusters
mrna_clusters <- setNames(
  res_pc_ks$k_3$FITS[[1]]$km$cluster,
  colnames(coexp_reqd_mat)
)
countsAll <- melt.data.table(data.table(outer(data.table(table(lnc_clusters))$N,
                                              data.table(table(mrna_clusters))$N),
                                        lncCluster = paste0("lncRNA ",c(1,2,3)))
)[
  ,pcCluster := paste0("mRNA ",gsub("V","",variable))
][
  ,clusterPair := paste0(lncCluster," x ",pcCluster)
]


##### gene * lnc matrix - PCA plot with mRNA clusters
set.seed(123)
pca_coexp_2 <- prcomp(t(coexp_reqd_mat), center = TRUE, scale. = TRUE)

# Existing k-means labels, aligned to matrix rows
# If km is the kmeans object fitted to these same rows:
# set.seed(123)
# km_pc <- kmeans(t(coexp_reqd_mat), centers = 4)
# clusters_2 <- factor(km_pc$cluster[match(
#   rownames(t(coexp_reqd_mat)), names(km_pc$cluster)
# )])

var_exp_2 <- 100 * pca_coexp_2$sdev^2 / sum(pca_coexp_2$sdev^2)

plot_df_2 <- data.table(
  Gene = rownames(t(coexp_reqd_mat)),
  PC1 = pca_coexp_2$x[, 1],
  PC2 = pca_coexp_2$x[, 2],
  Cluster = as.character(mrna_clusters)
)

mRNA_coexpPCA <- ggplot(plot_df_2, aes(PC1, PC2, color = Cluster,fill = Cluster)) +
  geom_point(alpha = 1, size = 1.5) +
  theme_classic() +
  stat_ellipse(
    geom = "polygon",
    type = "norm",
    level = 0.95,
    alpha = 0.4,
    colour = "black"
  ) +
  labs(
    title = "PCA of mRNA based on\nlncRNA*mRNA correlation profile",
    x = paste0("PC1 (", round(var_exp_1[1], 1), "%)"),
    y = paste0("PC2 (", round(var_exp_1[2], 1), "%)"),
    fill = NULL,
    colour = "mRNA clusters"
  ) +
  scale_colour_manual(values = c("1" = "skyblue2",
                                 "2" = "thistle3",
                                 "3" = "salmon2",
                                 "4" = "wheat2"),
                      labels = c("1" = "mRNA 1",
                                 "2" = "mRNA 2",
                                 "3" = "mRNA 3",
                                 "4" = "mRNA 4")) +
  scale_fill_manual(values = c("1" = "skyblue2",
                               "2" = "thistle3",
                               "3" = "salmon2",
                               "4" = "wheat2"),
                    labels = c("1" = "mRNA 1",
                               "2" = "mRNA 2",
                               "3" = "mRNA 3",
                               "4" = "mRNA 4")) +
  theme_test() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 15,colour = "black"),
        legend.title = element_text(size = 15,colour = "black"),
        axis.line = element_line(colour = "black",linewidth = 0),
        #axis.line = element_blank(),
        plot.background = element_blank(),
        #axis.ticks = element_blank(),
        #axis.text.x = element_blank(),
        #strip.placement = "outside",
        strip.text = element_text(size = 20,colour = "black"),
        strip.background = element_rect(fill = "white"),
        axis.text = element_text(size = 15,colour = "black"),
        panel.spacing = unit(0.5, "lines"),
        #panel.border = element_blank(),
        axis.title = element_text(size = 20)) + 
  #panel.border = element_blank()) +
  guides(fill = guide_legend(nrow = 2),
         colour = guide_legend(nrow = 2),
         shape = guide_legend(nrow = 1))
#mRNA_coexpPCA
mRNA_coexpPCA <- ggExtra::ggMarginal(
  p = mRNA_coexpPCA,
  type = "density",
  groupColour = FALSE,
  colour = NA,
  groupFill = TRUE,
  alpha = 0.6
)

############################## summarisation of the clustering
coexp_filtered <- coexp_fdr[padj <= 0.05 & R >= 0.75 & Contrast == "Severity_Severe_vs_Mild"]
coexp_filtered <- coexp_filtered[data.table(lnc_clusters,keep.rownames = TRUE),
                                 on = .(lncRNA = rn)]
coexp_filtered <- coexp_filtered[data.table(mrna_clusters,keep.rownames = TRUE),
                                 on = .(mRNA = rn)]
coexp_filtered[
  ,clusterPair := paste0("lncRNA ",lnc_clusters," x mRNA ",mrna_clusters)
][
  ,countsPerPair := .N,by = .(clusterPair)
]

####### SUMMARISATION
lnc_pc_dist[
  ,countsPer_mrnaCluster := .N,by = .(mrna_clusters)
][
  ,countsPer_mrnaCluster_chrCheck := .N,by = .(mrna_clusters,chrCheck)
]

t <- unique(lnc_pc_dist[
  ,.(mrna_clusters,countsPer_mrnaCluster,countsPer_mrnaCluster_chrCheck,chrCheck)
])
setorder(t,mrna_clusters,chrCheck)
t <- t[
  unique(countsAll[,totalPC := sum(value),by = pcCluster][,mrna_clusters := as.numeric(gsub("mRNA ","",pcCluster))][,.(mrna_clusters,totalPC)]),
  on = .(mrna_clusters = mrna_clusters),
  nomatch = NULL
][
  ,prop := (countsPer_mrnaCluster/totalPC)*100
][
  ,prop_chrCheck := (countsPer_mrnaCluster_chrCheck/totalPC)*100
][
  ,prop_chrCheck_cumSum := cumsum(mrna_clusters)
  ,by = .(mrna_clusters)
]
#setorder(t,-prop)
#clusterPairPlot
t %>%
  ggplot() +
  geom_col(aes(x = prop_chrCheck + 2,
               y = factor(mrna_clusters,
                          levels = unique(t[,mrna_clusters])),
               #colour = as.factor(mrna_clusters),
               fill = factor(mrna_clusters),
               alpha = factor(chrCheck,
                              levels = c("TRUE","FALSE"))),
           stat = "identity",
           width = 0.5,
           lineend = "butt") +
  geom_text(aes(label = paste0(round(prop_chrCheck,2),"%"),x = prop_chrCheck,
                y = mrna_clusters),
            colour = "black",size = 5) +
  coord_flip() +
  labs(fill = "mRNA clusters",
       alpha = "Same Chromosome",
       colour = "mRNA clusters",
       x = "% of mRNAs with\nhighly correlated pairs \n(R >= 0.75)",
       y = "mRNA Cluster") +
  scale_colour_manual(values = c("1" = "skyblue2",
                                 "2" = "thistle3",
                                 "3" = "salmon2",
                                 "4" = "wheat2"),
                      labels = c("1" = "mRNA 1",
                                 "2" = "mRNA 2",
                                 "3" = "mRNA 3",
                                 "4" = "mRNA 4")) +
  scale_fill_manual(values = c("1" = "skyblue2",
                               "2" = "thistle3",
                               "3" = "salmon2",
                               "4" = "wheat2"),
                    labels = c("1" = "mRNA 1",
                               "2" = "mRNA 2",
                               "3" = "mRNA 3",
                               "4" = "mRNA 4")) +
  scale_alpha_manual(values = c("TRUE" = 1,
                                "FALSE" = 0.5)) +
  theme_test() +
  theme(legend.position = "none",
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15),
        axis.line = element_line(colour = "black",linewidth = 0),
        #axis.line = element_blank(),
        plot.background = element_blank(),
        axis.ticks.y = element_blank(),
        #axis.text.x = element_blank(),
        #strip.placement = "outside",
        strip.text = element_text(size = 15),
        strip.background = element_rect(fill = "white"),
        axis.text = element_text(size = 15,colour = "black"),
        panel.spacing = unit(0.5, "lines"),
        #panel.border = element_blank(),
        axis.title = element_text(size = 15)) + 
  #panel.border = element_blank()) +
  guides(colour = guide_legend(nrow = 2),
         fill = guide_legend(nrow = 2),
         alpha = guide_legend(nrow = 2),
         shape = guide_legend(nrow = 1))

write_xlsx(t,
           "D:/dengue112_results_stats_New/manuscript/MANUSCRIPT_ALL/Supplementary/Supplementary Table 9.xlsx")










unique(coexp_filtered[,.(lnc_clusters,mrna_clusters,meanR)]) %>%
  ggplot(aes(x = lnc_clusters,
             y = mrna_clusters,
             fill = meanR)) +
  geom_tile() +
  coord_equal()



lncClCounts <- c(139, 297, 676, 100)
pcClCounts <- c(14, 19, 38, 35)
countsAll <- melt.data.table(data.table(outer(lncClCounts, pcClCounts, "*"),
                                        lncCluster = paste0("lnc ",c(1,2,3,4))),
                             id.vars = c("lncCluster"))[
                               ,pcCluster := paste0("pc ",gsub("V","",variable))
                             ][
                               ,clusterPair := paste0(lncCluster," x ",pcCluster)
                             ]
countsAll
