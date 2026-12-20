'''@Title: R script for pathway-mRNA-lnCRNA sankey plot
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Pathway results per cluster and the lncNRA_mRNA correlation profile
   @Output: Pathway sankey plots for each cluster
'''
######### LIBRARIES
library(data.table)
library(reshape2)
library(ggplot2)
library(dplyr)
library(ggsankey)

####### Pathways - per mRNA clusters
mRNA_pathways <- rbind(fread("enrichr_reactome_mRNA_cluster1.txt",
                       header = TRUE, stringsAsFactors = FALSE)[,mRNA_clusters := 1],
                       fread("enrichr_reactome_mRNA_cluster2.txt",
                             header = TRUE, stringsAsFactors = FALSE)[,mRNA_clusters := 2],
                       fread("enrichr_reactome_mRNA_cluster3.txt",
                             header = TRUE, stringsAsFactors = FALSE)[,mRNA_clusters := 3])

setorder(mRNA_pathways,mRNA_clusters,`P-value`)

mRNA_pathways <- mRNA_pathways[
    order(`P-value`),head(.SD, 10),by = mRNA_clusters
  ][
    , .(Gene = trimws(unlist(strsplit(Genes, ";", fixed = TRUE)))),
    by = setdiff(names(mRNA_pathways), "Genes")
  ]

mRNA_pathways1 <- unique(lnc_pc_dist[chrCheck == TRUE,.(Genes,lnc,R)])[mRNA_pathways,
                                                          on = .(Genes = Gene),
                                                          allow.cartesian = TRUE,
                                                        nomatch = NULL]

write_xlsx(mRNA_pathways1,
           "D:/dengue112_results_stats_New/manuscript/MANUSCRIPT_ALL/Supplementary/Supplementary Table 10.xlsx")


tempPathways_c1 <- setorder(unique(mRNA_pathways1[
  mRNA_clusters == 1
][
  ,.(Term,`P-value`,Genes,lnc,`Combined Score`,R)
])[
  ,count := .N,by = Term
][
  ,countGene := .N, by = lnc
],
`P-value`)

#setorder(tempPathways_c1,`P-Value`)

sankey_c1 <- tempPathways_c1[,.(Pathways = Term,mRNA = Genes,lncRNA = lnc)] %>%
  make_long(Pathways,mRNA,lncRNA)

node_order <- unique(c(sankey_c1$node, sankey_c1$next_node))

#%>% mutate(nodeCol := ifelse(node %in% levels(tempPathways[,Term]),node,"Genes"))
sankey_c1  %>%
  mutate(
    node = factor(node, levels = node_order),
    next_node = factor(next_node, levels = node_order),
    x = factor(x, levels = unique(x))
  ) %>%
  ggplot(aes(x = factor(x), 
             next_x = next_x, 
             node = node, 
             next_node = next_node,
             label = stringr::str_wrap(node, width = 30),
             fill = factor(x))) +
  geom_sankey(flow.alpha = 0.5, 
              flow.fill = "gray",
              node.color = 0,
              smooth = 5,
              space = 2,width = 0.2) +
  # geom_sankey(
  #   flow.alpha = 0.6,
  #   node.color = "grey40",
  #   width = 0.15,
  #   space = 
  # ) +
  # 
  # geom_sankey_text(size = 4.5,hjust = 0.5,angle = 0,vjust = 0.5,
  #                  lineheight = 0.7,
  #                  space = 2) +
  geom_sankey_text(aes(size = x), color = "black", fill = NA,
                   hjust = 0,angle = 0,vjust = 0.5,
                   lineheight = 0.7,
                   space = 2) +
  #scale_x_discrete(expand = expansion(mult = c(0.2, 0.05)))+
  scale_fill_viridis_d(option = "A", alpha = 0.5,
                       begin = 0.8,end = 0.2,
                       direction = 1) +
  scale_size_manual(values = c("Pathways" = 4,
                               "mRNA" = 4,
                               "lncRNA" = 4)) +
  theme_sankey() +
  #coord_flip() +
  theme(legend.position = "none",
        axis.title = element_blank(),
        axis.text.x = element_text(size = 18,colour = "black")) + 
  #panel.border = element_blank()) +
  guides(fill = guide_legend(nrow = 1),
         shape = guide_legend(nrow = 1))

#############
tempPathways_c2 <- setorder(unique(mRNA_pathways1[
  mRNA_clusters == 2 
][
  ,.(Term,Genes,`P-value`,lnc,`Combined Score`,R)
]),Term,-R)[
  ,head(.SD, 10), by = .(Term,Genes)
][
  ,count := .N,by = Term
][
  ,countGene := .N, by = lnc
]

setorder(tempPathways_c2,`P-value`)
sankey_c2 <- tempPathways_c2[,.(Pathways = Term,mRNA = Genes,lncRNA = lnc)] %>%
  make_long(Pathways,mRNA,lncRNA)

node_order2 <- unique(c(sankey_c2$node, sankey_c2$next_node))

#%>% mutate(nodeCol := ifelse(node %in% levels(tempPathways[,Term]),node,"Genes"))
sankey_c2  %>%
  mutate(
    node = factor(node, levels = node_order2),
    next_node = factor(next_node, levels = node_order2),
    x = factor(x, levels = unique(x))
  ) %>%
  ggplot(aes(x = x, 
             next_x = next_x, 
             node = node, 
             next_node = next_node,
             label = stringr::str_wrap(node, width = 35),
             fill = factor(x))) +
  geom_sankey(flow.alpha = 0.5, 
              flow.fill = "gray",
              node.color = 0,
              smooth = 5,
              space = 0.8,width = 0.2) +
  # geom_sankey(
  #   flow.alpha = 0.6,
  #   node.color = "grey40",
  #   width = 0.15,
  #   space = 
  # ) +
  # 
  # geom_sankey_text(size = 4.5,hjust = 0.5,angle = 0,vjust = 0.5,
  #                  lineheight = 0.7,
  #                  space = 2) +
  #labs(title = "mRNA Cluster 2") +
  geom_sankey_text(aes(size = x), color = "black", fill = NA,
                    hjust = 0,angle = 0,vjust = 0.5,
                    lineheight = 0.7,
                    space = 0.8) +
  #scale_x_discrete(expand = expansion(mult = c(0.2, 0.05)))+
  scale_fill_viridis_d(option = "A", alpha = 0.5,
                       begin = 0.8,end = 0.2,
                       direction = 1) +
  scale_size_manual(values = c("Pathways" = 4.5,
                                 "mRNA" = 4.5,
                                 "lncRNA" = 2.5)) +
  theme_sankey() +
  #coord_flip() +
  theme(legend.position = "none",
        axis.title = element_blank(),
        axis.text.x = element_text(size = 18,colour = "black")) + 
  #panel.border = element_blank()) +
  guides(fill = guide_legend(nrow = 1),
         shape = guide_legend(nrow = 1))

tempPathways_c3 <- setorder(unique(mRNA_pathways1[
  mRNA_clusters == 3
][
  ,.(Term,`P-value`,Genes,lnc,`Combined Score`,R)
])[
  ,count := .N,by = Term
][
  ,countGene := .N, by = lnc
],
-`P-value`)
