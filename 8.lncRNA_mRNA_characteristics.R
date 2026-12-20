'''@Title: R script to plot combine characteristics of lncRNA and mRNA
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Annotated lncRNAs and mRNAs
   @Output: Plots to represent the length and gc content distribution between lncRNA and mRNA
'''
######### LIBRARIES
library(data.table)
library(reshape2)
library(ggplot2)
library(dplyr)

######## allAnnotation
annotations_length <- fread("allAnnotation.tsv",
                            header = TRUE, stringsAsFactors = FALSE)
lncLengths <- annotations_length[
                    gene_type %in% c("lncRNA_lncipedia")
                  ][
                    ,Global := TRUE
                  ]
lncLengths <- upsetData_lncRNA[
                                lncLengths,
                                on = .(Genes = gene_name)
                              ]
pcLengths <- annotations_length[
                                  gene_type %in% c("protein_coding")
                               ][
                                  ,Global := TRUE
                               ]
pcLengths <- upsetData_mRNA[
                            pcLengths,
                            on = .(Genes = gene_name)
                          ]
rbind(lncLengths,pcLengths)

write_xlsx(rbind(lncLengths,pcLengths),
           "Supplementary Table 5.xlsx")

lengthsPlot <- melt.data.table(rbind(lncLengths,pcLengths),
                id.vars = c("Genes","seqnames","start","end","width","strand","gene_type"))[value == TRUE][variable != "Severe_vs_Moderate"] %>%
  ggplot(aes(x = log(width),
             y = interaction(factor(gene_type,
                                    levels = c("lncRNA_lncipedia","protein_coding"),
                                    labels = c("lncRNA","mRNA")),
                             factor(variable,
                        levels = c("Global","Severe_vs_Moderate","Moderate_vs_Mild","Severe_vs_Mild"),
                        #levels = c("Severe vs\nModerate","Moderate vs\nMild","Severe vs\nMild"),
                        labels = c("Global","Severe vs Moderate","Moderate vs Mild","Severe vs Mild"))),
             fill = factor(variable,
                           levels = c("Severe_vs_Moderate","Moderate_vs_Mild","Severe_vs_Mild","Global"),
                           #levels = c("Severe vs\nModerate","Moderate vs\nMild","Severe vs\nMild","Global"),
                           labels = c("Severe vs Moderate","Moderate vs Mild","Severe vs Mild","Global")),
             colour = factor(variable,
                             levels = c("Severe_vs_Moderate","Moderate_vs_Mild","Severe_vs_Mild","Global"),
                             #levels = c("Severe vs\nModerate","Moderate vs\nMild","Severe vs\nMild","Global"),
                             labels = c("Severe vs Moderate","Moderate vs Mild","Severe vs Mild","Global")))) +
  stat_summary(
    fun = median,
    geom = "point",
    size = 2,
    shape = 21
  ) +
  stat_summary(
    fun = median,
    geom = "crossbar",
    width = 0.9,
    fatten = 0
  ) +
  stat_summary(
    fun.min = min,
    fun.max = max,
    geom = "errorbar",
    orientation = "y",
    width = 0.3,
    linewidth = 1
  ) +
  # facet_grid(factor(gene_type,
  #                   levels = c("lncRNA_lncipedia","protein_coding"),
  #                   labels = c("lncRNA","mRNA"))~.,
  #            scale = "free") +
  #geom_boxplot(width = 2,colour = "black") +
  #geom_density_ridges(scale = 1) +
  theme_test() +
  labs(x = "log(Gene Length)") +
  #xlim(0,100000) +
  scale_fill_manual(values = c("Moderate vs Mild" = "#89a02cff",
                               "Severe vs Mild" = "#d38d5fff",
                               "Severe vs Moderate" = "#87cddeff",
                               "Global" = "grey40")) +
  scale_colour_manual(values = c("Moderate vs Mild" = "#89a02cff",
                                 "Severe vs Mild" = "#d38d5fff",
                                 "Severe vs Moderate" = "#87cddeff",
                                 "Global" = "grey40")) +
  theme(legend.position = "none",
        legend.text = element_text(size = 15,colour = "black"),
        #axis.line = element_line(colour = "black",linewidth = 0),
        axis.line = element_blank(),
        plot.title = element_text(size = 18,hjust = 0.5),
        plot.background = element_blank(),
        #axis.ticks = element_blank(),
        #axis.text.x = element_blank(),
        #strip.placement = "outside",
        #strip.text = element_text(size = 15,colour = "black"),
        strip.text = element_blank(),
        strip.background = element_rect(fill = "white"),
        #axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 15,colour = "black",angle = 0,hjust = 0.5,vjust = 0.5),
        axis.text.y = element_text(size = 15,colour = "black",angle = 0),
        panel.spacing = unit(0, "lines"),
        #panel.border = element_blank(),
        axis.title = element_text(size = 15)) +
  guides(fill = guide_legend(nrow = 4),
         shape = guide_legend(nrow = 1))
#lengthsPlot  

stats_length <-  melt.data.table(rbind(lncLengths,pcLengths),
                                 id.vars = c("Genes","seqnames","start","end","width","strand","gene_type"))[value == TRUE][variable != "Severe_vs_Moderate"]
stats_length %>% 
  group_by(gene_type) %>%
  pairwise_wilcox_test(
    width ~ variable,
    p.adjust.method = "BH",
    exact = FALSE
  )


############ GC ################
mRNA_gc <- fread("gencode_trasncript_gc.tsv",
                 header = FALSE, stringsAsFactors = FALSE)[V8 == "protein_coding"]
lncRNA_gc <- fread("lncipedia_trasncript_gc.tsv",
                 header = FALSE, stringsAsFactors = FALSE)[,c("gene","tid") := tstrsplit(V1,":")]

mRNA_gc <- unique(mRNA_gc[,.(gene = V6,type = "mRNA",gc = V9,Global = TRUE)])
mRNA_gc <- upsetData_mRNA[
                             mRNA_gc,
                             on = .(Genes = gene)
                           ]
lncRNA_gc <- unique(lncRNA_gc[,.(gene,type = "lncRNA",gc = V2,Global = TRUE)])
lncRNA_gc <- upsetData_lncRNA[
                                lncRNA_gc,
                                on = .(Genes = gene)
                             ]

write_xlsx(rbind(lncRNA_gc,mRNA_gc),
           "Supplementary Table 6.xlsx")

gcPlot <- melt.data.table(rbind(lncRNA_gc,mRNA_gc),
                id.vars = c("Genes","type","gc"))[value == TRUE][variable != "Severe_vs_Moderate"] %>%
  ggplot(aes(x = gc,
             y = interaction(factor(type,
                                     levels = c("lncRNA","mRNA")),
                             factor(variable,
                        levels = c("Global","Severe_vs_Moderate","Moderate_vs_Mild","Severe_vs_Mild"),
                        #levels = c("Severe vs\nModerate","Moderate vs\nMild","Severe vs\nMild","Global"),
                        labels = c("Global","Severe vs Moderate","Moderate vs Mild","Severe vs Mild"))),
             fill = factor(variable,
                           levels = c("Severe_vs_Moderate","Moderate_vs_Mild","Severe_vs_Mild","Global"),
                           #levels = c("Severe vs\nModerate","Moderate vs\nMild","Severe vs\nMild","Global"),
                           labels = c("Severe vs Moderate","Moderate vs Mild","Severe vs Mild","Global")),
             colour = factor(variable,
                             levels = c("Severe_vs_Moderate","Moderate_vs_Mild","Severe_vs_Mild","Global"),
                             #levels = c("Severe vs\nModerate","Moderate vs\nMild","Severe vs\nMild","Global"),
                             labels = c("Severe vs Moderate","Moderate vs Mild","Severe vs Mild","Global")))) +
  stat_summary(
    fun = median,
    geom = "point",
    size = 2,
    shape = 21
  ) +
  stat_summary(
    fun = median,
    geom = "crossbar",
    width = 0.9,
    fatten = 0
  ) +
  stat_summary(
    fun.min = min,
    fun.max = max,
    geom = "errorbar",
    orientation = "y",
    width = 0.3,
    linewidth = 1
  ) +
  # facet_grid(factor(type,
  #                   #levels = c("lncRNA_lncipedia","protein_coding"),
  #                   levels = c("lncRNA","mRNA"))~.,
  #            scale = "free") +
  #geom_boxplot(width = 2,colour = "black") +
  #geom_density_ridges(scale = 1) +
  theme_test() +
  labs(x = "GC%") +
  #xlim(0,100000) +
  scale_fill_manual(values = c("Moderate vs Mild" = "#89a02cff",
                               "Severe vs Mild" = "#d38d5fff",
                               "Severe vs Moderate" = "#87cddeff",
                               "Global" = "grey40")) +
  scale_colour_manual(values = c("Moderate vs Mild" = "#89a02cff",
                                 "Severe vs Mild" = "#d38d5fff",
                                 "Severe vs Moderate" = "#87cddeff",
                                 "Global" = "grey40")) +
  theme(legend.position = "none",
        legend.text = element_text(size = 15,colour = "black"),
        #axis.line = element_line(colour = "black",linewidth = 0),
        axis.line = element_blank(),
        plot.title = element_text(size = 18,hjust = 0.5),
        plot.background = element_blank(),
        axis.ticks.y = element_blank(),
        #axis.text.x = element_blank(),
        #strip.placement = "outside",
        strip.text = element_text(size = 15,colour = "black"),
        strip.background = element_rect(fill = "white"),
        axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 15,colour = "black",angle = 0,hjust = 0.5,vjust = 0.5),
        panel.spacing = unit(0, "lines"),
        #panel.border = element_blank(),
        axis.title = element_text(size = 15)) +
  guides(fill = guide_legend(nrow = 4),
         shape = guide_legend(nrow = 1))

stats_gc <-  melt.data.table(rbind(lncRNA_gc,mRNA_gc),
                             id.vars = c("Genes","type","gc"))[value == TRUE][variable != "Severe_vs_Moderate"]
stats_gc %>% 
  group_by(type) %>%
  pairwise_wilcox_test(
    gc ~ variable,
    p.adjust.method = "BH",
    exact = FALSE
  )

library(patchwork)
lengthsPlot + gcPlot
