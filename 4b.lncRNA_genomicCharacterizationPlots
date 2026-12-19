'''@Title: R script to plot lncRNA proprortions per strand and genic biotype
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Annotated lncRNAs
   @Output: Plots to represent the strand and biotype proportions in each differential expression contrast and global representation
'''
######### LIBRARIES
library(data.table)
library(reshape2)
library(ggplot2)
library(dplyr)
library(ggalluvial)
library(patchwork)

######## lncRNA genomic localisations
lnc_gl <- fread("lncRNA_genomicCharacterization.tsv",
                header = TRUE, stringsAsFactors = FALSE)
lnc_gl <- upsetData_lncRNA[
  lnc_gl,
  on = .(Genes = gene_name)
]
lnc_gl_temp <- dcast.data.table(lnc_gl[
  ,type2 := ifelse(type %in% c("Antisense","Sense"),"Geneic",type)
][
  ,.(lnc_name,lnc_strand,type2)
],lnc_name + lnc_strand  ~ type2)[
  ,type := ifelse(Intergenic != 0 & Bidirectional != 0,"Intergenic + Bidirectional",
                  ifelse(Intergenic != 0 & Bidirectional == 0,"Intergenic",
                         ifelse(Geneic != 0,"Geneic","Others")))
]

lnc_gl_temp <- lnc_gl_temp[
  ,Global := TRUE
]
lnc_gl_temp <- upsetData_lncRNA[
  lnc_gl_temp,
  on = .(Genes = lnc_name)
]

test <- dcast.data.table(melt.data.table(lnc_gl_temp,id.vars = c("Genes","type"))[value == TRUE],Genes ~ type) 
test1 <- dcast.data.table(melt.data.table(lnc_gl_temp_geneic,id.vars = c("Genes","type1"))[value == TRUE],Genes ~ type1) 
test <- test[unique(lnc_gl[,.(lnc_name,lnc_seqnames,lnc_strand,lnc_start,lnc_end,lnc_width)]),
             on = .(Genes = lnc_name)]
test1 <- test1[test,
             on = .(Genes = Genes)]

write_xlsx(lnc_gl_temp,
           "Supplementary/Supplementary Table 2.xlsx")

temp <- unique(melt.data.table(lnc_gl_temp,
                               id.vars = c("Genes","type"))[value == TRUE][
                                 ,count := .N,by = .(variable,type)
                               ][,.(variable,type,count)])[
                                 ,total := sum(count),by = .(variable)
                               ][
                                 ,percentage := round(count/total * 100,2)
                               ]
lncBiotypePlot <- temp %>%
  ggplot(
    aes(
      x = factor(variable,
                 levels = c("Global","Severe_vs_Moderate","Moderate_vs_Mild","Severe_vs_Mild"),
                 #levels = c("Severe vs\nModerate","Moderate vs\nMild","Severe vs\nMild","Global"),
                 labels = c("Global\n(49372)","Severe vs Moderate\n(33)","Moderate vs Mild\n(67)","Severe vs Mild\n(1375)")),
      fill = percentage,
      stratum = factor(type,
                       levels = c("Intergenic","Sense","Antisense","Bidirectional")),
      alluvium = factor(type,
                        levels = c("Intergenic","Sense","Antisense","Bidirectional")),
      y = factor(type,
                 levels = c("Intergenic","Intergenic + Bidirectional","Geneic"),
                 labels = c("Intergenic","Bidirectional","Geneic")),
      # colour = factor(type,
      #                 levels = c("Intergenic","Sense","Antisense","Bidirectional"))
    )
  ) +
  geom_tile(colour = "white") +
  geom_text(aes(label = c(paste0(count,"\n(",percentage,"%)")))) +
  coord_flip() +
  scale_fill_gradientn(
    colours = c(
      "#FFF3B0",  # Pale yellow
      "#F9D976",  # Warm yellow
      "#8FD3C7",  # Soft teal
      "#40A6C8",  # Blue-teal
      "#2878B5"   # Deep blue
    ),
    values = scales::rescale(c(0, 15, 30, 45, 65)),
    limits = c(0, 65),
    breaks = c(10, 20, 30, 40, 50, 60),
    name = "% of lncRNA"
  ) +
  labs(
    x = NULL,
    y = "lncRNA Biotype",
    fill = NULL,
    colour = NULL
  ) +
  theme_test() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 12,colour = "black"),
        legend.title = element_text(size = 12,colour = "black"),
        #axis.line = element_line(colour = "black",linewidth = 0),
        axis.line = element_blank(),
        plot.title = element_text(size = 18,hjust = 0.5),
        plot.background = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.y = element_blank(),
        #strip.placement = "outside",
        strip.text = element_text(size = 15,colour = "black"),
        strip.background = element_rect(fill = "white"),
        axis.text = element_text(size = 15,colour = "black"),
        axis.text.x = element_text(size = 15,colour = "black",angle = 0
                                   ,hjust = 0.5,vjust = 0.5),
        panel.spacing = unit(0, "lines"),
        #panel.border = element_blank(),
        axis.title = element_text(size = 15),
        axis.title.y = element_blank()) + 
  guides(fill = guide_legend(nrow = 2),
         shape = guide_legend(nrow = 1))

################################################

lnc_gl_temp_geneic <- dcast.data.table(lnc_gl[
  type %in% c("Antisense","Sense")
][
  ,.(lnc_name,lnc_strand,type)
],lnc_name + lnc_strand  ~ type)[
  ,type1 := ifelse(Antisense == 1 & Sense == 0,"Antisense",
                   ifelse(Antisense == 0 & Sense == 1,"Sense","Both"))
]

lnc_gl_temp_geneic <- lnc_gl_temp_geneic[
  ,Global := TRUE
]
lnc_gl_temp_geneic <- upsetData_lncRNA[
  lnc_gl_temp_geneic,
  on = .(Genes = lnc_name)
]

write_xlsx(lnc_gl_temp_geneic,
      "D:/dengue112_results_stats_New/manuscript/MANUSCRIPT_ALL/Supplementary/temp.xlsx")
temp_geneic <- unique(melt.data.table(lnc_gl_temp_geneic,
                                      id.vars = c("Genes","type1"))[value == TRUE][
                                        ,count := .N,by = .(variable,type1)
                                      ][,.(variable,type1,count)])[
                                        ,total := sum(count),by = .(variable)
                                      ][
                                        ,percentage := round(count/total * 100,2)
                                      ]
lncBiotypePlot_strand <- temp_geneic %>%
  ggplot(
    aes(
      x = factor(variable,
                 levels = c("Global","Severe_vs_Moderate","Moderate_vs_Mild","Severe_vs_Mild"),
                 #levels = c("Severe vs\nModerate","Moderate vs\nMild","Severe vs\nMild","Global"),
                 labels = c("Global\n(49372)","Severe vs Moderate\n(33)","Moderate vs Mild\n(67)","Severe vs Mild\n(1375)")),
      fill = percentage,
      y = factor(type1,
                 levels = c("Antisense","Sense","Both")),
    )
  ) +
  geom_tile(colour = "white") +
  geom_text(aes(label = c(paste0(count,"\n(",percentage,"%)")))) +
  coord_flip() +
  scale_fill_gradientn(
    colours = c(
      "#FFF3B0",  # Pale yellow
      "#F9D976",  # Warm yellow
      "#8FD3C7",  # Soft teal
      "#40A6C8",  # Blue-teal
      "#2878B5"   # Deep blue
    ),
    values = scales::rescale(c(0, 15, 30, 45, 65)),
    limits = c(0, 65),
    breaks = c(10, 20, 30, 40, 50, 60),
    name = "% of lncRNA"
  ) +
  labs(
    x = NULL,
    y = "lncRNA Geneic Biotype",
    fill = NULL,
    colour = NULL
  ) +
  theme_test() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 12,colour = "black"),
        legend.title = element_text(size = 12,colour = "black"),
        #axis.line = element_line(colour = "black",linewidth = 0),
        axis.line = element_blank(),
        plot.title = element_text(size = 18,hjust = 0.5),
        plot.background = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.y = element_blank(),
        #strip.placement = "outside",
        strip.text = element_text(size = 15,colour = "black"),
        strip.background = element_rect(fill = "white"),
        axis.text = element_text(size = 15,colour = "black"),
        axis.text.x = element_text(size = 15,colour = "black",angle = 0
                                   ,hjust = 0.5,vjust = 0.5),
        panel.spacing = unit(0, "lines"),
        #panel.border = element_blank(),
        axis.title = element_text(size = 15),
        axis.title.y = element_blank()) + 
  guides(fill = guide_legend(nrow = 2),
         shape = guide_legend(nrow = 1))

##### lncRNA strand
tempStrand <- unique(melt.data.table(lnc_gl_temp,
                                     id.vars = c("Genes","type","lnc_strand"))[value == TRUE][
                                       ,count := .N,by = .(variable,lnc_strand)
                                     ][,.(variable,lnc_strand,count)])[
                                       ,total := sum(count),by = .(variable)
                                     ][
                                       ,percentage := round(count/total * 100,2)
                                     ]
lncStrandPlot <- tempStrand[,loc := ifelse(lnc_strand == "-",percentage + 5,percentage/2)] %>%
  ggplot(
    aes(
      x = factor(variable,
                 levels = c("Global","Severe_vs_Moderate","Moderate_vs_Mild","Severe_vs_Mild"),
                 #levels = c("Severe vs\nModerate","Moderate vs\nMild","Severe vs\nMild","Global"),
                 labels = c("Global\n(49372)","Severe vs Moderate\n(33)","Moderate vs Mild\n(67)","Severe vs Mild\n(1375)")),
      y = percentage,
      fill = factor(lnc_strand),
      stratum = factor(lnc_strand),
      alluvium = factor(lnc_strand)
    )
  ) +
  geom_flow(
    stat = "alluvium",
    aes(group = lnc_strand),
    lode.guidance = "forward",
    alpha = 0.3,
    #color = NA,
    width = 0.65,
    decreasing = FALSE,
    reverse = TRUE
  ) +
  geom_stratum(
    width = 0.65,
    color = NA
  ) +
  geom_text(aes(label = c(paste0(count,"\n(",percentage,"%)")),
                y = loc)) +
  coord_flip() +
  labs(
    x = NULL,
    y = "% of lncRNAs",
    fill = "Strand",
    colour = NULL
  ) +
  theme_test() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 12,colour = "black"),
        legend.title = element_text(size = 12,colour = "black"),
        #axis.line = element_line(colour = "black",linewidth = 0),
        axis.line = element_blank(),
        plot.title = element_text(size = 18,hjust = 0.5),
        plot.background = element_blank(),
        #axis.ticks.y = element_blank(),
        #axis.text.y = element_blank(),
        #strip.placement = "outside",
        strip.text = element_text(size = 15,colour = "black"),
        strip.background = element_rect(fill = "white"),
        axis.text = element_text(size = 15,colour = "black"),
        axis.text.x = element_text(size = 15,colour = "black",angle = 0
                                   ,hjust = 0.5,vjust = 0.5),
        panel.spacing = unit(0, "lines"),
        #panel.border = element_blank(),
        axis.title = element_text(size = 15),
        axis.title.y = element_blank()) + 
  guides(fill = guide_legend(nrow = 2),
         shape = guide_legend(nrow = 1))

lncStrandPlot + lncBiotypePlot + lncBiotypePlot_strand + plot_layout(widths = c(0.25,0.75/2,0.75/2))

