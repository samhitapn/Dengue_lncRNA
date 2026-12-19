'''@Title: R script to plot the clinical data across groups
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Text file with all clinical parameters of the cohort
   @Output: Clinical parameter wise rain cloud plots
'''
######### LIBRARIES
library(ggdist)
library(ggbeeswarm)
library(ggpubr)
library(rstatix)
library(patchwork)

clinical <- fread("clinical.txt",
                  header = TRUE,stringsAsFactors = FALSE)

clinical <- melt.data.table(clinical,
                            id.vars = c("SampleID","Severity","Sex"))
stat_results_main <- clinical[variable %in% unique(clinical[,variable])[c(1,2,5,6,12,13,16,19,20)]] %>%
  mutate(value1 = as.numeric(value)) %>%
  pairwise_wilcox_test(
    value1 ~ variable,
    p.adjust.method = "BH"
  ) 

#### PLOTTING FOR ONLY THOSE PARAMETERS THAT HAVE A SIGNIFICANCE
clinicalPlots_main <- lapply(unique(clinical[,variable])[c(1,2,5,6,7,12,13,16,19)], function(x){
  print(x)
  severity_positions <- c(
    "Severe" = 1,
    "Moderate" = 5,
    "Mild" = 8
  )
  stat_results <- clinical[variable == x] %>%
    group_by(variable) %>%
    mutate(value1 = as.numeric(value)) %>%
    pairwise_wilcox_test(
      value1 ~ Severity,
      p.adjust.method = "BH"
    ) %>%
    ungroup() %>%
    add_xy_position(
      x = "Severity",
      fun = "max",
      step.increase = 0.15,
      data = clinical[variable == x] %>%
        mutate(value1 = as.numeric(value))
    )
  stat_results <- stat_results %>%
    mutate(
      xmin = unname(severity_positions[group1]),
      xmax = unname(severity_positions[group2])
    )
  
  clinical[variable == x] %>%
    mutate(
      Severity_num = case_when(
        Severity == "Mild" ~ 8,
        Severity == "Moderate" ~ 5,
        Severity == "Severe" ~ 1
      )) %>%
    ggplot(aes(#Severity,
      x = Severity_num,
      y = as.numeric(value),
      fill = Severity,
      colour = Severity)) +
    geom_boxplot(width = 0.5,median.colour = "black",colour = NA,whisker.colour = "black",
                 whisker.linewidth = 1,colour = "black") +
    stat_pvalue_manual(
      stat_results,
      label = "p.adj.signif",
      hide.ns = TRUE,
      tip.length = 0.035,
      coord.flip = TRUE,
      size = 6
    ) +
    stat_dots(side = "left", justification = 1.1, colour = NA,
              overflow = "compress",alpha = 0.5,
              dotsize = 1,
              bin_width = 0.1,
              position = position_dodge(orientation = "y",width = 0.1)) +
    stat_halfeye(width = .6, justification = -0.2, .width = 0, point_colour = NA,
                 alpha = 0.7,
                 normalize = "groups",
                 adjust = 0.5) +
    facet_wrap(~variable,scales = "free",
               strip.position = "bottom") +
    coord_flip() +
    labs(x = NULL,
         #y = "Repeat coverage (%)",
         fill = NULL,
         colour = NULL) +
    #facet_grid(~Biotype) +
    theme_test(base_size = 14) +
    scale_colour_manual(values = c("Mild" = "#67c0ac",
                                   "Moderate" = "#fed144",
                                   "Severe" = "red")) +
    scale_fill_manual(values = c("Mild" = "#67c0ac",
                                 "Moderate" = "#fed144",
                                 "Severe" = "red")) +
    # scale_x_discrete(
    #   expand = expansion(add = 0.1)
    # ) +
    scale_x_continuous(
      breaks = rev(c(8, 5, 1)),
      labels = rev(c("Mild", "Moderate", "Severe"))
    ) +
    theme(legend.position = "none",
          legend.text = element_text(size = 15),
          axis.line = element_line(colour = "black",linewidth = 0.5),
          plot.background = element_blank(),
          #axis.ticks = element_blank(),
          strip.placement = "outside",
          strip.position = "bottom",
          strip.background = element_rect(colour = NA,fill  ="white"),
          strip.text = element_text(size = 13.5),
          panel.spacing = unit(0.3, "lines"),
          panel.border = element_rect(linetype = "solid",colour = "grey10",linewidth = 0.1),
          axis.text = element_text(size = 15,colour = "black"),
          axis.text.x = element_text(size = 15,angle = 0,colour = "black"),
          axis.title = element_blank(),
          axis.title.x.top = element_text(size = 15)) 
})

wrap_plots(clinicalPlots_main,
           nrow = 3, ncol = 3) & 
  theme(plot.margin = margin(t = 5, r = 5, b = 5, l = 5, unit = "pt"))
# 
# wrap_plots(clinicalPlots_others,
#            nrow = 5, ncol = 3)
# 
