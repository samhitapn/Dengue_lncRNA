'''@Title: R script for Genomic co-ordiante of interested lncRNA-mRNA pairs and their loops, annotations
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Co-ordinates of various genomic elements and loop analysis results
   @Output: Plots for each lncRNA separately
'''

######## LIBRARIES
library(reshape2)
library(ggplot2)
library(dplyr)
library(patchwork)
library(data.table)
library(reshape2)

#load("D:/dengue112_results_stats_New/manuscript/plotsReqd.RData")
#print("Data loaded")

annotationPlots <- lapply(c("lnc-CNIH3-2",
         "lnc-BTBD10-2",
         "lnc-MYF5-2",
         "lnc-ITPR2-2",
         "lnc-SHC3-9",
         "lnc-TRIM32-5"), function(x){
  print(x)

  ### Plot for all genomic coordinates each of lncRNA, mRNA and promoter of mRNA - all associated to the given lnRNA
  ga <- annotations_Int[type %in% c("lncRNA","pc","promoter")][lnc == x] %>%
    ggplot() +
    geom_segment(aes(x = start/1000,
                     xend = end/1000,
                     # y = factor(type,
                     #         levels = rev(c("ln","An","LINE","SINE","LTR","En"))),
                     y = as.character(name),
                     colour = type,
                     linewidth = type),
                 alpha = 0.7,
                 #linewidth = 3,
                 inherit.aes = FALSE) +
    geom_text(data = annotations_Int[type %in% c("lncRNA","pc")][
                        lnc == x
                      ][
                        order(start)
                      ][
                        ,x := fifelse(.I == 1,
                                      (end/1000 - start/1000)/2 + start/1000 + 20,
                                      (end/1000 - start/1000)/2 + start/1000 - 60)
                      ],
              aes(label = name,
                  x = x,
                  y = as.character(name)),
              colour = "black",
              size = 3.5) +
    theme_test() +
    #theme_minimal() +
    labs(y = NULL) +
    xlab("Position") +
    scale_colour_manual(values = c("lncRNA" = "darkgreen",
                                   "promoter" = "indianred4",
                                   "pc" = "cornflowerblue")) +
    scale_linewidth_manual(values = c("lncRNA" = 3,
                                      "promoter" = 8,
                                      "pc" = 3)) +
    theme(
      legend.position = "none",
      panel.grid.major = element_blank(),
      panel.grid.minor = element_line(linewidth = 0.1,colour = "black",linetype = "dashed"),
      axis.text.y = element_blank(),
      axis.title.x = element_blank(),
      axis.text.x = element_text(size = 15,colour = "black",angle = 0),
      axis.ticks = element_blank(),
      strip.background = element_rect(fill = "white",colour = "white"),
      plot.margin = margin(t = 2, r = 5, b = 0, l = 5),
      panel.spacing = unit(0, "lines"),
    )

  ### Anchor segments between lncRNA and promoter's of mRNA all anchors -> results from 11.loopAnalysis.R
  loops_anchors <- rbind(unique(loopAnalysisData[
    lnc_tname == x
  ][
    ,.(loopID,id1 = lncAnchorID,lnc = lnc_tname,chromosome,name = pc_name,
       id2 = pcPromAnchorID,start = pcAnchor_anchorS,end = pcAnchor_anchorE,
       lncAnchCenter,pcAnchCenter)
  ])[,type := "pc"],
  unique(loopAnalysisData[
    lnc_tname == x
  ][
    ,.(loopID,id1 = lncAnchorID,lnc = lnc_tname,chromosome,name = lnc_tname,
       id2 = pcPromAnchorID,start = lncAnchor_anchorS,end = lncAnchor_anchorE,
       lncAnchCenter,pcAnchCenter)
  ])[,type := "lnc"])
  
  curve_data <- unique(loops_anchors[,.(lnc,lncAnchCenter,pcAnchCenter)])[
    order(lncAnchCenter)
  ][
    ,curvature := round(runif(.N, min = -0.35, max = 0.35),2),
    by = .(lnc)
  ]
  curve_points <- curve_data[, {
    x0 <- lncAnchCenter / 1000
    x1 <- pcAnchCenter / 1000
    y0 <- 1
    y1 <- 1
    
    t <- seq(0, 1, length.out = 50)
    control_y <- y0 + curvature * abs(x1 - x0) * 0.08
    
    data.table(
      x = (1-t)^2 * x0 + 2*(1-t)*t * ((x0+x1)/2) + t^2*x1,
      y = (1-t)^2 * y0 + 2*(1-t)*t * control_y + t^2*y1
    )
  }, by = .(lnc, lncAnchCenter, pcAnchCenter, curvature)]
  
  loop <-  ggplot() +
    geom_segment(data = unique(loops_anchors[,.(lnc,start,end,type)]),
                 aes(x = start/1000,
                     xend = end/1000,
                     # y = factor(type,
                     #         levels = rev(c("ln","An","LINE","SINE","LTR","En"))),
                     y = lnc,
                     colour = type),
                 alpha = 0.4,
                 linewidth = 9,
                 inherit.aes = FALSE) +
    geom_path(data = curve_points,
              aes(x = x, y = y,
                  group = interaction(lncAnchCenter, pcAnchCenter, curvature)),
              linewidth = 0.1,
              linetype = "dashed",
              colour = "black",
              inherit.aes = FALSE
    )  +
    scale_colour_manual(values = c("lnc" = "darkseagreen4",
                                   #"pr" = "salmon3",
                                   "pc" = "indianred4")) +
    theme_minimal() +
    labs(y = "Loops and anchors") +
    xlab(NULL) +
    theme(
      legend.position = "none",
      panel.grid.major = element_blank(),
      panel.grid.minor = element_line(linewidth = 0.1,colour = "black",linetype = "dashed"),
      axis.text.x = element_text(size = 15,colour = "black",angle = 0,vjust = 0.5,hjust = 0.5),
      axis.text.y = element_blank(),
      axis.title.y = element_text(size = 15,colour = "black",angle = 90),
      axis.ticks = element_blank(),
      axis.title.x = element_blank(),
      strip.background = element_rect(fill = "white",colour = "white"),
      strip.text.y = element_text(size = 15,colour = "black",angle = 0),
      plot.margin = margin(t = 2, r = 5, b = 0, l = 5),
      panel.spacing = unit(0, "lines"),
    )

  ##### Zooming into the lncRNA with all its exons (exons overlapping both anchor and lncRNA are marked), 
  #####  repeat element annotation, enhancer locations and 
  ann <- unique(annotations_Int[lnc == x][!type %in% c("intron","pc","promoter_Anchors","promoter")][
    ,col := ifelse(type == "En_lnc" & name %in% enAn[,ref_name],"Enhancers",type)
  ][
    type != "Enhancers"
  ][
    ,.(lnc,name,width,chr,start,end,type,col)
  ]) %>%
    ggplot() +
    geom_segment(aes(x = start/1000,
                     xend = end/1000,
                     y = factor(type,
                                levels = rev(c("lncRNA","exon","lnc_Anchors","En_lnc","LINE","SINE","LTR")),
                                labels = rev(c("lncRNA","Exons","Anchors","Enhancers","LINE","SINE","LTR"))),
                     colour = col),
                 alpha = 0.7,
                 linewidth = 6,
                 inherit.aes = FALSE) +
    theme_test() +
    scale_colour_manual(values = c("lncRNA" = "darkgreen",
                                   "exon" = "green4",
                                   "lnc_Anchors" = "darkseagreen4",
                                   "En_lnc" = "grey68",
                                   "Enhancers" = "coral2",
                                   "LINE" = "mediumpurple3",
                                   "SINE" = "plum3",
                                   "LTR" = "skyblue3")) +
    ylab("Annotations\n(on lncRNA)") +
    xlab("Position") +
    theme(
          legend.position = "none",
          panel.grid.major.x = element_blank(),
          axis.text.x = element_text(angle = 0),
          strip.background = element_rect(fill = "white"),
          panel.spacing = unit(0, "lines"),
          axis.text = element_text(size = 15,colour = "black"),
          axis.text.y = element_text(size = 13,colour = "black"),
          axis.title = element_text(size = 15,colour = "black"),
          strip.text = element_text(size = 15,colour = "black"),
          strip.text.x = element_blank()
        )
  
  
  tFull <- ga/loop/ann + plot_layout(heights = c(0.2,0.4,0.4))
  return(tFull)
})

annotationPlots[[1]]

wrap_plots(annotationPlots)
