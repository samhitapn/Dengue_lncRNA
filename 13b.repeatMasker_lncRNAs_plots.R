'''@Title: R script for analysing the repeat composition between exonic and intronic regions of interacting and non-interacting lncRNA
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Concatenated results of repeat masker for exonic and intronic positions of lncRNAs
   @Output: Statistics and plots
'''
######### LIBRARIES
library(data.table)
library(reshape2)
library(ggplot2)
library(dplyr)

rm_32_mult <- fread("repeatMasker_interacting_ni.txt",
               header = TRUE, stringsAsFactors = FALSE)
rm_32_mult_subset <- unique(rm_32_mult[
  is.na(Subtype)
][
  ,Type1 := ifelse(Type %in% c("LINE","SINE","LTR"),Type,"Others")
][
  ,groupedLength := sum(length),
  by = .(Type1,Category,SubCat)
][
  ,percentageMasked_perTypeG := (groupedLength/TotalBP_masked)*100
][
  ,.(Category,SubCat,Type1,groupedLength,TotalBP_masked,percentageMasked_perTypeG)
])



run_fisher <- function(data1, data2, group1, group2, tp,cat) {
  
  repeat1 <- data1[Type1 == tp, sum(groupedLength, na.rm = TRUE)]
  repeat2 <- data2[Type1 == tp, sum(groupedLength, na.rm = TRUE)]
  
  total1 <- unique(data1$TotalBP_masked)
  total2 <- unique(data2$TotalBP_masked)
  
  # if (length(total1) != 1L || length(total2) != 1L) {
  #   stop("TotalBP_masked must have exactly one unique value per group.")
  # }
  # 
  # if (repeat1 > total1 || repeat2 > total2) {
  #   stop("Repeat BP exceeds total BP. Check data aggregation.")
  # }
  
  tab <- matrix(
    c(
      repeat1, total1 - repeat1,
      repeat2, total2 - repeat2
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      c(group1, group2),
      c("Repeat_BP", "NonRepeat_BP")
    )
  )
  
  ft <- fisher.test(tab)
  
  data.table(
    Category = cat,
    Type1 = tp,
    Comparison = paste(group1, "vs", group2),
    Group1_Total = total1,
    Group1_Repeats = repeat1,
    Group2_Total = total2,
    Group2_Repeats = repeat2,
    OR = unname(ft$estimate),
    p = ft$p.value
  )
}

types <- unique(rm_32_mult_subset$Type1)

####### Exon regions
global_dt <- copy(rm_32_mult_subset)[Category == "Global" & SubCat == "Exon"]
subset_dt <- copy(rm_32_mult_subset)
interacting_dt <- rm_32_mult_subset[Category == "Interacting" & SubCat == "Exon"]
noninteracting_dt <- rm_32_mult_subset[Category == "Non-Interacting"  & SubCat == "Exon"]

fisher_results <- rbindlist( lapply(types, function(tp) { 
  rbindlist(list( 
    run_fisher( global_dt, interacting_dt, "Global", "Interacting", tp,"Exon"), 
    
    run_fisher( global_dt, noninteracting_dt, "Global", "Non-Interacting", tp,"Exon"), 
    
    run_fisher( interacting_dt, noninteracting_dt, "Interacting", "Non-Interacting", tp,"Exon") 
  )) 
}), 
fill = TRUE )


fisher_results[, p.adj := p.adjust(p, method = "BH")]

fisher_results[, significance := fifelse(
  p.adj < 0.001, "***",
  fifelse(
    p.adj < 0.01, "**",
    fifelse(p.adj < 0.05, "*", "ns")
  )
)]


####### Intron regions
global_dt_in <- copy(rm_32_mult_subset)[Category == "Global" & SubCat == "Intron"]
#subset_dt <- copy(rm_32_mult_subset)
interacting_dt_in <- rm_32_mult_subset[Category == "Interacting" & SubCat == "Intron"]
noninteracting_dt_in <- rm_32_mult_subset[Category == "Non-Interacting"  & SubCat == "Intron"]

fisher_results_in <- rbindlist( lapply(types, function(tp) { 
  rbindlist(list( 
    run_fisher( global_dt_in, interacting_dt_in, "Global", "Interacting", tp,"Intron"), 
    
    run_fisher( global_dt_in, noninteracting_dt_in, "Global", "Non-Interacting", tp,"Intron"), 
    
    run_fisher( interacting_dt_in, noninteracting_dt_in, "Interacting", "Non-Interacting", tp,"Intron") 
  )) 
}), 
fill = TRUE )

fisher_results_in[, p.adj := p.adjust(p, method = "BH")]

fisher_results_in[, significance := fifelse(
  p.adj < 0.001, "***",
  fifelse(
    p.adj < 0.01, "**",
    fifelse(p.adj < 0.05, "*", "ns")
  )
)]

write_xlsx(rbind(fisher_results,fisher_results_in),
           "Supplementary Table 14.xlsx")

### Plot
rm_32_mult_subset %>%
  ggplot(aes(x = Category,y = factor(Type1,
                                     levels = c("LINE","SINE","LTR","Others"),
                                     labels = c("LINE","SINE","LTR","Others")))) +
  geom_tile(colour = "grey45",fill = "white",
            width = 1,
            height = 1,
            linetype = "dashed",
            linewidth = 0.6) +
  geom_point(aes(fill = percentageMasked_perTypeG),shape = 21,
             size = 6.5,colour = "white") +
  # geom_text(
  #   aes(label = significance),
  #   size = 6,
  #   colour = "black",
  #   fontface = "bold"
  # ) +
  facet_grid(factor(SubCat,
                    levels = c("FullGene","Exon","Intron"),
                    labels = c("Full\nlncRNA","Exon\nregions","Intron\nregions"))~.) +
  coord_equal() +
  coord_flip() +
  labs(y = "Repeat Type",x = NULL) +
  scale_fill_gradientn(
    colours = c(
      "#AFC8B3",
      "#D2D5B5",
      "#E8C29F",
      "#D58F83",
      "#A9585D"
    ),
    limits = c(10, 50),
    oob = scales::squish,
    name = "Repeat coverage (%)"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom",
        legend.title = element_text(size = 15,colour = "black"),
        legend.text = element_text(size = 13,colour = "black"),
        axis.text.x = element_text(angle = 0,size = 15,colour = "black",hjust = 0.5,vjust = 1),
        axis.title = element_text(size = 15,colour = "black"),
        axis.text.y = element_text(size = 15, colour = "black"),
        strip.text = element_text(size = 15,colour = "black"))

ggsave("D:/dengue112_results_stats_New/manuscript/figures/rm_32_proportionTypes_dotplot_in_ex.svg")
