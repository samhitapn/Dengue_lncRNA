'''@Title: R script to perform statististical tests for the clinical data across groups
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Text file with all clinical parameters of the cohort
   @Output: Sample-wise transcipt level quant files
'''
######### LIBRARIES
library(data.table)

clinical <- fread("clinical.txt",
                  header = TRUE,stringsAsFactors = FALSE)
testColumns_numeric <- names(clinical)[c(3,seq(5,26))]

statTest <- lapply(testColumns_numeric,function(x){
  print(x)
  data <- clinical[,.(Severity,get(x))]
  
  data <- data[,value := as.numeric(sapply(strsplit(as.character(V2), "/"), `[`, 1))]
  
  median <- data[,.(Median = stats::median(value,na.rm = TRUE)),
                 by = Severity]
  #print(median)
  
  range <- data[,.(Range = paste(range(value, na.rm = TRUE), collapse = " - ")),by = Severity]
  
  pval <- kruskal.test(value ~ Severity, data[,c(1,3)])$p.value
  
  stats <- merge(median,range)
  stats <- stats[,Stats := paste0(Median, " (",Range,") ")]
  stats <- cbind(x,stats[,c(1,4)])
  stats <- dcast.data.table(stats,x ~ Severity)
  stats <- cbind(stats,"pValue" = round(pval,2))
  
  return(stats)
})

statTest <- rbindlist(statTest)

fwrite(statTest,
       "clinicalStats.txt",
       quote = FALSE, row.names = FALSE,sep = "\t")

kruskal.test(`Age (Years)` ~ Severity, clinical[, .(`Age (Years)`, Severity)]) ### For gender - categorical
