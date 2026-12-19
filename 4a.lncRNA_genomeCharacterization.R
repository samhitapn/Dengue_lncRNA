'''@Title: R script to annotate each lncRNA to their biotype based on the neighboring mRNA
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Gencode gtf, lncipedia gtf
   @Output: Annotated lncRNAs
'''
######### LIBRARIES

##### LIBRARIES
library(Rsamtools)
library(GenomicAlignments)
library(GenomicFeatures)
library(rtracklayer)
library(GenomicRanges)
library(data.table)
library(reshape2)
library(ggplot2)
library(dplyr)

#### Load GTF - Protein COding
gtf_dt <- as.data.table(import("gencode.v47.annotation.gtf"))

#### Load BED - lncRNA (lncipedia)
bedFile <- as.data.table(import("lncipedia_5_2_hc_hg38.bed"))
bedFile <- bedFile[,c("gene","tid") := tstrsplit(name,":")]
bedFile <- bedFile[order(gene)]
bedFile <- bedFile[,geneStart := min(start),by = gene][,geneEnd := max(end),by = gene]
lnc_gr <- makeGRangesFromDataFrame(unique(bedFile[,.(lnc_name = gene,seqnames,start = geneStart,end = geneEnd,width = geneEnd - geneStart + 1,
                                                     strand)]),keep.extra.columns = TRUE)

#### gene/ exon coordinates
pcGenes <- makeGRangesFromDataFrame(gtf_dt[type == "gene" & gene_type == "protein_coding" & seqnames %in% paste0("chr",c(seq(1,22,1),"X","Y")),.(gene_name,seqnames,start,end,strand)], 
                                    keep.extra.columns = TRUE)
pcExons <- makeGRangesFromDataFrame(gtf_dt[type == "exon" & gene_type == "protein_coding"  & seqnames %in% paste0("chr",c(seq(1,22,1),"X","Y")),.(gene_name,seqnames,start,end,strand)], 
                                    keep.extra.columns = TRUE)                         

#### Geneic
geneOverlaps <- findOverlaps(lnc_gr, pcGenes, ignore.strand=TRUE)
antiSense_geneList <- which(as.character(strand(lnc_gr[queryHits(geneOverlaps)])) != as.character(strand(pcGenes[subjectHits(geneOverlaps)])))
antisense_lnc <- as.data.table(lnc_gr[queryHits(geneOverlaps)[antiSense_geneList]])
names(antisense_lnc)[1:5] <- paste0("lnc_",names(antisense_lnc)[1:5])
antisense_pc <- as.data.table(pcGenes[subjectHits(geneOverlaps)[antiSense_geneList]])
names(antisense_pc)[1:5] <- paste0("pc_",names(antisense_pc)[1:5])
antisenseAll <- cbind(antisense_lnc,antisense_pc)[,type := "Antisense"]

sense_geneList <- which(as.character(strand(lnc_gr[queryHits(geneOverlaps)])) == as.character(strand(pcGenes[subjectHits(geneOverlaps)])))
sense_lnc <- as.data.table(lnc_gr[queryHits(geneOverlaps)[sense_geneList]])
names(sense_lnc)[1:5] <- paste0("lnc_",names(sense_lnc)[1:5])
sense_pc <- as.data.table(pcGenes[subjectHits(geneOverlaps)[sense_geneList]])
names(sense_pc)[1:5] <- paste0("pc_",names(sense_pc)[1:5])
senseAll <- cbind(sense_lnc,sense_pc)[,type := "Sense"]


#### Intergenic
genic_lnc_ids <- queryHits(geneOverlaps)
intergenic <- as.data.table(lnc_gr[-unique(genic_lnc_ids)])
# intergenicHits <- findOverlaps(lncDEGs_gr, pcGenes, ignore.strand=TRUE)
# intergenic <- unique(lncDEGs_gr[-queryHits(intergenicHits)])
names(intergenic)[1:5] <- paste0("lnc_",names(intergenic)[1:5])
intergenic <- intergenic[,type := "Intergenic"]

#### Bidirectional
geneTSS <- function(gr,width = 1) {
  pos <- ifelse(
    as.character(strand(gr)) == "-",
    end(gr),
    start(gr)
  )
  
  GRanges(
    seqnames = seqnames(gr),
    ranges = IRanges(start = pos, width = 1),
    strand = strand(gr)
  )
}

lncTSS <- geneTSS(lnc_gr)
pcTSS  <- geneTSS(pcGenes)

# Candidate pairs with TSSs within 1 kb
tssHits <- distanceToNearest(
  lncTSS,
  pcTSS,
  ignore.strand = TRUE
)
q <- queryHits(tssHits)
s <- subjectHits(tssHits)

oppositeStrand <- as.character(strand(lncTSS[q])) !=
  as.character(strand(pcTSS[s]))

keep <- mcols(tssHits)$distance <= 1000 & oppositeStrand

bidirectional_lnc <- as.data.table(lnc_gr[q[keep]])
names(bidirectional_lnc)[1:5] <- paste0("lnc_",names(bidirectional_lnc)[1:5])
bidirectional_pc <- as.data.table(pcGenes[s[keep]])
names(bidirectional_pc)[1:5] <- paste0("pc_",names(bidirectional_pc)[1:5])
birectionalAll <- cbind(bidirectional_lnc,bidirectional_pc)[,type := "Bidirectional"]

# bidirectional <- unique(lnc_gr[q[keep]])
# mcols(bidirectional)$type <- "Bidirectional"

###### Combined
combined_lncRNA_basic <- rbind(as.data.table(intergenic),
                               as.data.table(senseAll),
                               as.data.table(antisenseAll),
                               #as.data.table(intronicAll),
                               #as.data.table(birectionalAll),
                               fill = TRUE)

remainderData <- setdiff(as.data.table(lnc_gr)[,.(lnc_seqnames = seqnames,
                                                  lnc_start = start,
                                                  lnc_end = end,
                                                  lnc_width = width,
                                                  lnc_strand = strand,
                                                  lnc_name)],unique(combined_lncRNA_basic[,1:6]))
remainderData <- remainderData[,type := "Unknown"]

combined_lncRNA_basic <- rbind(combined_lncRNA_basic,
                               remainderData,
                               fill = TRUE)

combined_lncRNA_basic <- combined_lncRNA_basic[,countPerGene := .N,by = lnc_name]
combined_lncRNA_basic <- combined_lncRNA_basic[,type1 := ifelse(countPerGene == 1,type,"Multiple")]
combined_lncRNA_basic[,.(count = .N),by = type1]

fwrite(combined_lncRNA_basic,
       "lncRNA_genomicCharacterization.tsv",
       quote = FALSE, row.names = FALSE, sep = "\t")
