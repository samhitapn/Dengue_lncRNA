'''@Title: R script for analysing the position of lncRNAs and enhancers overlapping chromatin loops
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Anchor and loop definitions, lncRNA co-ordiantes, paired mRNA promoters and enhancer co-ordinates
   @Output: List of pairs of lncRNA-mRNA and their positions of overlap within each chromatin loop definition
'''

######## LIBRARIES
library(Rsamtools)
library(GenomicAlignments)
library(rtracklayer)
library(GenomicRanges)
library(data.table)
library(reshape2)
library(ggplot2)
library(dplyr)

###########################################################################################
######## FUNCTIONS
###1. GET THE OVERLAPS
getAnchorOverlaps <- function(anchor, ref, mo = 0L, loopTable, type = NA){
  print(type)
  # Get the overlaps (all)
  hits <- findOverlaps(anchor, ref, ignore.strand = FALSE,minoverlap = mo) # STRAND AWARE
  
  # Merge and calculate percent overlap
  overlap_dt <- data.table(
    # Anchor Info
    anchor_chr      = as.character(seqnames(anchor[queryHits(hits)])),
    anchor_start  = start(anchor[queryHits(hits)]),
    anchor_end    = end(anchor[queryHits(hits)]),
    anchor_width  = width(anchor[queryHits(hits)]),
    hg19_coord    = anchor[queryHits(hits)]$hg19_coord,
    
    # Ref Info
    ref_name     = ref$gene_name[subjectHits(hits)],
    ref_start     = start(ref[subjectHits(hits)]),
    ref_end       = end(ref[subjectHits(hits)]),
    ref_width     = width(ref[subjectHits(hits)]),
    
    ref_gene = NA_character_
  )
  if (!is.na(type) && type == "lnc") {
    print(type)
    overlap_dt <- overlap_dt[, ref_gene := ref$gene[subjectHits(hits)]]
  }
  
  # Compute overlap length
  overlap_dt[, overlap_start := pmax(anchor_start, ref_start)]
  overlap_dt[, overlap_end := pmin(anchor_end, ref_end)]
  overlap_dt[, overlap_width := pmax(0, overlap_end - overlap_start + 1)]
  
  # Percent anchor covered by anchor (relative to anchor length) and viceversa
  overlap_dt[, percent_ref_covered := round(100 * overlap_width / ref_width, 2)]
  overlap_dt[, percent_anchor_covered := round(100 * overlap_width / anchor_width, 2)]
  
  # Manual assignment of within categories
  overlap_dt[,overlapType := ifelse(anchor_start == ref_start & anchor_end == ref_end,"Equal",
                                    ifelse(anchor_start >= ref_start & anchor_end <= ref_end,"Within",
                                           ifelse(anchor_start <= ref_start & anchor_end >= ref_end,"Contains",
                                                  ifelse(anchor_start == ref_start,"StartMatch",
                                                         ifelse(anchor_end == ref_end,"EndMatch","Unknown/Others")))))]
  
  # Get the loop information
  
  overlap_dt <- merge(overlap_dt,
                      unique(loopTable),
                      by.x = "hg19_coord",
                      by.y = "anchor_hg19_coord",
                      all.y = FALSE, all.x = TRUE,
                      allow.cartesian = TRUE)
  
  
  
  return(overlap_dt)
}

###1. GET THE OVERLAPS
getOtherOverlaps <- function(query, ref, mo = 0L){
  #print(type)
  # Get the overlaps (all)
  hits <- findOverlaps(query, ref, ignore.strand = FALSE,minoverlap = mo) # STRAND AWARE
  
  # Merge and calculate percent overlap
  overlap_dt <- data.table(
    # Query Info
    query_name = query[queryHits(hits)]$gene_name,
    query_chr    = as.character(seqnames(query[queryHits(hits)])),
    query_start  = start(query[queryHits(hits)]),
    query_end    = end(query[queryHits(hits)]),
    query_width  = width(query[queryHits(hits)]),
    
    # Ref Info
    ref_name     = ref$gene_name[subjectHits(hits)],
    ref_start     = start(ref[subjectHits(hits)]),
    ref_end       = end(ref[subjectHits(hits)]),
    ref_width     = width(ref[subjectHits(hits)])
  )
  
  
  # Compute overlap length
  overlap_dt[, overlap_start := pmax(query_start, ref_start)]
  overlap_dt[, overlap_end := pmin(query_end, ref_end)]
  overlap_dt[, overlap_width := pmax(0, overlap_end - overlap_start + 1)]
  
  # Percent anchor covered by anchor (relative to anchor length) and viceversa
  overlap_dt[, percent_ref_covered := round(100 * overlap_width / ref_width, 2)]
  overlap_dt[, percent_query_covered := round(100 * overlap_width / query_width, 2)]
  
  # Manual assignment of within categories
  overlap_dt[,overlapType := ifelse(query_start == ref_start & query_end == ref_end,"Equal",
                                    ifelse(query_start >= ref_start & query_end <= ref_end,"Within",
                                           ifelse(query_start <= ref_start & query_end >= ref_end,"Contains",
                                                  ifelse(query_start == ref_start,"StartMatch",
                                                         ifelse(query_end == ref_end,"EndMatch","Unknown/Others")))))]
  return(overlap_dt)
}

###########################################################################################
######## GET ALL DATA
################## 1. GET THE CO-EXPRESSION DATA AND FILTER FOR THE NECESSARY LNCS AND PCS
coexpressionResults <- fread("lncDEG_mRNADEG_perContrast_all_batchVersion.tsv",
                             header = TRUE, stringsAsFactors = FALSE,sep = "\t")
coexpressionResults <- coexpressionResults[,ID := paste0(mRNA,"_",lncRNA)]                

lncIDs <- unique(coexpressionResults[R >= 0.75 & pValue <= 0.05,lncRNA])
pcIDs <- unique(coexpressionResults[R >= 0.75 & pValue <= 0.05,mRNA])

################## 2. GET GENCODE GTF AND DERIVE THE PROMOTER REGION FOR THE PC GENES
gtf <- import("gencode.v47.annotation.gtf")
genes_gr <- gtf[gtf$type == "gene" & gtf$gene_type == "protein_coding"]
mcols(genes_gr) <- mcols(genes_gr)[,c("gene_id","gene_type","gene_name")]
tss_gr <- promoters(
  genes_gr,
  upstream = 1000,
  downstream = 1000
)
mcols(tss_gr)$gene_name <- mcols(genes_gr)$gene_name

################## 3. GET LNCRNA DATA
bedFile <- as.data.table(import("lncipedia_5_2_hc_hg38.bed"))
bedFile1 <- bedFile[,c("gene","tid") := tstrsplit(name,":")]
bedFile1 <- bedFile1[order(gene)]
bedFile2 <- as.data.table(bedFile1)
lnc_gr <- makeGRangesFromDataFrame(bedFile1,keep.extra.columns = TRUE)
mcols(lnc_gr)$gene_name <- mcols(lnc_gr)$name

gtf_lncipedia <- fread("lncipedia_gtf.tsv",
                       header = FALSE, stringsAsFactors = FALSE,sep = "\t")
names(gtf_lncipedia) <- c("seqnames","source","type","start","end","V6","V7","V8","V9")
gtf_lncipedia <- gtf_lncipedia[,c("geneId","transcriptId") := tstrsplit(V9,split = " ; ",keep = c(1,2))]
gtf_lncipedia <- gtf_lncipedia[,gene_name := gsub("gene_id ","",geneId)][,transcriptId := gsub("transcript_id ","",transcriptId)][,width := end - start]
lnc_merged_gr <- makeGRangesFromDataFrame(unique(unique(gtf_lncipedia[,.(gene_name,seqnames,V7,start,end)])[order(gene_name,start)][,`:=` (exonFStart = start[1L],
                                                                                                                                           exonLEnd = max(end)),by = gene_name][,-c("start","end")]),
                                          keep.extra.columns = TRUE,start.field = "exonFStart",end.field = "exonLEnd",strand.field = "V7")

################## 4. GET ENHANCER DATA
enhancer <- fread("enhancer_ucsc.tsv",
                  header = TRUE,stringsAsFactors = FALSE,sep = ",")
enhancer <- enhancer[cCRE_class %in% c("Proximal enhancer","Distal enhancer")]
names(enhancer)[c(1,2,3)] <- c("seqnames","start","end")
enhancer_gr <- makeGRangesFromDataFrame(enhancer,keep.extra.columns = TRUE)
mcols(enhancer_gr)$gene_name <- mcols(enhancer_gr)$name

#### GET LOOPS/ANCHOR ORIGINAL HG19 DEFINITIONS
loops <- fread("loop_info.csv",
               header = TRUE,sep = ",", stringsAsFactors = FALSE)

tempLoops <- unique(loops[,.(anchor1ID,anchor1,anchor2ID,anchor2,cellLine,ChIP,qValue,normCount)])
tempLoops <- tempLoops[,ID := paste0(anchor1ID,"_",anchor2ID)]
tempLoops <- tempLoops[,hg19_ID := paste0(anchor1,"_",anchor2)]
tempLoops <- tempLoops[ID != "NA_NA"]
loopsTable <- rbind(tempLoops[,`:=` (anchorID = anchor1ID,anchor_hg19_coord = anchor1,anchorPos_orig = "Anchor1")][,.(ID,ChIP,cellLine,anchorID,anchor_hg19_coord,anchorPos_orig)],
                    tempLoops[,`:=` (anchorID = anchor2ID,anchor_hg19_coord = anchor2,anchorPos_orig = "Anchor2")][,.(ID,ChIP,cellLine,anchorID,anchor_hg19_coord,anchorPos_orig)])

################## 5. GET LOOPS/ANCHOR LIFT OVER HG38 COORDINATES
anchor1_LO <- fread("loops_anchor1_lo",
                    header = FALSE, stringsAsFactors = FALSE,sep = "\t")
anchor1_LO <- anchor1_LO[,anchorPos := "Anchor1"]

anchor2_LO <- fread("loops_anchor2_lo",
                    header = FALSE, stringsAsFactors = FALSE,sep = "\t")
anchor2_LO <- anchor2_LO[,anchorPos := "Anchor2"]

################## 6. COMBINE ANCHOR1 AND ANCHOR2 CO-ORDINATES - BUT MARK THEM
anchors <- rbind(anchor1_LO[,-5],anchor2_LO[,-5])
names(anchors)[c(1,2,3,4)] <- c("seqnames","start","end","hg19_coord")
anchors <- anchors[,start := start + 1]
anchor_LO_gr <- makeGRangesFromDataFrame(anchors,keep.extra.columns = TRUE) 

################## 7. DEGS - LNCRNA
degs_lnc <- fread("deResults_10S_10R_lncRNA_batch.tsv",
                  header = TRUE, stringsAsFactors = FALSE)
degs_list <- unique(degs_lnc[!DiffExpression %in% c("NoChange",""),GeneName])
nondegs_list <- unique(degs_lnc[DiffExpression %in% c("NoChange",""),][,count := .N,by = GeneName][count == 3,GeneName])
degs_lnc_gr <- lnc_merged_gr[mcols(lnc_merged_gr)$gene_name %in% degs_list]
nondegs_lnc_gr <- lnc_merged_gr[mcols(lnc_merged_gr)$gene_name %in% nondegs_list] # Expressed but not DEG

###########################################################################################
################## MAIN CALLS
#### 1. GET OVERLAPS AND LOOP INFORMATION
#### a. PC_PROMOTER AND ANCHOR
pcPromoter_overlaps <- getAnchorOverlaps(anchor_LO_gr, tss_gr, 0L, loopsTable,type = NA)

#### b. LNC AND ANCHOR
lnc_overlaps <- getAnchorOverlaps(anchor_LO_gr, lnc_merged_gr, 0L, loopsTable)
# fwrite(lnc_overlaps,
#         "/lustre/samhita.p/results_dengue_112/lncRNA_analysis/loops/lnc_overlaps.tsv",
#         sep = "\t",quote = FALSE, row.names = FALSE)  
# lnc_overlaps[ref_gene == "lnc-LARP4B-5"][order(ref_gene)]

#### c. COMBINE AND FILTER LNC AND PROMOTER; BASED ON LOOP IDs.
combined <- lnc_overlaps[pcPromoter_overlaps,on = .(ID,ChIP,cellLine),nomatch = NULL] #inner join

## To filter only pc anchor1 and lnc anchor2 or vice versa combinations
oppositeAnchorPairs <- rbind(unique(combined[anchorPos_orig == "Anchor2" & i.anchorPos_orig == "Anchor1"][,anchorComb := "GroupA"][,-c("ChIP","cellLine")]),
                             unique(combined[anchorPos_orig == "Anchor1" & i.anchorPos_orig == "Anchor2"][,anchorComb := "GroupB"][,-c("ChIP","cellLine")]))
oppositeAnchorPairs <- oppositeAnchorPairs[,pair := paste0(i.ref_name,"_",ref_name)]

## Filter based on co-expressed lncRNAs and then PCs
oppositeAnchorPairs_coexp <- oppositeAnchorPairs[pair %in% unique(coexpressionResults[R >= 0.75 & pValue <= 0.05,ID])]
#unique(oppositeAnchorPairs_coexp[,pair])
#oppositeAnchorPairs_coexp <- oppositeAnchorPairs[ref_gene %in% lncIDs] # filtering the lncs first
#oppositeAnchorPairs_coexp <- oppositeAnchorPairs_coexp[i.ref_name %in% pcIDs] # filtering the pcs then

## Unique
oppositeAnchorPairs_coexp <- unique(oppositeAnchorPairs_coexp)
oppositeAnchorPairs_coexp1 <- oppositeAnchorPairs_coexp[,.(anchorComb,ref_name,ref_gene,ID,anchor_chr,ref_start,ref_end,
                                                           anchorID,anchor_start,anchor_end,overlap_start,overlap_end,overlap_width,percent_anchor_covered,percent_ref_covered,overlapType,
                                                           i.ref_name,i.ref_start,i.ref_end,
                                                           i.anchorID,i.anchor_start,i.anchor_end,i.overlap_start,i.overlap_end,i.overlap_width,i.percent_anchor_covered,i.percent_ref_covered,i.overlapType)]
names(oppositeAnchorPairs_coexp1) <- c("anchorComb","lnc_tname","lnc_name","loopID","chromosome","lnc_start","lnc_end",
                                       "lncAnchorID","lncAnchor_anchorS","lncAnchor_anchorE","lncAnchorOverlap_start","lncAnchorOverlap_end","lncAnchorOverlap_width",
                                       "percent_lnc_anchor_covered","percent_lnc_covered","lncAnchorOverlap_type",
                                       "pc_name","pcPromoter_start","pcPromoter_end",
                                       "pcPromAnchorID","pcAnchor_anchorS","pcAnchor_anchorE","pcPromoter_AnchorOverlap_start","pcPromoter_AnchorOverlap_end","pcPromoter_AnchorOverlap_width",
                                       "percent_pcPromoter_anchor_covered","percent_pcPromoter_covered","pcPromoter_AnchorOverlap_type")  


#### d. SELECTED LNC-ANCHORS AND ENHANCER
enh_overlaps <- getAnchorOverlaps(anchor_LO_gr[mcols(anchor_LO_gr)$hg19_coord %in% unique(oppositeAnchorPairs_coexp[,hg19_coord])], enhancer_gr, 50L, loopsTable) # Atleast 50bp overlap

## Fillter based on overlap % of enhancer. Atleast 50% of enhancer to be overlapped with anchor
enh_overlaps_filtered <- unique(enh_overlaps[percent_ref_covered > 50][,-c("ChIP","cellLine")])

## Combine with lnc_pc data
# oppositeAnchorPairs_coexp1 <- oppositeAnchorPairs_coexp1[enh_overlaps_filtered[,.(ID,anchor_start,anchor_end,ref_name,ref_start,ref_end,overlap_start,overlap_end,overlap_width,percent_ref_covered,percent_anchor_covered,overlapType)],
#                                                         on = .(loopID = ID),
#                                                         allow.cartesian = TRUE]
oppositeAnchorPairs_coexp1 <- merge(oppositeAnchorPairs_coexp1,
                                    enh_overlaps_filtered[,.(ID,anchor_start,anchor_end,ref_name,ref_start,ref_end,overlap_start,overlap_end,overlap_width,percent_ref_covered,percent_anchor_covered,overlapType)],
                                    by.x = "loopID",
                                    by.y = "ID",
                                    all.x = TRUE,
                                    all.y = FALSE,
                                    allow.cartesian = TRUE)                                                            

#### e. MARK ENHANCER -LNC - ANCHOR OVERLAP GROUPS
## Calculate the shared width between lnc_anchor overlaps and enhancer_anchor overlaps
oppositeAnchorPairs_coexp1 <- oppositeAnchorPairs_coexp1[, anchorSharedWidth :=
                                                           pmax(
                                                             0,
                                                             pmin(lncAnchorOverlap_end, overlap_end) -
                                                               pmax(lncAnchorOverlap_start, overlap_start) + 1
                                                           )]
## Mark the categories/ type of enahncer_lnc_anchor overlaps
oppositeAnchorPairs_coexp1 <- oppositeAnchorPairs_coexp1[, anchorSharedType :=
                                                           fifelse(anchorSharedWidth == 0,
                                                                   "Only on anchor",
                                                                   fifelse(
                                                                     overlap_start >= lncAnchorOverlap_start &
                                                                       overlap_end   <= lncAnchorOverlap_end,
                                                                     "Enhancer region within lncRNA-anchor region",
                                                                     fifelse(
                                                                       lncAnchorOverlap_start >= overlap_start &
                                                                         lncAnchorOverlap_end   <= overlap_end,
                                                                       "lncRNA-anchor region within enhancer region",
                                                                       "Partial overlap"
                                                                     )))]

## Calculate percentage of lncANchor overlap and enhancerAnchor overlap
oppositeAnchorPairs_coexp1 <- oppositeAnchorPairs_coexp1[, pctEnhShared :=
                                                           100 * anchorSharedWidth /
                                                           (overlap_end - overlap_start + 1)]

oppositeAnchorPairs_coexp1 <- oppositeAnchorPairs_coexp1[, pctLncShared :=
                                                           100 * anchorSharedWidth /
                                                           (lncAnchorOverlap_end - lncAnchorOverlap_start + 1)]

fwrite(oppositeAnchorPairs_coexp1,
       "loopsAnalysis_2307.tsv",
       sep = "\t",quote = FALSE, row.names = FALSE)                                                                                                        

