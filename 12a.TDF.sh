'''@Title: Bash script for running the promoter test using RGT- toolbox
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Fatsa sequence of lncRNA and the list of target mRNAs
   @Output: TDF results
'''

FASTA=LNC.fasta # Fasta sequence of the given lnc (or lnc trasncript)
DE=LNC.txt # List of coexpressed gene (mRNA) names for the given lncRNA
OUTDIR=/tdf/promoterTest/

~/.conda/envs/RGT/bin/rgt-TDF promotertest \
  -r "$FASTA" \
  -de "$DE" \
  -organism hg38 \
  -rn "$TRANSCRIPT" \
  -t "$TRANSCRIPT" \
  -o "$OUTDIR" \
  -l 20 \
  -rt \
  -rm 2
