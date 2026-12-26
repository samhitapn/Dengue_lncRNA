'''@Title: Bash script for running the Repeat Masker
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Fatsa sequence of the interested region : lncRNA/ enhancer coordiantes
   @Output: Overall repeat composition
'''

cd RepeatMasker/RepeatMasker

./RepeatMasker \
-dir /tdf/nonInteracting_rm/ \
/tdf/lncRNA.fa \
-gc \
-html \
-gff
