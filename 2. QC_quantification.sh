'''@Title: Generic bash scripts for trimming and quantification
   @Author: Samhita
   @Lab: INGEN-HOPE Lab, CSIR-IGIB
   @Description: 
   @Input: Demultiplexed paired end reads : R1 and R2
   @Output: Sample-wise transcipt level quant files
'''

######## READ TRIMMING USING TRIMMOMATIC ########
java -jar Trimmomatic-0.39/trimmomatic-0.39.jar PE \
          -threads 15 \
          ${sample_id}_R1.fastq ${sample_id}_R2.fastq \
          ${sample_id}_R1_paired.fq.gz ${sample_id}_R1_unpaired.fq.gz \
          ${sample_id}_R2_paired.fq.gz ${sample_id}_R2_unpaired.fq.gz \
          ILLUMINACLIP:${customdapters}:2:30:15 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36

######## TRANSCRIPT QUANTIFICATION USING SALMON MAPPING MODE ########
salmon quant -i ${salmon_index} \
             -l A \
             -1 ${sample_id}_R1_paired.fq.gz \
             -2 ${sample_id}_R2_paired.fq.gz \
             --validateMappings \
             --gcBias \
             --seqBias \
             -g ${gencode_gtf} \
             -o ${sample_id}_salmonmap \
             -p 15
