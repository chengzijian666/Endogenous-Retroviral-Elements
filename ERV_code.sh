#upstream sequence analysis
#step1:trim_galore
ls /as500/*_1fq.gz >1
ls /as500/*_2fq.gz >2
paste 1 2
paste 1 2 > config

dir=/as500/Rawdata/
cat config |while read id
do
      arr=($id)
      fq1=${arr[0]}
      fq2=${arr[1]}
      nohup trim_galore -q 25 --phred33 --length 35 -e 0.1 --stringency 3 --paired -o $dir $fq1 $fq2 &
done

#step2:STAR
ls *gz|cut -d"_" -f 1 |sort -u |while read id;do
ls -lh ${id}_1_val_1.fq.gz ${id}_2_val_2.fq.gz
nohup STAR --runThreadN 20 --runMode alignReads --readFilesCommand zcat --quantMode TranscriptomeSAM GeneCounts --twopassMode Basic --outSAMtype BAM SortedByCoordinate --outSAMunmapped None --genomeDir /mnt/DATA/home/index_star_hg38/ --readFilesIn ${id}_1_val_1.fq.gz  ${id}_2_val_2.fq.gz --outFileNamePrefix ${id}  --outFilterMultimapNmax 100  --winAnchorMultimapNmax 100 &
done

#step3.1:TEtranscripts
GTF="/mnt/Homo_sapiens.GRCh38.115.gtf"
TE_GTF="/mnt/GRCh38_Ensembl_rmsk_TE.gtf"
MAX_JOBS=6

for bamfile in *Aligned.sortedByCoord.out.bam; do
    sample_name=$(basename $bamfile Aligned.sortedByCoord.out.bam)
    
    echo "[$(date +%T)] start an acceleration task: $sample_name"
    
    nohup TEcount --mode multi \
                  --format BAM \
                  -b $bamfile \
                  --GTF $GTF \
                  --TE $TE_GTF \
                  --sortByPos \
                  --project $sample_name > ${sample_name}_TEcount.log 2>&1 &
    
    # queue logic
    while [ $(jobs -r | wc -l) -ge $MAX_JOBS ]; do
        sleep 5
    done
done

echo "Waiting"
wait
echo "All finished"


#step3.2:Telescope
cat > run_telescope.sh <<'EOF'
#!/bin/bash
BAM_DIR=star
GTF=erv.telescope.gtf
OUT=/tele
MAXJOBS=4
mkdir -p $OUT/logs
command -v telescope >/dev/null || { echo "Please run: conda activate telescope"; exit 1; }
for bam in $BAM_DIR/*.Aligned.out.bam; do
    s=$(basename $bam .Aligned.out.bam)
    [ -s $OUT/${s}-telescope_report.tsv ] && { echo "$s done, skip"; continue; }
    while [ $(jobs -rp | wc -l) -ge $MAXJOBS ]; do sleep 60; done
    echo "[$(date '+%F %T')] start $s"
    telescope assign $bam $GTF --attribute locus --outdir $OUT --exp_tag $s > $OUT/logs/${s}.log 2>&1 &
done
wait
echo "[$(date '+%F %T')] all done"
EOF
nohup bash run_telescope.sh > run_telescope.log 2>&1 &

#step3.3:featureCounts
gtf="/mnt/DATA/home/gtf/HERVd.gtf"
nohup featureCounts -T 10 -p --countReadPairs -t BED_feature -g Name  -a $gtf -o HERVd_counts.txt *Aligned.sortedByCoord.out.bam > HERVd.out 2>&1 &


#downstream sequence analysis
library(DESeq2)
# Read data
mydata <- read.csv("HERVd.csv", header = T, row.names = 1)
 
# Set filtering parameters
min_mean_expression <- 1  
min_expression_in_sample <- 1  
min_sample_percent <- 0.5  
min_samples <- ceiling(ncol(mydata) * min_sample_percent)  
 
# Apply dual filtering criteria
# Condition 1: Mean expression > 1
condition1 <- rowMeans(mydata) > min_mean_expression
 
# Condition 2: Expression >= 1 in at least 50% of samples
condition2 <- rowSums(mydata >= min_expression_in_sample) >= min_samples
 
# Both conditions must be met
keep <- condition1 & condition2
countData <- mydata[keep,]
countData <- round(countData)
condition <- factor(c(rep("RA", 6), rep("OA", 6), rep("HC", 6) ),levels = c("RA","OA","HC"))
condition
colData <- data.frame(row.names = colnames(countData), condition)
colData
dds <- DESeqDataSetFromMatrix(countData, colData, design = ~ condition)
dds <- DESeq(dds)
res1 = results(dds, contrast=c("condition", "RA", "OA"))
res1 = res[order(res1$pvalue),]
write.csv(res1, file="allresults_RA_OA.csv")
res2 = results(dds, contrast=c("condition", "RA", "HC"))
res2 = res[order(res2$pvalue),]
write.csv(res2, file="allresults_RA_HC.csv")
