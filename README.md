# Skeleton for the Snakemake tutorial

This repository hosts the skeleton code needed for the [Snakemake tutorial](http://snakemake.readthedocs.io/en/latest/tutorial/welcome.html).
#!/bin/bash

# ===== Paths =====
TUMOR_FASTQ1="tumor_R1.fastq.gz"
TUMOR_FASTQ1="/data/input_bam/SRR9200627_1.fastq.gz"
TUMOR_FASTQ2="/data/input_bam/SRR9200627_2.fastq.gz"

TUMOR_FASTQ2="tumor_R2.fastq.gz"
NORMAL_FASTQ1="normal_R1.fastq.gz"
NORMAL_FASTQ2="normal_R2.fastq.gz"
REF_GENOME="T2T-chm13v2.0.fa"
REF_GENOME="/data/chm13v2.0.fa"

OUTPUT_DIR="pipeline_output"
OUTPUT_DIR="/data/output/SRR9200627_sv"

THREADS=4

mkdir -p $OUTPUT_DIR/qc $OUTPUT_DIR/bam $OUTPUT_DIR/manta $OUTPUT_DIR/bedpe

# ===== Step 1: QC (Python 3.10) =====
echo "Activating Python 3.10 environment for QC..."
conda activate py310

fastp -i $TUMOR_FASTQ1 -I $TUMOR_FASTQ2 -o $OUTPUT_DIR/qc/tumor_R1.clean.fastq.gz -O $OUTPUT_DIR/qc/tumor_R2.clean.fastq.gz
fastp -i $NORMAL_FASTQ1 -I $NORMAL_FASTQ2 -o $OUTPUT_DIR/qc/normal_R1.clean.fastq.gz -O $OUTPUT_DIR/qc/normal_R2.clean.fastq.gz

#have to Align FASTQ with read group
bwa-mem2 mem -t 2 \
  -R '@RG\tID:sample1\tSM:tumor\tPL:ILLUMINA' \
  /data/chr17.fa \
  /data/output/SRR9200627_sv/qc/tumor_R1.clean.fastq.gz \
  /data/output/SRR9200627_sv/qc/tumor_R2.clean.fastq.gz \
  > /data/output/SRR9200627_sv/aligned_chr17.sam

#thern Convert SAM → sorted BAM → index
samtools view -bS /data/output/SRR9200627_sv/aligned_chr17.sam | \
samtools sort -o /data/output/SRR9200627_sv/aligned_chr17.bam

samtools index /data/output/SRR9200627_sv/aligned_chr17.bam


# Alignment(skip this one cause it need the upper one with adding@RG)
bwa-mem2 mem -t $THREADS $REF_GENOME $OUTPUT_DIR/qc/tumor_R1.clean.fastq.gz $OUTPUT_DIR/qc/tumor_R2.clean.fastq.gz | samtools sort -o $OUTPUT_DIR/bam/tumor.sorted.bam
bwa-mem2 mem -t $THREADS $REF_GENOME $OUTPUT_DIR/qc/normal_R1.clean.fastq.gz $OUTPUT_DIR/qc/normal_R2.clean.fastq.gz | samtools sort -o $OUTPUT_DIR/bam/normal.sorted.bam

bwa-mem2 mem -t 4 chr1.fa \
    /data/output/SRR9200627_sv/qc/tumor_R1.clean.fastq.gz \
    /data/output/SRR9200627_sv/qc/tumor_R2.clean.fastq.gz \
    > /data/output/SRR9200627_sv/aligned.sam
samtools view -bS /data/output/SRR9200627_sv/aligned.sam | samtools sort -o /data/output/SRR9200627_sv/aligned.bam
samtools index /data/output/SRR9200627_sv/aligned.bam

# Mark duplicates(optional, can be replaces by the samtools command below since it's not aupport4ed by docker)
biobambam2 bammarkduplicates I=$OUTPUT_DIR/bam/tumor.sorted.bam O=$OUTPUT_DIR/bam/tumor.markdup.bam M=$OUTPUT_DIR/bam/tumor.metrics.txt
biobambam2 bammarkduplicates I=$OUTPUT_DIR/bam/normal.sorted.bam O=$OUTPUT_DIR/bam/normal.markdup.bam M=$OUTPUT_DIR/bam/normal.metrics.txt

# replace by samtools
## Mark duplicates (native ARM)
samtools markdup -@ 4 $OUTPUT_DIR/bam/tumor.sorted.bam $OUTPUT_DIR/bam/tumor.markdup.bam

# ===== Step 2: SV Calling with Manta (Python 2.7) =====
echo "Activating Python 2.7 environment for Manta..."
conda activate manta_env

configManta.py \
    --tumorBam $OUTPUT_DIR/bam/tumor.markdup.bam \
    --normalBam $OUTPUT_DIR/bam/normal.markdup.bam \
    --referenceFasta $REF_GENOME \
    --runDir $OUTPUT_DIR/manta

#tumor only
configManta.py \
    --tumorBam $OUTPUT_DIR/bam/tumor.markdup.bam \
    --referenceFasta $REF_GENOME \
    --runDir $OUTPUT_DIR/manta

$OUTPUT_DIR/manta/runWorkflow.py -m local -j $THREADS

# ===== Step 3: Post-processing (Python 3.10) =====
echo "Switching back to Python 3.10 for filtering and annotation..."
conda activate py310_env

viola vcf2bedpe $OUTPUT_DIR/manta/results/variants/somaticSV.vcf.gz -o $OUTPUT_DIR/bedpe/somaticSV.bedpe

echo "Pipeline completed!"


docker run --rm \
  -v /Users/pei-chen-wu/data:/data \
  --platform linux/amd64 \
  kfdrc/manta \
  python2.7 /manta-1.4.0.centos6_x86_64/bin/configManta.py \
    --bam /data/sample.bam \
    --referenceFasta /data/reference.fasta \
    --runDir /data/manta_run