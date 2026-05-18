#! /bin/bash
#SBATCH -n 1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --verbose
#SBATCH -J scaleFactor_bw
#SBATCH -e %x-%j-%a.err
#SBATCH -o %x-%j-%a.out

# sbatch -p hpc_l40s --array=1-8 --export=inputfiles=/lustre/fs4/fnbk_lab/scratch/hkonishi/spermATAC/ATAC_deep_sequencing_Novogene_10112024/Justin_ATAC_pipeline/bamCoverage_bigwigs/Tn5_insertion_Coverage_multimap/inputfiles.txt,outdir=/lustre/fs4/risc_lab/scratch/jyeung/for_Hide/ATAC_deep_sequencing_Novogene_10112024/Justin_ATAC_pipeline/bamCoverage_bigwigs/Tn5_insertion_Coverage_multimap,samplelist=/lustre/fs4/fnbk_lab/scratch/hkonishi/spermATAC/ATAC_deep_sequencing_Novogene_10112024/Justin_ATAC_pipeline/bamCoverage_bigwigs/Tn5_insertion_Coverage_multimap/samplenames.txt,scalefactors=/lustre/fs4/fnbk_lab/scratch/hkonishi/spermATAC/ATAC_deep_sequencing_Novogene_10112024/Justin_ATAC_pipeline/bamCoverage_bigwigs/Tn5_insertion_Coverage_multimap/scaleFactor.txt /lustre/fs4/fnbk_lab/scratch/hkonishi/spermATAC/ATAC_deep_sequencing_Novogene_10112024/Justin_ATAC_pipeline/bamCoverage_bigwigs/Tn5_insertion_Coverage_multimap/cutsCoverage_from_tagAlign.slurm

########################################
# Parse array inputs
########################################

INPUT=$(head -n $SLURM_ARRAY_TASK_ID $inputfiles | tail -n 1)
NAME=$(head -n $SLURM_ARRAY_TASK_ID $samplelist | tail -n 1)
SCALE=$(head -n $SLURM_ARRAY_TASK_ID $scalefactors | tail -n 1)

OUTPUT=${outdir}/${NAME}

mkdir -p ${OUTPUT}

########################################
# Activate conda
########################################

source $(conda info --base)/etc/profile.d/conda.sh
conda activate encode-atac-seq-pipeline

########################################
# Chromosome sizes file: generated from /lustre/fs4/risc_lab/scratch/jyeung/ncbi-genomes-2022-09-11/Xenopus_laevis_v10.1/GCF_017654675.1_Xenopus_laevis_v10.1_assembly_report.txt 
########################################

CHROMSIZES=/lustre/fs4/risc_lab/scratch/jyeung/ncbi-genomes-2022-09-11/Xenopus_laevis_v10.1/Xenla10.1_chrom_sizes

########################################
# Generate 1 bp Tn5 insertion sites
########################################

zcat $INPUT | \
awk 'BEGIN{OFS="\t"}
{
    if ($6=="+")
        print $1, $2, $2+1, $4, $5, $6;
    else if ($6=="-")
        print $1, $3-1, $3, $4, $5, $6;
}' | gzip -c \
> ${OUTPUT}/${NAME}.tn5.cutSites.tagAlign.gz

########################################
# Generate normalized bedGraph
########################################

zcat ${OUTPUT}/${NAME}.tn5.cutSites.tagAlign.gz | \
sort -k1,1 -k2,2n | \
bedtools genomecov \
-bg \
-scale ${SCALE} \
-i - \
-g ${CHROMSIZES} \
> ${OUTPUT}/${NAME}.tn5.cutSites.scaleFactornorm.bedGraph

########################################
# Convert bedGraph to bigWig
########################################

bedGraphToBigWig \
${OUTPUT}/${NAME}.tn5.cutSites.scaleFactornorm.bedGraph \
${CHROMSIZES} \
${OUTPUT}/${NAME}.tn5.cutSites.scaleFactornorm.bw