#! /bin/bash
#SBATCH -n 1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --verbose
#SBATCH -J scaleFactor_bw
#SBATCH -e %x-%j-%a.err
#SBATCH -o %x-%j-%a.out

INPUT_DIR="/lustre/fs4/risc_lab/scratch/jyeung/for_Hide/ATAC_deep_sequencing_Novogene_10112024/Justin_ATAC_pipeline/atac_4_bam_markduplicates/mergedbams"
OUTPUT="/lustre/fs4/fnbk_lab/scratch/hkonishi/spermATAC/ATAC_deep_sequencing_Novogene_10112024/Justin_ATAC_pipeline/bamCoverage_bigwigs/bigwigs_markdups_final"

# sbatch -p hpc_l40_b /lustre/fs4/risc_lab/scratch/jyeung/for_Hide/ATAC_deep_sequencing_Novogene_10112024/Justin_ATAC_pipeline/bamCoverage_bigwigs/bigwigs_markdups_final/bamCoverage_scaleFactor_noOffset_mergedbams.slurm 

# keep entire fragment length, normalize by scaleFactor determined by DESeq2 and convert to bigwig for coverage plots. 

source $(conda info --base)/etc/profile.d/conda.sh
conda activate ATACseq

# convert bam to bigwig using userspecified scale factors
bamCoverage -b $INPUT_DIR/Interphase_merged_markdups_final_multimap.sorted.bam -o "${OUTPUT}/Interphase_merged_markdups_final_scaleFactornorm.bw" \
    --binSize 10 \
    --scaleFactor 0.9682458 \
    --extendReads \
    --numberOfProcessors 16
    
bamCoverage -b $INPUT_DIR/Mitosis_merged_markdups_final_multimap.sorted.bam -o "${OUTPUT}/Mitosis_merged_markdups_final_scaleFactornorm.bw" \
    --binSize 10 \
    --scaleFactor 1.0327956 \
    --extendReads \
    --numberOfProcessors 16
