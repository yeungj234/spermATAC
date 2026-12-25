#! /bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --verbose
#SBATCH -J picard.FLD
#SBATCH -e %x-%j-%a.err
#SBATCH -o %x-%j-%a.out

# example of sbatch command to run this script:
# sbatch --array=1-6--export=inputfiles=allreads_inputfiles.txt,outdir=$(pwd),samplelist=samplenames.txt atac_5_bam_FLD.slurm

INPUT_ALL=$(head -n $SLURM_ARRAY_TASK_ID $inputfiles | tail -n 1)
NAME=$(head -n $SLURM_ARRAY_TASK_ID $samplelist | tail -n 1)
OUTPUT=$outdir\/$NAME

source activate fastq2bam

picard CollectInsertSizeMetrics INPUT=$INPUT_ALL OUTPUT=$OUTPUT\_allreads_insertdata.txt H=$OUTPUT\_allreads_FLD.pdf VERBOSITY=ERROR QUIET=TRUE USE_JDK_DEFLATER=TRUE USE_JDK_INFLATER=TRUE W=1000 