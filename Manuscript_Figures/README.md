# Mitotic HIRA eviction preserves centromeric R-loops for chromosome segregation

### Authors: Hide A. Konishi<sup>1</sup>, Wenchao Qian<sup>2,3,†,</sup>, Joanna L. Yeung<sup>4,†</sup>, Christopher Jenness<sup>1,</sup>, Christian Zierhut<sup>1,</sup>, Viviana I. Risca<sup>4</sup>, Matthew C. Good<sup>2,3,5</sup>, and Hironori Funabiki<sup>1*</sup>

1. Laboratory of Chromosome and Cell Biology, The Rockefeller University, New York, NY 10065
2. Department of Cell and Developmental Biology, Perelman School of Medicine, University of Pennsylvania, Philadelphia, PA 19104
3. Cell and Molecular Biology Graduate Group, Perelman School of Medicine, University of Pennsylvania, Philadelphia, PA 19104
4. Laboratory of Genome Architecture and Dynamics, The Rockefeller University, New York, NY 10065
5. Department of Bioengineering, School of Engineering and Applied Science, University of Pennsylvania, Philadelphia, PA 19104

† These authors contributed equally.<br>
* Correspondence: funabih@rockefeller.edu

## 1. System Requirements

### Operating System

The command-line workflows run on **64-bit Linux (x86-64)** with Bash and the SLURM workload manager.

The pipeline was tested on the following system:

| Component | Version |
|:---|:---|
| Linux | Rocky Linux 9.3 (Blue Onyx), kernel `5.14.0-362.8.1.el9_3.x86_64` |
| SLURM | 23.11.4 |

### Software Dependencies

Software dependencies are managed using **Conda**. Each workflow uses a dedicated Conda environment, as listed below.

The shell scripts activate their respective environments automatically. R Markdown files should be executed from the `Hide_R_env` environment.

#### `fastq2bam` — Alignment, filtering, and read processing

| Software | Version | Used for |
|:---|:---|:---|
| Bowtie2 | 2.3.4.3 | Multi-mapping alignment |
| SAMtools | 1.9 | BAM filtering, sorting, and merging |
| Picard | 2.20.3 | Duplicate marking and insert size analysis |
| BEDTools | 2.28.0 | Peak merging, centromere overlap, and tagAlign conversion |
| Java | 8 (OpenJDK 8.0.152) | Required by Picard |

#### `macs2_python2` — Peak calling

| Software | Version | Used for |
|:---|:---|:---|
| MACS2 | 2.1.2 (Python 2.7.16, NumPy 1.16.4) | Peak calling |

#### `encode-atac-seq-pipeline` — Reproducible peaks, coverage plots, and Tn5 insertion tracks

| Software | Version | Used for |
|:---|:---|:---|
| IDR | 2.0.4.2 (Python 3.7.0) | Reproducible peaks |
| deepTools | 3.3.1 | Heatmaps and profiles (`computeMatrix`, `plotProfile`, `plotHeatmap`) |
| BEDTools | 2.29.0 | Tn5 insertion coverage |
| UCSC bedGraphToBigWig | 377 | Tn5 insertion bigWig tracks |

#### `ATACseq` — Normalized coverage tracks

| Software | Version | Used for |
|:---|:---|:---|
| deepTools | 3.3.0 | Normalized bigWig tracks (`bamCoverage`) |

#### `Hide_ATAC` — Deduplication, k-mers, and read counting

| Software | Version | Used for |
|:---|:---|:---|
| BBMap (Clumpify) | 38.18 | FASTQ deduplication |
| SeqKit | 2.10.0 | FASTQ statistics |
| Jellyfish | 2.2.10 | k-mer decomposition of FCR monomers |
| Subread (featureCounts) | 2.1.1 | Read counting in peaks |
| Java | 8 (OpenJDK 8.0.412) | Required by BBMap |

#### `pyahocorasick` — k-mer matching

Used by `count_kmers_in_fastq_verbose.py`.

| Software | Version | Used for |
|:---|:---|:---|
| Python | 3.13.3 | k-mer matching |
| pyahocorasick | 2.1.0 | Exact k-mer matching |
| Biopython | 1.85 | FASTA and FASTQ parsing |

#### `Hide_R_env` — Differential accessibility and figure generation

Used by the R Markdown workflows:

- `Manuscript_Figures/*.Rmd`
- `scaleFactors_for_bamCoverage.Rmd`
- `kmer_histograms.Rmd`

| Software / Package | Version | Source |
|:---|:---|:---|
| R | 4.4.3 | Conda |
| DESeq2 | 1.46.0 | Bioconductor |
| GenomicRanges | 1.58.0 | Bioconductor |
| GenomicFeatures | 1.58.0 | Bioconductor |
| rtracklayer | 1.66.0 | Bioconductor |
| txdbmaker | 1.2.0 | Bioconductor |
| ChIPseeker | 1.42.0 | Bioconductor |
| chromVAR | 1.28.0 | Bioconductor |
| chromPlot | 1.34.0 | Bioconductor |
| ggplot2 | 3.5.2 | CRAN |
| pheatmap | 1.0.12 | CRAN |
| cowplot | 1.1.3 | CRAN |
| ggrepel | 0.9.6 | CRAN |
| ggsci | 3.2.0 | CRAN |
| eulerr | 7.0.2 | CRAN |
| RColorBrewer | 1.1-3 | CRAN |
| scales | 1.4.0 | CRAN |
| readr | 2.1.5 | CRAN |
| dplyr | 1.1.4 | CRAN |
| tidyr | 1.3.1 | CRAN |

### Hardware requirements
There are no specific hardware requirements. Access to a high-performance computing (HPC) environment is highly recommended. 

---

## 2. Installation Guide

### Instructions

1. Install [Miniconda](https://www.anaconda.com/docs/getting-started/miniconda/install).
2. Clone this repository:

   ```bash
   git clone https://github.com/yeungj234/spermATAC.git
   cd spermATAC
   ```

3. Create the Conda environment.
   For example: 
   ```bash
   conda env create -f Hide_R_env.yml
   ```
   
4. Activate the environment:

   ```bash
   conda activate Hide_R_env
   ```

### Typical installation time

Installing all Conda environments is estimated to take approximately 1–3 hours, depending on network connectivity, package resolution, and system resources. The **Hide_R_env** environment may require the most time due to its Bioconductor and CRAN dependencies.
Installation times are estimates and may vary across systems.

## 3. Demo

### Sequencing datasets

Raw sequencing data are available through the Gene Expression Omnibus (GEO).

- **GEO accession:** [GSE350877](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE350877) reviewer token: khehekysjzwnnmr
- **Raw sequencing data:** Available through the associated SRA records.

### Expected Outputs

Successful execution of the analysis workflows is expected to generate the intermediate files and analysis results required to reproduce the corresponding figures in the manuscript.

These outputs include processed sequencing data, peak calls, coverage tracks, k-mer quantification results, differential chromatin accessibility analyses, and associated visualizations.

The final expected outputs are the corresponding main and supplementary figures presented in the manuscript.

### Expected Runtime and Computational Requirements

The total runtime depends on sequencing depth, dataset size, CPU availability, memory, and disk I/O performance.

The multi-mapping alignment step is expected to be one of the most computationally intensive parts of the workflow. Reads are aligned while allowing up to 20 genomic mapping locations (k = 20), which increases computational demands compared with conventional single-mapping alignment.

On a typical desktop computer, execution of the complete pipeline may require **several hours to multiple days**, depending on the number of samples and available computational resources. Runtime may be substantially reduced when using a high-performance computing (HPC) environment with multiple CPU cores and sufficient memory.

For reference, the pipeline was originally developed and executed in an HPC environment using SLURM. Desktop users should account for potentially longer execution times and ensure sufficient storage and memory are available. **Access to a high-performance computing (HPC) environment is highly recommended.** 

## 4. Instructions

1. Download the test sequencing dataset from GEO/SRA.
2. Activate the Conda environment.
3. Follow the instructions in the ***ATAC-seq Data Processing and Analysis*** section to execute preprocessing and analysis scripts that reproduce figures/results from the manuscript. 

# ATAC-seq Data Processing and Analysis

## 1. Preprocessing pipeline

### 1.1 Adapter trimming and quality control

Adapters were trimmed from paired-end FASTQ files using a custom script adapted from Corces et al. (2017) ([original script](https://github.com/riscalab/pipeSeq/blob/master/scripts/pyadapter_trimP3V2.py)). FASTQC and FASTQC Screen were subsequently performed to assess per-base sequence quality scores.

PCR duplicates were removed using Clumpify from the BBMap package (v38.18).

[Clumpify deduplication script](kmer_analysis/clumpify/clumpify_dedup.slurm)

### 1.2 FASTQ alignment

Deduplicated FASTQ files were aligned to the *Xenla* 10.1 genome using Bowtie2 (v2.3.4.3). Up to 20 distinct alignments were allowed per read to accommodate multimapping reads.

[FASTQ alignment script](preprocessing_ATACseq_scripts/atac_2_fastq_align/atac_2_fastq_align.slurm)

The following Bowtie2 parameters were used:

```bash
bowtie2 -k 20 -p 16 -X2000 --local --mm \
    -x "$genomeIndexName" \
    -1 "$INPUT_R1" \
    -2 "$INPUT_R2" \
    --seed 23 2> "${BAM_OUT%.bam}.log" \
| samtools view -Su -@ 8 - \
| samtools sort -n -@ 8 -m 4G -o "$BAM_OUT" -
```

### 1.3 Mitochondrial read removal

Reads mapping to the mitochondrial genome were removed by filtering out aligned reads containing the mitochondrial chromosome identifier (`MT`) using SAMtools (v1.9).

[Mit mitochondrial read filtering script](preprocessing_ATACseq_scripts/atac_3_bam_managemito/atac_3_bam_managemito.slurm)

### 1.4 BAM filtering and duplicate marking

Reads were further filtered to remove unmapped reads while retaining duplicates and secondary alignments for downstream centromere analysis. Quality filtering was intentionally excluded to account for multimapping reads.

[ BAM filtering and duplicate marking script](preprocessing_ATACseq_scripts/atac_4_bam_markduplicates/)

The following commands were used to retain mapped, properly paired reads:

```bash
samtools view -@ 6 -F 4 -f 2 -u "$INPUT" | \
    samtools sort -n --threads 6 - \
    > "${OUTPUT_DIR}/${NAME}_filter.bam"

samtools flagstat -@ 6 "${OUTPUT_DIR}/${NAME}_filter.bam" \
    > "${OUTPUT_DIR}/${NAME}_filter.flagstat"
```

Mate information was added using SAMtools `fixmate`, while retaining secondary alignments:

```bash
samtools fixmate -@ 6 \
    "${OUTPUT_DIR}/${NAME}_filter.bam" \
    "${OUTPUT_DIR}/${NAME}_fixmate.bam"

samtools view -@ 6 -u "${OUTPUT_DIR}/${NAME}_fixmate.bam" | \
    samtools sort --threads 6 - \
    -o "${OUTPUT_DIR}/${NAME}_fixmate_sort.bam"
```

Duplicate reads were marked using Picard (v2.20.3), followed by sorting and indexing with SAMtools:

```bash
picard MarkDuplicates \
    I="${OUTPUT_DIR}/${NAME}_fixmate_sort.bam" \
    O="${OUTPUT_DIR}/${NAME}_markdups.bam" \
    M="${OUTPUT_DIR}/${NAME}_metrics.txt"

samtools sort -@ 6 "${OUTPUT_DIR}/${NAME}_markdups.bam" \
    -o "${OUTPUT_DIR}/${NAME}_markdups_final.bam"

samtools index -@ 6 "${OUTPUT_DIR}/${NAME}_markdups_final.bam"

samtools flagstat -@ 6 "${OUTPUT_DIR}/${NAME}_markdups_final.bam" \
    > "${OUTPUT_DIR}/${NAME}_markdups_final.flagstat"
```

### 1.5 Fragment length distribution (FLD)

Fragment length distributions were calculated using Picard's `CollectInsertSizeMetrics` command.

[Fragment length distribution script](preprocessing_ATACseq_scripts/atac_5_bam_FLD/atac_5_bam_FLD.slurm)

```bash
picard CollectInsertSizeMetrics \
    INPUT=$INPUT_ALL \
    OUTPUT=$OUTPUT_allreads_insertdata.txt \
    H=$OUTPUT_allreads_FLD.pdf \
    VERBOSITY=ERROR \
    QUIET=TRUE \
    USE_JDK_DEFLATER=TRUE \
    USE_JDK_INFLATER=TRUE \
    W=1000
```

### 1.6 BAM-to-tagAlign conversion and Tn5 correction

Final BAM files were converted into BEDPE files using BEDTools (v2.28.0), followed by conversion into tagAlign format.

[TagAlign generation and IDR pipeline script](preprocessing_ATACseq_scripts/atac_6_IDR_tagalign/atac_6_IDR_tagalign_3reps.slurm)

```bash
samtools sort -@ 6 -n $INPUT | \
    bedtools bamtobed -bedpe -mate1 -i - | \
    gzip -nc > ${OUTPUT_DIR}/${NAME}.bedpe.gz

zcat ${OUTPUT_DIR}/${NAME}.bedpe.gz | \
    awk 'BEGIN{OFS="\t"}{
        printf "%s\t%s\t%s\tN\t1000\t%s\n%s\t%s\t%s\tN\t1000\t%s\n",
        $1,$2,$3,$9,$4,$5,$6,$10
    }' | gzip -nc > ${OUTPUT_DIR}/${NAME}.tagAlign.gz
```

Tn5 insertion bias was corrected by shifting reads by +4 bp on the forward strand and -5 bp on the reverse strand.

```bash
zcat ${OUTPUT_DIR}/${NAME}.tagAlign.gz | \
    awk -F $'\t' 'BEGIN {OFS = FS}{
        if ($6=="+") {$2=$2+4}
        else if ($6=="-") {$3=$3-5}
        print $0
    }' | gzip -nc > ${OUTPUT_DIR}/${NAME}.tn5.tagAlign.gz
```

### 1.7 Peak calling

Peaks were called using MACS2 (v2.1.2) with a p-value cutoff of 0.01 and a mappable genome size of 2.7 × 10⁹ bp.

```bash
macs2 callpeak \
    -t ${OUTPUT_DIR}/${NAME}.tn5.tagAlign.gz \
    -f BED \
    -n ${OUTPUT_DIR}/${NAME}.tn5 \
    -g 2.7e9 \
    -p 0.01 \
    --shift -75 \
    --extsize 150 \
    --nomodel \
    -B \
    --SPMR \
    --keep-dup all \
    --call-summits
```

NarrowPeak files were sorted by MACS2-generated -log10(p-value) scores in descending order, with the top 300,000 peaks retained.

```bash
sort -k 8gr,8gr ${OUTPUT_DIR}/${NAME}.tn5_peaks.narrowPeak | \
    awk 'BEGIN{OFS="\t"}{$4="Peak_"NR ; print $0}' | \
    head -n 300000 | \
    gzip -nc > ${OUTPUT_DIR}/${NAME}.tn5.narrowPeak.gz
```

### 1.8 IDR analysis and reproducible peak identification

IDR (v2.0.4.2) was used to identify reproducible peaks across technical replicates using MACS2 peak rankings based on p-value.

For three technical replicates, IDR was first performed pairwise between replicates 1 and 2 and between replicates 2 and 3. The resulting reproducible peak sets were subsequently compared using IDR.

[IDR analysis script](preprocessing_ATACseq_scripts/atac_6_IDR_tagalign/IDR.slurm)

The following command illustrates the final IDR analysis:

```bash
idr \
    --samples ${OUTPUT_DIR}/${NAME}_IDR_12.tn5.narrowPeak \
              ${OUTPUT_DIR}/${NAME}_IDR_23.tn5.narrowPeak \
    --peak-list ${OUTPUT_DIR}/${NAME}_pool.tn5.narrowPeak.gz \
    --input-file-type narrowPeak \
    --output-file ${OUTPUT_DIR}/${NAME}_IDR_final.tn5.narrowPeak \
    --rank p.value \
    --soft-idr-threshold 0.05 \
    --plot \
    --use-best-multisummit-IDR
```

The final IDR-filtered narrowPeak file was filtered using the transformed IDR threshold and sorted by signal value to generate the reproducible peak set.

### 1.9 Master peak set generation

Reproducible peaks across interphase and mitosis conditions were concatenated into a single master peak set. Overlapping peaks were merged using BEDTools to generate a non-redundant master peak set.

[Master peak merging script](preprocessing_ATACseq_scripts/atac_6_IDR_tagalign/bedtools_merge.slurm)

The following commands were used:

```bash
# Combine reproducible peaks across samples
zcat $(find $outdir | egrep "_REP1_VS_REP2_VS_REP3\.IDR\.${peaknum}\.${pval}\.narrowPeak\.gz$") \
    > masterpeaks_IDR.${peaknum}.${pval}.narrowPeak

# Sort peaks by genomic coordinates
sort -k1,1 -k2,2n masterpeaks_IDR.${peaknum}.${pval}.narrowPeak \
    > masterpeaks_IDR.${peaknum}.${pval}.sorted.narrowPeak

# Merge overlapping peaks
bedtools merge \
    -i masterpeaks_IDR.${peaknum}.${pval}.sorted.narrowPeak \
    > nonredundant_masterpeaks_IDR.${peaknum}.${pval}.bed

# Convert the non-redundant master peak set to GTF format
awk 'BEGIN {OFS="\t"}
{
    chrom=$1;
    start=$2+1;
    end=$3;
    name=chrom ":" start "-" end;
    score=".";
    strand=".";
    print chrom, "narrowPeak", "peak", start, end, score, strand,
    ".", "peak_id \""name"\""
}' nonredundant_masterpeaks_IDR.${peaknum}.${pval}.bed \
    > nonredundant_masterpeaks_IDR.${peaknum}.${pval}.gtf
```

### 1.10 Read count quantification

Read counts were quantified using featureCounts with multimapping reads enabled and all overlapping reads reported. Fractional assignment was used for reads overlapping multiple features, and paired-end reads were counted as fragments.

[featureCounts script](preprocessing_ATACseq_scripts/atac_7_featureCounts/atac_7_featureCounts.slurm)

---

## 2. Generation of normalized bigWig files

### 2.1 Merging biological replicates

BAM files from biological replicates within each condition were merged using SAMtools.

[ BAM merging script](deepTools/merge_bams.slurm)

### 2.2 Calculation of normalization factors

To determine the scale factors used for bigWig normalization, fragments were counted across non-overlapping 500 bp genomic tiles spanning the *Xenla* 10.1 genome.

The resulting count matrix was used to generate a DESeq2 dataset object. Size factors were estimated using DESeq2's `estimateSizeFactors()` function.

Counting fragments across genomic tiles rather than called peaks allowed lowly accessible regions that did not meet peak-calling thresholds to contribute to the overall sequencing depth normalization.

[DESeq2 scale factor calculation](deepTools/scaleFactors_for_bamCoverage.Rmd)

### 2.3 bigWig generation and normalization

DeepTools' `bamCoverage` function was used to convert BAM files into bigWig files with a bin size of 10 bp.

BigWigs were normalized for sequencing depth using the inverse DESeq2 size factor as the scale factor:

<p align="center">
  <strong>Scale factor</strong> = 1 / DESeq2 size factor
</p>

[bamCoverage normalization script](deepTools/bamCoverage_scaleFactor_noOffset.slurm)

```bash
bamCoverage \
    -b $INPUT \
    -o "${OUTPUT}_markdups_final_scaleFactornorm.bw" \
    --binSize 10 \
    --scaleFactor $SCALE \
    --extendReads \
    --numberOfProcessors 16
```

---

## 3. Quality control and differential peak analysis

### 3.1 Quality control metrics

The following analyses were performed to assess sequencing quality and sample relationships:

- Principal component analysis (PCA).
- Sample-to-sample distance matrix.
- Fragment length distribution (FLD).
- Differential ATAC-seq peak analysis.

[Complete QC and differential analysis R Markdown](Figures_mitoticEviction_HIRA_Manuscript_05142026.Rmd)

### 3.2 Fragment length distribution normalization

FLD was normalized by dividing the number of fragments at each insertion length by the total number of fragments in the corresponding sample.

The following R code was used to calculate the normalized fragment length distributions:

```r
# Read sample names
samplenames <- read_lines("samplenames.txt")

samplenames <- samplenames[c(1,3,4,2,5,6)]

# Define sample metadata
metaData <- data.frame(
    sample = samplenames,
    Condition = c(
        "Interphase", "Interphase", "Interphase",
        "Mitosis", "Mitosis", "Mitosis"
    ),
    Genotype = rep("WT", length(samplenames)),
    Biorep = c("1", "2", "3", "1", "2", "3")
)

# Read fragment length distributions
samplesList <- list()

for (i in 1:length(samplenames)) {
    samplesList[[i]] <- read.table(
        paste0(samplenames[i], "_allreads_insertdata.txt"),
        skip = 10,
        header = TRUE
    )
}

names(samplesList) <- samplenames

# Ensure all samples contain insertion sizes from 1 to 1000 bp
for (i in 1:length(samplesList)) {

    hist <- data.frame(insert_size = 1:1000)

    samplesList[[i]] <- merge(
        hist,
        samplesList[[i]],
        by = "insert_size",
        all = TRUE
    )

    samplesList[[i]]$All_Reads.fr_count[
        is.na(samplesList[[i]]$All_Reads.fr_count)
    ] <- 0
}

# Normalize fragment counts by total reads per sample
percent_hist <- samplesList

percent_count <- lapply(percent_hist, function(percent_hist) {
    percent_hist$All_Reads.fr_count /
        sum(na.omit(percent_hist$All_Reads.fr_count))
})

for (i in 1:length(percent_hist)) {
    percent_hist[[i]]$percent_count <- percent_count[[i]]
}

# Combine samples into a single dataframe
percent_hist <- do.call(rbind, percent_hist)

percent_hist$sample <- unlist(
    lapply(names(samplesList), rep, 1000)
)

percent_hist$sample <- factor(
    percent_hist$sample,
    levels = names(samplesList)
)

percent_hist <- merge(percent_hist, metaData, by = "sample")
```

### 3.3 DESeq2 differential ATAC-seq analysis

A sample metadata dataframe was generated and used to construct a DESeqDataSet object from the featureCounts matrix.

DESeq2 was used to perform differential accessibility analysis between interphase and mitosis conditions, accounting for biological replicate.

```r
# Generate DESeq2 dataset
dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = IvsM_Counts,
    design = ~ Biorep + Condition,
    colData = metaData
)

# Estimate size factors
dds <- estimateSizeFactors(dds)

# Perform differential analysis
IvsM.dds <- DESeq(IvsM.dds)

IvsM.res <- results(IvsM.dds)

# Identify significantly differentially accessible peaks
IvsM.sigResWald <- IvsM.res[
    IvsM.res$padj < 0.05 &
    abs(IvsM.res$log2FoldChange) > 1.3,
]

IvsM.sigResWald <- IvsM.sigResWald[
    order(IvsM.sigResWald$log2FoldChange, decreasing = TRUE),
]

# Extract significant peak IDs
sigPeak.ID.Wald <- unique(row.names(IvsM.sigResWald))
```

Significantly differentially accessible peaks were defined using an adjusted p-value (padj) below 0.05 and an absolute log2 fold change greater than 1.3, based on the default Wald test in DESeq2.

### 3.4 PCA analysis

PCA was performed using regularized log-transformed (rlog) counts from DESeq2.

The top 500 most variable peaks were used for PCA visualization.

```r
# Regularized log transformation
rlogdds <- rlog(dds)

# PCA using the top 500 most variable peaks
plotPCA(
    rlogdds,
    intgroup = c("Condition")
) +
    theme_classic() +
    ggtitle("Principal Component: top 500 most variable peaks") +
    scale_colour_manual(values = hm_cols$Condition) +
    scale_x_continuous(limits = c(-30, 30)) +
    scale_y_continuous(limits = c(-30, 30))
```

PCA was also performed using all peaks after centering and scaling normalized counts.

```r
# Center and scale normalized counts
scaled_data <- scale(t(counts(dds, normalized = TRUE)))

# Perform PCA
pca_result <- prcomp(scaled_data)

# Plot variance explained by each principal component
plot(
    1:length(pca_result$sdev),
    pca_result$sdev^2 / sum(pca_result$sdev^2),
    type = "b",
    xlab = "Principal Component",
    ylab = "Variance Explained"
)

# Extract PCA coordinates
pca_result_df <- as.data.frame(pca_result$x)

# Add sample metadata
pca_result_df <- cbind(pca_result_df, IvsM.metaData)

# Calculate percentage variance explained
VarianceExplained <- as.integer(
    (pca_result$sdev^2 / sum(pca_result$sdev^2)) * 100
)
```

### 3.5 K-means clustering of differentially accessible peaks

K-means clustering was performed on rlog-normalized counts from significant peaks after row-wise scaling.

Two clusters were generated to distinguish peaks with higher accessibility in interphase versus mitosis.

```r
set.seed(2025)

k <- pheatmap(
    rlog_IvsM.sigMat,
    scale = "row",
    k = 2
)

# Annotate peak cluster assignments
anno.IvsM.sigPeaks_df <- data.frame(
    row.names = names(k$kmeans$cluster),
    Cluster = k$kmeans$cluster
)

# Annotate peaks overlapping centromeric regions
anno.IvsM.sigPeaks_df$Centromere <- ifelse(
    row.names(anno.IvsM.sigPeaks_df) %in%
        IvsM.masterpeaks[
            IvsM.masterpeaks %over% CENPA_OwenSmith_regions
        ]$peak_id,
    "Yes",
    "No"
)
```

Cluster 1 represents mitosis-up peaks, while Cluster 2 represents interphase-up peaks.

---

## 4. Centromeric repeat analysis: FCR-derived 25-mers

### 4.1 Generation of FCR reference 25-mers

FCR monomer sequences from Smith et al. (Genome Research, 2021) were used to generate unique k-mer sequences using Jellyfish.

[Jellyfish k-mer generation script](kmer_analysis/FCR_monomers/jellyfish_count_dump.sh)

K-mer lengths of 5, 10, 15, 20, and 25 bp were generated. A total of 1,284 unique 25-mers were identified.

The following commands illustrate the 25-mer generation procedure:

```bash
conda activate Hide_ATAC

# Count 25-mers
jellyfish count \
    -m 25 \
    -s 10M \
    -t 4 \
    -C \
    -o fcr_25mers.jf \
    GSE153058_FCR_monomers.fa

# Dump k-mer sequences and their occurrence counts
jellyfish dump -c fcr_25mers.jf > fcr_25mers.txt

# Retain only the sequences
cat fcr_25mers.txt | sed 's/ [0-9]//g' \
    > FCR_25mers_seqonly.txt

# Convert sequences to FASTA format
awk '{print ">" NR "\n" $0}' \
    FCR_25mers_seqonly.txt \
    > FCR_25mers_seqonly.fasta
```

### 4.2 Identification of FCR 25-mers in ATAC-seq reads

A custom Python script was used to scan deduplicated FASTQ files for the 1,284 FCR-derived 25-mers using exact pattern matching. Only perfect matches with zero mismatches were considered.

The output consists of TSV files containing the number of FCR-derived k-mers identified in each read.

[Python k-mer matching script](kmer_analysis/count_kmers_in_fastq_verbose/count_kmers_in_fastq_verbose.py)

[Array job for k-mer counting](kmer_analysis/count_kmers_in_fastq_verbose/array_25mer_count.sh)

The Python script was executed using the following arguments:

```bash
python count_kmers_in_fastq_verbose.py \
    -k FCR_25mers_seqonly.fasta \
    -f "$INPUT" \
    -o "$OUT_COUNT" \
    -d "$OUT_DETAIL"
```

Where:

- `-k`: FASTA file containing the FCR-derived 25-mer reference sequences.
- `-f`: Input FASTQ file.
- `-o`: Output TSV file containing the number of k-mers identified per read.
- `-d`: Output file containing detailed k-mer matching information.

### 4.3 Summarization of k-mer frequencies

The number of reads containing different numbers of FCR-derived 25-mers was summarized for each sample.

[ K-mer frequency summarization script](kmer_analysis/count_kmers_in_fastq_verbose/output/calculate_kmer_freq_reads_summary.sh)

The following commands were used to calculate the number of reads associated with each k-mer frequency:

```bash
#!/bin/bash

# Loop over all files ending with _counts.tsv
for f in *_counts.tsv; do

    # Generate output filename
    out="${f%.tsv}_summary.tsv"

    (
        # Print header
        echo -e "kmer_frequencies\tNumber_of_reads"

        # Count reads with each k-mer frequency
        cut -f2 "$f" |
            sort |
            uniq -c |
            sort -nr |
            sort -n -k2 |
            awk '{print $2 "\t" $1}'

    ) > "$out"

done
```

To account for differences in sequencing depth, the percentage of total reads was calculated by dividing the number of reads at each k-mer frequency by the total number of reads in the corresponding FASTQ file.

The resulting distributions were visualized as histograms across 25-mer frequencies.

[K-mer frequency histogram analysis](kmer_analysis/count_kmers_in_fastq_verbose/Figures/kmer_histograms.Rmd)

---
## 5. Standard ATAC-seq Preprocessing with pipeSeq

For comparison, standard ATAC-seq preprocessing was also performed using the `pipeSeq` [workflow](https://github.com/riscalab/pipeSeq) with its default Bowtie2 alignment parameters.

The default alignment configuration uses Bowtie2 in paired-end mode, allowing fragments to be assigned to a single reported genomic alignment rather than explicitly retrieving multiple mapping locations.

The relevant Bowtie2 command is:

```bash
bowtie2 -X 2000 -p 2*{threads} \
    -x {config[genomeRef]} \
    -1 {input.unzip1} \
    -2 {input.unzip2}
```

Unlike the custom multi-mapping workflow, which explicitly allows up to 20 reported alignment locations per read (`-k 20`), the default pipeSeq configuration uses Bowtie2's default reporting behavior. This provides a conventional ATAC-seq preprocessing reference for comparison with the multi-mapping analysis. 

## System Requirements

### Operating System

pipeSeq runs on **64-bit Linux (x86-64)** with Bash and the SLURM workload manager. It is not designed to run natively on macOS or Windows.

The pipeline has been tested on the following system, using the software versions listed below:

| Component | Version |
|:---|:---|
| Linux | Rocky Linux 9.3 (Blue Onyx), kernel `5.14.0-362.8.1.el9_3.x86_64` |
| SLURM | 23.11.4 |

### Software Dependencies

Dependencies are installed through **Conda**, in environments named `fastq2bam` (used by `fastq2bam.sh` and `CUTnTag.sh`) and `ATACseq` (used by `ATACseq.sh`). MACS2 runs in a separate Python 2 environment, `macs2_python2`, defined in `envs/macs2_python2.yaml`.

#### `fastq2bam` — Core alignment, QC, and read processing

Used by `fastq2bam.sh` and `CUTnTag.sh` (core dependencies are also used by `ATACseq.sh`).

| Software | Version | Used for |
|:---|:---|:---|
| Python | 3.7.3 | Workflow and helper scripts |
| Snakemake | 5.5.2 | Workflow management |
| FastQC | 0.11.8 | Read quality control |
| FastQ Screen | 0.13.0 | Contamination screening |
| Bowtie2 | 2.3.4.3 | Alignment |
| SAMtools (HTSlib) | 1.9 (1.9) | BAM processing |
| Picard | 2.20.3 | Sorting, duplicate removal, insert sizes |
| Java | 8 (OpenJDK 8.0.152) | Required by Picard and FastQC |
| BEDTools | 2.28.0 | Blacklist filtering, coverage |
| R | 3.6.0 | Insert size plots (base R only) |
| pigz | 2.4 | Compression |
| NumPy | 1.16.2 | Helper script, TSS enrichment |
| Biopython | 1.73 | Paired-end adapter trimming |
| python-Levenshtein | 0.12.0 | Paired-end adapter trimming |

#### `ATACseq` — Additional ATAC-seq processing and TSS enrichment

Used by `ATACseq.sh` (in addition to the core dependencies above).

| Software | Version | Used for |
|:---|:---|:---|
| deepTools | 3.3.0 | Tn5 offset correction (`alignmentSieve`) |
| UCSC `bedClip`, `bedGraphToBigWig` | 332 | bigWig tracks |
| pysam | 0.15.3 | TSS enrichment |
| Matplotlib | 3.0.3 | TSS enrichment plots |

#### `macs2_python2` — Peak calling and signal tracks

Defined in `envs/macs2_python2.yaml` and used by `ATACseq.sh`.

| Software | Version | Used for |
|:---|:---|:---|
| MACS2 | 2.1.2 (with Python 2.7.16 and NumPy 1.16.4) | Peak calling and signal tracks |

#### `--singleend` — Additional dependencies for single-end data

| Software | Version | Used for |
|:---|:---|:---|
| Trim Galore | 0.6.6 | Adapter trimming |
| Cutadapt | 1.18 | Called by Trim Galore |
