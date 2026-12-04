# Bulk RNA-seq Data and Differential Expression Analysis (DEA)

## What will you learn in this tutorial?

In this tutorial, you will follow the main workflow of Bulk RNA-seq data analysis, from sequencing data to the identification of differentially expressed genes. You will become familiar with the main files and steps involved in the workflow, including FASTQ files and sequencing quality, read alignment/mapping, BAM files, genome annotation using GTF files, generation of gene-level count data, and preparation of a count matrix for downstream analysis. You will then learn why RNA-seq count data need to be normalized and how differential expression analysis (DEA) is performed and interpreted in R. By the end of the tutorial, you should be able to connect each analysis step with its input and output and interpret key DEA results such as log2 fold change, statistical significance, and sample relationships.


## Introduction to Bulk RNA-seq

Bulk RNA sequencing (bulk RNA-seq) is a high-throughput technique used to measure gene expression by sequencing RNA molecules selected by the library-preparation method (for example, poly(A)-selected mRNA or rRNA-depleted total RNA) from a biological sample. Unlike single-cell RNA-seq, which analyzes individual cells, bulk RNA-seq measures the average transcriptomic profile of all cells combined. This makes it powerful for studying tissue-level changes, disease states, treatment effects, and biological pathways.

---

# What are the steps?

**1- RNA Extraction**: Total RNA (or mRNA) is purified from tissue or cells.

**2- Library Preparation**: Depending on the library preparation kit, RNA or cDNA is fragmented, RNA is converted into cDNA, and sequencing adapters and sample barcodes are added.

<img src="../assets/Bulk_seq1.png" alt="Bulk_seq1" width="800">

<a href="../assets/Intro2RNAseq.pdf" target="_blank">**Read the reference, Pages 4-9, for more explanation**</a>

**3- Sequencing**: Prepared libraries are sequenced on a high-throughput platform (e.g., Illumina).

<img src="../assets/Illumina_seq.png" alt="Illumina_seq" width="800">

<a href="../assets/Intro2RNAseq.pdf" target="_blank">**Read the reference, Page 8, for more explanation**</a>

**4- Bioinformatics Analysis**: Reads are quality-checked, trimmed if necessary, aligned to a reference genome, counted per gene, and statistically evaluated for differential expression.

**A typical bioinformatics workflow of differential gene expression analysis** 

<img src="../assets/workflow.png" alt="workflow" width="800">

<a href="../assets/Intro2RNAseq.pdf" target="_blank">**Read the reference, Page 17, for more explanation**</a>
  
---

# Understanding FASTQ Files as First Inputs

**FASTQ** files are text files commonly used to store raw sequencing data produced by next-generation sequencing technologies. Each sequencing read is recorded together with its nucleotide sequence (A, T, C, G, and N for an undetermined base) and a corresponding quality score for each base, indicating how confident the sequencer is in that base call. FASTQ files are usually the starting point for many bioinformatics workflows, such as RNA-seq, whole-genome sequencing, and metagenomics.

A typical FASTQ file starts with lines like these:

```
@SRR6849240.1 1 length=76
CCTAGNTAATTTTTTGTATTTTTAGTCGAGACAGGGTTTCTCCATGTTGGTCAGGCTGGTCTCGAACTCCCGACCT
+SRR6849240.1 1 length=76
AAAAA#EEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEAEEEEEEEEEEE<EAEEEAEAE/<AA
```

Each read is made up of four lines:

| Line | Description                                       | Example                     |
| ---- | ------------------------------------------------- | --------------------------- |
| 1    | **Read ID** (starts with `@`) — unique identifier | `@SRR6849240.1`             |
| 2    | **DNA sequence** — bases A, T, G, C, or N         | `CCTAGNTAATTTTTTGTATTTT...` |
| 3    | **Separator line**, starts with `+`               | `+SRR6849240.1`             |
| 4    | **Quality scores**, one symbol per base           | `AAAAA#EEE/EEEEEEEEEE...`   |


So, this record describes one sequencing read with:

- 76 nucleotides
- 76 corresponding quality characters

The first quality character describes the first base, the second character describes the second base, and so on. The sequence and quality lines must have the same length.

**Quality score line**

The 4th line (AAAAA#EEE/EEEE...) encodes the Phred quality score (Q) for each base, using [ASCII symbols](https://www.ascii-code.com/).

Each character corresponds to a numeric quality value. For Phred+33 encoding:

**Q = ASCII decimal value − 33**

In other words, the Phred quality score (Q) expresses the estimated probability that a base was called incorrectly:

**Q = −10 × log10(P(error))**

To calculate the error probability from a Phred score, use the inverse formula:

**P(error) = 10^(-Q/10)**

To express this probability as a percentage, multiply it by 100. The estimated base-call accuracy (%) is `100 × (1 − P(error))`.

| Q score | Base call accuracy | Error probability | ASCII character (Illumina 1.8+) |
| ------- | ------------------ | ----------------- | ------------------------------- |
| 10      | 90%                | 1 in 10           | `+`                             |
| 20      | 99%                | 1 in 100          | `5`                             |
| 30      | 99.9%              | 1 in 1,000        | `?`                             |
| 40      | 99.99%             | 1 in 10,000       | `I`                             |


So, the higher the score → the more reliable that base call.

Modern Illumina FASTQ files typically use Phred+33 encoding, meaning the ASCII decimal value of the character minus 33 gives you the numeric quality score. Older FASTQ files may use different encodings; in this tutorial, assume Phred+33.

**Let’s decode a few examples**

| Character | ASCII code | Q score | Base call accuracy                         |
| --------- | ---------- | ------- | ------------------------------------------ |
| **C**     | 67         | 34      | 99.96% correct (1 error in ~2500 bases)    |
| **F**     | 70         | 37      | 99.98% correct (1 error in ~5000 bases)    |
| **H**     | 72         | 39      | 99.99% correct (1 error in ~8000 bases)    |
| **J**     | 74         | 41      | 99.992% correct (1 error in ~12,600 bases) |
| **E**     | 69         | 36      | 99.97% correct                             |
| **D**     | 68         | 35      | 99.97% correct                             |


| Character | ASCII | Q score | Accuracy |
| --------- | ----- | ------- | -------- |
| `A`       | 65    | 32      | 99.94%   |
| `E`       | 69    | 36      | 99.97%   |
| `#`       | 35    | 2       | 37%      |
| `/`       | 47    | 14      | 96%      |
| `<`       | 60    | 27      | 99.8%    |

**Worked example — from a quality character to error probability**

For the character `/`, the ASCII decimal value is 47.

```text
Q = 47 − 33 = 14
P(error) = 10^(-14/10) ≈ 0.0398
Error probability ≈ 3.98%
Base-call accuracy ≈ 96.02%
```

In R, you can calculate the probability using `10^(-14/10)`. When comparing bases within a read, the lowest Phred score corresponds to the highest estimated error probability.

**Quick rule of thumb**

| Q Score | Meaning    | Interpretation          |
| ------- | ---------- | ----------------------- |
| Q ≥ 30  | Excellent  | Keep                    |
| 20–29   | Acceptable | Keep, but monitor       |
| 10–19   | Poor       | Trim / filter           |
| <10     | Very low quality | Elevated risk of a base-call error |

These are illustrative guidelines, not universal trimming rules. Quality-control tools such as FastQC summarize read quality; trimming or filtering decisions depend on the quality profile and the downstream analysis.



## Mapping vs Aligning RNA-seq Reads

Before measuring gene expression from RNA-seq data, we must determine where each sequencing read originated in the genome. This process is often called mapping or alignment. Mapping refers to finding the approximate genomic region a read comes from, while alignment describes the precise, base-by-base match between the read and the genome, including mismatches, gaps, or splice junctions. In RNA-seq, both are essential because transcripts contain exons separated by introns, so many reads span exon–exon boundaries and require a splice-aware aligner.

Several tools exist for aligning next-generation sequencing reads, such as **BWA**, **Bowtie2**, **HISAT2**, and **STAR**. However, not all of them are suitable for RNA-seq. Tools like **BWA** or **Bowtie2** are widely used for DNA-seq but are not splice-aware genome aligners. **HISAT2** and **STAR** are both splice-aware. **STAR** is widely used for bulk RNA-seq because it is fast and specifically designed to detect splice junctions. 

**STAR** uses two main reference genome files before mapping RNA-seq reads:

- **FASTA** file (.fa or .fasta): contains the reference genome DNA sequence.
- **GTF** file (.gtf): contains the genome annotation, including the coordinates of genes, exons and transcripts; known splice junctions can be inferred from exon coordinates.

In this annotation-guided workflow, STAR uses the FASTA and GTF files to build a **genome index**. The genome FASTA provides the reference sequence; the GTF provides annotation and is not itself a sequence file. It then maps the sequencing reads from FASTQ files to this indexed reference genome. The **GTF** annotation helps **STAR** recognize known exon boundaries and splice junctions, which is especially important for RNA-seq read alignment.

<img src="../assets/Alaigning_1.png" alt="Aligning to the transcriptome vs Genome" width="800">

**STAR** can produce **BAM** files containing sequencing reads and their alignment records. **BAM** (Binary Alignment/Map) is the compressed binary representation of the human-readable **SAM** (Sequence Alignment/Map) format. BAM files store information such as read identifiers, genomic coordinates, mapping quality, alignment operations, read sequences, base quality scores and optional tags. Depending on the output settings, they may also include unmapped reads.

**Example interpretation of an alignment record from a BAM file (shown in SAM format)**

A BAM file is binary, so we use a tool such as `samtools view` to inspect its alignment records as text. The following teaching example abbreviates the sequence and quality fields with `...`; a complete SAM record contains the full fields and is tab-separated.

```text
SRR6849240.5225765   0   1   14518   0   76M   *   0   0   CCCCGC...GTCA   AAAAAE...E/E/   NH:i:8  HI:i:1  AS:i:74  nM:i:0
```

**SRR6849240.5225765** → Read name

**0** → FLAG = mapped, primary, forward-strand alignment; no paired-end flags are set

**1** → Chromosome 1

**14518** → Alignment start position on chr1

**0** (MAPQ) → Low confidence in the mapping location. In this example, the `NH:i:8` tag shows that the read maps to multiple locations. MAPQ is not the same as the base-call Phred score.

**76M** → CIGAR: 76 aligned positions; `M` can represent either a matching or a mismatching base. The CIGAR operation alone does not establish a perfect match. In a splice-aware alignment, `N` can represent a skipped reference region such as an intron.

**SEQ** → Read sequence (76 bp)

**QUAL** → Base quality scores (ASCII encoded)

**NH:i:8** → This read aligns to 8 different genomic locations (multi-mapped)

**HI:i:1** → Hit index 1 among the reported alignments. The FLAG, rather than the hit index alone, identifies whether this is a primary alignment.

**AS:i:74** → Alignment score = 74, calculated using the aligner’s scoring scheme. Its interpretation depends on that scheme and the read length.

**nM:i:0** → STAR reports zero mismatches. Together with `76M`, this indicates no mismatches in the shown aligned region; it does not imply that the mapping location is unique.

For further reading: [SAM/BAM format specification](https://github.com/samtools/hts-specs/blob/master/SAMv1.tex) and [SAM optional tags](https://github.com/samtools/hts-specs/blob/master/SAMtags.tex).
 
---- 

## Quantifying Gene Expression by featureCounts

featureCounts quantifies gene expression by assigning aligned RNA-seq reads (or fragments in paired-end counting mode) to annotated genomic features. For gene-level counting, it typically groups annotated exons by gene ID. It uses the aligned BAM files together with a GTF annotation file and produces raw gene-level counts, which can then be combined into a gene count matrix for downstream differential expression analysis. The GTF is needed to identify which annotated gene or exon overlaps each aligned read or fragment. The BAM and GTF must refer to the same genome assembly.

In the resulting count matrix, **rows represent genes, columns represent samples**, and each cell contains the raw count assigned to that gene in that sample. Additional annotation columns may be present in the original featureCounts output.
Although featureCounts is one of the fastest and most widely used tools for counting reads that overlap annotated genes, several other methods exist depending on the analysis needs.

| Tool                            | Type                                           | Input                  | Speed                  | Outputs                      | Strengths                                                                | Limitations                                  |
| ------------------------------- | ---------------------------------------------- | ---------------------- | ---------------------- | ---------------------------- | ------------------------------------------------------------------------ | -------------------------------------------- |
| **featureCounts** (Subread)     | Aligned read counter                           | BAM                    |   **Very fast**        | Raw gene counts              | Highly efficient; widely used; supports strandedness & exon-level counting | Requires aligned reads (BAM)                 |
| **HTSeq-count**                 | Aligned read counter                           | BAM                    |   **Slow**             | Raw gene counts              | Very configurable; simple counting logic                                 | Slow on large datasets; single-threaded      |
| **STAR --quantMode GeneCounts** | Built-in aligner counter                       | BAM (during alignment) |   Fast (no extra step) | 3 count types per gene       | Convenient; no extra tools needed                                        | Less flexible; limited annotation handling   |
| **RSEM**                        | Probabilistic gene & transcript quantification | FASTQ/BAM              |   Moderate             | TPM, FPKM, counts            | Models isoforms; widely used in publications                             | More computationally expensive; more complex |
| **Kallisto**                    | Alignment-free transcript quantification       | FASTQ                  |   **Very fast**        | Transcript-level TPM, counts | Lightweight; excellent speed & accuracy                                  | Can use tximport to summarize transcript-level estimates for gene-level DEA   |
| **Salmon**                      | Alignment-free / quasi-mapping quantification  | FASTQ                  |   **Very fast**        | Transcript-level TPM, counts | Bias correction; modern, accurate                                        | Can use tximport to import transcript-level estimates for DEA               |


# Bulk RNA-seq Differential Expression and Pathway Enrichment Analysis in R/RStudio

# Differential Expression Analysis and Enrichment Analysis

Once we have a clean gene-level count matrix, the next step is **differential expression analysis**, also called **DEA**.

DEA tests which genes show statistically significant changes in expression between conditions, for example:

```text
MS vs Control
```

The count-based workflows introduced here start from **raw counts**, account for library differences and variability between biological replicates, and perform statistical testing. DESeq2 and edgeR model counts directly; limma-voom transforms counts to logCPM and estimates precision weights before fitting linear models.

The most widely used tools in bulk RNA-seq are:

- DESeq2
- edgeR
- limma-voom

They all aim to answer the same question:

> Which genes are differentially expressed?

However, they differ in how they normalize counts, model variance, and handle different experimental designs.

A key point is that **biological replicates are essential** for reliable statistics.  
Technical sequencing replicates of the same biological sample (for example, sequencing the same library across multiple lanes) are usually combined rather than treated as independent biological samples.

---

# Common DEA Tools and When to Use Them

| Tool | Input | Normalization method | Pros | Cons | Best for |
|---|---|---|---|---|---|
| **DESeq2** | Raw counts | Median-of-ratios size factors | Robust, intuitive, excellent for typical RNA-seq designs, built-in fold-change shrinkage, strong documentation | Slower on very large datasets | Small to moderate sample sizes, simple or moderately complex designs |
| **edgeR** | Raw counts | TMM normalization | Flexible, handles complex designs, GLMs, low replicate numbers, strong dispersion modeling | More technical syntax; sensitive to filtering choices | Few replicates or complex designs with batch, interaction, or paired samples |
| **limma-voom** | Raw counts converted to logCPM with precision weights | Library-size scaling plus voom mean-variance modeling | Very fast, powerful for larger sample sizes and multi-factor designs | Less ideal for very low replicate numbers | Larger studies and multi-factor designs |

---

## Question

Imagine you have **10 biological replicates per condition**, collected at **two different time points**, and there are confounding variables across replicates, such as donor effects or batch differences.

Which DEA tool would be most appropriate: **DESeq2**, **edgeR**, or **limma-voom**, and why?

A good answer would be:

> **limma-voom** or **DESeq2** could both be appropriate, but **limma-voom** is especially attractive for larger multi-factor designs because it is fast and works well with linear models, covariates, batches, donor effects, and time points. DESeq2 can also model covariates and is very robust, especially for moderate sample sizes. edgeR is also valid but is often especially useful when replicate numbers are low or when flexible GLM-based modeling is needed.

---

# Common RNA-seq Normalization Methods

RNA-seq samples usually have different sequencing depths.  
For example, one sample may have 20 million reads while another has 35 million reads.

Normalization adjusts for these differences so that expression values can be compared fairly across samples.

For example, if one sample has twice the sequencing depth of another, a gene may have approximately twice as many raw counts even if its relative expression has not changed. Raw count differences alone are therefore not sufficient evidence of differential expression.

Different RNA-seq tools use different normalization strategies.

---

## 1. CPM Normalization

**CPM** means **counts per million**.

It adjusts each sample based on its total library size.

The formula is:

```text
CPM = raw count / library size × 1,000,000
```

Example:

```text
Gene count = 500
Total sample counts = 10,000,000

CPM = 500 / 10,000,000 × 1,000,000
CPM = 50
```

This means the gene has 50 counts per million assigned reads (or fragments, depending on the counting mode).

Here, library size means the total assigned counts in the count matrix for that sample. In simplified examples, total mapped reads may be used as the denominator, but mapped reads and assigned gene counts are not necessarily identical. Use the same definition consistently.

**Example — why raw counts can be misleading:**

| Sample | Gene count | Library size | CPM |
|---|---:|---:|---:|
| Sample A | 500 | 10,000,000 | 50 |
| Sample B | 1,000 | 20,000,000 | 50 |

Although the raw gene count is twice as high in Sample B, the CPM is the same. This simple example illustrates why sequencing depth must be considered before comparing expression. CPM alone, however, cannot establish whether a gene is differentially expressed; a statistical analysis of biological replicates is needed.

CPM is useful for:

- basic expression comparison
- exploratory plots
- filtering low-expression genes
- visualization

However, CPM alone does not fully correct for **composition bias**.

Composition bias happens when a few highly expressed genes take up a large fraction of reads in one sample.  
This can make the remaining genes look artificially lower, even if they did not biologically change.

In edgeR, CPM values can be calculated using the following example, assuming `dge` is a `DGEList` object already created from raw counts. These edgeR snippets illustrate the method; the main practical workflow below uses DESeq2. If TMM factors have been calculated, `cpm(dge)` uses effective library sizes by default.

```r
cpm_values <- cpm(dge)
```

Log-transformed CPM is often used for visualization:

```r
log_cpm_values <- cpm(dge, log = TRUE)
```

---

## 2. TMM Normalization

**TMM** means **Trimmed Mean of M values**.

TMM is used by **edgeR**.

TMM corrects for:

- different sequencing depths
- RNA composition bias between samples

For example, imagine two samples have similar total read numbers, but in one sample a small number of genes are extremely highly expressed.  
Those genes consume a large proportion of the sequencing reads.  
As a result, other genes may appear lower in that sample even when they did not truly decrease.

TMM addresses this by comparing each sample to a reference sample and estimating a normalization factor. Effective library size is calculated as the original library size multiplied by its TMM normalization factor.

The method works by:

1. Comparing gene expression ratios between samples
2. Removing genes with extreme expression differences
3. Removing genes with very high or very low expression
4. Calculating a weighted trimmed mean of the remaining log-ratios
5. Converting the trimmed log-ratio estimate to a scaling factor (on the original scale)

In edgeR:

```r
dge <- calcNormFactors(dge, method = "TMM")
```

After TMM normalization, edgeR stores normalization factors in:

```r
dge$samples
```

TMM is especially useful when:

- RNA composition differs between samples
- there are strong expression differences
- only a subset of genes is highly expressed
- edgeR or limma-voom workflows are used

---

## 3. Median-of-Ratios Size Factor Normalization

**Median-of-ratios normalization** is used by **DESeq2**.

DESeq2 does not simply divide by total library size.  
Instead, it estimates a **size factor** for each sample.

The goal is to correct for sequencing depth while reducing the influence of highly expressed genes.

---

### Step 1: Create a Reference for Each Gene

For each gene, DESeq2 calculates the **geometric mean** of its counts across all samples. Under the default median-of-ratios method, genes with a geometric mean of zero are not used in size-factor estimation.

Example:

```text
Gene A counts = 10, 20, 5

Geometric mean = cube root of 10 × 20 × 5
Geometric mean ≈ 10
```

This gives a typical reference value for each gene.

---

### Step 2: Calculate Ratios

For each sample, DESeq2 divides each gene count by the gene’s geometric mean.

```text
ratio = gene count in sample / geometric mean of that gene
```

Example for one sample:

```text
Gene A = 10  → ratio = 10 / 10 = 1
Gene B = 100 → ratio = 100 / 50 = 2
Gene C = 5   → ratio = 5 / 10 = 0.5
```

---

### Step 3: Take the Median Ratio

DESeq2 takes the median of all ratios in each sample.

Example:

```text
ratios = 1, 2, 0.5
sorted ratios = 0.5, 1, 2
median = 1
```

This median becomes the **size factor**.

```text
size factor > 1 → counts are scaled down relative to the reference
size factor < 1 → counts are scaled up relative to the reference
```

---

### Step 4: Normalize the Counts

Finally:

```text
normalized count = raw count / size factor
```

Example:

```text
Raw count = 200
Size factor = 2

Normalized count = 200 / 2 = 100
```

This method works well when most genes are unchanged or when increases and decreases are sufficiently balanced. Strong global shifts in RNA abundance may require additional experimental controls or alternative normalization strategies.  
Because it uses the median instead of the total count, it is less affected by a few extremely highly expressed genes.

In DESeq2, once the object `dds` has been created and size factors have been estimated (see Sections 9–12), size factors can be viewed using:

```r
sizeFactors(dds)
```

Normalized counts can be extracted using:

```r
normalized_counts <- counts(dds, normalized = TRUE)
```

---

# Comparison of CPM, TMM, and Median-of-Ratios

| Method | Used by | Main idea | Best used for |
|---|---|---|---|
| **CPM** | edgeR, general RNA-seq workflows | Divides counts by total library size and scales to one million | Simple expression comparison, filtering, exploratory plots |
| **TMM** | edgeR, limma-voom | Corrects library size and composition bias using trimmed log-ratios | Differential expression workflows with edgeR or limma-voom |
| **Median-of-ratios size factors** | DESeq2 | Uses median gene-level ratios to estimate sample-specific size factors | Differential expression workflows with DESeq2 |


**Does normalization make all samples contain the same number of reads?**

No. Normalization does not change the original sequencing data or force all samples to have exactly the same number of reads. Instead, it adjusts for differences in sequencing depth and, depending on the method, RNA composition, allowing gene expression to be compared more fairly across samples.

CPM expresses counts on a common per-million scale, whereas DESeq2 and TMM estimate sample-specific normalization factors. With DESeq2 or TMM, normalized count totals do not necessarily have to be identical. None of these methods physically changes the original number of sequenced reads.

---

## Important Note

For differential expression testing:

- **DESeq2 expects raw counts**
- **edgeR expects raw counts**
- **limma-voom expects raw counts**

Do not input already normalized CPM values into DESeq2 or edgeR for DEA testing.

Normalization is estimated and incorporated by the analysis workflow (for example, `DESeq()` estimates size factors, and edgeR uses normalization factors in its model). Do not supply VST-transformed values, percentages, or manually normalized CPM values as raw counts to DESeq2.

---

# Mini Diagram of DESeq2 DEA

```text
Raw counts
    │
    ▼
Normalization using size factors
    │
    ▼
Dispersion estimation
    │
    ▼
Model fitting
    │
    ▼
Statistical test
    │
    ▼
Multiple-testing correction
    │
    ▼
Meets the chosen statistical and effect-size criteria?
    ├── Yes → Selected DEG
    └── No  → Not selected under these criteria
```

---

# 1. Install Required Packages

Open RStudio and create a new R script for the steps below. At each step, copy the provided R code into your script and run it section by section. After running each part, observe what changes in the RStudio environment, including any new objects that appear in the Environment pane, messages or results shown in the Console, and plots generated in the Plots pane. Try to understand what each block of code is doing and how its output contributes to the next step of the analysis.

You only need to install packages **once**.

After installation, you only need to load them using `library()`.

Repeatedly reinstalling packages is unnecessary and may cause problems.

```r
# ============================================================
# Install CRAN packages only if missing
# ============================================================

cran_packages <- c(
  "tidyverse",
  "readr",
  "dplyr",
  "ggplot2",
  "ggrepel",
  "pheatmap",
  "RColorBrewer",
  "tibble",
  "enrichR"
)

for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}


# ============================================================
# Install Bioconductor packages only if missing
# ============================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_packages <- c(
  "DESeq2",
  "edgeR",
  "limma",
  "biomaRt",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "clusterProfiler",
  "enrichplot",
  "msigdbr",
  "pathview",
  "KEGGREST"
)

for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}
```

---

# 2. Load Packages

```r
# ============================================================
# Load libraries
# ============================================================

library(tidyverse)
library(readr)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(tibble)

library(DESeq2)
library(edgeR)
library(limma)
library(biomaRt)
library(AnnotationDbi)
library(org.Hs.eg.db)

library(clusterProfiler)
library(enrichplot)
library(msigdbr)
library(enrichR)
library(pathview)
library(KEGGREST)
library(pheatmap)
library(RColorBrewer)
```

---

# 3. Define File Paths

## Download the input count matrix

Before starting the analysis, download the **featureCounts gene-level count matrix** using the link below:

[Download `featureCounts_counts_matrix.tsv`](https://github.com/Samaneh-Tousi/Bioinfo_course_2627/blob/main/assets/featureCounts_counts_matrix.tsv)

On the GitHub page, click the **Download raw file** icon at the top right to save the file to your computer. Save it in a location that you can easily find when you import it into RStudio.

The file you need is:


**featureCounts_counts_matrix.tsv**


```r
# ============================================================
# Define local paths
# ============================================================

assets_dir <- "your preferred path on your local computer"

counts_path <- file.path(assets_dir, "featureCounts_counts_matrix.tsv")

out_dir <- file.path(assets_dir, "bulkRNAseq_results")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

counts_path
out_dir
```

---

# 4. Import the Count Matrix

```r
# ============================================================
# Import featureCounts count matrix
# ============================================================

counts_raw <- read_tsv(counts_path)

head(counts_raw)
dim(counts_raw)
colnames(counts_raw)
```

---

## 5. Prepare the Count Matrix

For differential expression analysis, we need a count matrix in which:

- **rows = genes**
- **columns = samples**
- **values = raw read counts**

In the imported table, the first column (`gene`) contains the Ensembl gene IDs. We will use these gene IDs as the row names and keep only the sample count columns in the matrix.

```r
# ============================================================
# Prepare count matrix
# ============================================================

# Save the gene IDs
gene_ids <- counts_raw$gene

# Remove the gene column and keep only the sample counts
cts <- counts_raw %>%
  dplyr::select(-gene) %>%
  as.data.frame()

# Use the gene IDs as row names
rownames(cts) <- gene_ids

# Convert the count table to a matrix
cts <- as.matrix(cts)

# Check the prepared count matrix
head(cts)
dim(cts)
colSums(cts)
```
---

## 6. Verify and Reorder the Samples

Before creating the DESeq2 dataset, we need to make sure that the samples in our count matrix are in the correct order.

This is important because, in the next step, we will create a **sample metadata table** that tells DESeq2 which samples belong to the **MS group** and which belong to the **Control group**.

The order of the columns in the count matrix must match the order of the samples in the metadata table.

For this dataset (`GSE111972`), we are using six white-matter microglia samples:

```text
SRR6849240, SRR6849241, SRR6849242 = MS

SRR6849255, SRR6849256, SRR6849257 = Control
```

You can verify the sample identities on the GEO page by checking the sample names.

For example, the GEO sample list contains:

```text
Sample_MS_WM_1
Sample_MS_WM_10
Sample_MS_WM_11

Sample_CON_WM_1
Sample_CON_WM_10
Sample_CON_WM_11
```

This confirms which samples belong to the **MS** and **Control** groups.

Now define the sample order that we want to use:

```r
# ============================================================
# Verify and reorder samples
# ============================================================

expected_samples <- c(
  "SRR6849240", "SRR6849241", "SRR6849242",
  "SRR6849255", "SRR6849256", "SRR6849257"
)

# Check the current sample order
colnames(cts)

# Reorder the count matrix
cts <- cts[, expected_samples]

# Check the final sample order
colnames(cts)
```

After running the final command:

```r
colnames(cts)
```

you should see the samples in this order:

```text
"SRR6849240" "SRR6849241" "SRR6849242"
"SRR6849255" "SRR6849256" "SRR6849257"
```

The first three columns are the **MS samples**, followed by the three **Control samples**.

### Why is the order important?

DESeq2 uses:

- the **columns of the count matrix** for the samples
- the **rows of the metadata table** for the sample information

These must correspond to each other in exactly the same order.

For example:

```text
Count matrix column 1  -> SRR6849240
Metadata row 1         -> SRR6849240
```

If the order does not match, DESeq2 could assign the wrong experimental condition to a sample. This would lead to incorrect differential expression results.

> **Important:** Always verify the sample identities and sample order before starting the differential expression analysis.

---

## 7. Create the Sample Metadata

Now that the samples are in the correct order, we need to tell DESeq2 which samples belong to the **MS group** and which belong to the **Control group**.

This information is stored in a **metadata table**.

Each row represents one sample and contains information about its experimental condition.

```r
# ============================================================
# Create sample metadata
# ============================================================

coldata <- data.frame(
  sample = colnames(cts),
  condition = c(
    "MS", "MS", "MS",
    "Control", "Control", "Control"
  )
)

# Use the sample IDs as row names
rownames(coldata) <- coldata$sample

# Check the metadata table
coldata
```

You should obtain a table similar to:

```text
               sample      condition
SRR6849240     SRR6849240  MS
SRR6849241     SRR6849241  MS
SRR6849242     SRR6849242  MS
SRR6849255     SRR6849255  Control
SRR6849256     SRR6849256  Control
SRR6849257     SRR6849257  Control
```

### Set the reference group

For differential expression analysis, DESeq2 needs to know which group should be used as the **reference**.

Here, we want to compare:

```text
MS vs Control
```

Therefore, we set **Control** as the reference level:

```r
coldata$condition <- factor(
  coldata$condition,
  levels = c("Control", "MS")
)

coldata
```
> **Reference level:** In R, the first level of a factor is used as the reference by default. By setting `levels = c("Control", "MS")`, **Control** becomes the reference group, so DESeq2 will estimate expression changes for **MS compared with Control**.

With this setup:

- a **positive log2 fold change** means higher expression in **MS**
- a **negative log2 fold change** means lower expression in **MS** compared with Control

### Check that the metadata matches the count matrix

The sample order in the metadata must match the sample order in the count matrix.

Run:

```r
all(colnames(cts) == rownames(coldata))
```

You should obtain:

```text
TRUE
```

This confirms that each column of the count matrix corresponds to the correct row in the metadata table.

> **Important:** DESeq2 assumes that the columns of the count matrix and the rows of the metadata describe the same samples in the same order.

---

## 8. Check Library Sizes

Before starting differential expression analysis, it is useful to compare the total number of gene-assigned reads across the samples.

Here, the **library size** is calculated as the sum of all raw gene counts in each sample:

```r
colSums(cts)
```

Samples do not need to have exactly the same library size. However, a sample with a very low or unusually high number of counts compared with the others may need further investigation.

```r
# ============================================================
# Library size quality control
# ============================================================

library_sizes <- data.frame(
  sample = colnames(cts),
  library_size = colSums(cts),
  condition = coldata$condition
)

p_library <- ggplot(
  library_sizes,
  aes(x = sample, y = library_size, fill = condition)
) +
  geom_col() +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(
    title = "Library size per sample",
    x = "Sample",
    y = "Total gene-assigned counts"
  )

p_library
```

### What should you look for?

The height of each bar represents the total number of reads assigned to genes in that sample.

Compare the six samples and ask:

- Are the library sizes reasonably similar?
- Does one sample have much fewer counts than the others?
- Are there any samples that look unusual?

> **Important:** Different library sizes are normal in RNA-seq experiments. Do **not** manually divide or modify the raw counts at this stage. DESeq2 will perform normalization later in the analysis.

### Save the plot

```r
ggsave(
  file.path(assets_dir, "bulkRNAseq_library_sizes.png"),
  p_library,
  width = 7,
  height = 5,
  dpi = 300
)
```

The plot will be saved as:

```text
bulkRNAseq_library_sizes.png
```

![Library size per sample](../assets/Library_size_per_sample.png)
---

## 9. Create the DESeq2 Dataset

Now we have the two main inputs required by DESeq2:

- `cts` = the **raw gene count matrix**
- `coldata` = the **sample metadata**

We can combine them into a **DESeq2 dataset**.

```r
# ============================================================
# Create DESeq2 dataset
# ============================================================

dds <- DESeqDataSetFromMatrix(
  countData = cts,
  colData = coldata,
  design = ~ condition
)

dds
```

### What is happening here?

The function `DESeqDataSetFromMatrix()` creates a DESeq2 object containing the count data, sample information, and experimental design.

The three main arguments are:

- `countData = cts` → the **raw gene counts**
- `colData = coldata` → the **sample metadata**
- `design = ~ condition` → tells DESeq2 that we want to study differences related to the experimental **condition**

Because we previously set **Control** as the reference level, the analysis will evaluate expression changes in **MS compared with Control**.

**Important:** DESeq2 expects **raw, unnormalized counts** as input. Do not manually normalize the count matrix before creating the DESeq2 dataset.

You can check the dimensions of the new DESeq2 object:

```r
dim(dds)
```

For this dataset, you should obtain:

```text
78691     6
```

This represents **78,691 genes** across **6 samples**.

At this point, we have created the DESeq2 dataset, but the differential expression analysis has **not yet been run**. This will be done in the next step.


---

## 10. Filter Low-Count Genes

RNA-seq datasets often contain many genes with very low counts or no counts at all.

These genes provide little information for differential expression analysis. Removing them can reduce the size of the dataset, speed up the analysis, and improve downstream visualizations.

For this dataset, each experimental group contains **3 samples**:

```text
3 MS samples
3 Control samples
```

We will keep genes that have at least **10 counts in at least 3 samples**.

```r
# ============================================================
# Filter low-count genes
# ============================================================

# Number of genes before filtering
nrow(dds)

# Keep genes with at least 10 counts in at least 3 samples
keep <- rowSums(counts(dds) >= 10) >= 3

dds <- dds[keep, ]

# Number of genes after filtering
nrow(dds)
```

### What is happening here?

The expression:

```r
counts(dds) >= 10
```

checks whether each gene has at least 10 counts in each sample.

Then:

```r
rowSums(counts(dds) >= 10) >= 3
```

keeps genes that meet this condition in at least **3 samples**.

Compare the number of genes before and after filtering using:

```r
nrow(dds)
```

You should see that the number of genes decreases after filtering.

**Important:** This step removes genes with very little expression information. It does **not** normalize the counts. DESeq2 normalization will be performed in the next steps.


---

## 11. Run DESeq2

Now we can run the differential expression analysis.

```r
# ============================================================
# Run DESeq2
# ============================================================

dds <- DESeq(dds)

dds
```

### What is happening here?

The `DESeq()` function performs the main statistical steps of the analysis:

1. **Normalization** – estimates size factors to account for differences in library size between samples.
2. **Dispersion estimation** – estimates how much gene counts vary between biological samples.
3. **Model fitting and statistical testing** – fits a negative binomial model and tests for expression differences between **MS and Control**.

**Important:** DESeq2 performs the normalization internally. The original raw counts are not manually replaced or transformed before running `DESeq()`.

After this step, the `dds` object contains the information needed to extract the differential expression results.


---

## 12. Inspect DESeq2 Size Factors

During the previous `DESeq()` step, DESeq2 estimated a **size factor** for each sample to account for differences in sequencing depth and library composition.

You can inspect these values using:

```r
# ============================================================
# Inspect DESeq2 size factors
# ============================================================

sizeFactors(dds)
```

Each sample has one size factor.

DESeq2 uses these values to bring the samples onto a comparable scale. In simplified terms:

```text
normalized count = raw count / size factor
```

Therefore:

- a size factor **greater than 1** means the sample counts are scaled down
- a size factor **less than 1** means the sample counts are scaled up

> **Important:** The size factor is a relative normalization factor. It is not simply the ratio of total mapped reads between samples.

The original raw counts remain stored in the `dds` object. If you want to inspect the normalized counts, use:

```r
counts(dds, normalized = TRUE)
```

These normalized counts are useful for inspecting and comparing expression values across samples.

---

## 13. Inspect the Dispersion Estimates

DESeq2 estimates how much the expression of each gene varies between biological samples. This variability is described by the **dispersion**.

The dispersion plot helps us inspect these estimates and the overall relationship between gene expression level and variability.

```r
# ============================================================
# Dispersion plot
# ============================================================

plotDispEsts(dds)
```

### Save the plot

```r
png(
  file.path(assets_dir, "Disp_plot.png"),
  width = 800,
  height = 600
)

plotDispEsts(dds)

dev.off()
```

<p align="center">
  <img src="../assets/Disp_plot.png" alt="Dispersion plot" width="800">
</p>

### How to interpret the plot

The dispersion plot shows:

- **Black dots** = gene-wise dispersion estimates calculated for individual genes
- **Red curve** = the fitted relationship between mean expression and dispersion
- **Blue circles** = the final dispersion estimates used by DESeq2 for statistical testing

DESeq2 uses information from all genes to estimate the general dispersion trend. Noisy gene-wise estimates can then be **shrunk toward this fitted trend**, giving more stable estimates of biological variability.

Genes with low mean counts often have less precise dispersion estimates, while genes with higher counts generally provide more information for estimating variability.

Some genes may behave as dispersion outliers. Their estimates may not be shrunk toward the fitted trend.

> **Why is this useful?**  
> Reliable dispersion estimates are important because DESeq2 uses them when testing whether the expression difference between **MS and Control** is larger than expected from normal biological variability.


---

## 14. Inspect the MA Plot

An **MA plot** provides an overview of the differential expression results by comparing the average expression of each gene with its log2 fold change.

```r
# ============================================================
# MA plot
# ============================================================

DESeq2::plotMA(
  dds,
  alpha = 0.05,
  ylim = c(-10, 10),
  main = "DESeq2 MA plot: MS vs Control"
)
```

### Save the plot

```r
png(
  file.path(assets_dir, "MAplot.png"),
  width = 800,
  height = 600
)

DESeq2::plotMA(
  dds,
  alpha = 0.05,
  ylim = c(-10, 10),
  main = "DESeq2 MA plot: MS vs Control"
)

dev.off()
```

<p align="center">
  <img src="../assets/MAplot.png" alt="MA plot" width="800">
</p>

### How to interpret the MA plot

Each point represents one gene.

- **x-axis** = mean normalized expression of the gene across all samples
- **y-axis** = log2 fold change for **MS compared with Control**
- **Grey points** = genes with `padj >= 0.05` or without a significant adjusted p-value
- **Blue points** = genes with `padj < 0.05`

Because **Control** was set as the reference group:

- **positive log2FC** = higher expression in MS
- **negative log2FC** = lower expression in MS compared with Control

Genes with lower counts often show a wider spread in log2 fold changes because their fold-change estimates are less precise. Genes with higher counts generally have more stable estimates.

If a gene has a log2 fold change outside the displayed range (`-10` to `10`), it is shown as a triangle at the top or bottom of the plot.

**Important:** The blue color here is based only on the adjusted p-value threshold (`padj < 0.05`). It does **not** apply a log2 fold-change cutoff. We will apply both statistical significance and fold-change criteria later when selecting differentially expressed genes.

---

## 15. VST Transformation and PCA Plot

Raw RNA-seq counts have a strong relationship between their mean and variance. Before using the data for exploratory analyses such as PCA, we apply a **variance-stabilizing transformation (VST)**.

VST makes the variability of gene-expression values more comparable across the range of expression levels and is useful for visualization and sample-level quality assessment.

```r
# ============================================================
# VST transformation and PCA
# ============================================================

vsd <- vst(dds, blind = TRUE)

p_pca <- plotPCA(vsd, intgroup = "condition") +
  theme_minimal(base_size = 12) +
  labs(title = "PCA plot of variance-stabilized expression")

p_pca
```

### Save the plot

```r
ggsave(
  file.path(assets_dir, "PCAplot.png"),
  p_pca,
  width = 7,
  height = 5,
  dpi = 300
)
```

<p align="center">
  <img src="../assets/PCAplot.png" alt="PCA plot" width="800">
</p>

### How to interpret the PCA plot

A **Principal Component Analysis (PCA)** plot summarizes the major patterns of variation between samples based on their gene-expression profiles.

By default, `plotPCA()` uses the **500 genes with the highest variance** across the samples.

Each point represents one sample.

- Samples that are **close together** have relatively similar expression profiles.
- Samples that are **far apart** have more different expression profiles.
- The percentages shown on the PC1 and PC2 axes indicate how much of the total variation is explained by each principal component.

Look at whether samples from the same condition tend to cluster together and whether any sample behaves differently from the others.

For example:

- Control samples may cluster together if their expression profiles are similar.
- MS samples may show more biological variability.
- A sample located far from the other samples in its group may require further investigation.

> **Important:** VST-transformed values are used for exploratory analyses such as PCA and clustering. DESeq2 differential expression testing is performed using the **raw counts**, not the VST-transformed values.

### How to investigate an unexpected sample

Biological replicates are not expected to be identical, so some variation between samples is normal.

If one sample does not cluster with the other samples from the same condition, possible explanations include:

**Biological factors:**

- Natural biological variation between individuals
- Differences in biological response
- Differences in tissue or cell composition

**Technical factors:**

- Differences in RNA or sequencing quality
- Differences in library preparation or sequencing batch
- Low sequencing depth or poor alignment quality
- Incorrect sample labeling or metadata

Before excluding a sample, investigate the possible reason for its unusual position.

You could:

- check the sample identifiers and metadata
- compare the library sizes
- review sequencing quality and alignment statistics, if available
- examine a sample-distance heatmap
- check whether a technical factor such as sequencing batch could explain the pattern

> **Important:** Do not remove a sample simply because it appears separated from the other samples in the PCA plot. Sample exclusion should be supported by additional evidence.

### Self-check

Imagine that two MS samples cluster closely together, but the third MS sample is positioned close to the Control samples.

- [ ] What biological or technical factors could explain this observation?
- [ ] What additional information would you check?
- [ ] Would you immediately remove this sample from the analysis? Why or why not?

---

## 16. Sample Similarity Heatmap

The PCA plot gives one way to compare the overall expression profiles of the samples. A **sample similarity heatmap** provides another view of the same question.

Here, we calculate the **correlation between every pair of samples** using the VST-transformed expression values created in the previous step.

A higher correlation means that two samples have more similar overall gene-expression profiles.

```r
# ============================================================
# Sample similarity heatmap
# ============================================================

# Extract the VST-transformed expression matrix
vst_matrix <- assay(vsd)

# Calculate Pearson correlation between samples
sample_cor <- cor(
  vst_matrix,
  method = "pearson"
)

# Create sample annotation
annotation_col <- data.frame(
  condition = coldata$condition
)

rownames(annotation_col) <- rownames(coldata)
```

### Create and save the heatmap

```r
png(
  file.path(assets_dir, "bulkRNAseq_sample_similarity_heatmap.png"),
  width = 800,
  height = 700
)

pheatmap(
  sample_cor,
  annotation_col = annotation_col,
  annotation_row = annotation_col,
  clustering_distance_rows = as.dist(1 - sample_cor),
  clustering_distance_cols = as.dist(1 - sample_cor),
  main = "Sample similarity heatmap"
)

dev.off()
```

<p align="center">
  <img src="../assets/bulkRNAseq_sample_similarity_heatmap.png" alt="Sample similarity heatmap" width="800">
</p>

### How to interpret the heatmap

Both the rows and columns represent the **samples**.

The values in the heatmap represent the **Pearson correlation** between the overall expression profiles of two samples.

- **correlation close to 1** = very similar expression profiles
- **lower correlation** = less similar expression profiles
- a sample compared with itself always has a correlation of **1**, representing maximum similarity

The clustering helps show which samples have the most similar gene-expression patterns.

Compare the heatmap with the PCA plot from the previous section.

Ask:

- Do samples from the same condition tend to show high similarity?
- Do samples from the same condition tend to cluster together?
- Does the heatmap support the pattern seen in the PCA plot?
- Is there a sample that appears less similar to the other samples in its group?

**Important:** The sample similarity heatmap is an exploratory quality-control tool. It can help identify unusual sample relationships, but a sample should not be excluded based on this plot alone.

---

## 17. Extract the DESeq2 Results

After running `DESeq()`, we can extract the differential expression results for **MS compared with Control**.

```r
# ============================================================
# Extract DESeq2 results
# ============================================================

res <- results(
  dds,
  contrast = c("condition", "MS", "Control"),
  alpha = 0.05
)

summary(res)
```

The contrast:

```r
c("condition", "MS", "Control")
```

means that we are comparing:

```text
MS / Control
```

Therefore:

- **positive log2FC** = higher expression in MS
- **negative log2FC** = lower expression in MS compared with Control

The `alpha = 0.05` setting tells DESeq2 that our adjusted p-value significance threshold is **0.05**.

### Inspect the results

The `summary()` function gives an overview of the differential expression results:

```r
summary(res)
```

It reports, among other things, how many genes have:

- significantly higher expression in MS
- significantly lower expression in MS
- low counts
- unusually large Cook's distances

DESeq2 automatically performs **independent filtering** to remove genes with very little information from multiple-testing correction. It also checks for genes strongly affected by count outliers using **Cook's distance**.

These default safeguards are useful and should normally be kept.

### Convert the results to a data frame

```r
res_tbl <- as.data.frame(res)

# Add the Ensembl gene IDs as a separate column
res_tbl$gene_id <- rownames(res_tbl)

# Inspect the first rows
head(res_tbl)
```

The results table contains several important columns:

- `baseMean` = average normalized expression across samples
- `log2FoldChange` = expression change in MS relative to Control
- `lfcSE` = standard error of the log2 fold change
- `stat` = statistical test statistic
- `pvalue` = raw p-value
- `padj` = p-value adjusted for multiple testing

**Important:** Some genes may have `NA` for `padj`. This can occur when DESeq2 determines that a gene has too little information for reliable statistical testing or is affected by an extreme count outlier. Do not automatically treat `NA` as a significant or non-significant value.

---

# 18. Shrink Log2 Fold Changes

Fold-change shrinkage stabilizes noisy effect-size estimates, especially for genes with low counts or high uncertainty. The workflow below uses the `normal` shrinkage method retained from the original course example. The p-values and adjusted p-values come from the original statistical test; the shrunken log2 fold changes are used for interpretation and effect-size filtering in the following sections.

```r
# ============================================================
# Shrink log2 fold changes
# ============================================================

res_shrunk <- lfcShrink(
  dds,
  contrast = c("condition", "MS", "Control"),
  res = res,
  type = "normal"
)

res_shrunk_tbl <- as.data.frame(res_shrunk)

res_shrunk_tbl$gene_id <- rownames(res_shrunk_tbl)

head(res_shrunk_tbl)
```

---

# 19. Gene Annotation

DESeq2 results often contain Ensembl IDs such as:

```text
ENSG00000141510.12
```

These IDs are accurate but not easy to interpret.

We remove the version suffix and map Ensembl IDs to:

- gene symbols
- Entrez IDs

```r
# ============================================================
# Annotate genes with org.Hs.eg.db
# ============================================================

res_shrunk_tbl$ensembl_gene_id <- gsub("\\..*", "", res_shrunk_tbl$gene_id)

res_shrunk_tbl$external_gene_name <- mapIds(
  org.Hs.eg.db,
  keys = res_shrunk_tbl$ensembl_gene_id,
  keytype = "ENSEMBL",
  column = "SYMBOL",
  multiVals = "first"
)

res_shrunk_tbl$ENTREZID <- mapIds(
  org.Hs.eg.db,
  keys = res_shrunk_tbl$ensembl_gene_id,
  keytype = "ENSEMBL",
  column = "ENTREZID",
  multiVals = "first"
)

res_annot <- res_shrunk_tbl %>%
  arrange(padj)

head(res_annot)

write_tsv(
  res_annot,
  file.path(out_dir, "deseq2_results_annotated.tsv")
)
```

---

# 20. Identify Differentially Expressed Genes

A gene is statistically differentially expressed when there is sufficient evidence against the null hypothesis of no expression difference, according to the chosen statistical criterion. For the **selected DEG list in this tutorial**, we consider:

1. The magnitude of the estimated expression change (an analysis-specific effect-size threshold)
2. Variability across biological replicates, which is accounted for by the statistical model
3. Statistical significance after multiple-testing correction

In this tutorial, we use:

```text
padj < 0.05
absolute log2FC > 0.5
```

**Choosing thresholds for differentially expressed genes:**

The thresholds used to select differentially expressed genes depend on the biological question and the purpose of the analysis.

For example, we may use an adjusted p-value < 0.05 together with an absolute log2 fold change > 0.5 in one analysis, or a more stringent absolute log2 fold change ≥ 1 in another analysis.

An absolute log2 fold change of 1 corresponds to an expression ratio of 2 (twice the reference level) or 0.5 (half the reference level).

Always apply the thresholds specified for the particular analysis or exercise. A gene may have a statistically significant adjusted p-value but still not meet the selected fold-change threshold.

For example, a gene with `padj = 0.01` and `log2FC = +0.75` meets the tutorial criteria but does not meet a criterion of `|log2FC| ≥ 1`. The effect-size filter is applied to an estimated log2 fold change; it is not itself a formal statistical test that the true effect exceeds the chosen threshold.


```r
# ============================================================
# Define DEG thresholds
# ============================================================

lfc_thr <- 0.5
padj_thr <- 0.05

DEGs <- res_annot %>%
  filter(
    !is.na(padj),
    padj < padj_thr,
    abs(log2FoldChange) > lfc_thr
  ) %>%
  arrange(padj)

nrow(DEGs)

write_tsv(
  DEGs,
  file.path(
    out_dir,
    sprintf("DEGs_MS_vs_Control_padj%.2f_LFC%.2f.tsv", padj_thr, lfc_thr)
  )
)
```

---

# 21. p-value, Adjusted p-value, and FDR

In differential expression analysis (DEA), a **p-value** represents the probability of observing a test statistic at least as extreme as the one obtained, assuming that the null hypothesis of no differential expression is true.

However, RNA-seq analysis involves statistical testing of thousands of genes simultaneously. Therefore, some genes may appear statistically significant simply by chance.

To address this multiple-testing problem, we commonly apply the **Benjamini-Hochberg** procedure to control the **False Discovery Rate (FDR)**.

The **adjusted p-value**, also called **padj**, is the p-value adjusted for multiple testing. In DESeq2, the default adjustment method is Benjamini-Hochberg. A p-value (raw or adjusted) is not the probability that the null hypothesis is true.

An adjusted p-value threshold of 0.05 aims to control the expected proportion of false discoveries among the genes declared statistically significant at 5%, under the assumptions of the procedure.

Statistical significance should also be considered together with the magnitude of the expression change.

In practice, we usually use:

```text
padj < 0.05
```

Under the assumptions of the Benjamini-Hochberg procedure, this targets an expected false-discovery proportion of at most 5% among the rejected hypotheses. It does not guarantee that exactly 5% of the significant genes in a particular dataset are false discoveries, or that each significant gene has a 5% probability of being a false discovery. Additional filtering by an estimated fold-change threshold is an analytical selection step and does not by itself establish the same FDR guarantee for that subset.

---

## Question

A gene has:

```text
p-value = 0.002
padj = 0.10
```

What does this tell you?

A good answer would be:

> The gene looked significant before correction, but after correcting for thousands of tests, it is not significant at padj < 0.05. The difference occurs because the raw p-value does not account for multiple testing, while padj does.

---

# 22. Volcano Plot

A volcano plot combines effect size (log2 fold change on the x-axis) with statistical evidence (−log10 of the adjusted p-value on the y-axis). The dashed lines indicate the thresholds defined in Section 20. Red points are selected upregulated genes, blue points are selected downregulated genes, and grey points do not meet both criteria.

```r
# ============================================================
# Volcano plot
# ============================================================

df <- res_annot

if (!"external_gene_name" %in% names(df)) {
  df$external_gene_name <- NA_character_
}

df$status <- "NotSig"

df$status[
  !is.na(df$padj) &
    df$padj < padj_thr &
    df$log2FoldChange > lfc_thr
] <- "Up"

df$status[
  !is.na(df$padj) &
    df$padj < padj_thr &
    df$log2FoldChange < -lfc_thr
] <- "Down"

df$mlog10padj <- -log10(df$padj)

df$mlog10padj[!is.finite(df$mlog10padj)] <- NA

sig <- df %>%
  filter(
    !is.na(padj),
    padj < padj_thr,
    abs(log2FoldChange) > lfc_thr
  )

top10 <- sig %>%
  arrange(padj, desc(abs(log2FoldChange))) %>%
  slice_head(n = 10)

p_volcano <- ggplot(df, aes(x = log2FoldChange, y = mlog10padj, color = status)) +
  geom_point(size = 1.3, alpha = 0.8, na.rm = TRUE) +
  geom_vline(xintercept = c(-lfc_thr, lfc_thr), linetype = "dashed") +
  geom_hline(yintercept = -log10(padj_thr), linetype = "dashed") +
  ggrepel::geom_text_repel(
    data = top10,
    aes(label = external_gene_name),
    size = 3,
    max.overlaps = 20
  ) +
  scale_color_manual(
    values = c(
      NotSig = "grey70",
      Up = "red",
      Down = "blue"
    )
  ) +
  labs(
    x = "log2 fold change",
    y = expression(-log[10]("adjusted p-value")),
    color = "Status",
    title = "MS vs Control — Volcano Plot"
  ) +
  theme_minimal(base_size = 12)

p_volcano

ggsave(
  file.path(assets_dir, "DEGs_Volcano.png"),
  p_volcano,
  width = 7,
  height = 5,
  dpi = 300
)
```

<p align="center">
  <img src="../assets/DEGs_Volcano.png" alt="DEGs_Volcano" width="900">
</p>

---

# 23. What log2 Fold Change Means

| log2FC | Meaning | Fold change |
|---|---|---|
| +1 | Upregulated | 2.00 — twice the reference level |
| +2 | Upregulated | 4.00 — four times the reference level |
| -1 | Downregulated | 0.50 — half the reference level (50% lower) |
| -2 | Downregulated | 0.25 — one quarter of the reference level (75% lower) |
| 0 | No estimated change | 1.00 — same expression level |

A gene is included in our **selected DEG list** if it meets the statistical and effect-size criteria in Section 20. Variability across replicates is accounted for by the model. The sign of log2FC tells us the direction of change, but does not establish statistical significance by itself. In this tutorial, the reference condition is Control.

| Gene | log2FC | padj | Interpretation |
|---|---:|---:|---|
| GeneA | +1.5 | 0.001 | Strongly upregulated in MS |
| GeneB | -2.0 | 0.03 | Downregulated in MS |
| GeneC | 0.2 | 0.8 | Does not meet the DEG criteria; insufficient evidence of differential expression |

### How to convert log2 fold change into fold change

The log2 fold change represents the estimated expression ratio between two conditions on a logarithmic scale. For MS vs Control, `log2FC = log2(expression in MS / expression in Control)` describes the model-estimated ratio, not simply the ratio of raw counts.

To convert a log2 fold change into the actual expression ratio, use:

**Fold change = 2^(log2FC)**

Fold change is the estimated expression ratio of the condition of interest to the reference condition. To express the change as a percentage, use `(fold change − 1) × 100`.

| log2FC | Fold change | Interpretation |
|---|---:|---|
| +2.0 | 4.00 | Expression is four times as high |
| +1.5 | 2.83 | Expression is approximately 2.83 times as high |
| +0.5 | 1.41 | Expression is approximately 41% higher |
| 0 | 1.00 | No change in expression |
| -0.5 | 0.71 | Expression is approximately 29% lower |
| -1.5 | 0.35 | Expression is approximately 65% lower |
| -2.0 | 0.25 | Expression is 25% of the reference level |

The conversion can also be performed in R:

`2^1.5`

`2^(-1.5)`

A negative log2 fold change does not mean that gene expression is negative. It means that expression is lower in the condition being compared with the reference condition.

**Self-check:** A gene has a log2FC of +1.8 and another gene has a log2FC of -1.3. Calculate their fold changes and explain what they mean biologically.

<details>
<summary>Check your answer</summary>

- `2^1.8 ≈ 3.48`: estimated expression in MS is approximately 3.48 times the Control level.
- `2^(-1.3) ≈ 0.41`: estimated expression in MS is approximately 41% of the Control level (about 59% lower).

These estimates indicate direction and magnitude; the adjusted p-values are still needed to assess statistical significance.

</details>


---

# 24. Heatmap of Most Variable Genes

```r
# ============================================================
# Heatmap of top 50 most variable genes
# ============================================================

gene_variances <- apply(vst_matrix, 1, var)

top_variable_genes <- head(names(sort(gene_variances, decreasing = TRUE)), 50)

top_variable_matrix <- vst_matrix[top_variable_genes, ]

top_variable_matrix_scaled <- t(scale(t(top_variable_matrix)))

png(file.path(assets_dir, "bulkRNAseq_top50_variable_genes_heatmap.png"),
    width = 900,
    height = 1000)

pheatmap(
  top_variable_matrix_scaled,
  annotation_col = annotation_col,
  show_rownames = FALSE,
  main = "Top 50 most variable genes"
)

dev.off()
```
---

# 25. Heatmap of Top DEGs

```r
# ============================================================
# Heatmap of top 50 DEGs
# ============================================================

top_deg_ids <- DEGs %>%
  filter(gene_id %in% rownames(vst_matrix)) %>%
  arrange(padj) %>%
  slice_head(n = 50) %>%
  pull(gene_id)

top_deg_matrix <- vst_matrix[top_deg_ids, ]

top_deg_matrix_scaled <- t(scale(t(top_deg_matrix)))

deg_labels <- DEGs %>%
  filter(gene_id %in% top_deg_ids) %>%
  dplyr::select(gene_id, external_gene_name)

deg_labels <- deg_labels[match(top_deg_ids, deg_labels$gene_id), , drop = FALSE]

rownames(top_deg_matrix_scaled) <- ifelse(
  is.na(deg_labels$external_gene_name) | deg_labels$external_gene_name == "",
  deg_labels$gene_id,
  deg_labels$external_gene_name
)

png(file.path(assets_dir, "bulkRNAseq_top50_DEGs_heatmap.png"),
    width = 900,
    height = 1000)

pheatmap(
  top_deg_matrix_scaled,
  annotation_col = annotation_col,
  show_rownames = TRUE,
  fontsize_row = 7,
  main = "Top 50 DEGs"
)

dev.off()
```
---

# 26. Prepare Gene Lists for Enrichment Analysis

The background gene list represents genes with interpretable DEA results that could have been selected as DEGs and have a mapped Entrez ID. Use the same identifier type for the DEG list and its background.

```r
# ============================================================
# Prepare gene lists
# ============================================================

deg_entrez <- DEGs %>%
  filter(!is.na(ENTREZID)) %>%
  pull(ENTREZID) %>%
  unique()

deg_symbols <- DEGs %>%
  filter(!is.na(external_gene_name), external_gene_name != "") %>%
  pull(external_gene_name) %>%
  unique()

background_entrez <- res_annot %>%
  filter(!is.na(padj), !is.na(log2FoldChange), !is.na(ENTREZID)) %>%
  pull(ENTREZID) %>%
  unique()

length(deg_entrez)
length(deg_symbols)
length(background_entrez)
```

---

# 27. GO Enrichment with clusterProfiler

GO Biological Process enrichment tests whether particular annotated biological processes are overrepresented in the selected DEG list relative to the background. Enrichment suggests associations for further investigation; it does not prove that a pathway is activated or inhibited.

```r
# ============================================================
# GO Biological Process enrichment
# ============================================================

ego_bp <- enrichGO(
  gene = deg_entrez,
  universe = background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)

ego_bp_df <- as.data.frame(ego_bp)

write_tsv(
  ego_bp_df,
  file.path(out_dir, "clusterProfiler_GO_BP_enrichment.tsv")
)

head(ego_bp_df)
```

```r
# ============================================================
# GO dotplot
# ============================================================

p_go_dot <- dotplot(ego_bp, showCategory = 15) +
  ggtitle("GO Biological Process enrichment")

p_go_dot

ggsave(
  file.path(assets_dir, "bulkRNAseq_clusterProfiler_GO_BP_dotplot.png"),
  p_go_dot,
  width = 8,
  height = 6,
  dpi = 300
)
```

<p align="center">
  <img src="../assets/bulkRNAseq_clusterProfiler_GO_BP_dotplot.png" alt="GO enrichment dotplot" width="750">
</p>

---

### Self-check before WZ1

Before attending the practical session, check whether you can answer the following questions:

- [ ] Can I explain what information is stored in each of the four lines of a FASTQ record?
- [ ] Can I explain what a Phred quality score represents?
- [ ] Can I calculate a Phred quality score from an ASCII character and convert it into an error probability?
- [ ] Can I explain what alignment/mapping means and why sequencing reads are mapped to a reference genome?
- [ ] Can I name a suitable RNA-seq alignment tool?
- [ ] Do I know what a BAM file contains?
- [ ] Can I explain what a GTF annotation file contains and how it differs from a reference genome FASTA file?
- [ ] Do I understand how aligned reads are converted into gene-level raw counts and a count matrix?
- [ ] Can I explain what the rows and columns of a gene-level count matrix represent?
- [ ] Can I explain why raw RNA-seq counts should be normalized before samples are compared?
- [ ] Can I explain how differences in sequencing depth may lead to misleading comparisons of raw gene counts?
- [ ] Do I understand why DESeq2 requires raw counts rather than manually normalized counts as input?
- [ ] Can I interpret the direction and magnitude of a log2 fold change (log2FC)?
- [ ] Can I convert a log2 fold change into an actual fold change and explain its biological meaning?
- [ ] Do I understand the difference between a p-value and an adjusted p-value?
- [ ] Can I use both the log2FC and adjusted p-value to decide whether a gene meets the specified criteria for differential expression?
- [ ] Can I interpret the general pattern of a PCA plot and recognize a sample that may behave as an outlier?
- [ ] Can I explain possible biological and technical reasons for unexpected sample clustering?
- [ ] Do I know which checks I should perform before deciding whether to exclude a sample?
- [ ] Can I follow the provided R workflow and explain what the main analysis steps are doing?

> If you cannot confidently answer some of these questions, return to the corresponding section of the tutorial before WZ1.

