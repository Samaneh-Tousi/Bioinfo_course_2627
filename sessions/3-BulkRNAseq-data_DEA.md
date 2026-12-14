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

**FASTQ** files are text files commonly used to store raw sequencing data produced by next-generation sequencing technologies. Each sequencing read is recorded together with its nucleotide sequence (A, T, C, G, and N for an undetermined base) and a corresponding quality score for each base, indicating how confident the sequencer is in that base call.

FASTQ files are usually the starting point for many bioinformatics workflows, such as RNA-seq, whole-genome sequencing, and metagenomics.

A typical FASTQ file starts with lines like these:

```text
@SRR6849240.1 1 length=76
CCTAGNTAATTTTTTGTATTTTTAGTCGAGACAGGGTTTCTCCATGTTGGTCAGGCTGGTCTCGAACTCCCGACCT
+SRR6849240.1 1 length=76
AAAAA#EEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEAEEEEEEEEEEE<EAEEEAEAE/<AA
```

Each read is made up of four lines:

| Line | Description | Example |
| ---- | ----------- | ------- |
| 1 | **Read ID** (starts with `@`) - identifier of the sequencing read | `@SRR6849240.1` |
| 2 | **Nucleotide sequence** - bases A, T, G, C, or N | `CCTAGNTAATTTTTTGTATTTT...` |
| 3 | **Separator line**, starts with `+` | `+SRR6849240.1` |
| 4 | **Quality scores**, one character per base | `AAAAA#EEE/EEEEEEEEEE...` |

So, this record describes one sequencing read with:

- 76 nucleotides
- 76 corresponding quality characters

The first quality character describes the first base, the second character describes the second base, and so on. The sequence and quality lines must have the same length.

## Quality score line

The fourth line (`AAAAA#EEE/EEEE...`) encodes the Phred quality score (Q) for each base using [ASCII symbols](https://www.ascii-code.com/).

ASCII (American Standard Code for Information Interchange) is a character encoding system in which each character, such as a letter, number, or punctuation symbol, corresponds to a numerical value.

In FASTQ files, these characters provide a compact way to store numerical sequencing quality scores.

For Phred+33 encoding:

**Q = ASCII decimal value - 33**

The Phred quality score (Q) expresses the estimated probability that a base was called incorrectly during sequencing:

**Q = -10 × log10(P(error))**

To calculate the error probability from a Phred score, use the inverse formula:

**P(error) = 10^(-Q/10)**

To express this probability as a percentage, multiply it by 100.

**Error probability (%) = P(error) × 100**

The estimated base-call accuracy is:

**Base-call accuracy (%) = 100 × (1 - P(error))**

| Q score | Base-call accuracy | Error probability | ASCII character (Phred+33) |
| ------- | ------------------ | ----------------- | -------------------------- |
| 10 | 90% | 1 in 10 | `+` |
| 20 | 99% | 1 in 100 | `5` |
| 30 | 99.9% | 1 in 1,000 | `?` |
| 40 | 99.99% | 1 in 10,000 | `I` |

So, the higher the Phred score, the lower the estimated error probability and the more reliable the base call.

Modern Illumina FASTQ files typically use Phred+33 encoding, meaning that the ASCII decimal value of the character minus 33 gives you the numerical quality score.

Older FASTQ files may use different encodings. In this tutorial, assume Phred+33 encoding.

## How to use the ASCII table

Open the following website:

[ASCII Code Table](https://www.ascii-code.com/)

At first, the ASCII table may look complicated because it contains several columns representing different numerical encoding systems. However, for our purpose, you only need to focus on two columns:

- **Symbol:** The character representing the quality score in the fourth line of a FASTQ record.
- **DEC (decimal value):** The numerical ASCII value corresponding to that character.

You do not need to understand or use the OCT, HEX, BIN, or HTML columns for this exercise.

To calculate a Phred quality score:

1. Identify a quality character in the fourth line of the FASTQ record.
2. Find that character in the **Symbol** column of the ASCII table.
3. Read its corresponding numerical value from the **DEC** column.
4. Subtract 33 from this decimal value.
5. The resulting number is the Phred quality score (Q).

For example, if the quality character is `H`, find `H` in the Symbol column. Its corresponding DEC value is 72.

```text
Quality character = H
ASCII decimal value = 72
Phred quality score = 72 - 33 = 39
```

Remember that uppercase letters, lowercase letters, numbers, and punctuation symbols have different ASCII values.

Also, a numerical character in the quality line does not directly represent its Phred score. For example, the character `5` has an ASCII decimal value of 53, corresponding to a Phred score of 20, not 5.

> **Important:** You do not need to memorize ASCII values or learn the different computer encoding systems. You only need to know how to find the correct character in the ASCII table, read its decimal value, and convert it into a Phred quality score.

## Let's decode a few examples

| Character | ASCII decimal value | Q score | Estimated base-call accuracy |
| --------- | ------------------- | ------- | ---------------------------- |
| `C` | 67 | 34 | 99.96% correct (approximately 1 error in 2,500 bases) |
| `F` | 70 | 37 | 99.98% correct (approximately 1 error in 5,000 bases) |
| `H` | 72 | 39 | 99.99% correct (approximately 1 error in 8,000 bases) |
| `J` | 74 | 41 | 99.992% correct (approximately 1 error in 12,600 bases) |
| `E` | 69 | 36 | 99.97% correct |
| `D` | 68 | 35 | 99.97% correct |

Here are some additional examples from the FASTQ record shown above:

| Character | ASCII decimal value | Q score | Estimated base-call accuracy |
| --------- | ------------------- | ------- | ---------------------------- |
| `A` | 65 | 32 | 99.94% |
| `E` | 69 | 36 | 99.97% |
| `#` | 35 | 2 | 36.90% |
| `/` | 47 | 14 | 96.02% |
| `<` | 60 | 27 | 99.80% |

Notice that different quality characters can represent very different levels of confidence in the corresponding base calls.

## Worked example 1 - From a quality character to error probability

For the character `/`, the ASCII decimal value is 47.

```text
Q = 47 - 33 = 14

P(error) = 10^(-14/10)
         = 10^(-1.4)
         ≈ 0.0398

Error probability = 0.0398 × 100
                  ≈ 3.98%

Base-call accuracy = (1 - 0.0398) × 100
                   ≈ 96.02%
```

This means that the estimated probability of incorrectly identifying this nucleotide during sequencing is approximately 3.98%.

In R, you can calculate the error probability using:

```r
10^(-14/10)
```

To obtain the error probability as a percentage:

```r
100 * 10^(-14/10)
```

To calculate the estimated base-call accuracy as a percentage:

```r
100 * (1 - 10^(-14/10))
```

When comparing bases within a read, the lowest Phred score corresponds to the highest estimated error probability.

## Quick rule of thumb

| Q score | Meaning | General interpretation |
| ------- | ------- | ---------------------- |
| Q ≥ 30 | Excellent quality | High confidence in the base call |
| 20-29 | Acceptable quality | Generally reliable, but monitor quality |
| 10-19 | Poor quality | Consider quality trimming or filtering |
| Q < 10 | Very low quality | Elevated risk of a base-call error |

These are illustrative guidelines, not universal trimming rules.

Quality-control tools such as FastQC summarize sequencing read quality. Decisions about trimming or filtering depend on the overall quality profile, read length, location of low-quality bases, and requirements of the downstream analysis.

## Worked example 2 - Assessing the quality of an entire sequencing read

Imagine that you obtained the following short FASTQ record from a bulk RNA-seq experiment:

```text
@Example_Read
GCTAGC
+
H5)BFI
```

Would you consider this a good-quality sequencing read? How can you justify your conclusion?

### Step 1. Match each nucleotide with its quality character

The second line contains six nucleotides, and the fourth line contains six corresponding quality characters.

Each quality character describes the estimated quality of the nucleotide at the same position.

| Position | 1 | 2 | 3 | 4 | 5 | 6 |
| -------- | - | - | - | - | - | - |
| Nucleotide | G | C | T | A | G | C |
| Quality character | `H` | `5` | `)` | `B` | `F` | `I` |

### Step 2. Find the ASCII decimal values

Open the [ASCII table](https://www.ascii-code.com/) and look for each quality character in the **Symbol** column.

Read the corresponding numerical value from the **DEC** column.

### Step 3. Calculate the Phred quality score for each nucleotide

Using the formula:

**Q = ASCII decimal value - 33**

We obtain the following results:

| Position | Nucleotide | Quality character | ASCII decimal value | Phred score |
| -------- | ---------- | ----------------- | ------------------- | ----------- |
| 1 | G | `H` | 72 | 72 - 33 = 39 |
| 2 | C | `5` | 53 | 53 - 33 = 20 |
| 3 | T | `)` | 41 | 41 - 33 = 8 |
| 4 | A | `B` | 66 | 66 - 33 = 33 |
| 5 | G | `F` | 70 | 70 - 33 = 37 |
| 6 | C | `I` | 73 | 73 - 33 = 40 |

The Phred quality scores for this sequencing read are therefore:

```text
39, 20, 8, 33, 37, 40
```

### Step 4. Identify the lowest-quality nucleotide

The lowest Phred quality score is **8**, corresponding to nucleotide **T at position 3**.

This nucleotide has the highest estimated probability of being incorrectly identified during sequencing.

### Step 5. Calculate its estimated error probability

Using the formula:

**P(error) = 10^(-Q/10)**

For the nucleotide at position 3:

```text
Q = 8

P(error) = 10^(-8/10)
         = 10^(-0.8)
         ≈ 0.1585

Error probability = 0.1585 × 100
                  ≈ 15.85%

Base-call accuracy = (1 - 0.1585) × 100
                   ≈ 84.15%
```

Therefore, the estimated probability that the nucleotide T at position 3 was incorrectly identified during sequencing is approximately **15.85%**.

For comparison, a nucleotide with a Phred score of 30 has an estimated error probability of only 0.1%.

### Step 6. Interpret the overall quality of the sequencing read

Looking at the calculated Phred scores:

- Four nucleotides have Phred scores above 30, indicating excellent quality.
- One nucleotide has a Phred score of 20, indicating acceptable quality.
- One nucleotide has a Phred score of 8, indicating very low quality.

**Conclusion:**

Although most nucleotides in this read have good or excellent quality scores, the nucleotide at position 3 has a considerably higher estimated probability of sequencing error.

Therefore, the read cannot be considered uniformly high quality. Quality assessment and possible filtering should be considered before using the data for downstream analysis.

However, the presence of one low-quality nucleotide does not automatically mean that the entire read must be discarded.

For example, trimming may be appropriate when low-quality bases are located near the ends of a sequencing read. In this example, the low-quality base is located internally, so simple end trimming may not be an appropriate solution.

The final decision depends on the overall quality profile of the sequencing data and the quality-control criteria used in the analysis.

> **Remember:** A low Phred score does not prove that a nucleotide is incorrect. It indicates that there is a higher estimated probability of an incorrect base call.

## Practice exercise - Can you assess sequencing quality independently?

Now try to assess the quality of the following sequencing read yourself.

```text
@Practice_Read
ATCGGT
+
D?7HAF
```

Using the [ASCII table](https://www.ascii-code.com/) and the explanations above, answer the following questions:

1. What is the ASCII decimal value of each quality character?
2. What is the Phred quality score of each nucleotide?
3. Which nucleotide has the lowest quality score, and at which position?
4. What is the estimated error probability of this nucleotide?
5. Would you consider this a good-quality sequencing read? Justify your conclusion and explain whether quality trimming or filtering should be considered.

Try to complete the exercise independently before opening the answer below.

<details>
<summary><strong>Click here to reveal the answer and explanation</strong></summary>

### Answer

#### 1. ASCII decimal values and Phred quality scores

| Position | Nucleotide | Quality character | ASCII decimal value | Phred score |
| -------- | ---------- | ----------------- | ------------------- | ----------- |
| 1 | A | `D` | 68 | 35 |
| 2 | T | `?` | 63 | 30 |
| 3 | C | `7` | 55 | 22 |
| 4 | G | `H` | 72 | 39 |
| 5 | G | `A` | 65 | 32 |
| 6 | T | `F` | 70 | 37 |

The Phred quality scores are:

```text
35, 30, 22, 39, 32, 37
```

#### 2. Lowest-quality nucleotide

The lowest Phred score is **22**, corresponding to nucleotide **C at position 3**.

#### 3. Error probability

```text
Q = 22

P(error) = 10^(-22/10)
         = 10^(-2.2)
         ≈ 0.00631

Error probability = 0.00631 × 100
                  ≈ 0.63%

Base-call accuracy = (1 - 0.00631) × 100
                   ≈ 99.37%
```

Therefore, the estimated probability that nucleotide C at position 3 was incorrectly identified is approximately 0.63%.

#### 4. Interpretation of the sequencing read

Five nucleotides have Phred quality scores of 30 or higher, indicating excellent quality. The remaining nucleotide has a Phred score of 22, which is still within the acceptable quality range according to our illustrative guidelines.

**Conclusion:**

This sequencing read can generally be considered a good-quality read. Although the third nucleotide has the lowest quality score, its estimated base-call accuracy is still approximately 99.37%.

Based on these quality scores alone, there is no clear reason to trim or discard the read. However, the final decision should also consider the overall sequencing quality and the quality-control criteria used in the analysis.

</details>

## Take-home messages

After completing this section, you should be able to:

- Recognize the four lines of a FASTQ record and explain what each line represents.
- Understand the relationship between each nucleotide and its corresponding quality character.
- Use the Symbol and DEC columns of an ASCII table.
- Convert ASCII characters into Phred quality scores using Phred+33 encoding.
- Calculate and interpret the estimated probability of a sequencing error.
- Identify low-quality nucleotides within a sequencing read.
- Evaluate the overall quality of a sequencing read and explain whether quality filtering should be considered.

You are not expected to memorize ASCII values or study computer encoding systems in detail. The important learning objective is to understand what sequencing quality scores represent and how they can be used to evaluate the reliability of sequencing data.

---


## What should we do if sequencing reads contain low-quality bases?

If quality assessment reveals low-quality nucleotides or unwanted adapter sequences, preprocessing tools such as [Trimmomatic](https://github.com/usadellab/Trimmomatic), [Cutadapt](https://cutadapt.readthedocs.io/), or [fastp](https://github.com/OpenGene/fastp) can be used to trim low-quality regions and remove adapter sequences from FASTQ files.

These tools can also filter out reads that are too short or do not meet the selected quality criteria after trimming.

[FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) can be used before and after trimming to assess sequencing quality and evaluate whether preprocessing has improved the overall quality of the data. However, FastQC itself does not trim or modify sequencing reads.

The resulting quality-filtered FASTQ files can then be used for downstream analysis, such as alignment to a reference genome.

> **Take-home message:** FastQC helps identify quality problems, whereas tools such as Trimmomatic, Cutadapt, and fastp help address them. Trimming should be performed when justified by the quality-control results, rather than automatically applied to every dataset.


---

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

**Example - why raw counts can be misleading:**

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

# 1. Open Your R Project and Prepare the Files

Before starting the Bulk RNA-seq analysis, open the R project that you already created during the previous preparation steps:

```text
Bulkseq_DEA
```

For this analysis, you need two files that have already been shared with you on **Blackboard**:

```text
Bulk_RNAseq_DESeq2_Workflow.R
featureCounts_counts_matrix.tsv
```

Download both files from Blackboard and save them directly inside your `Bulkseq_DEA` project folder.

Your project folder should initially look approximately like this:

```text
Bulkseq_DEA/
├── Bulk_RNAseq_DESeq2_Workflow.R
└── featureCounts_counts_matrix.tsv
```

Then open the provided R script in RStudio.

> **How to work through this tutorial**
>
> Do not simply run the complete R script from beginning to end.
>
> For each section:
>
> 1. Read the corresponding explanation in this tutorial.
> 2. Make sure you understand what the step is doing and why it is needed.
> 3. Find the corresponding section in the provided R script.
> 4. Select the relevant R code and run it.
> 5. Inspect the output in the **Console**, **Environment**, **Plots pane**, or generated output folders.
> 6. Then continue to the next section of the tutorial.
>
> Additional guidance about how to use the R script has already been communicated to you in the **Blackboard announcement**.

Lines in the R script that start with `#` are **comments and explanations**. They are there to guide you and are not commands that R needs to execute.

To run selected code in RStudio, you can:

- select the relevant lines and click **Run**, or
- press **Ctrl + Enter**

Some analysis steps may take longer than others. Allow the current command to finish before starting the next step.

---

# 2. Install and Load the Required Packages

The provided R script first checks whether the required R packages are already installed.

You normally need to install packages **only once** on your computer. If a package is already installed, the script will not install it again.

Run the package-installation section of the provided R script:

```r
# ============================================================
# Install required packages (only if missing)
# ============================================================

cran_packages <- c(
  "readr",
  "dplyr",
  "ggplot2",
  "ggrepel",
  "pheatmap"
)

for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_packages <- c(
  "DESeq2",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "clusterProfiler",
  "enrichplot"
)

for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}
```

Package installation may take some time, especially when Bioconductor packages are installed for the first time.

Wait until R has finished before continuing.

After the packages are installed, run the next section to load the packages required for the analysis:

```r
# ============================================================
# Load required libraries
# ============================================================

library(readr)
library(dplyr)
library(ggplot2)
library(DESeq2)
library(org.Hs.eg.db)
library(pheatmap)
```

> **Important:** You do not need to reinstall the packages every time you open RStudio. Normally, you only need to load them again using `library()`.

---

# 3. Define Your Project Folder and File Paths

The R script needs to know where your `Bulkseq_DEA` project folder is located on your computer.

You only need to change **one line** in the provided R script:

```r
project_dir <- "C:/REPLACE/WITH/YOUR/OWN/FOLDER"
```

Replace this path with the location of your own `Bulkseq_DEA` project folder.

For example:

```r
project_dir <- "C:/Users/YourName/Desktop/Bulkseq_DEA"
```

### Important for Windows users

When you copy a folder address from Windows File Explorer, it usually contains backslashes:

```text
C:\Users\YourName\Desktop\Bulkseq_DEA
```

In R, replace every backslash:

```text
\
```

with a forward slash:

```text
/
```

so that the path becomes:

```text
C:/Users/YourName/Desktop/Bulkseq_DEA
```

Then place the corrected path between quotation marks in the R script.

The script will use this project folder to locate the input count matrix:

```text
featureCounts_counts_matrix.tsv
```

and it will automatically create two additional folders:

```text
assets/
bulkRNAseq_results/
```

The relevant section of the R script is:

```r
# ============================================================
# Define your local project folder
# ============================================================

project_dir <- "C:/REPLACE/WITH/YOUR/OWN/FOLDER"

# Input count matrix
counts_path <- file.path(
  project_dir,
  "featureCounts_counts_matrix.tsv"
)

# Folder for generated plots
assets_dir <- file.path(
  project_dir,
  "assets"
)

# Folder for result tables
out_dir <- file.path(
  project_dir,
  "bulkRNAseq_results"
)

dir.create(
  assets_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

dir.create(
  out_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# Check that the input file exists
if (!file.exists(counts_path)) {
  stop(
    paste0(
      "The count matrix was not found:\n",
      counts_path,
      "\n\nCheck project_dir and make sure ",
      "'featureCounts_counts_matrix.tsv' is saved there."
    )
  )
}

counts_path
assets_dir
out_dir
```

After running this section, your project folder will look approximately like this:

```text
Bulkseq_DEA/
├── Bulk_RNAseq_DESeq2_Workflow.R
├── featureCounts_counts_matrix.tsv
├── assets/
└── bulkRNAseq_results/
```

The `assets` folder will contain the plots generated during the analysis.

The `bulkRNAseq_results` folder will contain the result tables generated during the analysis.

**Important:** Continue working through the tutorial step by step. Read each section first, understand what is being done, and then run the corresponding section of the provided R script.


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

# 5. Prepare the Count Matrix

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

# 6. Verify and Reorder the Samples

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

# 7. Create the Sample Metadata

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

# 8. Check Library Sizes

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

# 9. Create the DESeq2 Dataset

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

# 10. Filter Low-Count Genes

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

# 11. Run DESeq2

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

# 12. Inspect DESeq2 Size Factors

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

# 13. Inspect the Dispersion Estimates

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

# 14. Inspect the MA Plot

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

# 15. VST Transformation and PCA Plot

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

# 16. Sample Similarity Heatmap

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

# 17. Extract the DESeq2 Results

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
- `stat` = Test Statistic: Measures how strong the expression difference is relative to its variation (in the default **Wald test**, `log2FoldChange / lfcSE`). Larger absolute numbers point to a stronger signal.
- `pvalue` = Converts `stat` into a probability specifically, the chance of seeing a test statistic at least that extreme if there were actually no difference between your conditions.
- `padj` = Adjusts the **raw pvalue** using the Benjamini-Hochberg procedure to control the False Discovery Rate across the thousands of genes tested simultaneously.

## Understanding P-values and Adjusted P-values

In differential gene expression analysis, a **p-value** indicates how 
strongly the observed data provide evidence against the null hypothesis 
(no difference in gene expression between conditions).

When thousands of genes are tested simultaneously, some genes may appear 
statistically significant purely by chance. For example, if 20,000 genes 
are tested and none are truly differentially expressed, we expect around 
1,000 false positives using a raw p-value threshold of 0.05.

An **adjusted p-value** accounts for multiple testing. The 
Benjamini–Hochberg (BH) method is commonly used in bioinformatics 
to control the False Discovery Rate (FDR).

<p align="center">
  <img src="../assets/P-val.png" width="700">
</p>

## True Positives, False Positives and False Discovery Rate (FDR)

When identifying differentially expressed genes, four outcomes are possible:

- **True Positive (TP):** A real biological difference is correctly detected.
- **False Positive (FP):** A gene without a real difference is incorrectly identified as significant.
- **True Negative (TN):** A gene without a real difference is correctly classified as non-significant.
- **False Negative (FN):** A real biological difference is missed.

<p align="center">
  <img src="../assets/p-adj.png" width="800">
</p>

The **False Discovery Rate (FDR)** is the expected proportion of false 
positives among all results declared significant. The formula shown 
in the figure represents this proportion in an individual experiment.

Using a BH-adjusted p-value threshold of 0.05 aims to control the 
FDR at 5% or below, under appropriate statistical assumptions.

**Take-home message:** In differential gene expression analysis, 
use adjusted p-values to assess statistical significance and fold 
changes to assess the magnitude and direction of biological differences.

**Important:** Some genes may have `NA` for `padj`. This can occur when DESeq2 determines that a gene has too little information for reliable statistical testing or is affected by an extreme count outlier. Do not automatically treat `NA` as a significant or non-significant value.

---

# 18. Annotate the Genes

The DESeq2 results currently identify genes using **Ensembl gene IDs**, for example:

```text
ENSG00000141510
```

These identifiers are useful for computational analysis, but gene symbols such as `TP53` are easier to recognize and interpret.

We will therefore add:

- the **gene symbol**
- the **Entrez Gene ID**

Some Ensembl IDs may contain a version suffix, for example:

```text
ENSG00000141510.12
```

Before annotation, we remove this suffix so that the ID can be matched correctly.

```r
# ============================================================
# Annotate genes
# ============================================================

# Remove Ensembl version numbers, if present
res_tbl$ensembl_gene_id <- gsub(
  "\\..*",
  "",
  res_tbl$gene_id
)

# Add gene symbols
res_tbl$gene_symbol <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = res_tbl$ensembl_gene_id,
  keytype = "ENSEMBL",
  column = "SYMBOL",
  multiVals = "first"
)

# Add Entrez Gene IDs
res_tbl$ENTREZID <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = res_tbl$ensembl_gene_id,
  keytype = "ENSEMBL",
  column = "ENTREZID",
  multiVals = "first"
)

# Sort the results by adjusted p-value
res_annot <- res_tbl %>%
  arrange(padj)

# Inspect the annotated results
head(res_annot)
```

### What is happening here?

`gsub()` removes the version number from an Ensembl ID if one is present.

For example:

```text
ENSG00000141510.12
        ↓
ENSG00000141510
```

`mapIds()` then uses the human annotation database `org.Hs.eg.db` to match the Ensembl IDs with gene symbols and Entrez Gene IDs.

> **Note:** Not every Ensembl ID will necessarily have a matching gene symbol or Entrez ID. In these cases, the annotation may appear as `NA`.

### Save the annotated results

```r
write_tsv(
  res_annot,
  file.path(out_dir, "deseq2_results_annotated.tsv")
)
```

This creates an annotated DESeq2 results table that can be used in the next steps of the analysis.

---

# 19. Identify Differentially Expressed Genes

Now we can select the genes that meet our criteria for **differential expression**.

For this tutorial, a gene will be included in the DEG list when it meets **both** of the following criteria:

```text
padj < 0.05
|log2FC| > 0.5
```

These two criteria provide different information:

- `padj < 0.05` indicates that the expression difference is statistically significant after correcting for multiple testing.
- `|log2FC| > 0.5` ensures that the estimated expression change is large enough to meet the effect-size threshold chosen for this analysis.

### Understanding the log2 fold-change threshold

A log2 fold change can be converted to an ordinary fold change using:

```text
Fold change = 2^(log2FC)
```

For example:

```text
log2FC = +0.5  → approximately 1.41-fold higher expression
log2FC = +1    → 2-fold higher expression

log2FC = -0.5  → approximately 0.71-fold expression
log2FC = -1    → 0.5-fold expression
```

Because we are comparing **MS with Control**:

- positive log2FC = higher expression in **MS**
- negative log2FC = lower expression in **MS**

> **Important:** A gene can have a statistically significant adjusted p-value but still not meet the selected log2 fold-change threshold. To be included in our DEG list, the gene must meet **both criteria**.

### Define the DEG thresholds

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
```

### Check how many DEGs were identified

```r
nrow(DEGs)
```

You can also inspect the first genes in the DEG table:

```r
head(DEGs)
```

### Save the DEG table

```r
write_tsv(
  DEGs,
  file.path(
    out_dir,
    sprintf(
      "DEGs_MS_vs_Control_padj%.2f_LFC%.2f.tsv",
      padj_thr,
      lfc_thr
    )
  )
)
```

This file contains the genes that meet both the adjusted p-value and log2 fold-change criteria used in this tutorial.

**Note:** DEG thresholds are analysis-specific. Another study may use different criteria, such as `padj < 0.05` and `|log2FC| >= 1`. Always use the thresholds specified for the particular analysis or biological question.


---

# 20. p-value, Adjusted p-value, and FDR

In differential expression analysis, thousands of genes are tested at the same time.

For each gene, DESeq2 calculates a **p-value** that indicates how compatible the observed expression difference is with the null hypothesis of **no differential expression**.

A small p-value provides evidence against the null hypothesis.

However, when thousands of genes are tested simultaneously, some genes may have small p-values simply by chance. Therefore, we need to correct for **multiple testing**.

### Adjusted p-value

DESeq2 uses the **Benjamini-Hochberg** method by default to adjust p-values for multiple testing.

The adjusted p-value is reported in the results table as:

```text
padj
```

In this tutorial, we use:

```text
padj < 0.05
```

as our statistical significance criterion.

This threshold aims to control the **False Discovery Rate (FDR)** at 5%.

In simple terms, FDR controls the expected proportion of false-positive findings among the genes that are declared statistically significant.

### p-value vs adjusted p-value

For example:

```text
Gene A: p-value = 0.001, padj = 0.02
Gene B: p-value = 0.01,  padj = 0.15
```

Gene A meets our significance criterion because:

```text
padj < 0.05
```

Gene B does not, even though its original p-value is below 0.05.

> **Important:** In RNA-seq analysis, use the **adjusted p-value (`padj`)**, rather than the raw p-value alone, when deciding whether a gene is statistically significant.

Also remember that statistical significance does not tell us how large the expression change is. Therefore, in the next step we will consider both:

```text
adjusted p-value
+
log2 fold change
```

when selecting differentially expressed genes.


---

## Self-check Question

A gene has:

```text
p-value = 0.002
padj = 0.10
```

Is this gene statistically significant in our RNA-seq analysis?

### Answer

No.

Although the raw p-value is small (`p = 0.002`), the adjusted p-value is:

```text
padj = 0.10
```

This is higher than our significance threshold:

```text
padj < 0.05
```

Therefore, this gene is **not statistically significant after correction for multiple testing**.

> The raw p-value does not account for the fact that thousands of genes are tested at the same time. The adjusted p-value does, which is why we use `padj` when deciding whether a gene is statistically significant.

---

# 21. Volcano Plot

A **volcano plot** combines two important pieces of information from the differential expression analysis:

- **x-axis** = log2 fold change, showing the direction and magnitude of the expression change
- **y-axis** = `-log10(padj)`, showing the strength of the statistical evidence

Genes that are both statistically significant and have a sufficiently large expression change appear toward the upper left or upper right of the plot.

The thresholds used here are the same thresholds defined when selecting DEGs: padj < 0.05 and |log2FC| > 0.5

```r
# ============================================================
# Volcano plot
# ============================================================

df <- res_annot

# Classify genes according to the DEG criteria
df$status <- case_when(
  !is.na(df$padj) &
    df$padj < padj_thr &
    df$log2FoldChange > lfc_thr ~ "Up",

  !is.na(df$padj) &
    df$padj < padj_thr &
    df$log2FoldChange < -lfc_thr ~ "Down",

  TRUE ~ "Not significant"
)

# Calculate -log10 adjusted p-value
df$mlog10padj <- -log10(
  pmax(df$padj, .Machine$double.xmin)
)

# Select significant genes
sig <- df %>%
  filter(
    !is.na(padj),
    padj < padj_thr,
    abs(log2FoldChange) > lfc_thr
  )

# Select the top 10 significant genes for labeling
top10 <- sig %>%
  filter(!is.na(gene_symbol)) %>%
  arrange(padj, desc(abs(log2FoldChange))) %>%
  slice_head(n = 10)

# Create the volcano plot
p_volcano <- ggplot(
  df,
  aes(
    x = log2FoldChange,
    y = mlog10padj,
    color = status
  )
) +
  geom_point(
    size = 1.3,
    alpha = 0.8,
    na.rm = TRUE
  ) +
  geom_vline(
    xintercept = c(-lfc_thr, lfc_thr),
    linetype = "dashed"
  ) +
  geom_hline(
    yintercept = -log10(padj_thr),
    linetype = "dashed"
  ) +
  ggrepel::geom_text_repel(
    data = top10,
    aes(label = gene_symbol),
    size = 3,
    max.overlaps = 20
  ) +
  scale_color_manual(
    values = c(
      "Not significant" = "grey70",
      "Up" = "red",
      "Down" = "blue"
    )
  ) +
  labs(
    title = "MS vs Control — Volcano Plot",
    x = "log2 fold change",
    y = expression(-log[10]("adjusted p-value")),
    color = "Status"
  ) +
  theme_minimal(base_size = 12)

p_volcano
```

### Save the plot

```r
ggsave(
  file.path(assets_dir, "DEGs_Volcano.png"),
  p_volcano,
  width = 7,
  height = 5,
  dpi = 300
)
```

<p align="center">
  <img src="../assets/DEGs_Volcano.png" alt="Volcano plot of MS versus Control" width="900">
</p>

### How to interpret the volcano plot

Each point represents one gene.

- **Red points** = significantly upregulated genes in MS
- **Blue points** = significantly downregulated genes in MS
- **Grey points** = genes that do not meet both DEG criteria

Because the comparison is **MS versus Control**:

- genes on the **right side** have positive log2FC and higher expression in MS
- genes on the **left side** have negative log2FC and lower expression in MS
- genes higher on the plot have smaller adjusted p-values and therefore stronger statistical evidence

The dashed vertical lines represent the selected log2 fold-change threshold:

```text
log2FC = -0.5 and +0.5
```

The dashed horizontal line represents:

```text
padj = 0.05
```

Therefore, the selected DEGs are mainly found:

- **above the horizontal dashed line**, and
- **outside the two vertical dashed lines**

**Important:** A gene must meet both the adjusted p-value and log2 fold-change criteria to be classified as a DEG in this tutorial.

**Note**: When you have a small number of biological replicates (such as \(n = 2\) or \(n = 3\) per group), avoid a low |log2FC| cutoff (like 0.26 or 0.5) and instead sticking to a stricter threshold-typically |log2FC| > 1 (a 2-fold change).

---

# 22. What log2 Fold Change Means

The **log2 fold change (log2FC)** describes the direction and magnitude of the expression difference between two conditions.

In this tutorial, we compare:

```text
MS vs Control
```

Because **Control is the reference condition**:

- **positive log2FC** = higher expression in MS
- **negative log2FC** = lower expression in MS
- **log2FC = 0** = no estimated expression difference

> **Important:** The sign and size of the log2FC describe the estimated expression change. They do **not** tell us whether the change is statistically significant. For that, we also need the adjusted p-value (`padj`).

### Convert log2FC to fold change

To convert a log2 fold change into an ordinary fold change, use:

```text
Fold change = 2^(log2FC)
```

For MS vs Control, this fold change represents the estimated expression ratio:

```text
MS / Control
```

| log2FC | Fold change | Interpretation |
|---:|---:|---|
| +2.0 | 4.00 | Expression in MS is 4 times the Control level |
| +1.5 | 2.83 | Expression in MS is about 2.83 times the Control level |
| +1.0 | 2.00 | Expression in MS is twice the Control level |
| +0.5 | 1.41 | Expression in MS is about 41% higher |
| 0 | 1.00 | No estimated expression difference |
| -0.5 | 0.71 | Expression in MS is about 29% lower |
| -1.0 | 0.50 | Expression in MS is half the Control level |
| -1.5 | 0.35 | Expression in MS is about 65% lower |
| -2.0 | 0.25 | Expression in MS is 25% of the Control level |

A negative log2FC does **not** mean that gene expression is negative. It means that expression is lower in MS compared with the Control reference group.

### Calculate fold change in R

For example:

```r
2^1.5
```

gives approximately:

```text
2.83
```

and:

```r
2^(-1.5)
```

gives approximately:

```text
0.35
```

### Interpret log2FC together with padj

For this tutorial, a gene is included in our selected DEG list when it meets both criteria:

```text
padj < 0.05
|log2FC| > 0.5
```

For example:

| Gene | log2FC | padj | Interpretation |
|---|---:|---:|---|
| GeneA | +1.5 | 0.001 | Significantly upregulated in MS |
| GeneB | -2.0 | 0.03 | Significantly downregulated in MS |
| GeneC | +0.2 | 0.80 | Does not meet the DEG criteria |

### Self-check

A gene has a log2FC of `+1.8`, and another gene has a log2FC of `-1.3`.

Calculate their fold changes and explain what they mean biologically.

<details>
<summary>Check your answer</summary>

- `2^1.8 ≈ 3.48`  
  Expression in MS is approximately **3.48 times** the Control level.

- `2^(-1.3) ≈ 0.41`  
  Expression in MS is approximately **41% of the Control level**, or about **59% lower**.

Remember that these values describe the **direction and magnitude** of the expression change. The `padj` is still needed to determine whether the difference is statistically significant.

</details>

---
# 23. Heatmap of Top DEGs

We can visualize the expression patterns of the **most statistically significant differentially expressed genes (DEGs)** across the samples.

Here, we select up to the **top 50 DEGs**, ranked by adjusted p-value (`padj`), and display their VST-transformed expression values.

> If fewer than 50 genes meet the DEG criteria, all available DEGs will be shown.

```r
# ============================================================
# Heatmap of top 50 DEGs
# ============================================================

# Select up to the 50 most significant DEGs
top_deg_ids <- DEGs %>%
  filter(gene_id %in% rownames(vst_matrix)) %>%
  arrange(padj) %>%
  slice_head(n = 50) %>%
  pull(gene_id)

# Extract their VST-transformed expression values
top_deg_matrix <- vst_matrix[top_deg_ids, ]

# Scale expression values for each gene
top_deg_matrix_scaled <- t(
  scale(t(top_deg_matrix))
)
```

### Add gene symbols as row labels

The expression matrix is identified internally by Ensembl gene IDs. For easier interpretation, we will display the corresponding **gene symbols** on the heatmap.

```r
# Get gene symbols for the selected DEGs
deg_labels <- DEGs %>%
  filter(gene_id %in% top_deg_ids) %>%
  dplyr::select(gene_id, gene_symbol)

# Put the labels in the same order as the heatmap matrix
deg_labels <- deg_labels[
  match(top_deg_ids, deg_labels$gene_id),
  ,
  drop = FALSE
]

# Use the Ensembl ID if no gene symbol is available
heatmap_labels <- ifelse(
  is.na(deg_labels$gene_symbol) | deg_labels$gene_symbol == "",
  deg_labels$gene_id,
  deg_labels$gene_symbol
)
```

### Create and save the heatmap

```r
png(
  file.path(
    assets_dir,
    "bulkRNAseq_top50_DEGs_heatmap.png"
  ),
  width = 900,
  height = 1000
)

pheatmap(
  top_deg_matrix_scaled,
  annotation_col = annotation_col,
  labels_row = heatmap_labels,
  show_rownames = TRUE,
  fontsize_row = 7,
  main = "Top 50 DEGs"
)

dev.off()
```

<p align="center">
  <img src="../assets/bulkRNAseq_top50_DEGs_heatmap.png" alt="Heatmap of the top 50 DEGs" width="800">
</p>

### How to interpret the heatmap

- **Rows** represent the selected DEGs.
- **Columns** represent the samples.
- The sample annotation indicates whether each sample belongs to the **MS** or **Control** group.
- The colors represent the **relative expression of each gene across the samples**.

Because each gene is scaled separately:

- positive values indicate relatively higher expression for that gene
- negative values indicate relatively lower expression for that gene
- values around zero are close to that gene's average expression across the samples

Look for genes that show a consistent expression difference between the MS and Control samples.

Also examine whether samples from the same condition tend to show similar expression patterns.

> **Important:** These genes were already selected as DEGs based on the chosen `padj` and `|log2FC|` criteria. The heatmap is used to visualize their expression patterns; it is not an additional statistical test.

---

# 24. Heatmap of the 50 Most Variable Genes

Another way to explore the RNA-seq data is to visualize the genes that vary the most across all six samples.

Here, we select the **50 genes with the highest variance** in the VST-transformed expression data.

Unlike the previous DEG heatmap, these genes are selected based on **variability across samples**, not statistical significance.

```r
# ============================================================
# Heatmap of top 50 most variable genes
# ============================================================

# Calculate the variance of each gene across samples
gene_variances <- apply(vst_matrix, 1, var)

# Select the 50 genes with the highest variance
top_variable_genes <- head(
  names(sort(gene_variances, decreasing = TRUE)),
  50
)

# Extract these genes from the VST matrix
top_variable_matrix <- vst_matrix[top_variable_genes, ]

# Scale expression values for each gene
top_variable_matrix_scaled <- t(
  scale(t(top_variable_matrix))
)
```

### Add gene symbols as row labels

The rows of the VST expression matrix are identified by **Ensembl gene IDs**.

To make the heatmap easier to interpret, we will display the corresponding **gene symbols** when available.

```r
# Get gene symbols for the selected variable genes
variable_labels <- res_annot %>%
  filter(gene_id %in% top_variable_genes) %>%
  dplyr::select(gene_id, gene_symbol)

# Put the labels in the same order as the heatmap matrix
variable_labels <- variable_labels[
  match(top_variable_genes, variable_labels$gene_id),
  ,
  drop = FALSE
]

# Use the Ensembl ID if no gene symbol is available
variable_heatmap_labels <- ifelse(
  is.na(variable_labels$gene_symbol) |
    variable_labels$gene_symbol == "",
  variable_labels$gene_id,
  variable_labels$gene_symbol
)
```

The expression matrix still uses the original Ensembl IDs internally. The gene symbols are used only as labels in the heatmap.

### Why do we scale the genes?

Genes can have very different overall expression levels.

Scaling each gene allows us to focus on its **relative expression pattern across the samples** rather than its absolute expression level.

After scaling:

- positive values indicate relatively higher expression for that gene
- negative values indicate relatively lower expression for that gene
- values around zero are close to that gene's average expression across the samples

> **Important:** The colors in the heatmap represent relative expression within each gene. They do not represent raw read counts.

### Create and save the heatmap

```r
png(
  file.path(
    assets_dir,
    "bulkRNAseq_top50_variable_genes_heatmap.png"
  ),
  width = 900,
  height = 1000
)

pheatmap(
  top_variable_matrix_scaled,
  annotation_col = annotation_col,
  labels_row = variable_heatmap_labels,
  show_rownames = TRUE,
  fontsize_row = 7,
  main = "Top 50 most variable genes"
)

dev.off()
```

<p align="center">
  <img src="../assets/bulkRNAseq_top50_variable_genes_heatmap.png" alt="Heatmap of the top 50 most variable genes" width="800">
</p>

### How to interpret the heatmap

- **Rows** represent the 50 most variable genes.
- **Gene symbols** are shown when an annotation is available.
- If no gene symbol is available, the **Ensembl gene ID** is shown instead.
- **Columns** represent the samples.
- The sample annotation indicates whether each sample belongs to the **MS** or **Control** group.
- Samples with similar overall expression patterns may cluster together.
- Genes with similar expression patterns may also cluster together.

Compare this heatmap with the **PCA plot**, **sample similarity heatmap**, and **top DEG heatmap**.

Ask:

- Do samples from the same condition tend to cluster together?
- Do the MS and Control samples show different expression patterns?
- Is there a sample that behaves differently from the other samples in its group?
- Are the patterns similar to those observed in the top DEG heatmap?

**Important:** The **most variable genes are not necessarily DEGs**. A gene can vary strongly across samples without showing a statistically significant difference between MS and Control. Variability and differential expression are different concepts.

---

# 25. Prepare Gene Lists for Enrichment Analysis

Differential expression analysis tells us **which genes change**, but enrichment analysis helps us investigate **which biological functions or pathways are represented among those genes**.

For enrichment analysis, we need two gene lists:

1. the **DEG list** = genes that met our differential-expression criteria
2. the **background gene list** = genes that were tested in the RNA-seq analysis and could potentially have been selected as DEGs

It is important that both lists use the **same type of gene identifier**.

In this tutorial, we will use **Entrez Gene IDs**.

```r
# ============================================================
# Prepare gene lists for enrichment analysis
# ============================================================

# Entrez IDs of the selected DEGs
deg_entrez <- DEGs %>%
  filter(!is.na(ENTREZID)) %>%
  pull(ENTREZID) %>%
  unique()

# Entrez IDs of genes included in the tested gene background
background_entrez <- res_annot %>%
  filter(
    !is.na(padj),
    !is.na(ENTREZID)
  ) %>%
  pull(ENTREZID) %>%
  unique()
```

### Check the gene lists

```r
length(deg_entrez)
length(background_entrez)
```

The first number tells you how many DEGs have a valid Entrez ID.

The second number tells you how many tested genes are available as the **background gene set**.

> **Why do we need a background gene list?**  
> Enrichment analysis asks whether a biological pathway or functional category is represented among the DEGs **more often than expected based on the genes that could have been detected in this experiment**.

Therefore, the background should represent the genes that were actually tested in the RNA-seq analysis, rather than every gene in the genome.

**Important:** The DEG list and the background list must use the same identifier type. In this tutorial, both lists use **Entrez Gene IDs**.


---
# 26. GO Biological Process Enrichment Analysis

Differential expression analysis identifies individual genes that change between MS and Control. We may also want to know whether groups of these genes are associated with particular **biological processes**.

For this, we perform **Gene Ontology (GO) enrichment analysis**, focusing on the **Biological Process (BP)** category.

Because the DEGs can be either upregulated or downregulated in MS, we first separate the two groups.

In this comparison:

```text
positive log2FC  = higher expression in MS
negative log2FC  = lower expression in MS
```

## Prepare the gene lists

```r
# ============================================================
# Prepare gene lists for GO enrichment
# ============================================================

# Upregulated genes in MS
up_entrez <- DEGs %>%
  filter(
    log2FoldChange > lfc_thr,
    !is.na(ENTREZID)
  ) %>%
  pull(ENTREZID) %>%
  unique()

# Downregulated genes in MS
down_entrez <- DEGs %>%
  filter(
    log2FoldChange < -lfc_thr,
    !is.na(ENTREZID)
  ) %>%
  pull(ENTREZID) %>%
  unique()

# Background genes
background_entrez <- res_annot %>%
  filter(
    !is.na(padj),
    !is.na(ENTREZID)
  ) %>%
  pull(ENTREZID) %>%
  unique()

length(up_entrez)
length(down_entrez)
length(background_entrez)
```

The same background gene list is used for both enrichment analyses.

---

## GO enrichment of upregulated genes

We first test whether particular GO Biological Process terms are overrepresented among the genes that are **upregulated in MS**.

```r
# ============================================================
# GO Biological Process enrichment: upregulated genes
# ============================================================

ego_up <- clusterProfiler::enrichGO(
  gene = up_entrez,
  universe = background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)

ego_up_df <- as.data.frame(ego_up)

head(ego_up_df)
```

Save the enrichment results:

```r
write_tsv(
  ego_up_df,
  file.path(
    out_dir,
    "GO_BP_upregulated_MS.tsv"
  )
)
```

### Visualize the enriched biological processes

```r
# ============================================================
# GO dot plot: upregulated genes
# ============================================================

p_go_up <- enrichplot::dotplot(
  ego_up,
  showCategory = 15
) +
  ggtitle("GO Biological Process — Upregulated in MS")

p_go_up
```

Save the plot:

```r
ggsave(
  file.path(
    assets_dir,
    "GO_BP_upregulated_MS.png"
  ),
  p_go_up,
  width = 8,
  height = 6,
  dpi = 300
)
```

<p align="center">
  <img src="../assets/GO_BP_upregulated_MS.png" alt="GO Biological Process enrichment of upregulated genes" width="750">
</p>

---

## GO enrichment of downregulated genes

We can perform the same enrichment analysis for genes that are **downregulated in MS**.

```r
# ============================================================
# GO Biological Process enrichment: downregulated genes
# ============================================================

ego_down <- clusterProfiler::enrichGO(
  gene = down_entrez,
  universe = background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)

ego_down_df <- as.data.frame(ego_down)

nrow(ego_down_df)
```

For this dataset, no GO Biological Process terms passed the enrichment criteria for the downregulated gene list.

Therefore, there are **no statistically significant enriched GO terms to visualize** for the downregulated genes.

> **Important:** The absence of significant enrichment is a valid result. It does not mean that the downregulated genes have no biological function. It means that, using the selected gene list, background, and statistical thresholds, no GO Biological Process was significantly overrepresented.

---

## How to interpret the GO enrichment plot

The dot plot therefore shows the enriched biological processes associated with the genes that are **upregulated in MS**.

Each dot represents one enriched GO Biological Process.

Look at:

- the **GO term name** to identify the biological process
- the **GeneRatio** to see how strongly the process is represented in the upregulated gene list
- the **Count** to see how many upregulated genes contribute to the GO term
- the **adjusted p-value** to assess the statistical evidence for enrichment

Focus on the overall biological patterns rather than interpreting one GO term in isolation.

Ask:

- Which biological processes are enriched among the upregulated genes?
- Do several related GO terms point toward a common biological theme?
- How might these processes relate to the biological differences between MS and Control microglia?

**Important:** Enrichment among upregulated genes means that genes associated with these biological processes are **overrepresented among genes with higher expression in MS**. It does not by itself prove that the entire biological process is activated.

---
### Self-check before WZ1

Before attending the practical session, check whether you can answer the following questions:

- [ ] Can I explain what information is stored in the four lines of a **FASTQ record**?
- [ ] Can I explain what a **Phred quality score** represents?
- [ ] Can I calculate a Phred score from an ASCII character and relate it to sequencing error probability?
- [ ] Can I explain what **alignment/mapping** means and why RNA-seq reads are mapped to a reference genome?
- [ ] Can I name a suitable RNA-seq alignment tool?
- [ ] Do I know what a **BAM file** contains?
- [ ] Can I explain what a **GTF annotation file** contains and how it differs from a reference genome FASTA file?
- [ ] Do I understand how aligned reads are converted into **gene-level raw counts** and a count matrix?
- [ ] Can I explain what the **rows, columns, and values** of a gene-level count matrix represent?
- [ ] Can I explain why the **sample order in the count matrix must match the sample metadata**?
- [ ] Can I explain what **library size** means and why library sizes may differ between samples?
- [ ] Can I explain why raw RNA-seq counts need to be **normalized** before samples are compared?
- [ ] Do I understand why DESeq2 requires **raw counts** as input rather than manually normalized counts?
- [ ] Can I explain what a DESeq2 **size factor** represents?
- [ ] Can I interpret the direction and magnitude of a **log2 fold change (log2FC)**?
- [ ] Can I convert a log2FC into an ordinary **fold change** and explain its biological meaning?
- [ ] Do I understand the difference between a **p-value** and an **adjusted p-value (`padj`)**?
- [ ] Can I explain why multiple-testing correction is necessary when thousands of genes are tested?
- [ ] Can I use both `padj` and `|log2FC|` to decide whether a gene meets the specified **DEG criteria**?
- [ ] Can I interpret the main features of an **MA plot**?
- [ ] Can I interpret the general pattern of a **PCA plot** and recognize a sample that behaves differently from the others?
- [ ] Can I interpret a **sample similarity heatmap** and explain what a high correlation between two samples means?
- [ ] Can I explain possible biological and technical reasons for unexpected sample clustering?
- [ ] Do I understand why a sample should not be excluded based on a single plot alone?
- [ ] Can I explain the difference between a heatmap of the **most variable genes** and a heatmap of the **top DEGs**?
- [ ] Can I explain, at a basic level, what **GO Biological Process enrichment analysis** tells us?
- [ ] Can I follow the provided R workflow and explain the purpose of the main analysis steps?

> If you cannot confidently answer some of these questions, return to the corresponding section of the tutorial before WZ1.