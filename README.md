# Germline Variant Calling and Annotation Pipeline: NA12878 (chr20), Benchmarked Against GIAB

A Bash pipeline that calls small germline variants (SNVs and indels) from Illumina short reads, measures its own accuracy against the Genome in a Bottle (GIAB) truth set, and annotates the variants with their predicted effect on genes (SnpEff) and their reported clinical significance (ClinVar).

This was a learning project: the aim was to build and understand every step of a clinical-style variant analysis workflow myself, from a reference genome and raw reads through to a benchmarked, annotated variant list.

---

## Overview

The pipeline analyses the GIAB reference sample **NA12878 (HG001)**. To fit the storage and compute of a laptop, it works on a **2 Mb region of chromosome 20 (chr20:10,000,000–12,000,000, GRCh38)** at **~30x** coverage.

Reads were taken from GIAB's 300x alignment, downsampled to 30x, converted back to FASTQ and **re-aligned from scratch** with BWA-MEM. After quality control, duplicate marking and variant calling with bcftools, the calls were compared with the GIAB v4.2.1 truth set inside GIAB's high-confidence regions. All variants that passed filtering were then annotated with SnpEff and ClinVar.

**Results:**

- **Accuracy:** the pipeline found **3,059 of 3,086** true variants (**recall 99.1%**), and only **4** of its calls were false (**precision 99.9%**). SNVs reached **99.6% recall**; indels were harder at **96.5%**, mostly because many sit in repetitive DNA.
- **Annotation:** of 3,375 PASS variants, only **7 change a protein-coding sequence** (3 missense, 4 synonymous), in the genes *ANKEF1*, *SLX4IP* and *JAG1*. **None has a HIGH predicted impact.** 18 variants are listed in ClinVar, **all classified Benign**, which is what is expected for a healthy individual.

---

## Data

| Data | Source | Details |
|---|---|---|
| Reference genome | UCSC hg38 (`chr20.fa.gz`) | GRCh38 chromosome 20 only; 64,444,167 bp; uses `chr20` naming |
| Sequencing reads | GIAB, NA12878 / HG001, Illumina HiSeq 300x, aligned to GRCh38 (Novoalign) | Only the target region was fetched from the remote BAM using its index |
| Truth set | GIAB NISTv4.2.1, GRCh38 | Benchmark VCF + high-confidence regions (BED) for chromosomes 1–22 |
| Gene annotation | SnpEff database `GRCh38.mane.1.5.refseq` | MANE Select v1.5: one agreed transcript per protein-coding gene, with RefSeq (`NM_`) IDs |
| Clinical significance | NCBI ClinVar, GRCh38 VCF (file dated 2026-11-08) | Public archive of variant classifications submitted by clinical and research labs |

**NA12878** is one of the most thoroughly characterised human genomes. GIAB publishes a "truth set" of its variants, so any pipeline run on its reads can be scored, the standard way clinical and research labs validate variant calling pipelines.

**About the reference:** 0.8% of chr20 (499,586 bp) is unknown sequence (`N`), and 53.5% of the known sequence is soft-masked repeats (lowercase in the FASTA).

---

## Pipeline

The work is split into two scripts, each run in its own conda environment.

### Part 1: variant calling and benchmarking (`script/run_pipeline.sh`)

```
Reference (UCSC chr20) ──► bwa index + samtools faidx ─────────────────┐
                                                                       │
GIAB 300x BAM (remote) ──► fetch chr20:10–12 Mb ──► keep 10% (~30x)    │
        ──► collate ──► FASTQ (R1, R2) ──► FastQC                      │
                              │                                        │
                              └──────────► bwa mem ◄───────────────────┘
                                              │
                         fixmate ──► sort ──► markdup ──► index
                                              │
                         bcftools mpileup + call ──► raw VCF
                                              │
                         bcftools filter (QUAL<30 or DP<10 → lowQual)
                                              │
     GIAB truth VCF + confident BED ──► restrict both to confident regions
                                              │
                         bcftools norm (left-align, split multiallelic)
                                              │
                         bcftools isec ──► TP / FN / FP ──► summary table
```

| # | Step | Tool | Why |
|---|---|---|---|
| 1 | Download and index the reference | `wget`, `bwa index`, `samtools faidx` | BWA needs its index to place reads; bcftools needs `.fai` to look up reference bases |
| 2 | Fetch the target region from GIAB's BAM | `samtools view -X` with a local `.bai` | Downloads only ~350 MB instead of the full ~500 GB file |
| 3 | Downsample 300x → ~30x | `samtools view -s 42.1` | 30x is typical for clinical genomes; the seed (42) makes it reproducible |
| 4 | Convert back to paired FASTQ | `samtools collate`, `samtools fastq` | Discards GIAB's alignment so the reads can be re-aligned independently |
| 5 | Read quality control | `fastqc` | Checks read quality before alignment |
| 6 | Align to the reference | `bwa mem` (with read group `SM:NA12878`) | Places each read pair on chr20 |
| 7 | Prepare the alignment | `samtools fixmate -m`, `sort`, `markdup`, `index` | Adds mate information, sorts by position, marks PCR duplicates |
| 8 | Call variants | `bcftools mpileup -q 20 -Q 20 -a AD,DP` + `bcftools call -mv` | Ignores poorly mapped reads (MAPQ < 20) and low-quality bases |
| 9 | Filter | `bcftools filter -s lowQual -e 'QUAL<30 \|\| INFO/DP<10'` | Labels low-confidence calls instead of deleting them |
| 10 | Restrict to GIAB confident regions | `awk`, `bcftools view -R` | Scores only where GIAB is confident of the true answer |
| 11 | Normalise both call sets | `bcftools norm -m -any` | Left-aligns indels and splits multiallelic sites so equivalent variants match |
| 12 | Compare with the truth | `bcftools isec` | Sorts every variant into true positive, false negative or false positive |

### Part 2: annotation (`script/run_annotation.sh`)

```
Filtered VCF (3,441 calls) ──► keep PASS (3,375)
                                     │
                                     ▼
                          SnpEff (MANE 1.5 RefSeq) ──► + gene, effect, impact, HGVS
                                     │
ClinVar GRCh38 VCF ──► cut to region ──► rename 20 → chr20
                                     │
                                     ▼
                          bcftools annotate ──► + ClinVar verdict, review status, disease
                                     │
                                     ▼
                          summary: impact counts + ClinVar verdicts
```

| # | Step | Tool | Why |
|---|---|---|---|
| 1 | Keep PASS variants | `bcftools view -f PASS` | Annotates all passing calls, not only those in GIAB's confident regions (a real patient has no truth set) |
| 2 | Predict effects on genes | `snpEff GRCh38.mane.1.5.refseq` | Adds an `ANN` field: gene, region (exon, intron, intergenic…), effect (missense, synonymous…), impact class and HGVS names |
| 3 | Download ClinVar | `wget` | GRCh38 VCF and its index from NCBI |
| 4–5 | Prepare ClinVar | `bcftools view -r`, `bcftools annotate --rename-chrs` | Keeps only the target region and renames `20` → `chr20`; ClinVar (NCBI) and the UCSC reference name chromosomes differently, so without this nothing would match |
| 6 | Add clinical significance | `bcftools annotate -c INFO/CLNSIG,INFO/CLNREVSTAT,INFO/CLNDN` | Copies ClinVar's verdict, review status and assessed condition onto matching variants (same position, REF and ALT) |
| 7 | Summarise | `bcftools query`, `sort \| uniq -c` | Counts impacts and ClinVar verdicts into `results/annotation/annotation_summary.txt` |

---

## Results

### Read and alignment QC

| Metric | Value |
|---|---|
| Reads fetched (region, 300x) | 3,963,323 |
| Reads after downsampling (~30x) | 397,597 |
| Read pairs used for alignment | 198,257 (1,083 reads without a partner in the region were set aside) |
| Read length | 148 bp, paired-end |
| Reads mapped | **99.57%** |
| Properly paired | **98.92%** |
| Duplicate rate | **0.09%** (342 reads) |
| Split (supplementary) alignments | 489 |

The duplicate rate is low partly because random downsampling from 300x to 30x removes most copies of duplicated fragments.

As a consistency check, properly paired primary reads split exactly evenly between the forward and reverse strands (196,125 each), as expected when every pair has one read from each DNA strand.

### Variant calls (whole 2 Mb region)

| | Raw calls | After filtering (PASS) |
|---|---|---|
| SNVs | 2,851 | 2,812 |
| Indels | 590 | 563 |
| **Total** | **3,441** | **3,375** |

Of the 66 calls labelled `lowQual`, 62 were heterozygous. Weak or false calls usually affect only some reads at a position, so they tend to look heterozygous. Indels were filtered about three times more often than SNVs (4.6% vs 1.4%).

### Benchmark against GIAB v4.2.1

GIAB's high-confidence regions cover **1,952,263 bp (97.6%)** of the target region. Only PASS variants inside these regions were scored.

| Type | True positives | False negatives (missed) | False positives (false calls) | Precision | Recall | F1 |
|---|---|---|---|---|---|---|
| SNVs | 2,642 | 12 | 2 | 99.92% | 99.55% | 99.7% |
| Indels | 417 | 15 | 2 | 99.52% | 96.53% | 98.0% |
| **All** | **3,059** | **27** | **4** | **99.87%** | **99.13%** | **99.5%** |

- **Precision** = TP / (TP + FP): of the variants the pipeline reported, the share that are real.
- **Recall** = TP / (TP + FN): of the real variants, the share the pipeline found.

The summary table is written automatically to `results/benchmark_summary.txt`.

#### Interpretation

- **SNVs** are called with very high accuracy on both measures.
- **Indels are the main weakness**: they make up only 14% of true variants but more than half of the missed ones. Many indels lie in tandem repeats (for example, a deletion of one `AAAT` unit in a long `AAAT` repeat), where reads are harder to align and repeat lengths harder to count.
- **Errors cluster in difficult DNA.** The non-confident 2.4% of the region contained 10% of the PASS calls (337 of 3,375). GIAB excludes these regions because the true answer is uncertain, and this is where short-read pipelines are least reliable.
- **Normalisation mattered.** `bcftools norm` rewrote 391 of the pipeline's records (mostly indels in repeats). Without it, many correct indels would have been scored as errors only because they were written differently from the truth set.
- **Genotypes were also checked.** Of the 3,059 matched variants, 9 had the wrong genotype (99.7% concordance); 8 of these were homozygous variants called heterozygous, the typical error when some reads carrying the variant are misaligned (for example, in a tandem repeat at chr20:10,002,513).

### Annotation

SnpEff processed the 3,375 PASS records as 3,416 variants (41 sites carry two different alternative alleles) and produced 3,607 annotations, with no warnings or errors.

**Predicted impact** (most severe annotation per variant):

| Impact | Meaning | Variants |
|---|---|---|
| HIGH | Likely to disrupt the protein (stop-gain, frameshift, splice-site…) | **0** |
| MODERATE | May change protein function (e.g. missense) | **3** |
| LOW | Unlikely to change the protein (e.g. synonymous) | **5** |
| MODIFIER | Outside protein-coding sequence; effect hard to predict | **3,367** |

**Where the variants fall** (all annotations, from the SnpEff report):

| Region | Annotations | Share |
|---|---|---|
| Intergenic (between genes) | 2,801 | 77.7% |
| Intron | 650 | 18.0% |
| Upstream of a gene | 95 | 2.6% |
| Downstream of a gene | 35 | 1.0% |
| 3′ UTR | 16 | 0.4% |
| 5′ UTR | 3 | 0.1% |
| **Exon (coding)** | **7** | **0.2%** |

**The 7 coding variants** (all heterozygous, `0/1`):

| Position (chr20) | Gene | DNA change | Protein change | Effect | ClinVar |
|---|---|---|---|---|---|
| 10,038,445 | *ANKEF1* | c.144A>G | p.Gly48Gly | synonymous | not listed |
| 10,049,540 | *ANKEF1* | c.971T>A | p.Leu324Gln | **missense** | not listed |
| 10,051,765 | *ANKEF1* | c.1746T>G | p.Ala582Ala | synonymous | not listed |
| 10,622,678 | *SLX4IP* | c.526A>G | p.Lys176Glu | **missense** | not listed |
| 10,623,102 | *SLX4IP* | c.950G>A | p.Arg317Gln | **missense** | not listed |
| 10,639,738 | *JAG1* | c.3417T>C | p.Tyr1139Tyr | synonymous | Benign (multiple submitters, no conflicts) |
| 10,652,589 | *JAG1* | c.765C>T | p.Tyr255Tyr | synonymous | Benign (multiple submitters, no conflicts) |

*JAG1* is read from the reverse (−) strand, so its HGVS letters are the complements of the VCF letters (VCF `A>G` = `c.3417T>C`).

**ClinVar:** the region contains 4,146 ClinVar entries, but only **18** of NA12878's variants match one, and **all 18 are Benign**: 13 in and around *JAG1* (assessed for Alagille syndrome and congenital heart disease) and 5 in *SNAP25* (assessed for congenital myasthenic syndrome 18). Twelve of the 18 have a two-star review status (multiple submitters, no conflicts).

#### Interpretation

- **The findings fit a healthy individual:** no HIGH-impact variants and no Pathogenic or Likely pathogenic ClinVar matches.
- **Few coding variants because the region is gene-poor.** 78% of variants are intergenic. The genome-wide average of ~1.5% coding sequence does not apply evenly to every 2 Mb stretch.
- **Annotation quality checks agree with the benchmark.** The transition/transversion ratio is 2.26, close to the ~2.0–2.1 expected for real whole-genome variants (random errors would pull it towards ~0.5). The heterozygous/homozygous counts (2,360 / 1,015) match the VCF.
- **The disease name in ClinVar is not a diagnosis.** `CLNDN=Alagille syndrome` means a lab assessed the variant while testing for that condition, and here concluded it was Benign.
- **"Not in ClinVar" does not mean benign.** The 3 missense variants have no ClinVar classification; judging them would need population frequency data (gnomAD) and functional predictions.
- **SnpEff's "variant rate" is misleading here.** It reports one variant per ~18,900 bases because it divides by the whole of chr20 (64 Mb). Over the 2 Mb actually analysed, the rate is about **one variant per 585 bases**.

---

## Repository structure

```
variant-calling-pipeline/
├── script/
│   ├── run_pipeline.sh                   # Part 1: download → align → call → benchmark
│   └── run_annotation.sh                 # Part 2: PASS → SnpEff → ClinVar → summary
├── results/
│   ├── benchmark_summary.txt             # TP / FN / FP table
│   ├── NA12878_R1_fastqc.html            # FastQC reports
│   ├── NA12878_R2_fastqc.html
│   ├── bwa_mem.log                       # alignment log
│   └── annotation/
│       ├── annotation_summary.txt        # impact and ClinVar verdict counts
│       ├── SnpEff_summary.html           # SnpEff report (open in a browser)
│       └── SnpEff_summary.genes.txt      # per-gene variant counts
└── README.md
```

Raw and intermediate data (reference, BAM, FASTQ and VCF files, the GIAB truth set, ClinVar) are not stored in the repository because of their size. The scripts download or regenerate all of them.

---

## How to run

### Requirements

Two conda environments are used, so that SnpEff's Java dependencies stay separate from the alignment and calling tools.

| Environment | Tool | Version |
|---|---|---|
| `variant_calling` | bwa | 0.7.19 |
| | samtools | 1.24 |
| | bcftools | 1.24 |
| | FastQC | 0.13.0 |
| `Annotation` | SnpEff | 5.4c |
| | bcftools | 1.25 |

```bash
conda create -n variant_calling -c conda-forge -c bioconda bwa samtools bcftools fastqc
conda create -n Annotation -c conda-forge -c bioconda snpeff bcftools

conda activate Annotation
snpEff download GRCh38.mane.1.5.refseq     # once: the SnpEff gene database
```

### Run

From the project root folder:

```bash
conda activate variant_calling
bash script/run_pipeline.sh

conda activate Annotation
bash script/run_annotation.sh
```

Every step checks whether its output already exists and skips it if so, so the scripts can be safely re-run. A first run of Part 1 downloads about 520 MB (reference, region of the GIAB BAM and its index, truth set) and takes roughly 20–30 minutes, most of it fetching reads from the GIAB server. Part 2 downloads ClinVar (~180 MB) and takes a few minutes.

Both scripts use `set -euo pipefail`, so they stop at the first error instead of continuing with missing or broken files.

---

## Limitations

- **Small region:** 2 Mb of one chromosome. Accuracy on the whole genome, especially in difficult regions, would be lower.
- **chr20-only reference:** reads that truly belong elsewhere can be forced onto chr20. Aligning to the full genome would be more accurate.
- **Reads were re-extracted from an existing alignment** rather than taken from raw sequencer output, so reads that GIAB's aligner could not place near this region were not included.
- **Simple hard filters** (QUAL and depth only); production pipelines use richer filters or models.
- **Comparison by `bcftools isec`** matches variants on position and alleles only. Genotypes were compared separately (99.7% concordance), but standard benchmarking tools (`hap.py`, `rtg vcfeval`) also handle complex indel representations; scores with those tools may be slightly lower.
- **Annotation uses MANE transcripts only:** one transcript per protein-coding gene. Effects on other transcripts and on non-coding genes are not reported.
- **ClinVar matching is exact:** a variant must have the same position, REF and ALT. The PASS variants were not normalised before matching, so a differently written indel could be missed.
- **No population frequencies yet:** without gnomAD, variants absent from ClinVar (including the 3 missense variants) cannot be classified.
- **A harmless header warning** (`MQ should be declared as Type=Float`) appears with this combination of bcftools/htslib versions and does not affect results.

---

## Possible next steps

- Add **gnomAD** population frequencies, and compare SnpEff with **Ensembl VEP**
- Normalise variants (`bcftools norm`) before ClinVar matching
- Benchmark with **hap.py** or **rtg vcfeval** for genotype-aware scores
- Compare callers: **GATK HaplotypeCaller** and **DeepVariant** versus bcftools, especially for indels
- Use the kept 300x data to test how **coverage** (for example 10x, 30x, 60x) affects accuracy
- Scale up to **all of chromosome 20** or the whole genome
- Package the tools with **Docker** and re-write the pipeline in **Nextflow** (or run nf-core/sarek) for parallel, resumable runs

---

## Acknowledgements

Data from the **Genome in a Bottle Consortium** (NIST), the **UCSC Genome Browser** and **NCBI ClinVar**. Variant effects predicted with **SnpEff** using the **MANE** transcript set (NCBI and EMBL-EBI).
