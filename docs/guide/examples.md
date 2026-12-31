# Example Workflows

These walkthroughs reproduce two complete filamentous fungal runs we used to validate AnnoRefine on real public RNA-seq datasets:

1. **Illumina short-read RNA-seq**: *Neurospora crassa* OR74A (NC12) — `denovo`, `utrs`, and `bam2hints`
2. **Oxford Nanopore (ONT) long-read cDNA**: *Aspergillus niger* CBS 513.88 — `denovo -L`

All commands assume `annorefine`, `samtools`, and the relevant aligner (`hisat2` or `minimap2`) are on your `PATH`. Run them in a scratch directory outside your repository.

---

## 1. Illumina Short-Read Workflow — *Neurospora crassa* NC12

### Dataset

| Component | Accession / Source | Details |
|---|---|---|
| Reference genome & GFF3 | NCBI RefSeq `GCF_000182925.2` (NC12) | 41.1 Mb, 21 contigs, GC 48.2%, 9,757 coding genes (10,812 mRNAs) |
| RNA-seq reads | SRA `SRR12424535` | Paired-end Illumina, `RF`-stranded (`fr-firststrand`) |
| Subset used for benchmark | First 5,000,000 read pairs | 97.42% overall HISAT2 alignment rate (6,628 RefSeq genes ≥10× mean CDS depth) |

### Step 1: Download the Public Data

Using NCBI `datasets` (or direct RefSeq FTP) and SRA Toolkit (`fasterq-dump`):

```bash
mkdir -p ncrassa-demo && cd ncrassa-demo

# Download reference genome + GFF3 (NCBI RefSeq GCF_000182925.2)
datasets download genome accession GCF_000182925.2 --include genome,gff3 --filename nc12.zip
unzip -o nc12.zip
cp ncbi_dataset/data/GCF_000182925.2/GCF_000182925.2_NC12_genomic.fna nc12.fna
cp ncbi_dataset/data/GCF_000182925.2/genomic.gff nc12.gff3

# Download 5M paired-end reads from SRR12424535 (omit -X to use all reads)
fasterq-dump --split-files -X 5000000 SRR12424535
```

### Step 2: Align with HISAT2

```bash
hisat2-build -p 4 nc12.fna nc12_idx

hisat2 -p 4 --max-intronlen 5000 \
    -x nc12_idx \
    -1 SRR12424535_1.fastq \
    -2 SRR12424535_2.fastq \
    | samtools sort -@ 4 -o nc12_rnaseq.bam

samtools index nc12_rnaseq.bam
```

*Note: Adding `--rna-strandness RF` is optional for AnnoRefine (which reads pair orientation flags directly for `RF`/`FR`), though it also populates `XS:A` tags if you use the BAM with other tools.*

### Step 3: Run AnnoRefine Commands

```bash
# 1. Standalone de novo coding gene prediction
annorefine denovo \
    -f nc12.fna \
    -b nc12_rnaseq.bam \
    -o denovo.gff3 \
    --stranded RF \
    -t 4

# 2. Refine UTRs on the existing RefSeq annotation (auto-detects RF)
annorefine utrs \
    -f nc12.fna \
    -g nc12.gff3 \
    -b nc12_rnaseq.bam \
    -o refined.gff3 \
    -t 4

# 3. Generate Augustus/GeneMark hints
annorefine bam2hints \
    -i nc12_rnaseq.bam \
    -o hints.gff \
    --stranded RF \
    -t 4
```

### Observed Runtime & Results

Measured with 4 threads (`-t 4`) on the 5M-pair *N. crassa* NC12 BAM (9,741,767 alignments):

| Command | Wall Time | Peak RSS | Key Output Summary |
|---|---:|---:|---|
| `annorefine denovo --stranded RF -t 4` | **6.2 s** | **47 MiB** | 6,502 gene models (5,431 multi-exon, 1,071 single-exon) |
| `annorefine utrs -t 4` | **6.6 s** | **137 MiB** | Auto-detected `RF`; 9,757 genes processed, 0 failed; 514 5'UTR & 388 3'UTR extensions, 6,234 5'UTR & 5,155 3'UTR trims, 174 structure updates |
| `annorefine bam2hints --stranded RF -t 4` | **16.3 s** | **2.1 GiB** | 186,536 hints written from 9.74M alignments |

`annorefine denovo` accuracy evaluated against RefSeq NC12 coding annotations (6,628 expressed genes at ≥10× mean CDS depth), compared with StringTie3 transcripts converted with longest-ORF calling:

| Metric | `annorefine denovo` | `StringTie3` fungal (`-g 10 -c 3 -j 2 -f 0.1`, +ORF) | `StringTie3` default (+ORF) |
|---|---:|---:|---:|
| Predicted genes (multi / single) | **6,502** (5,431 / 1,071) | 5,840 (5,094 / 746) | 7,833 (6,870 / 963) |
| Base CDS Sn (≥10×) / Pr / F1 | **91.3%** / 98.1% / **94.2%** | 79.0% / **98.4%** / 87.5% | 83.7% / 95.9% / 83.4% |
| Base Exons Sn (≥10×) / Pr / F1 | **85.9%** / 93.3% / **89.0%** | 76.6% / **94.8%** / 84.5% | 81.9% / 88.6% / 79.1% |
| Introns Sn (≥10×) / Pr | **86.2%** / 93.7% | 81.7% / **95.6%** | 85.5% / 85.7% |
| IntronChain Sn (≥10×) / Pr | **68.8%** / 82.9% | 66.8% / **85.6%** | 65.1% / 68.3% |
| Exact CDS count | **5,540** | 4,796 | 5,298 |
| Exact CDS Sn (all / ≥10×) / Pr | **56.8%** / **83.4%** / **85.2%** | 49.2% / 72.2% / 82.1% | 54.3% / 73.9% / 67.6% |
| Locus 1-to-1 | 92.1% (5,987) | **93.3%** (5,446) | 81.9% (6,416) |
| Fused / AntiOnly / Intergenic | 2.9% / 2.3% / 1.6% | **2.8%** / **1.9%** / 1.7% | 3.5% / 4.4% / 7.4% |

---

## 2. ONT Long-Read Workflow — *Aspergillus niger* CBS 513.88

### Dataset

| Component | Accession / Source | Details |
|---|---|---|
| Reference genome & GFF3 | NCBI RefSeq `GCF_000002855.4` (`ASM285v2`) | 34.4 Mb, 14,058 coding genes (8,107 ≥3×, 6,168 ≥10× mean CDS depth) |
| ONT RNA-seq reads | SRA `SRR38176233` (`PRJNA1455216`) | 2,258,395 WT ONT cDNA reads; median length 981 bp (p90 1,825 bp) |
| Alignment diagnostics | `minimap2 -ax splice -G 5k` | 2,079,768 primary mapped (92.1%), 79.8% spliced, `ts:A` tag on 99.6% of spliced reads (98.3% strand concordance vs RefSeq) |

### Step 1: Download the Public Data

```bash
mkdir -p aniger-ont-demo && cd aniger-ont-demo

# Download reference genome + GFF3 (NCBI RefSeq GCF_000002855.4)
datasets download genome accession GCF_000002855.4 --include genome,gff3 --filename aniger.zip
unzip -o aniger.zip
cp ncbi_dataset/data/GCF_000002855.4/GCF_000002855.4_ASM285v2_genomic.fna ref.fna
cp ncbi_dataset/data/GCF_000002855.4/genomic.gff ref.gff3

# Download ONT cDNA reads from SRR38176233
fasterq-dump SRR38176233
```

### Step 2: Align with minimap2

Use `-ax splice` and cap the intron length (`-G 5k`) for fungal genomes:

```bash
minimap2 -ax splice -G 5k -t 4 ref.fna SRR38176233.fastq \
    | samtools sort -@ 4 -o ont_rnaseq.bam

samtools index ont_rnaseq.bam
```

*Tip: On very large ONT FASTQ files in resource-limited environments, you can split the FASTQ into chunks, align each chunk with `minimap2 -ax splice -G 5k`, sort each, and combine them with `samtools merge -@ 4 ont_rnaseq.bam part_*.bam` before indexing.*

### Step 3: Run `annorefine denovo -L`

```bash
annorefine denovo \
    -f ref.fna \
    -b ont_rnaseq.bam \
    -o denovo_ont.gff3 \
    -L \
    -t 4
```

This automatically applies the ONT defaults (`--min-coverage 2 --min-novel-coverage 3 --min-splice-support 2`), reads `ts:A` / `XS:A` strand tags, corrects ±5 bp splice jitter, stitches multi-kb fungal transcripts, and produces identical output regardless of thread count (`-t 1` matches `-t 4`).

### Observed Runtime & Results

Measured with 4 threads (`-t 4`) against RefSeq *A. niger* CBS 513.88 (14,058 coding genes; StringTie3 transcripts converted with longest-ORF calling for an apples-to-apples CDS comparison):

| Metric | `annorefine denovo -L` | `StringTie3 -L` fungal (`-g 10 -c 3 -j 2 -f 0.1`, +ORF) | `StringTie3 -L` default (+ORF) | `annorefine denovo` short-read (`2/3/2`) |
|---|---:|---:|---:|---:|
| Wall time (`-t 4`) | **13.2 s** | 51.9 s | 53.7 s | 16.4 s |
| Peak RSS (`-t 4`) | 38.8 MiB | **19.4 MiB** | **19.2 MiB** | 36.8 MiB |
| Predicted genes (multi / single) | 7,257 (6,172 / 1,085) | 6,693 (5,850 / 843) | 7,394 (6,541 / 853) | 7,048 (6,032 / 1,016) |
| Base CDS Sn (≥3× / ≥10×) | 77.6% / 83.9% | 76.0% / 84.2% | **78.3%** / **84.8%** | 74.9% / 79.3% |
| Base CDS Pr / F1 (≥3×) | 94.9% / **84.2%** | **95.3%** / 84.0% | 94.7% / 83.7% | 94.6% / 82.3% |
| Base Exons Pr / F1 (≥3×) | **65.6%** / **71.6%** | 61.5% / 69.4% | 61.2% / 68.3% | 61.8% / 69.0% |
| Introns Sn (≥3× / ≥10×) / Pr | 58.7% / **67.4%** / 76.7% | 57.2% / 66.6% / **77.8%** | **59.0%** / 66.7% / 75.6% | 59.3% / 67.1% / 74.7% |
| IntronChain Sn (≥3× / ≥10×) / Pr | **40.2%** / **46.6%** / 46.4% | 39.3% / 45.9% / **47.5%** | 39.7% / 45.4% / 44.4% | 35.4% / 40.0% / 41.8% |
| Exact CDS count | 3,300 | 3,168 | **3,318** | 3,058 |
| Exact CDS Sn (all / ≥3× / ≥10×) | 23.5% / **40.2%** / 46.2% | 22.5% / 38.9% / 46.2% | **23.6%** / 39.8% / **46.3%** | 21.8% / 37.3% / 42.3% |
| Exact CDS Pr | 45.5% | **47.3%** | 44.9% | 43.4% |
| Locus 1-to-1 | **85.9%** (6,234) | 83.5% (5,586) | 81.7% (6,042) | 81.0% (5,707) |
| Fused total (CDS-fused / UTR-touch) | **5.4%** (44 / 345) | 9.4% (56 / 571) | 8.8% (62 / 589) | 9.8% (43 / 645) |
| AntiOnly / Intergenic | 3.9% / 2.5% | **3.6%** / **1.9%** | 5.0% / 2.3% | 3.7% / 2.8% |
| SplitRef | 120 | **106** | 133 | 143 |

!!! note "About *A. niger* RefSeq Annotations"
    *A. niger* CBS 513.88 (`GCF_000002855.4`) has almost no annotated UTRs (only 5 of 14,058 genes), so most "Fused" hits across all tools reflect UTR-touch overlaps rather than true coding fusions (only **44 genes / 0.6%** are CDS-fused for `annorefine denovo -L`). In addition, a small number of expressed RefSeq genes span single-base `N` assembly gaps from the original assembly, which `annorefine`'s strict CDS validator intentionally rejects.

## Python Equivalent

Both workflows can also be driven directly from Python:

```python
import annorefine

# Short-read Illumina (N. crassa NC12)
short_res = annorefine.denovo(
    fasta_file="nc12.fna",
    bam_file="nc12_rnaseq.bam",
    output_file="denovo.gff3",
    library_type="RF",
    threads=4,
)

# Long-read ONT cDNA (A. niger CBS 513.88)
ont_res = annorefine.denovo(
    fasta_file="ref.fna",
    bam_file="ont_rnaseq.bam",
    output_file="denovo_ont.gff3",
    long_reads=True,
    threads=4,
)
```
