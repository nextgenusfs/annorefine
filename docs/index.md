# AnnoRefine Documentation

**High-performance genome annotation refinement and de novo RNA-seq gene prediction toolkit**

AnnoRefine is a Rust-based toolkit with Python bindings for building protein-coding gene models from Illumina short-read or Oxford Nanopore (ONT) long-read RNA-seq alignments, refining UTRs on existing annotations, and generating Augustus/GeneMark hints.

## Which Tool Should I Use?

| Goal | CLI Command | Python Function |
|---|---|---|
| Predict coding gene models directly from RNA-seq (short reads) | `annorefine denovo` | `annorefine.denovo()` |
| Predict coding gene models from ONT / long-read RNA-seq | `annorefine denovo -L` | `annorefine.denovo(..., long_reads=True)` |
| Extend/trim UTRs (and optionally add novel genes) on an existing GFF3 | `annorefine utrs` | `annorefine.refine()` |
| Convert BAM alignments to Augustus / GeneMark hints | `annorefine bam2hints` | `annorefine.bam2hints()` |
| Join/merge multiple hint GFF files (e.g., RNA + protein) | *(Python API)* | `annorefine.join_hints()` |
| Filter hints by type, multiplicity, or contig | *(Python API)* | `annorefine.filter_hints()` |
| Detect library strandedness using existing GFF3 models | *(automatic in `utrs` / `denovo -g`)* | `annorefine.detect_library_type()` |

## Quick Start

### 1. Install

```bash
pip install annorefine
```

### 2. Align RNA-seq Reads

Prepare a coordinate-sorted, indexed BAM file (`.bam` + `.bai`). For fungal genomes, cap the maximum intron length at ~5 kb:

```bash
# Illumina short reads (HISAT2)
hisat2-build -p 4 genome.fa genome_idx
hisat2 -p 4 --max-intronlen 5000 --rna-strandness RF \
    -x genome_idx -1 reads_R1.fq.gz -2 reads_R2.fq.gz \
    | samtools sort -@ 4 -o rnaseq.bam
samtools index rnaseq.bam

# Oxford Nanopore cDNA long reads (minimap2)
minimap2 -ax splice -G 5k -t 4 genome.fa ont_cdna.fq.gz \
    | samtools sort -@ 4 -o ont.bam
samtools index ont.bam
```

See the **[Read Alignment Guide](guide/alignment.md)** for `STAR`, ONT Direct RNA (`-uf -k14` + `--stranded F`), and PacBio Iso-Seq commands.

### 3. Command Line Usage

```bash
# De novo gene prediction (Illumina short reads)
annorefine denovo -f genome.fa -b rnaseq.bam -o denovo.gff3 --stranded RF -t 4

# De novo gene prediction (ONT cDNA long reads)
annorefine denovo -f genome.fa -b ont.bam -o denovo_ont.gff3 -L -t 4

# Refine UTRs on existing annotations
annorefine utrs -f genome.fa -g annotations.gff3 -b rnaseq.bam -o refined.gff3 -t 4

# Generate Augustus/GeneMark hints
annorefine bam2hints -i rnaseq.bam -o hints.gff --stranded RF -t 4
```

### 4. Python API Usage

```python
import annorefine

# De novo gene prediction from ONT long reads
ont_result = annorefine.denovo(
    fasta_file="genome.fa",
    bam_file="ont.bam",
    output_file="denovo_ont.gff3",
    long_reads=True,
    threads=4,
)

# Refine existing annotations
ref_result = annorefine.refine(
    fasta_file="genome.fa",
    gff3_file="annotations.gff3",
    bam_file="rnaseq.bam",
    output_file="refined.gff3",
    enable_novel_gene_detection=True,
    threads=4,
)

# Convert BAM to hints
hint_result = annorefine.bam2hints(
    bam_file="rnaseq.bam",
    output_file="hints.gff",
    library_type="RF",
    threads=4,
)

# Join hints from multiple sources
joined = annorefine.join_hints(
    input_files=["hints.gff", "protein_hints.gff"],
    output_file="joined_hints.gff",
)
```

## Documentation Guide

- **[Installation](guide/installation.md)** — PyPI, standalone binaries, and building from source
- **[Read Alignment](guide/alignment.md)** — `HISAT2`, `STAR`, and `minimap2` alignment recipes and strandedness table
- **[De Novo Gene Prediction](guide/denovo.md)** — Short-read and ONT long-read (`-L`) gene calling
- **[UTR Refinement](guide/utrs.md)** — Extending/trimming UTRs on existing GFF3 annotations
- **[BAM to Hints](guide/bam2hints.md)** — Generating hints for Augustus and GeneMark
- **[Example Workflows](guide/examples.md)** — Complete *Neurospora crassa* (Illumina) and *Aspergillus niger* (ONT) walkthroughs with benchmarks
- **[Python API Guide](guide/python.md)** — Pipeline and `funannotate2` integration patterns
- **[CLI Reference](api/overview.md)** — Full command-line reference for all subcommands
- **[Python Functions](api/functions.md)** — Complete Python API signatures and return values

## Links

- [GitHub Repository](https://github.com/nextgenusfs/annorefine)
- [PyPI Package](https://pypi.org/project/annorefine/)
- [Issue Tracker](https://github.com/nextgenusfs/annorefine/issues)
- [License](https://github.com/nextgenusfs/annorefine/blob/main/LICENSE)

## Citation

If you use AnnoRefine in your research, please cite:

```
Palmer, J. (2025). AnnoRefine: Genome annotation refinement toolkit using RNA-seq data.
https://github.com/nextgenusfs/annorefine
```
