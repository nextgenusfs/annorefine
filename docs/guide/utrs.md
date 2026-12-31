# UTR Refinement

The `utrs` command refines existing protein-coding gene annotations (GFF3) using RNA-seq alignments by:

- Extending and trimming 5' and 3' UTRs based on RNA-seq coverage
- Refining splice junctions with canonical splice-site support
- Optionally detecting novel genes in intergenic regions (`--detect-novel-genes`)

Before running `utrs`, prepare a coordinate-sorted, indexed BAM file (see the [Read Alignment Guide](alignment.md)).

!!! tip "Need only RNA-seq gene models (or ONT long-read assembly)?"
    Use the standalone [`annorefine denovo`](denovo.md) command when you want only predicted RNA-seq gene models (with or without an exclusion GFF3) or when working with ONT long reads (`-L` / `--long-reads`).

## Command Line Usage

### Basic Usage

Library strandedness defaults to `--stranded auto`, which samples alignments overlapping your existing GFF3 gene models:

```bash
annorefine utrs \
    -f genome.fa \
    -g annotations.gff3 \
    -b rnaseq.bam \
    -o refined.gff3 \
    -t 4
```

### With Novel Gene Detection

```bash
annorefine utrs \
    -f genome.fa \
    -g annotations.gff3 \
    -b rnaseq.bam \
    -o refined.gff3 \
    --detect-novel-genes \
    --min-novel-coverage 10 \
    --min-novel-length 300 \
    -t 4
```

### Advanced Options

```bash
annorefine utrs \
    -f genome.fa \
    -g annotations.gff3 \
    -b rnaseq.bam \
    -o refined.gff3 \
    --stranded RF \
    --min-coverage 5 \
    --min-splice-support 3 \
    --max-utr-extension 1000 \
    --min-exon-length 50 \
    --strand-bias-threshold 0.65 \
    --max-reads-strand-detection 10000 \
    -t 8
```

To skip canonical splice-site validation, add `--no-splice-validation`.

### Key CLI Flags

| Flag | Default | Description |
|---|---|---|
| `-f, --fasta <FILE>` | *required* | Input genome FASTA file |
| `-g, --gff3 <FILE>` | *required* | Input GFF3 annotation file |
| `-b, --bam <FILE>` | *required* | Input sorted, indexed RNA-seq BAM file |
| `-o, --output <FILE>` | *required* | Output refined GFF3 file |
| `--stranded <TYPE>` | `auto` | `auto`, `F`, `R`, `U`, `RF`, `FR`, or `UU` |
| `--min-coverage <INT>` | `5` | Minimum coverage threshold for UTR extension |
| `--min-splice-support <INT>` | `3` | Minimum supporting reads for a splice junction |
| `--max-utr-extension <INT>` | `1000` | Maximum UTR extension length (bp) |
| `--detect-novel-genes` | off | Enable novel gene detection in intergenic regions |
| `--min-novel-coverage <INT>` | `10` | Minimum coverage for novel gene detection |
| `--min-novel-length <INT>` | `300` | Minimum length for novel genes (bp) |
| `--min-exon-length <INT>` | `50` | Minimum exon length (bp) |
| `--no-splice-validation` | off | Skip canonical splice-site validation |
| `--strand-bias-threshold <F>` | `0.65` | Threshold for strandedness auto-detection (0.5–1.0) |
| `--max-reads-strand-detection <N>` | `10000` | Maximum reads sampled for strand detection |
| `-t, --threads <INT>` | auto | Number of parallel worker threads |
| `-v, --verbose` | off | Show warnings and debug logs |

## Python API Usage

### Basic Refinement

```python
import annorefine

result = annorefine.refine(
    fasta_file="genome.fa",
    gff3_file="annotations.gff3",
    bam_file="rnaseq.bam",
    output_file="refined.gff3",
    threads=4,
)

print(f"Genes processed: {result['genes_processed']}")
print(f"Genes failed: {result['genes_failed']}")
print(f"Structure changes: {result['transcripts_with_structure_changes']}")
print(f"5' UTR extended/trimmed: {result['transcripts_with_5utr_extension']} / {result['transcripts_with_5utr_trimming']}")
print(f"3' UTR extended/trimmed: {result['transcripts_with_3utr_extension']} / {result['transcripts_with_3utr_trimming']}")
```

### With Novel Gene Detection and Explicit Library Type

```python
result = annorefine.refine(
    fasta_file="genome.fa",
    gff3_file="annotations.gff3",
    bam_file="rnaseq.bam",
    output_file="refined.gff3",
    enable_novel_gene_detection=True,
    min_novel_gene_coverage=10,
    min_novel_gene_length=300,
    min_exon_length=50,
    validate_splice_sites=True,
    library_type="RF",
    threads=8,
)

print(f"Novel genes detected: {result['novel_genes_detected']}")
```

### Using `RefinementConfig`

```python
import annorefine

config = annorefine.RefinementConfig(
    min_coverage=10,
    min_splice_support=5,
    max_utr_extension=2000,
    enable_novel_gene_detection=True,
    min_novel_gene_coverage=15,
    min_novel_gene_length=500,
    validate_splice_sites=True,
    library_type="auto",
)

result = annorefine.refine_annotations(
    fasta_file="genome.fa",
    gff3_file="annotations.gff3",
    bam_file="rnaseq.bam",
    output_file="refined.gff3",
    config=config,
    threads=8,
)
```

If your GFF3/FASTA contig names differ from your BAM header, pass `contig_map={"chr1": "NC_000001.11"}` to `annorefine.refine()` or `annorefine.refine_annotations()`.

## Output

AnnoRefine writes standard GFF3 containing refined gene models with updated `five_prime_UTR`, `three_prime_UTR`, `exon`, and `CDS` features, plus newly discovered genes if `--detect-novel-genes` is enabled. All output models pass CDS translation validation before writing.

## Next Steps

- [De Novo Gene Prediction](denovo.md) — Standalone short-read and ONT (`-L`) gene calling
- [Example Workflows](examples.md) — *N. crassa* NC12 refinement run (6.6 s, 137 MiB RSS)
- [BAM to Hints](bam2hints.md) — Generate hints for Augustus/GeneMark
- [Python API Guide](python.md) — Full Python integration examples
