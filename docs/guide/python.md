# Python API Guide

AnnoRefine provides a complete Python API for integrating de novo gene calling, UTR refinement, and hint generation into bioinformatics pipelines such as `funannotate2`.

## Installation

```bash
pip install annorefine
```

## Quick Start

```python
import annorefine

print(annorefine.version())

# 1. De novo gene prediction (ONT long-read mode)
denovo_res = annorefine.denovo(
    fasta_file="genome.fa",
    bam_file="ont.bam",
    output_file="denovo_ont.gff3",
    long_reads=True,
    threads=4,
)

# 2. Refine existing annotations
refine_res = annorefine.refine(
    fasta_file="genome.fa",
    gff3_file="annotations.gff3",
    bam_file="rnaseq.bam",
    output_file="refined.gff3",
    threads=4,
)

# 3. Generate Augustus/GeneMark hints
hint_res = annorefine.bam2hints(
    bam_file="rnaseq.bam",
    output_file="hints.gff",
    library_type="RF",
    threads=4,
)
```

## Core Functions

### `denovo()`

Predict coding gene models directly from short-read or ONT long-read BAM alignments:

```python
result = annorefine.denovo(
    fasta_file="genome.fa",
    bam_file="rnaseq.bam",
    output_file="denovo.gff3",
    gff3_file=None,                 # Optional exclusion GFF3 (also used for library_type="auto")
    long_reads=False,               # True for ONT / long-read isoform assembly
    min_coverage=None,              # Default: 5 short-read, 2 long-read
    min_splice_support=None,        # Default: 3 short-read, 2 long-read
    min_novel_gene_coverage=None,   # Default: 10 short-read, 3 long-read
    min_novel_gene_length=300,
    min_exon_length=50,
    validate_splice_sites=True,
    strand_bias_threshold=0.65,
    max_reads_for_strand_detection=10000,
    library_type="auto",            # "auto", "F", "R", "U", "FR", "RF", "UU"
    contig_map=None,                # Map FASTA/GFF3 contig names -> BAM contig names
    threads=None,
)

print(
    f"Predicted {result['novel_genes_detected']} genes "
    f"({result['multi_exon_genes']} multi-exon, {result['single_exon_genes']} single-exon) "
    f"using library_type={result['library_type']}"
)
```

For ONT Direct RNA reads, pass `long_reads=True, library_type="F"`.

### `refine()`

Refine UTRs and optionally detect novel genes on an existing GFF3 annotation:

```python
result = annorefine.refine(
    fasta_file="genome.fa",
    gff3_file="annotations.gff3",
    bam_file="rnaseq.bam",
    output_file="refined.gff3",
    min_coverage=5,
    min_splice_support=3,
    max_utr_extension=1000,
    enable_novel_gene_detection=False,
    min_novel_gene_coverage=10,
    min_novel_gene_length=300,
    min_exon_length=50,
    validate_splice_sites=True,
    strand_bias_threshold=0.65,
    max_reads_for_strand_detection=10000,
    library_type="auto",            # "auto", "F", "R", "U", "FR", "RF", "UU"
    contig_map=None,                # Map GFF3 contig names -> BAM contig names
    threads=None,
)

print(f"Processed: {result['genes_processed']} (failed: {result['genes_failed']})")
print(f"5' UTR extended/trimmed: {result['transcripts_with_5utr_extension']} / {result['transcripts_with_5utr_trimming']}")
print(f"3' UTR extended/trimmed: {result['transcripts_with_3utr_extension']} / {result['transcripts_with_3utr_trimming']}")
print(f"Novel genes: {result['novel_genes_detected']}")

for gene in result["gene_models"][:5]:
    print(gene.id, gene.chromosome, gene.start, gene.end, gene.strand, gene.transcript_count)
```

### `bam2hints()`

Convert BAM alignments to Augustus/GeneMark hints:

```python
result = annorefine.bam2hints(
    bam_file="rnaseq.bam",
    output_file="hints.gff",
    library_type="RF",              # "FR", "RF", "UU", "F", "R", "U"
    priority=4,
    source="E",
    introns_only=False,
    splice_sites_on=None,           # Defaults to True when introns_only=False
    min_intron_len=32,
    max_intron_len=350000,          # Use 5000 for fungal genomes
    min_mapping_quality=0,
    filter_multimappers=False,
    remove_redundant=False,
    threads=None,
    contig=None,
    region=None,                    # (contig, start, end)
    contig_map=None,                # Rename BAM contigs in output
)

print(
    f"Alignments: {result['alignments_processed']} "
    f"-> {result['total_hints_generated']} hints in {result['output_file']}"
)
```

### `join_hints()`

Merge hints from multiple GFF files (summing `mult=` for identical hints while keeping distinct `src=`/`pri=`):

```python
result = annorefine.join_hints(
    input_files=["bam_hints.gff", "protein_hints.gff"],
    output_file="joined_hints.gff",
    introns_only=False,
)

print(f"Merged {result['total_input_hints']} -> {result['output_hints']} hints")
```

### `filter_hints()`

Filter hints by feature type, minimum multiplicity, or contig:

```python
result = annorefine.filter_hints(
    input_file="all_hints.gff",
    output_file="high_conf_introns.gff",
    hint_types=["intron"],
    min_multiplicity=10,
    contig="chr1",
)

print(f"Kept {result['kept_hints']} / {result['total_hints']} hints")
```

## Configuration Objects

Use `RefinementConfig` with `refine_annotations()` or `denovo_predict()`:

```python
import annorefine

config = annorefine.RefinementConfig(
    min_coverage=2,
    min_splice_support=2,
    max_utr_extension=0,
    enable_novel_gene_detection=True,
    min_novel_gene_coverage=3,
    min_novel_gene_length=300,
    min_exon_length=50,
    validate_splice_sites=True,
    library_type="auto",
    long_reads=True,
)

result = annorefine.denovo_predict(
    fasta_file="genome.fa",
    bam_file="ont.bam",
    output_file="denovo_ont.gff3",
    config=config,
    threads=4,
)
```

## Funannotate2-Style Pipeline Pattern

### Per-Contig Parallel Hint Generation & Contig Remapping

```python
import annorefine

# Map BAM RefSeq names to simplified annotation contig names
contig_map = {"NC_000001.11": "chr1", "NC_000002.12": "chr2"}

for bam_contig in contig_map:
    annorefine.bam2hints(
        bam_file="rnaseq.bam",
        output_file=f"{bam_contig}.bam_hints.gff",
        library_type="RF",
        contig=bam_contig,
        contig_map=contig_map,
        max_intron_len=5000,
        threads=1,
    )

# Merge BAM + protein hints for Augustus and GeneMark
annorefine.join_hints(
    input_files=[f"{c}.bam_hints.gff" for c in contig_map] + ["protein_hints.gff"],
    output_file="augustus_hints.gff",
)
annorefine.join_hints(
    input_files=[f"{c}.bam_hints.gff" for c in contig_map] + ["protein_hints.gff"],
    output_file="genemark_hints.gff",
    introns_only=True,
)

# Refine consensus models using the reverse mapping (GFF3 -> BAM)
gff_to_bam = {v: k for k, v in contig_map.items()}
ref_res = annorefine.refine(
    fasta_file="genome.fa",
    gff3_file="consensus.gff3",
    bam_file="rnaseq.bam",
    output_file="refined.gff3",
    contig_map=gff_to_bam,
    threads=4,
)
```

## Error Handling

```python
import annorefine

try:
    result = annorefine.denovo(
        fasta_file="genome.fa",
        bam_file="ont.bam",
        output_file="denovo_ont.gff3",
        long_reads=True,
    )
except (IOError, ValueError, RuntimeError) as exc:
    print(f"AnnoRefine failed: {exc}")
```

## Next Steps

- [Python Functions Reference](../api/functions.md) — Exact signatures and return dictionaries
- [Example Workflows](examples.md) — Real *N. crassa* and *A. niger* runs
- [Read Alignment Guide](alignment.md) — Preparing BAM files for AnnoRefine
