# AnnoRefine

[![Tests](https://github.com/nextgenusfs/annorefine/actions/workflows/tests.yml/badge.svg)](https://github.com/nextgenusfs/annorefine/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![PyPI](https://img.shields.io/pypi/v/annorefine.svg)](https://pypi.org/project/annorefine/)
[![Documentation](https://img.shields.io/badge/docs-mkdocs-blue.svg)](https://nextgenusfs.github.io/annorefine/)

**High-performance genome annotation refinement and de novo RNA-seq gene prediction toolkit**

AnnoRefine is a Rust-based toolkit with Python bindings for predicting coding gene models from short-read or Oxford Nanopore (ONT) RNA-seq alignments, refining UTRs and splice sites on existing annotations, and generating Augustus/GeneMark hints.

📖 **[Full Documentation](https://nextgenusfs.github.io/annorefine/)**

## Features

- 🧬 **De Novo Gene Prediction (`denovo`)** - Build complete coding gene models (`gene`/`mRNA`/`exon`/`CDS`/UTRs) directly from Illumina short-read or ONT long-read (`-L`) BAM alignments
- 🧫 **ONT Long-Read Support (`-L` / `--long-reads`)** - Reads `ts:A`/`XS:A` strand tags, corrects ±5 bp splice jitter, stitches multi-kb transcripts, and filters chimeric/antisense artifacts
- 🔧 **UTR Refinement (`utrs`)** - Extend and trim 5'/3' UTRs and optionally detect novel genes using RNA-seq coverage
- 🎯 **Hint Generation (`bam2hints`)** - Convert BAM alignments to Augustus/GeneMark hints (multi-threaded, strand-aware)
- 📊 **Hint Processing (Python API)** - Join and filter hints from multiple evidence sources
- ⚡ **Fast & Memory-Efficient** - Streaming Rust implementation with deterministic multi-threaded output
- 🐍 **Python Bindings** - Seamless integration into Python workflows and `funannotate2`
- 🧭 **Strand-Aware** - Supports `FR`, `RF`, `UU`, `F`, `R`, `U`, and `auto` library types

## Installation

**Python Package (Recommended — includes the `annorefine` CLI):**
```bash
pip install annorefine
```

**Standalone Binary:**
Download from [GitHub Releases](https://github.com/nextgenusfs/annorefine/releases)

**Build from Source:**
```bash
git clone https://github.com/nextgenusfs/annorefine.git
cd annorefine
cargo build --release
```

See the [Installation Guide](https://nextgenusfs.github.io/annorefine/guide/installation/) for details.

## Quick Start

### 1. Align RNA-seq Reads

AnnoRefine expects a coordinate-sorted, indexed BAM file (`.bam` + `.bai`):

```bash
# Illumina short reads (HISAT2; cap intron length for fungal genomes)
hisat2-build -p 4 genome.fa genome_idx
hisat2 -p 4 --max-intronlen 5000 --rna-strandness RF \
    -x genome_idx -1 reads_R1.fq.gz -2 reads_R2.fq.gz \
    | samtools sort -@ 4 -o rnaseq.bam
samtools index rnaseq.bam

# Oxford Nanopore cDNA long reads (minimap2 emits ts:A strand tags)
minimap2 -ax splice -G 5k -t 4 genome.fa ont_cdna.fq.gz \
    | samtools sort -@ 4 -o ont.bam
samtools index ont.bam
```

See the [Read Alignment Guide](https://nextgenusfs.github.io/annorefine/guide/alignment/) for `STAR`, ONT Direct RNA (`-uf -k14` + `--stranded F`), and PacBio Iso-Seq recipes.

### 2. Run AnnoRefine (Command Line)

```bash
# De novo coding gene prediction (Illumina short reads)
annorefine denovo -f genome.fa -b rnaseq.bam -o denovo.gff3 --stranded RF -t 4

# De novo coding gene prediction (ONT cDNA long reads)
annorefine denovo -f genome.fa -b ont.bam -o denovo_ont.gff3 -L -t 4

# De novo coding gene prediction (ONT Direct RNA, forward-stranded)
annorefine denovo -f genome.fa -b drna.bam -o denovo_drna.gff3 -L --stranded F -t 4

# Refine UTRs on existing annotations (auto-detects strandedness)
annorefine utrs -f genome.fa -g annotations.gff3 -b rnaseq.bam -o refined.gff3 -t 4

# Generate hints for Augustus / GeneMark
annorefine bam2hints -i rnaseq.bam -o hints.gff --stranded RF -t 4
```

### 3. Run AnnoRefine (Python API)

```python
import annorefine

# De novo gene prediction (ONT long reads)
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
    threads=4,
)

# Generate hints for gene prediction
hint_result = annorefine.bam2hints(
    bam_file="rnaseq.bam",
    output_file="hints.gff",
    library_type="RF",
    contig_map={"NC_000001.11": "chr1"},  # Optional: rename contigs
    threads=4,
)

# Join hints from multiple sources (Python API)
joined = annorefine.join_hints(
    input_files=["bam_hints.gff", "protein_hints.gff"],
    output_file="joined_hints.gff",
)
```

## Use Cases

- **De Novo RNA-seq Gene Calling** - Build coding gene models from short-read or ONT long-read data without an existing annotation
- **Annotation Refinement** - Extend and trim UTRs and add missing RNA-seq genes to existing GFF3 models
- **Augustus / GeneMark Hints** - Generate strand-aware intron, exon, exonpart, and splice-site hints
- **funannotate2 Integration** - Core RNA-seq evidence and UTR refinement backend for `funannotate2`

## Performance

Measured on real filamentous fungal datasets with 4 threads (`-t 4`):

- ***Neurospora crassa* NC12** (41.1 Mb, 5M Illumina pairs / 9.74M alignments):
  - `denovo`: **6.2 s**, **47 MiB** peak RSS (6,502 coding genes; 94.2% Base CDS F1 on expressed genes)
  - `utrs`: **6.6 s**, **137 MiB** peak RSS (9,757 genes refined)
  - `bam2hints`: **16.3 s**, **2.1 GiB** peak RSS (186,536 hints written)
- ***Aspergillus niger* CBS 513.88** (34.4 Mb, 2.26M ONT cDNA reads / 2.08M primary mapped):
  - `denovo -L`: **13.2 s**, **38.8 MiB** peak RSS (7,257 coding genes; ~4× faster than StringTie3 `-L`)

See [Example Workflows](https://nextgenusfs.github.io/annorefine/guide/examples/) for full commands and benchmarks.

## Documentation

- 📖 [Read Alignment Guide](https://nextgenusfs.github.io/annorefine/guide/alignment/) — `HISAT2`, `STAR`, and `minimap2` recipes
- 🧬 [De Novo Gene Prediction](https://nextgenusfs.github.io/annorefine/guide/denovo/) — Short-read & ONT (`-L`) usage
- 🔧 [UTR Refinement](https://nextgenusfs.github.io/annorefine/guide/utrs/) — Extending/trimming UTRs
- 🎯 [BAM to Hints](https://nextgenusfs.github.io/annorefine/guide/bam2hints/) — Generating Augustus/GeneMark hints
- 🧪 [Example Workflows](https://nextgenusfs.github.io/annorefine/guide/examples/) — *N. crassa* (Illumina) & *A. niger* (ONT) walkthroughs
- 🐍 [Python API Guide](https://nextgenusfs.github.io/annorefine/guide/python/) — Pipeline and `funannotate2` integration
- 💻 [CLI Reference](https://nextgenusfs.github.io/annorefine/api/overview/) & [Python Functions](https://nextgenusfs.github.io/annorefine/api/functions/)

## Support

- 🐛 [Bug Reports](https://github.com/nextgenusfs/annorefine/issues)
- 💬 [Discussions](https://github.com/nextgenusfs/annorefine/discussions)

## Citation

```
Palmer, J. (2025). AnnoRefine: High-performance genome annotation refinement using RNA-seq data.
GitHub: https://github.com/nextgenusfs/annorefine
```

## License

MIT License - see [LICENSE](LICENSE) file for details.

---

**Built with ❤️ in Rust** | [Documentation](https://nextgenusfs.github.io/annorefine/) | [PyPI](https://pypi.org/project/annorefine/)
