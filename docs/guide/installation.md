# Installation

## Requirements

- **Python**: 3.9 or later (for the Python package and `pip` install)
- **Operating System**: Linux (x86_64/arm64), macOS, or Windows (via WSL2)
- **External tools (optional, for preparing BAM inputs)**: `samtools` plus an RNA-seq aligner such as `hisat2`, `STAR`, or `minimap2` (see the [Read Alignment Guide](alignment.md))

## Install from PyPI (Recommended)

```bash
pip install annorefine
```

This installs both the `annorefine` command-line executable and the Python bindings, with no extra Python runtime dependencies.

## Install Standalone Binary

Prebuilt release binaries can be downloaded from [GitHub Releases](https://github.com/nextgenusfs/annorefine/releases).

## Build from Source

To build from source (for development or unreleased features):

```bash
git clone https://github.com/nextgenusfs/annorefine.git
cd annorefine

# Install Rust (if not already installed)
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh

# Build the standalone Rust CLI binary
cargo build --release
# Binary is at ./target/release/annorefine

# Or build and install the Python package (includes the CLI)
pip install maturin
maturin develop --release --features python
```

## Verify Installation

```bash
# Check command-line tool and available subcommands
annorefine --version
annorefine --help

# Check Python bindings
python -c "import annorefine; print(annorefine.version())"
```

## System Requirements

- **Memory**: Streaming locus-by-locus processing keeps `denovo` and `utrs` memory very low (typically **< 200 MiB** on ~40 Mb fungal genomes). `bam2hints` aggregates hints in memory before sorting and writing (e.g., ~2.1 GiB on 9.7M alignments).
- **Disk Space**: Ensure space for your sorted/indexed input BAM and output GFF/GFF3 files.
- **CPU**: Multi-core recommended; pass `-t` / `--threads` to control parallelism.

## Troubleshooting

### Build Errors

If building from source fails:

1. Ensure Rust is up to date:
   ```bash
   rustup update
   ```

2. Install required C build libraries for `htslib` / `openssl`:
   ```bash
   # Ubuntu/Debian
   sudo apt-get install -y build-essential libssl-dev pkg-config zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev

   # macOS
   brew install openssl pkg-config
   ```

### Import Errors

If Python cannot import `annorefine`:

```bash
pip list | grep annorefine
pip install --force-reinstall annorefine
```

## Next Steps

- [Read Alignment Guide](alignment.md) — Align Illumina or ONT reads into sorted, indexed BAMs
- [De Novo Gene Prediction](denovo.md) — Predict coding gene models from short-read or ONT BAMs
- [UTR Refinement](utrs.md) — Extend and trim UTRs on existing annotations
- [BAM to Hints](bam2hints.md) — Generate hints for Augustus and GeneMark
- [Example Workflows](examples.md) — Complete *N. crassa* and *A. niger* walkthroughs
