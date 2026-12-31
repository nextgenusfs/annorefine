# Read Alignment

AnnoRefine operates on **coordinate-sorted, indexed BAM files** produced by splice-aware RNA-seq aligners. This guide shows practical alignment commands for Illumina short reads and Oxford Nanopore (ONT) / PacBio long reads so your BAM files work cleanly with `annorefine denovo`, `annorefine utrs`, and `annorefine bam2hints`.

## BAM Requirements

Before running AnnoRefine, make sure your alignments meet these requirements:

1. **Coordinate-sorted and indexed**: Sort with `samtools sort` and create a `.bai` index with `samtools index`.
2. **Matching contig names**: Sequence identifiers in the genome FASTA, BAM header, and optional GFF3 must match. (In the Python API, you can pass `contig_map=` if your BAM and FASTA/GFF3 use different naming conventions.)
3. **Sensible maximum intron length**: Aligners often default to vertebrate intron limits (500 kb–1 Mb). For compact **fungal** genomes, cap introns around **5,000 bp** (`--max-intronlen 5000` in HISAT2, `--alignIntronMax 5000` in STAR, `-G 5k` in minimap2) to avoid spurious long-range splice artifacts. Increase this for plants or animals (e.g., 50 kb–500 kb).
4. **Strand tags for long reads**: `minimap2 -ax splice` writes the `ts:A` tag on spliced alignments. Keep all auxiliary tags in the BAM so `annorefine denovo -L` can orient transcripts accurately.

---

## Illumina Short-Read RNA-seq

### HISAT2 (Recommended for Fungi)

HISAT2 is fast, low-memory, and works well across fungal and eukaryotic genomes.

```bash
# 1. Build genome index (run once per assembly)
hisat2-build -p 4 genome.fa genome_idx

# 2. Align paired-end reads and write sorted BAM
#    Add --rna-strandness RF (or FR) if your library is stranded
hisat2 -p 4 \
    --max-intronlen 5000 \
    --rna-strandness RF \
    -x genome_idx \
    -1 reads_R1.fastq.gz \
    -2 reads_R2.fastq.gz \
    | samtools sort -@ 4 -o rnaseq.bam

# 3. Index the sorted BAM
samtools index rnaseq.bam
```

For **single-end** reads:

```bash
hisat2 -p 4 \
    --max-intronlen 5000 \
    --rna-strandness R \
    -x genome_idx \
    -U reads.fastq.gz \
    | samtools sort -@ 4 -o rnaseq.bam
samtools index rnaseq.bam
```

!!! tip "Unstranded Illumina Libraries"
    Omit `--rna-strandness` for unstranded libraries, then pass `--stranded UU` (paired-end) or `--stranded U` (single-end) to AnnoRefine.

### STAR

STAR is a strong alternative when you have sufficient RAM and want explicit `XS:A` tags for unstranded reads:

```bash
# 1. Generate genome index (adjust --genomeSAindexNbases for small genomes)
STAR --runMode genomeGenerate \
    --runThreadN 8 \
    --genomeDir star_idx \
    --genomeFastaFiles genome.fa

# 2. Align paired-end reads (output directly as coordinate-sorted BAM)
STAR --runThreadN 8 \
    --genomeDir star_idx \
    --readFilesIn reads_R1.fastq.gz reads_R2.fastq.gz \
    --readFilesCommand zcat \
    --alignIntronMax 5000 \
    --outSAMstrandField intronMotif \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix star_

# 3. Index the sorted BAM
mv star_Aligned.sortedByCoord.out.bam rnaseq.bam
samtools index rnaseq.bam
```

!!! note "STAR `--genomeSAindexNbases`"
    For small fungal genomes (~30–50 Mb), STAR recommends setting `--genomeSAindexNbases` to roughly `min(14, floor(log2(genome_length)/2 - 1))` (typically `11` for a ~40 Mb genome). `--outSAMstrandField intronMotif` adds `XS:A` tags to spliced alignments for unstranded data.

---

## Oxford Nanopore (ONT) Long-Read RNA-seq

Use `minimap2` in splice-aware mode and pass `-L` / `--long-reads` to `annorefine denovo`.

### ONT cDNA (Unstranded / PCR-cDNA)

ONT cDNA reads can align in either orientation relative to the transcript. `minimap2 -ax splice` infers transcript orientation from canonical splice motifs and records it in the `ts:A` tag (relative to the alignment strand). `annorefine denovo -L` reads `ts:A` (and `XS:A` if present) automatically, flipping `ts:A` when the alignment is on the reverse strand, and falls back to splice-motif voting when tags are absent.

```bash
minimap2 -ax splice -G 5k -t 8 genome.fa ont_cdna.fastq.gz \
    | samtools sort -@ 4 -o ont_cdna.bam
samtools index ont_cdna.bam

# Run de novo gene prediction in long-read mode
annorefine denovo \
    -f genome.fa \
    -b ont_cdna.bam \
    -o denovo_ont.gff3 \
    -L -t 4
```

### ONT Direct RNA (dRNA)

Direct RNA reads sequence the native mRNA strand from 3' to 5' and align in the forward transcript orientation. Pass `-uf -k14` to `minimap2`, and pass `--stranded F` to `annorefine denovo -L`:

```bash
minimap2 -ax splice -uf -k14 -G 5k -t 8 genome.fa ont_drna.fastq.gz \
    | samtools sort -@ 4 -o ont_drna.bam
samtools index ont_drna.bam

# Run de novo gene prediction with explicit forward strandedness
annorefine denovo \
    -f genome.fa \
    -b ont_drna.bam \
    -o denovo_drna.gff3 \
    -L --stranded F -t 4
```

### PacBio Iso-Seq

High-accuracy full-length PacBio Iso-Seq reads also align cleanly with `minimap2` splice presets:

```bash
minimap2 -ax splice:hq -uf -G 5k -t 8 genome.fa isoseq.fastq.gz \
    | samtools sort -@ 4 -o isoseq.bam
samtools index isoseq.bam

annorefine denovo \
    -f genome.fa \
    -b isoseq.bam \
    -o denovo_isoseq.gff3 \
    -L --stranded F -t 4
```

---

## Library Strandedness Cheat Sheet

| Protocol | Read Layout | `annorefine --stranded` | Notes |
|---|---|---|---|
| Illumina TruSeq / dUTP / NEBNext Ultra II | Paired-end | `RF` | First read is reverse complement of transcript (`fr-firststrand`) |
| Illumina SMARTer / ligation | Paired-end | `FR` | First read matches transcript sense strand (`fr-secondstrand`) |
| Illumina unstranded | Paired-end | `UU` | No strand orientation from read pair |
| Single-end sense (matches transcript) | Single-end | `F` | Also used for ONT Direct RNA and PacBio Iso-Seq |
| Single-end antisense (dUTP SE) | Single-end | `R` | Read is reverse complement of transcript |
| Single-end unstranded | Single-end | `U` | Default when `-L` runs with `--stranded auto` and no `--gff3` |
| ONT cDNA (with `-L`) | Long read | `auto` (or `U`) | Reads `ts:A` / `XS:A` tags + canonical splice motif voting |
| ONT Direct RNA (with `-L`) | Long read | `F` | Forward transcript strand from native RNA |
| Auto-detect with existing GFF3 | Short read | `auto` | Available in `utrs`, `denovo -g`, and `detect_library_type()` |

!!! tip "Checking Strandedness with Existing Annotations"
    If you already have a draft GFF3 annotation for your genome, you can check strand bias before running `bam2hints` or `denovo`:
    ```python
    import annorefine

    info = annorefine.detect_library_type(
        gff3_file="annotations.gff3",
        bam_file="rnaseq.bam",
    )
    print(info["library_type"], info["strand_bias"], f"{info['strand_bias_ratio']:.2f}")
    ```
    When running `annorefine denovo` on **short-read** data **without** `--gff3`, always specify `--stranded` (`RF`, `FR`, `F`, `R`, `UU`, or `U`) explicitly—otherwise `auto` cannot sample gene models and defaults to unstranded `UU`.

## Quick BAM Sanity Check

After sorting and indexing, inspect mapping counts and confirm splice tags (for long reads) before running AnnoRefine:

```bash
samtools flagstat rnaseq.bam

# For ONT BAMs: verify ts:A tags are present on spliced reads
samtools view ont_cdna.bam | awk '$6 ~ /N/ {n++; if ($0 ~ /ts:A:/) t++} END {print t "/" n " spliced reads have ts:A"}'
```

## Next Steps

- [De Novo Gene Prediction](denovo.md) — Predict coding gene models from short-read or ONT BAMs
- [UTR Refinement](utrs.md) — Extend/trim UTRs on an existing annotation
- [BAM to Hints](bam2hints.md) — Generate Augustus/GeneMark hints from alignments
- [Example Workflows](examples.md) — Run complete *N. crassa* (Illumina) and *A. niger* (ONT) walkthroughs
