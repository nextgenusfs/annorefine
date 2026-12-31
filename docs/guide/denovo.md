# De Novo Gene Prediction

The `denovo` command builds complete **protein-coding gene models** (`gene`, `mRNA`, `exon`, `CDS`, `five_prime_UTR`, `three_prime_UTR`) directly from RNA-seq BAM alignments in GFF3 format. It works with both **Illumina short reads** and **Oxford Nanopore (ONT) long reads** (`-L` / `--long-reads`).

If you have not aligned your reads yet, see the [Read Alignment Guide](alignment.md).

## When to Use `denovo`

- **Standalone annotation evidence**: Build high-precision RNA-seq gene models without an existing GFF3 (great for training predictors, curating expressed genes, or comparing annotations).
- **Gap filling (`-g` / `--gff3`)**: Predict novel genes in intergenic regions outside an existing annotation while automatically detecting library strandedness from existing models.
- **Long-read isoform assembly (`-L`)**: Cluster full-length or partial ONT cDNA/dRNA reads into canonical, coding gene models directly from `minimap2 -ax splice` BAMs.

!!! note "Comparison with `utrs --detect-novel-genes`"
    Both `utrs --detect-novel-genes` and `denovo` use the same underlying gene builder. Use `denovo` when you want **only** the newly predicted RNA-seq gene models (with or without an exclusion GFF3) or when running in ONT **long-read (`-L`) mode**. Use `utrs` when you want to refine UTRs on an existing GFF3 annotation.

---

## Command Line Usage

### Illumina Short-Read Mode

Always pass `--stranded` when running without `--gff3` on stranded short-read data:

```bash
annorefine denovo \
    -f genome.fa \
    -b rnaseq.bam \
    -o denovo.gff3 \
    --stranded RF \
    -t 4
```

### Oxford Nanopore (ONT) Long-Read Mode (`-L`)

Add `-L` / `--long-reads` to switch to the streaming ONT read-chain assembler:

```bash
# ONT cDNA (unstranded; reads minimap2 ts:A / XS:A tags + canonical splice motifs)
annorefine denovo \
    -f genome.fa \
    -b ont_cdna.bam \
    -o denovo_ont.gff3 \
    -L -t 4

# ONT Direct RNA (forward-stranded native RNA reads)
annorefine denovo \
    -f genome.fa \
    -b ont_drna.bam \
    -o denovo_drna.gff3 \
    -L --stranded F -t 4
```

**What `-L` / `--long-reads` changes automatically:**

- **Per-read strand resolution**: Uses `XS:A` or minimap2's `ts:A` tag (automatically flipped on reverse-strand alignments) and falls back to canonical splice-motif voting (`GT-AG`, `GC-AG`, `AT-AC`) for untagged spliced reads. When `--stranded F` (or `R`) is passed explicitly (e.g., Direct RNA), that protocol strand is used directly.
- **Two-stage splice correction**: Snaps ±5 bp indel/alignment jitter to canonical dinucleotide motifs (`GT-AG > GC-AG > AT-AC`, preferring frame-preserving shifts), then merges fuzzy ±5 bp junctions into dominant canonical junctions across each locus.
- **Phased read-chain assembly**: Handles chimeric read-through flagging, stitches partial long reads across multi-kb genes, absorbs compatible subchains while protecting major isoforms, suppresses low-depth antisense spliced artifacts, and clamps UTR ends at neighboring coverage valleys.
- **Single-exon splitting & depth filtering**: Splits bridged adjacent single-exon loci at coverage valleys and guards against stray spliced read overlaps using a spliced-to-total depth ratio rather than raw read presence.
- **Long-read defaults**: Lowers default coverage thresholds automatically (`--min-coverage 2 --min-novel-coverage 3 --min-splice-support 2`, vs `5 / 10 / 3` for short reads). You can still override any of these explicitly.

### Gap-Filling Mode (Exclude Existing Genes)

Pass `-g` / `--gff3` to ignore loci overlapping existing annotations and auto-detect library strandedness (`--stranded auto`):

```bash
annorefine denovo \
    -f genome.fa \
    -b rnaseq.bam \
    -g existing_annotations.gff3 \
    -o novel_only.gff3 \
    -t 4
```

---

## Parameters & Defaults

| Flag | Short | Short-Read Default | Long-Read (`-L`) Default | Description |
|---|---|---|---|---|
| `--fasta <FILE>` | `-f` | *required* | *required* | Genome FASTA file |
| `--bam <FILE>` | `-b` | *required* | *required* | Coordinate-sorted, indexed BAM file |
| `--output <FILE>` | `-o` | *required* | *required* | Output GFF3 path |
| `--gff3 <FILE>` | `-g` | none | none | Existing GFF3 to exclude from predictions and use for `--stranded auto` |
| `--stranded <TYPE>` | | `auto` (falls back to `UU` if no `-g`) | `auto` (uses `U` + `ts`/`XS`/motifs if no `-g`) | `auto`, `F`, `R`, `U`, `RF`, `FR`, `UU` |
| `--long-reads` | `-L` | `false` | `true` | Enable ONT long-read isoform assembly mode |
| `--min-coverage <N>` | | `5` | `2` | Minimum coverage for exon/UTR island boundaries |
| `--min-novel-coverage <N>` | | `10` | `3` | Minimum median exonic coverage for predicted genes |
| `--min-splice-support <N>` | | `3` | `2` | Minimum supporting reads for splice junctions |
| `--min-novel-length <N>` | | `300` | `300` | Minimum spliced transcript length (bp) |
| `--min-exon-length <N>` | | `50` | `50` | Minimum exon length (bp) |
| `--no-splice-validation` | | off | off | Skip canonical splice-site validation |
| `--strand-bias-threshold <F>` | | `0.65` | `0.65` | Strand bias threshold (0.5–1.0) for `--stranded auto` |
| `--max-reads-strand-detection <N>` | | `10000` | `10000` | Maximum reads sampled for `--stranded auto` |
| `--threads <N>` | `-t` | auto | auto | Number of parallel worker threads |
| `--verbose` | `-v` | off | off | Show warnings and debug logs |

### Tuning Tips

- **Higher precision on deep datasets**: Raise `--min-novel-coverage` (e.g., `15`–`20` for short reads, `5` for deep ONT) to filter weakly expressed loci.
- **Short internal exons**: Lower `--min-exon-length` (e.g., `30`) if your organism frequently has very short coding exons.
- **Low-depth pilot runs**: On shallow short-read libraries, try `--min-coverage 3 --min-novel-coverage 5 --min-splice-support 2`.
- **Assembly gaps (`N` bases)**: AnnoRefine validates translated CDS sequences strictly (valid start/stop, no internal stops, no ambiguous codons), so transcripts spanning unresolved `N` bases in draft assemblies are skipped rather than emitting broken CDS models.

---

## Python API Usage

### Short-Read Prediction

```python
import annorefine

result = annorefine.denovo(
    fasta_file="genome.fa",
    bam_file="rnaseq.bam",
    output_file="denovo.gff3",
    library_type="RF",
    threads=4,
)

print(
    f"Predicted {result['novel_genes_detected']} genes "
    f"({result['multi_exon_genes']} multi-exon, {result['single_exon_genes']} single-exon)"
)
```

### ONT Long-Read Prediction

```python
import annorefine

# ONT cDNA (defaults automatically to min_coverage=2, min_splice_support=2, min_novel_gene_coverage=3)
result = annorefine.denovo(
    fasta_file="genome.fa",
    bam_file="ont_cdna.bam",
    output_file="denovo_ont.gff3",
    long_reads=True,
    threads=4,
)

# ONT Direct RNA (forward-stranded)
result_drna = annorefine.denovo(
    fasta_file="genome.fa",
    bam_file="ont_drna.bam",
    output_file="denovo_drna.gff3",
    long_reads=True,
    library_type="F",
    threads=4,
)

print(result["library_type"], result["novel_genes_detected"])
```

See the [Python Functions Reference](../api/functions.md#denovo) for the full parameter list and `RefinementConfig` usage via `denovo_predict()`.

---

## Output Format

`denovo` writes standard GFF3 with complete transcript hierarchies (`gene`, `mRNA`, `exon`, `CDS`, `five_prime_UTR`, `three_prime_UTR`) and deterministic ordering across thread counts (`-t 1` matches `-t 4`):

```gff3
##gff-version 3
##generated-by annorefine v2026.2.22
NC_026501.1	annorefine	gene	1170	2938	.	-	.	ID=novel_NC_026501.1_1170_2938_minus;Name=Novel gene
NC_026501.1	annorefine	mRNA	1170	2938	.	-	.	ID=novel_NC_026501.1_1170_2938_minus-T1;Name=Novel transcript;Parent=novel_NC_026501.1_1170_2938_minus
NC_026501.1	annorefine	exon	1170	1449	.	-	.	ID=novel_NC_026501.1_1170_2938_minus-T1.exon1;Parent=novel_NC_026501.1_1170_2938_minus-T1
NC_026501.1	annorefine	exon	1528	2938	.	-	.	ID=novel_NC_026501.1_1170_2938_minus-T1.exon2;Parent=novel_NC_026501.1_1170_2938_minus-T1
NC_026501.1	annorefine	CDS	1436	1449	.	-	2	ID=novel_NC_026501.1_1170_2938_minus-T1.cds1;Parent=novel_NC_026501.1_1170_2938_minus-T1
NC_026501.1	annorefine	CDS	1528	1990	.	-	0	ID=novel_NC_026501.1_1170_2938_minus-T1.cds2;Parent=novel_NC_026501.1_1170_2938_minus-T1
NC_026501.1	annorefine	five_prime_UTR	1991	2938	.	-	.	ID=novel_NC_026501.1_1170_2938_minus-T1.5utr1;Parent=novel_NC_026501.1_1170_2938_minus-T1
NC_026501.1	annorefine	three_prime_UTR	1170	1435	.	-	.	ID=novel_NC_026501.1_1170_2938_minus-T1.3utr1;Parent=novel_NC_026501.1_1170_2938_minus-T1
```

## Next Steps

- [Example Workflows](examples.md) — End-to-end benchmarks on *Neurospora crassa* (Illumina) and *Aspergillus niger* (ONT)
- [UTR Refinement](utrs.md) — Refine UTRs on an existing annotation
- [BAM to Hints](bam2hints.md) — Export Augustus/GeneMark hints from the same BAM
