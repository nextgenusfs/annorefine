# CLI Reference

Complete command-line reference for all `annorefine` subcommands (`denovo`, `utrs`, `bam2hints`).

```bash
annorefine --help
annorefine --version
```

---

## `annorefine denovo`

Predict de novo protein-coding gene models directly from RNA-seq alignments (Illumina short reads or Oxford Nanopore long reads with `-L`).

**Usage:**
```bash
annorefine denovo [OPTIONS] --fasta <FILE> --bam <FILE> --output <FILE>
```

**Required Arguments:**
- `-f, --fasta <FILE>`: Input FASTA file containing genome sequences
- `-b, --bam <FILE>`: Input BAM file containing sorted and indexed RNA-seq alignments
- `-o, --output <FILE>`: Output GFF3 file for predicted de novo gene models

**Optional Arguments:**
- `-g, --gff3 <FILE>`: Optional GFF3 file of existing annotations (excluded from de novo predictions and used for `--stranded auto`)
- `--stranded <TYPE>`: Library strandedness specification: `auto`, `F`, `R`, `U`, `RF`, `FR`, `UU` (default: `auto`)
- `-L, --long-reads`: Enable Oxford Nanopore / long-read isoform assembly mode (uses `ts`/`XS` tags and read-chain clustering)
- `--min-coverage <MIN_COVERAGE>`: Minimum coverage for exon/UTR island boundaries (default: `5` short-read, `2` with `--long-reads`)
- `--min-novel-coverage <MIN_NOVEL_COVERAGE>`: Minimum median exonic coverage for predicted novel genes (default: `10` short-read, `3` with `--long-reads`)
- `--min-novel-length <MIN_NOVEL_LENGTH>`: Minimum spliced transcript length for novel genes in bp (default: `300`)
- `--min-exon-length <MIN_EXON_LENGTH>`: Minimum exon length in bp (default: `50`)
- `--min-splice-support <MIN_SPLICE_SUPPORT>`: Minimum number of supporting reads for splice junctions (default: `3` short-read, `2` with `--long-reads`)
- `--no-splice-validation`: Skip canonical splice site validation
- `--strand-bias-threshold <THRESHOLD>`: Strand bias threshold for detecting stranded RNA-seq, range 0.5–1.0 (default: `0.65`)
- `--max-reads-strand-detection <N>`: Maximum reads to sample for strand detection (default: `10000`)
- `-t, --threads <THREADS>`: Number of threads to use for parallel processing (default: auto-detected)
- `-v, --verbose`: Verbose output (shows warnings and debug info)

**Examples:**
```bash
# Short-read Illumina (RF-stranded)
annorefine denovo -f genome.fa -b rnaseq.bam -o denovo.gff3 --stranded RF -t 4

# ONT cDNA long reads (reads minimap2 ts:A / XS:A tags + splice motifs)
annorefine denovo -f genome.fa -b ont_cdna.bam -o denovo_ont.gff3 -L -t 4

# ONT Direct RNA (forward-stranded)
annorefine denovo -f genome.fa -b ont_drna.bam -o denovo_drna.gff3 -L --stranded F -t 4

# Gap-filling mode (exclude existing gene annotations)
annorefine denovo -f genome.fa -b rnaseq.bam -g existing.gff3 -o novel_only.gff3 -t 4
```

See the [De Novo Gene Prediction Guide](../guide/denovo.md) for tuning tips and internals.

---

## `annorefine utrs`

Extend and trim 5'/3' UTRs on existing gene annotations using RNA-seq evidence, with optional novel gene detection.

**Usage:**
```bash
annorefine utrs [OPTIONS] --fasta <FILE> --gff3 <FILE> --bam <FILE> --output <FILE>
```

**Required Arguments:**
- `-f, --fasta <FILE>`: Input FASTA file containing genome sequences
- `-g, --gff3 <FILE>`: Input GFF3 file containing gene annotations
- `-b, --bam <FILE>`: Input BAM file containing sorted and indexed RNA-seq alignments
- `-o, --output <FILE>`: Output GFF3 file for refined annotations

**Optional Arguments:**
- `--min-coverage <MIN_COVERAGE>`: Minimum coverage threshold for UTR extension (default: `5`)
- `--min-splice-support <MIN_SPLICE_SUPPORT>`: Minimum number of supporting reads for splice junction (default: `3`)
- `--max-utr-extension <MAX_UTR_EXTENSION>`: Maximum UTR extension length in bp (default: `1000`)
- `--detect-novel-genes`: Enable detection of novel genes from RNA-seq evidence
- `--min-novel-coverage <MIN_NOVEL_COVERAGE>`: Minimum coverage for novel gene detection (default: `10`)
- `--min-novel-length <MIN_NOVEL_LENGTH>`: Minimum length for novel genes in bp (default: `300`)
- `--min-exon-length <MIN_EXON_LENGTH>`: Minimum exon length in bp (default: `50`)
- `--no-splice-validation`: Skip splice site validation
- `--strand-bias-threshold <THRESHOLD>`: Strand bias threshold for detecting stranded RNA-seq, range 0.5–1.0 (default: `0.65`)
- `--stranded <TYPE>`: Library strandedness specification: `auto`, `F`, `R`, `U`, `RF`, `FR`, `UU` (default: `auto`)
- `--max-reads-strand-detection <N>`: Maximum reads to sample for strand detection (default: `10000`)
- `-t, --threads <THREADS>`: Number of threads to use for parallel processing (default: auto-detected)
- `-v, --verbose`: Verbose output (shows warnings and debug info)

**Example:**
```bash
annorefine utrs \
    -f genome.fa \
    -g annotations.gff3 \
    -b rnaseq.bam \
    -o refined.gff3 \
    --detect-novel-genes \
    -t 4
```

See the [UTR Refinement Guide](../guide/utrs.md) for details.

---

## `annorefine bam2hints`

Convert RNA-seq BAM alignments into hints GFF format for Augustus and GeneMark.

**Usage:**
```bash
annorefine bam2hints [OPTIONS] --bam <FILE> --output <FILE> --stranded <TYPE>
```

**Required Arguments:**
- `-i, --bam <FILE>`: Input BAM file (sorted by target sequence names and coordinates; indexed for multi-threaded streaming)
- `-o, --output <FILE>`: Output GFF hints file
- `--stranded <TYPE>`: Library strandedness specification: `FR`, `RF`, `UU`, `F`, `R`, `U`

**Optional Arguments:**
- `-p, --priority <PRIORITY>`: Priority of hint group (default: `4`)
- `-g, --maxgaplen <MAX_GAP_LEN>`: Gaps at most this length are closed (default: `14`)
- `-m, --minintronlen <MIN_INTRON_LEN>`: Gaps shorter than this and longer than `maxgaplen` are discarded (default: `32`)
- `-M, --maxintronlen <MAX_INTRON_LEN>`: Alignments with longer gaps are discarded (default: `350000`; use `5000` for fungi)
- `-b, --MinEndBlockLen <MIN_END_BLOCK_LEN>`: Minimum length of a dangling exon (default: `8`)
- `-q, --maxQgaplen <MAX_QUERY_GAP_LEN>`: Maximum gap length in query sequence (default: `5`)
- `-x, --exonhints`: Compute `exonpart`, `exon`, and splice-site hints in addition to `intron` hints
- `-e, --ep_cutoff <EXONPART_CUTOFF>`: Bases trimmed off each `exonpart` hint at alignment ends (default: `10`)
- `-s, --source <SOURCE>`: Source identifier (default: `E`)
- `-I, --intronsonly`: Only retrieve `intron` hints
- `-n, --nomult`: Do not summarize multiple identical intron hints into one
- `-r, --remove_redundant`: Keep only the strongest hint for a region
- `-C, --maxcoverage <MAX_COVERAGE>`: Maximum hints at a given position; `0` disables filtering (default: `0`)
- `-S, --ssOn`: Force splice-site (`dss`, `ass`) hints even with `--intronsonly` (auto-enabled when not `--intronsonly`)
- `-T, --trunkSS`: Include splice-site hints from ends of truncated alignments
- `-v, --score <SCORE>`: Score column value (default: `0.0`)
- `-G, --maxgenelen <MAX_GENE_LEN>`: Ignore alignments spanning more than this length (default: `400000`)
- `-Q, --min-mapq <MIN_MAPPING_QUALITY>`: Minimum MAPQ to accept an alignment; `0` disables filtering (default: `0`)
- `-F, --filter-multimappers`: Filter out multi-mapping reads (`NH` tag > 1)
- `-t, --threads <THREADS>`: Number of threads to use for parallel processing (default: `1`)
- `--verbose`: Enable verbose output

*Note: `-v` is `--score` in `bam2hints` (unlike `denovo`/`utrs`, where `-v` is `--verbose`). For per-contig filtering (`contig=`), region filtering (`region=`), contig renaming (`contig_map=`), `join_hints()`, and `filter_hints()`, use the [Python API](functions.md).*

**Examples:**
```bash
# Augustus hints (with exon/exonpart and splice-site hints)
annorefine bam2hints -i rnaseq.bam -o hints.gff --stranded RF -x -M 5000 -t 4

# GeneMark intron-only hints
annorefine bam2hints -i rnaseq.bam -o gm_hints.gff --stranded RF -I -M 5000 -t 4
```

---

## Output Formats

### GFF Hints Format (`bam2hints`)

```
# gene model hints generated by annorefine bam2hints
# Input BAM file: rnaseq.bam
# Configuration: priority=4, source=E, introns_only=false, max_coverage=0
# Format: seqname	source	feature	start	end	score	strand	frame	attributes
chr1	b2h	intron	1000	2000	0	+	.	mult=15;pri=4;src=E
chr1	b2h	dss	1000	1000	0	+	.	mult=15;pri=4;src=E
chr1	b2h	ass	2000	2000	0	+	.	mult=15;pri=4;src=E
chr1	b2h	exon	2001	2500	0	+	.	mult=10;pri=4;src=E
```

### GFF3 Annotation Format (`denovo` / `utrs`)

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

- [Python Functions Reference](functions.md) — Exact Python signatures and return dicts
- [Read Alignment Guide](../guide/alignment.md) — Preparing sorted, indexed BAM files
- [Example Workflows](../guide/examples.md) — *N. crassa* (Illumina) and *A. niger* (ONT) walkthroughs
