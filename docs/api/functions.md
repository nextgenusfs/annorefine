# Python Functions Reference

Complete reference for all Python functions and configuration classes exported by `annorefine`.

---

## De Novo Gene Prediction

### `denovo()`

Convenience wrapper around [`denovo_predict()`](#denovo_predict) accepting keyword arguments and automatically choosing short-read or ONT long-read defaults when coverage/junction thresholds are `None`.

**Signature:**
```python
annorefine.denovo(
    fasta_file: str,
    bam_file: str,
    output_file: str,
    *,
    gff3_file: str = None,
    long_reads: bool = False,
    min_coverage: int = None,
    min_splice_support: int = None,
    min_novel_gene_coverage: int = None,
    min_novel_gene_length: int = 300,
    min_exon_length: int = 50,
    validate_splice_sites: bool = True,
    strand_bias_threshold: float = 0.65,
    max_reads_for_strand_detection: int = 10000,
    library_type: str = "auto",
    contig_map: dict = None,
    threads: int = None,
) -> dict
```

**Parameters:**

- `fasta_file` (`str`): Path to genome FASTA file
- `bam_file` (`str`): Path to coordinate-sorted, indexed RNA-seq BAM file
- `output_file` (`str`): Path for output GFF3 file containing predicted de novo genes
- `gff3_file` (`str | None`): Optional GFF3 of existing annotations to exclude (also used when `library_type="auto"`)
- `long_reads` (`bool`): Enable ONT long-read isoform assembly mode (uses `ts:A`/`XS:A` tags and read-chain clustering) (default: `False`)
- `min_coverage` (`int | None`): Minimum coverage for exon/UTR island boundaries (`None` → `2` if `long_reads=True`, else `5`)
- `min_splice_support` (`int | None`): Minimum supporting reads for splice junctions (`None` → `2` if `long_reads=True`, else `3`)
- `min_novel_gene_coverage` (`int | None`): Minimum median exonic coverage for predicted genes (`None` → `3` if `long_reads=True`, else `10`)
- `min_novel_gene_length` (`int`): Minimum spliced transcript length in bp (default: `300`)
- `min_exon_length` (`int`): Minimum exon length in bp (default: `50`)
- `validate_splice_sites` (`bool`): Validate canonical splice sites (default: `True`)
- `strand_bias_threshold` (`float`): Threshold for strand detection, range `0.5`–`1.0` (default: `0.65`)
- `max_reads_for_strand_detection` (`int`): Max reads sampled for strand detection (default: `10000`)
- `library_type` (`str`): `"auto"`, `"F"`, `"R"`, `"U"`, `"FR"`, `"RF"`, or `"UU"` (default: `"auto"`)
- `contig_map` (`dict | None`): Map FASTA/GFF3 contig names to BAM contig names (default: `None`)
- `threads` (`int | None`): Number of parallel worker threads (`None` = auto-detected)

**Returns:**
```python
{
    "novel_genes_detected": int,   # Total predicted gene models
    "multi_exon_genes": int,       # Multi-exon predicted gene models
    "single_exon_genes": int,      # Single-exon predicted gene models
    "library_type": str,           # Effective library code ("F", "R", "U", "FR", "RF", "UU")
    "output_file": str,            # Output GFF3 path
    "gene_models": list[GeneModel] # List of predicted GeneModel summaries
}
```

**Example:**
```python
import annorefine

# ONT cDNA long reads
res = annorefine.denovo(
    fasta_file="genome.fa",
    bam_file="ont_cdna.bam",
    output_file="denovo_ont.gff3",
    long_reads=True,
    threads=4,
)
print(res["novel_genes_detected"], res["multi_exon_genes"], res["single_exon_genes"])
```

### `denovo_predict()`

Lower-level standalone de novo gene prediction accepting a [`RefinementConfig`](#refinementconfig) object.

**Signature:**
```python
annorefine.denovo_predict(
    fasta_file: str,
    bam_file: str,
    output_file: str,
    gff3_file: str = None,
    config: RefinementConfig = None,
    threads: int = None,
    contig_map: dict = None,
) -> dict
```

Always sets `enable_novel_gene_detection = True` on the effective configuration. Returns the same dictionary structure as `denovo()`.

---

## Annotation Refinement

### `refine()`

Convenience function for refining existing GFF3 annotations using RNA-seq alignments.

**Signature:**
```python
annorefine.refine(
    fasta_file: str,
    gff3_file: str,
    bam_file: str,
    output_file: str,
    *,
    min_coverage: int = 5,
    min_splice_support: int = 3,
    max_utr_extension: int = 1000,
    enable_novel_gene_detection: bool = False,
    min_novel_gene_coverage: int = 10,
    min_novel_gene_length: int = 300,
    min_exon_length: int = 50,
    validate_splice_sites: bool = True,
    strand_bias_threshold: float = 0.65,
    max_reads_for_strand_detection: int = 10000,
    library_type: str = "auto",
    contig_map: dict = None,
    threads: int = None,
) -> dict
```

**Parameters:**

- `fasta_file` (`str`): Path to genome FASTA file
- `gff3_file` (`str`): Path to input GFF3 annotation file
- `bam_file` (`str`): Path to sorted, indexed RNA-seq BAM file
- `output_file` (`str`): Path for output refined GFF3 file
- `min_coverage` (`int`): Minimum coverage for UTR extension (default: `5`)
- `min_splice_support` (`int`): Minimum reads supporting splice junctions (default: `3`)
- `max_utr_extension` (`int`): Maximum UTR extension length in bp (default: `1000`)
- `enable_novel_gene_detection` (`bool`): Enable novel gene discovery (default: `False`)
- `min_novel_gene_coverage` (`int`): Minimum coverage for novel genes (default: `10`)
- `min_novel_gene_length` (`int`): Minimum length for novel genes in bp (default: `300`)
- `min_exon_length` (`int`): Minimum exon length in bp (default: `50`)
- `validate_splice_sites` (`bool`): Validate canonical splice sites (default: `True`)
- `strand_bias_threshold` (`float`): Threshold for strand detection, range `0.5`–`1.0` (default: `0.65`)
- `max_reads_for_strand_detection` (`int`): Max reads sampled for strand detection (default: `10000`)
- `library_type` (`str`): `"auto"`, `"F"`, `"R"`, `"U"`, `"FR"`, `"RF"`, or `"UU"` (default: `"auto"`)
- `contig_map` (`dict | None`): Map GFF3 contig names to BAM contig names (default: `None`)
- `threads` (`int | None`): Number of threads (`None` = auto-detected)

**Returns:**
```python
{
    "genes_processed": int,                    # Total genes processed
    "genes_failed": int,                       # Genes that failed processing
    "transcripts_with_structure_changes": int, # Transcripts with exon/intron changes
    "transcripts_with_5utr_extension": int,    # Transcripts with 5' UTR extended
    "transcripts_with_3utr_extension": int,    # Transcripts with 3' UTR extended
    "transcripts_with_5utr_trimming": int,     # Transcripts with 5' UTR trimmed
    "transcripts_with_3utr_trimming": int,     # Transcripts with 3' UTR trimmed
    "novel_genes_detected": int,               # Novel genes discovered
    "gene_models": list[GeneModel],            # List of GeneModel summaries
    "output_file": str,                        # Path to output GFF3 file
}
```

### `refine_annotations()`

Lower-level annotation refinement interface accepting a [`RefinementConfig`](#refinementconfig) object.

**Signature:**
```python
annorefine.refine_annotations(
    fasta_file: str,
    gff3_file: str,
    bam_file: str,
    output_file: str,
    config: RefinementConfig = None,
    threads: int = None,
    contig_map: dict = None,
) -> dict
```

Returns the same dictionary structure as `refine()`.

---

## Hint Generation & Processing

### `bam2hints()`

Convert BAM alignments to Augustus/GeneMark hints format.

**Signature:**
```python
annorefine.bam2hints(
    bam_file: str,
    output_file: str,
    library_type: str,
    *,
    priority: int = 4,
    max_gap_len: int = 14,
    min_intron_len: int = 32,
    max_intron_len: int = 350000,
    min_end_block_len: int = 8,
    max_query_gap_len: int = 5,
    exonpart_cutoff: int = 10,
    source: str = "E",
    introns_only: bool = False,
    no_multiplicity: bool = False,
    remove_redundant: bool = False,
    max_coverage: int = 0,
    splice_sites_on: bool = None,
    truncated_splice_sites: bool = False,
    score: float = 0.0,
    max_gene_len: int = 400000,
    min_mapping_quality: int = 0,
    filter_multimappers: bool = False,
    threads: int = None,
    contig: str = None,
    region: tuple = None,
    contig_map: dict = None,
) -> dict
```

**Parameters:**

- `bam_file` (`str`): Input BAM file (must be sorted and indexed for multi-threaded streaming, `contig=`, or `region=`)
- `output_file` (`str`): Output GFF hints file path
- `library_type` (`str`): `"FR"`, `"RF"`, `"UU"`, `"F"`, `"R"`, or `"U"`
- `priority` (`int`): Priority of hint group (default: `4`)
- `max_gap_len` (`int`): Close alignment gaps at most this length (default: `14`)
- `min_intron_len` (`int`): Minimum intron length (default: `32`)
- `max_intron_len` (`int`): Maximum intron length (default: `350000`; use `5000` for fungi)
- `min_end_block_len` (`int`): Minimum dangling exon length (default: `8`)
- `max_query_gap_len` (`int`): Maximum gap length in query sequence (default: `5`)
- `exonpart_cutoff` (`int`): Bases trimmed off each `exonpart` hint at alignment ends (default: `10`)
- `source` (`str`): Source tag value (default: `"E"`)
- `introns_only` (`bool`): Only output `intron` hints (default: `False`)
- `no_multiplicity` (`bool`): Do not collapse identical intron hints (default: `False`)
- `remove_redundant` (`bool`): Keep only the strongest hint for a region (default: `False`)
- `max_coverage` (`int`): Maximum hints at a position; `0` = unlimited (default: `0`)
- `splice_sites_on` (`bool | None`): Output `dss`/`ass` hints (`None` → `not introns_only`)
- `truncated_splice_sites` (`bool`): Include splice sites from truncated alignments (default: `False`)
- `score` (`float`): Score column value (default: `0.0`)
- `max_gene_len` (`int`): Ignore alignments spanning more than this length (default: `400000`)
- `min_mapping_quality` (`int`): Minimum MAPQ; `0` = no filtering (default: `0`)
- `filter_multimappers` (`bool`): Filter reads with `NH` tag > 1 (default: `False`)
- `threads` (`int | None`): Number of parallel worker threads (`None` = auto-detected)
- `contig` (`str | None`): Process only this contig (requires `.bai` index)
- `region` (`tuple[str, int, int] | None`): Process `(contig, start, end)` (1-based; requires `.bai` index)
- `contig_map` (`dict | None`): Rename BAM contigs in output GFF (default: `None`)

**Returns:**
```python
{
    "alignments_processed": int,  # Valid primary alignments scanned
    "alignments_with_hints": int, # Alignments that contributed hints
    "total_hints_generated": int, # Hint lines written to output_file
    "output_file": str,           # Output GFF path
    "config": Bam2HintsConfig,    # Effective Bam2HintsConfig object
}
```

### `bam2hints_convert()`

Lower-level BAM-to-hints function accepting a [`Bam2HintsConfig`](#bam2hintsconfig) object.

**Signature:**
```python
annorefine.bam2hints_convert(
    bam_file: str,
    output_file: str,
    library_type: str,
    config: Bam2HintsConfig = None,
    threads: int = None,
    contig: str = None,
    region: tuple = None,
) -> dict
```

Returns the same dictionary structure as `bam2hints()`.

### `join_hints()`

Join multiple hint GFF files and merge identical hints (summing `mult=` while keeping distinct `src=` and `pri=` values separate).

**Signature:**
```python
annorefine.join_hints(
    input_files: list[str],
    output_file: str,
    introns_only: bool = False,
) -> dict
```

**Returns:**
```python
{
    "input_files": int,       # Number of input files read
    "total_input_hints": int, # Total non-comment hint lines read
    "output_hints": int,      # Hint lines written after merging
    "output_file": str,       # Output GFF path
}
```

### `filter_hints()`

Filter a hint GFF file by feature type, minimum multiplicity, or contig.

**Signature:**
```python
annorefine.filter_hints(
    input_file: str,
    output_file: str,
    hint_types: list[str] = None,
    min_multiplicity: int = 1,
    contig: str = None,
) -> dict
```

**Returns:**
```python
{
    "total_hints": int,    # Total hint records inspected
    "filtered_hints": int, # Records removed
    "kept_hints": int,     # Records written
    "input_file": str,     # Input GFF path
    "output_file": str,    # Output GFF path
}
```

---

## Library Detection & Utilities

### `detect_library_type()`

Detect RNA-seq library strandedness by comparing aligned reads against existing GFF3 gene models.

**Signature:**
```python
annorefine.detect_library_type(
    gff3_file: str,
    bam_file: str,
    strand_bias_threshold: float = 0.65,
    max_reads: int = 10000,
    contig_map: dict = None,
) -> dict
```

**Returns:**
```python
{
    "library_type": str,       # "FR", "RF", or "UU"
    "strand_bias": str,        # "ForwardStranded", "ReverseStranded", or "Unstranded"
    "strand_bias_ratio": float,# 0.5–1.0 (higher = stronger strand bias)
    "total_reads": int,        # Total reads analyzed
    "mapped_reads": int,       # Mapped reads analyzed
}
```

### `version()`

Returns the AnnoRefine version string (`str`).

### `current_num_threads()`

Returns the current Rayon thread pool size (`int`).

---

## Configuration & Model Classes

### `RefinementConfig`

Configuration object for `refine_annotations()` and `denovo_predict()`. All fields have both getters and setters.

**Constructor:**
```python
annorefine.RefinementConfig(
    min_coverage: int = 5,
    min_splice_support: int = 3,
    max_utr_extension: int = 1000,
    enable_novel_gene_detection: bool = False,
    min_novel_gene_coverage: int = 10,
    min_novel_gene_length: int = 300,
    min_exon_length: int = 50,
    validate_splice_sites: bool = True,
    strand_bias_threshold: float = 0.65,
    max_reads_for_strand_detection: int = 10000,
    library_type: str = "auto",
    long_reads: bool = False,
)
```

### `Bam2HintsConfig`

Configuration object for `bam2hints_convert()`. Note that `library_type` is a required first positional/keyword argument. All fields have both getters and setters.

**Constructor:**
```python
annorefine.Bam2HintsConfig(
    library_type: str,
    priority: int = 4,
    max_gap_len: int = 14,
    min_intron_len: int = 32,
    max_intron_len: int = 350000,
    min_end_block_len: int = 8,
    max_query_gap_len: int = 5,
    exonpart_cutoff: int = 10,
    source: str = "E",
    introns_only: bool = False,
    no_multiplicity: bool = False,
    remove_redundant: bool = False,
    max_coverage: int = 0,
    splice_sites_on: bool = False,
    truncated_splice_sites: bool = False,
    score: float = 0.0,
    max_gene_len: int = 400000,
    min_mapping_quality: int = 0,
    filter_multimappers: bool = False,
    contig_map: dict = None,
)
```

### `GeneModel`

Read-only summary object returned inside `result["gene_models"]` from `denovo()`, `denovo_predict()`, `refine()`, and `refine_annotations()`.

**Attributes:**

- `id` (`str`): Gene identifier
- `chromosome` (`str`): Contig/chromosome name
- `start` (`int`): 1-based start coordinate
- `end` (`int`): 1-based end coordinate
- `strand` (`str`): `"Forward"`, `"Reverse"`, or `"Unknown"`
- `has_structural_changes` (`bool`): Whether refinement modified exon/intron/CDS structure
- `transcript_count` (`int`): Number of transcripts in the gene model
