"""
Tests for AnnoRefine Python bindings
"""

import os
import struct
import tempfile
import zlib
from pathlib import Path

import pytest

try:
    import annorefine

    ANNOREFINE_AVAILABLE = True
except ImportError:
    ANNOREFINE_AVAILABLE = False


def _bgzf_block(payload: bytes) -> bytes:
    """Wrap raw bytes in a valid BGZF block (RFC 1952 with BC extra subfield)."""
    compressor = zlib.compressobj(
        level=6, method=zlib.DEFLATED, wbits=-zlib.MAX_WBITS
    )
    cdata = compressor.compress(payload) + compressor.flush()
    bsize = 18 + len(cdata) + 8 - 1  # XLEN(6) + header(12) + cdata + trailer(8) - 1
    header = struct.pack(
        "<BBBBIBBHBBHH",
        31,
        139,
        8,
        4,  # FEXTRA
        0,
        0,
        255,
        6,  # XLEN = 6
        66,
        67,  # 'B', 'C'
        2,  # SLEN = 2
        bsize,
    )
    crc = zlib.crc32(payload) & 0xFFFFFFFF
    trailer = struct.pack("<II", crc, len(payload) & 0xFFFFFFFF)
    return header + cdata + trailer


def _bam_record(
    qname: bytes,
    ref_id: int,
    pos0: int,
    flag: int,
    mapq: int,
    cigar_ops: list[tuple[int, str]],
    nh: int | None = None,
    ts: str | None = None,
) -> bytes:
    """Encode a single BAM v1 alignment record."""
    op_map = {"M": 0, "I": 1, "D": 2, "N": 3, "S": 4, "H": 5, "P": 6, "=": 7, "X": 8}
    cigar_ints = [((length << 4) | op_map[op]) for length, op in cigar_ops]
    qlen = sum(length for length, op in cigar_ops if op in ("M", "I", "S", "=", "X"))
    qname_nul = qname + b"\x00"
    seq_bytes = b"\x11" * ((qlen + 1) // 2)  # 'A' encoded as 1
    qual_bytes = b"\x1e" * qlen  # Q30
    aux = b""
    if nh is not None:
        aux += b"NHI" + struct.pack("<I", nh)
    if ts is not None:
        aux += b"tsA" + ts.encode("ascii")
    bin_val = 4681  # htslib reg2bin(0, 16384)
    fixed = struct.pack(
        "<iiBBHHHIiii",
        ref_id,
        pos0,
        len(qname_nul),
        mapq,
        bin_val,
        len(cigar_ints),
        flag,
        qlen,
        -1,
        -1,
        0,
    )
    assert len(fixed) == 32
    payload = fixed + qname_nul + struct.pack(f"<{len(cigar_ints)}I", *cigar_ints) + seq_bytes + qual_bytes + aux
    return struct.pack("<I", len(payload)) + payload


def _write_indexed_bam(bam_path: Path, contigs: list[tuple[str, int]], records: list[bytes]) -> None:
    """Write a minimal coordinate-sorted BGZF BAM file and a valid BAI v1 index."""
    header_text = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(
        f"@SQ\tSN:{name}\tLN:{length}\n" for name, length in contigs
    )
    header_bytes = header_text.encode("ascii")
    bam_hdr = b"BAM\x01" + struct.pack("<I", len(header_bytes)) + header_bytes + struct.pack("<I", len(contigs))
    for name, length in contigs:
        name_nul = name.encode("ascii") + b"\x00"
        bam_hdr += struct.pack("<I", len(name_nul)) + name_nul + struct.pack("<I", length)

    hdr_block = _bgzf_block(bam_hdr)
    rec_block = _bgzf_block(b"".join(records)) if records else b""
    eof_block = _bgzf_block(b"")
    bam_path.write_bytes(hdr_block + rec_block + eof_block)

    # Minimal BAI v1 indexing all alignments into bin 4681 (covers 0..16384 on ref 0)
    # and placing linear index entry 0 at start of rec_block.
    data_start_voff = (len(hdr_block) << 16)
    data_end_voff = ((len(hdr_block) + len(rec_block)) << 16)
    bai_path = Path(str(bam_path) + ".bai")
    bai = bytearray(b"BAI\x01")
    bai += struct.pack("<i", len(contigs))
    for idx in range(len(contigs)):
        if idx == 0 and records:
            # 1 bin (4681) with 1 chunk [data_start_voff, data_end_voff), 1 linear interval
            bai += struct.pack("<i", 1)
            bai += struct.pack("<Ii", 4681, 1)
            bai += struct.pack("<QQ", data_start_voff, data_end_voff)
            bai += struct.pack("<i", 1)
            bai += struct.pack("<Q", data_start_voff)
        else:
            bai += struct.pack("<ii", 0, 0)
    bai_path.write_bytes(bytes(bai))


def test_basic_imports():
    """Test that basic Python modules work"""
    import sys

    assert sys.version_info.major == 3
    assert os.path.exists(".")


@pytest.mark.skipif(not ANNOREFINE_AVAILABLE, reason="AnnoRefine Python bindings not available")
class TestAnnoRefine:
    """Test suite for AnnoRefine Python bindings"""

    def test_version(self):
        """Test version function"""
        version = annorefine.version()
        assert isinstance(version, str)
        assert len(version) > 0
        parts = version.split(".")
        assert len(parts) == 3
        assert int(parts[0]) >= 2025

    def test_refinement_config_default(self):
        """Test RefinementConfig with default values"""
        config = annorefine.RefinementConfig()

        assert config.min_coverage == 5
        assert config.min_splice_support == 3
        assert config.max_utr_extension == 1000
        assert config.enable_novel_gene_detection is False
        assert config.min_novel_gene_coverage == 10
        assert config.min_novel_gene_length == 300
        assert config.min_exon_length == 50
        assert config.validate_splice_sites is True

    def test_refinement_config_custom(self):
        """Test RefinementConfig with custom values"""
        config = annorefine.RefinementConfig(
            min_coverage=10,
            min_splice_support=5,
            max_utr_extension=2000,
            enable_novel_gene_detection=True,
            min_novel_gene_coverage=15,
            min_novel_gene_length=500,
            min_exon_length=100,
            validate_splice_sites=False,
        )

        assert config.min_coverage == 10
        assert config.min_splice_support == 5
        assert config.max_utr_extension == 2000
        assert config.enable_novel_gene_detection is True
        assert config.min_novel_gene_coverage == 15
        assert config.min_novel_gene_length == 500
        assert config.min_exon_length == 100
        assert config.validate_splice_sites is False

    def test_refinement_config_repr(self):
        """Test RefinementConfig string representation"""
        config = annorefine.RefinementConfig(min_coverage=10)
        repr_str = repr(config)
        assert "RefinementConfig" in repr_str
        assert "min_coverage=10" in repr_str

    def test_gene_model_repr(self):
        """Test GeneModel class is exported"""
        assert hasattr(annorefine, "GeneModel")

    def test_refine_function_signature(self):
        """Test that refine function exists with correct signature"""
        assert hasattr(annorefine, "refine")
        assert callable(annorefine.refine)

    def test_refine_annotations_function_signature(self):
        """Test that refine_annotations function exists with correct signature"""
        assert hasattr(annorefine, "refine_annotations")
        assert callable(annorefine.refine_annotations)

    def test_module_metadata(self):
        """Test module metadata"""
        assert hasattr(annorefine, "__version__")
        assert hasattr(annorefine, "__author__")
        assert hasattr(annorefine, "__description__")

        assert annorefine.__author__ == "Jon Palmer"
        assert "annotation" in annorefine.__description__.lower()

    def test_error_handling_missing_files(self):
        """Test error handling for missing input files"""
        with tempfile.NamedTemporaryFile(suffix=".gff3") as tmp_output:
            with pytest.raises(Exception):
                annorefine.refine(
                    fasta_file="nonexistent.fasta",
                    gff3_file="nonexistent.gff3",
                    bam_file="nonexistent.bam",
                    output_file=tmp_output.name,
                )

    def test_invalid_library_type_raises_value_error(self, tmp_path):
        """Invalid library_type strings must raise ValueError instead of silently defaulting."""
        out_hints = tmp_path / "hints.gff"
        with pytest.raises(ValueError):
            annorefine.bam2hints(
                bam_file=str(tmp_path / "missing.bam"),
                output_file=str(out_hints),
                library_type="INVALID",
            )
        with pytest.raises(ValueError):
            annorefine.refine(
                fasta_file=str(tmp_path / "missing.fa"),
                gff3_file=str(tmp_path / "missing.gff3"),
                bam_file=str(tmp_path / "missing.bam"),
                output_file=str(tmp_path / "out.gff3"),
                library_type="INVALID",
            )

    def test_join_hints_preserves_src_and_pri_and_handles_malformed(self, tmp_path):
        """funannotate2 merges Augustus src=XNT (protein) + src=E (RNA-seq) and GeneMark introns."""
        f1 = tmp_path / "augustus.hints.gff"
        f2 = tmp_path / "bam.hints.gff"
        out_all = tmp_path / "joined.gff"
        out_introns = tmp_path / "genemark.gff"

        f1.write_text(
            "# header\n"
            "contig_1\tprot\tintron\t100\t200\t0\t+\t.\tsrc=XNT;pri=4;grp=p1;\n"
            "contig_1\ttran\tintron\t100\t200\t0\t+\t.\tmult=2;pri=4;src=E;group=t1;\n"
            "contig_1\ttran\texonpart\t50\t99\t0\t+\t.\tsrc=E;pri=4;gp=t1;\n"
            "malformed_line_only_two\tcolumns\n"
        )
        f2.write_text(
            "contig_1\tb2h\tintron\t100\t200\t0\t+\t.\tmult=3;pri=4;src=E\n"
            "contig_1\tb2h\tintron\t100\t200\t0\t+\t.\tmult=1;pri=6;src=E\n"
        )

        res = annorefine.join_hints(input_files=[str(f1), str(f2)], output_file=str(out_all))
        assert res["input_files"] == 2
        assert res["total_input_hints"] == 6
        assert res["output_hints"] == 4

        data_lines = [l for l in out_all.read_text().splitlines() if not l.startswith("#")]
        assert len(data_lines) == 4
        # Ensure grp=/group=/gp= stripped and no double semicolons
        for line in data_lines:
            assert "grp=" not in line
            assert "group=" not in line
            assert "gp=" not in line
            assert ";;" not in line

        # src=E;pri=4 merged (2 + 3 = 5); src=XNT;pri=4 preserved (1); src=E;pri=6 preserved (1)
        assert any("mult=5;" in l and "src=E" in l and "pri=4" in l for l in data_lines)
        assert any("mult=1;" in l and "src=XNT" in l and "pri=4" in l for l in data_lines)
        assert any("mult=1;" in l and "src=E" in l and "pri=6" in l for l in data_lines)

        res_i = annorefine.join_hints(
            input_files=[str(f1), str(f2)],
            output_file=str(out_introns),
            introns_only=True,
        )
        assert res_i["output_hints"] == 3
        intron_lines = [l for l in out_introns.read_text().splitlines() if not l.startswith("#")]
        assert all(l.split("\t")[2] == "intron" for l in intron_lines)

    def test_filter_hints(self, tmp_path):
        """Test filter_hints by type, contig, and min_multiplicity."""
        inp = tmp_path / "in.gff"
        out = tmp_path / "out.gff"
        inp.write_text(
            "# comment\n"
            "c1\tb2h\tintron\t10\t50\t0\t+\t.\tmult=5; pri=4; src=E\n"
            "c1\tb2h\tintron\t60\t90\t0\t+\t.\tmult=1;pri=4;src=E\n"
            "c1\tb2h\texonpart\t1\t9\t0\t+\t.\tmult=10;pri=4;src=E\n"
            "c2\tb2h\tintron\t10\t50\t0\t+\t.\tmult=8;pri=4;src=E\n"
        )
        res = annorefine.filter_hints(
            input_file=str(inp),
            output_file=str(out),
            hint_types=["intron"],
            min_multiplicity=3,
            contig="c1",
        )
        assert res["total_hints"] == 4
        assert res["kept_hints"] == 1
        assert res["filtered_hints"] == 3
        lines = [l for l in out.read_text().splitlines() if not l.startswith("#")]
        assert len(lines) == 1
        assert lines[0].startswith("c1\tb2h\tintron\t10\t50\t")

    def test_end_to_end_bam2hints_detect_and_refine_with_contig_map(self, tmp_path):
        """Exercise funannotate2's exact bam2hints, detect_library_type, and refine call patterns."""
        bam_path = tmp_path / "reads.bam"
        fasta_path = tmp_path / "genome.fa"
        gff_path = tmp_path / "consensus.gff3"
        hints_default = tmp_path / "hints_default.gff"
        hints_no_ss = tmp_path / "hints_no_ss.gff"
        refined_path = tmp_path / "refined.gff3"

        # Soft-masked lowercase contig "contig_1" (len 800), BAM uses "NC_001"
        seq = ["c"] * 800
        # Forward gene: exon1 101..=200, intron 201..=260 (gt..ag), exon2 261..=380
        seq[120:123] = list("atg")
        seq[200:202] = list("gt")
        seq[258:260] = list("ag")
        seq[357:360] = list("taa")
        # Reverse gene: exon1 501..=680
        seq[677:680] = list("cat")
        seq[500:503] = list("tta")
        fasta_path.write_text(f">contig_1\n{''.join(seq)}\n")

        gff_path.write_text(
            "##gff-version 3\n"
            "contig_1\ttest\tgene\t101\t380\t.\t+\t.\tID=g_fwd\n"
            "contig_1\ttest\tmRNA\t101\t380\t.\t+\t.\tID=g_fwd-T1;Parent=g_fwd\n"
            "contig_1\ttest\texon\t101\t200\t.\t+\t.\tID=g_fwd-T1.e1;Parent=g_fwd-T1\n"
            "contig_1\ttest\texon\t261\t380\t.\t+\t.\tID=g_fwd-T1.e2;Parent=g_fwd-T1\n"
            "contig_1\ttest\tCDS\t121\t200\t.\t+\t0\tID=g_fwd-T1.c1;Parent=g_fwd-T1\n"
            "contig_1\ttest\tCDS\t261\t360\t.\t+\t1\tID=g_fwd-T1.c2;Parent=g_fwd-T1\n"
            "contig_1\ttest\tgene\t501\t680\t.\t-\t.\tID=g_rev\n"
            "contig_1\ttest\tmRNA\t501\t680\t.\t-\t.\tID=g_rev-T1;Parent=g_rev\n"
            "contig_1\ttest\texon\t501\t680\t.\t-\t.\tID=g_rev-T1.e1;Parent=g_rev-T1\n"
            "contig_1\ttest\tCDS\t501\t680\t.\t-\t0\tID=g_rev-T1.c1;Parent=g_rev-T1\n"
        )

        # RF paired-end reads covering forward gene 81..=400 and reverse gene 481..=700
        records = []
        for i in range(6):
            records.append(
                _bam_record(f"f{i}_1".encode(), 0, 80, 0x1 | 0x10 | 0x40, 60, [(120, "M"), (60, "N"), (140, "M")], nh=1)
            )
            records.append(
                _bam_record(f"f{i}_2".encode(), 0, 80, 0x1 | 0x80, 60, [(120, "M"), (60, "N"), (140, "M")], nh=1)
            )
            records.append(
                _bam_record(f"r{i}_1".encode(), 0, 480, 0x1 | 0x40, 60, [(220, "M")], nh=1)
            )
        # Multimapper NH=3 must be filtered when filter_multimappers=True
        records.append(
            _bam_record(b"multi", 0, 80, 0x1 | 0x10 | 0x40, 60, [(120, "M"), (60, "N"), (140, "M")], nh=3)
        )
        _write_indexed_bam(bam_path, [("NC_001", 800)], records)

        # 1. bam2hints with funannotate2's exact signature (splice_sites_on omitted -> True)
        res_b2h = annorefine.bam2hints(
            bam_file=str(bam_path),
            output_file=str(hints_default),
            library_type="RF",
            contig="NC_001",
            contig_map={"NC_001": "contig_1"},
            min_intron_len=30,
            max_intron_len=1000,
            min_mapping_quality=20,
            filter_multimappers=True,
            threads=1,
        )
        assert res_b2h["total_hints_generated"] > 0
        lines = [l for l in hints_default.read_text().splitlines() if not l.startswith("#")]
        assert all(l.startswith("contig_1\t") for l in lines)
        types = {l.split("\t")[2] for l in lines}
        assert {"intron", "dss", "ass"}.issubset(types)
        # Intron multiplicity must be 12 (6 R1 + 6 R2, excluding NH=3 multimapper)
        intron_line = next(l for l in lines if l.split("\t")[2] == "intron")
        assert "mult=12;" in intron_line

        # 2. Explicit splice_sites_on=False must be honored
        annorefine.bam2hints(
            bam_file=str(bam_path),
            output_file=str(hints_no_ss),
            library_type="RF",
            contig="NC_001",
            contig_map={"NC_001": "contig_1"},
            splice_sites_on=False,
        )
        no_ss_lines = [l for l in hints_no_ss.read_text().splitlines() if not l.startswith("#")]
        no_ss_types = {l.split("\t")[2] for l in no_ss_lines}
        assert "dss" not in no_ss_types
        assert "ass" not in no_ss_types
        assert "intron" in no_ss_types

        # 3. detect_library_type with contig_map
        det = annorefine.detect_library_type(
            gff3_file=str(gff_path),
            bam_file=str(bam_path),
            contig_map={"contig_1": "NC_001"},
        )
        assert det["library_type"] == "RF"
        assert det["strand_bias_ratio"] >= 0.99

        # 4. refine with funannotate2's exact signature and soft-masked genome + contig_map
        ref = annorefine.refine(
            fasta_file=str(fasta_path),
            gff3_file=str(gff_path),
            bam_file=str(bam_path),
            output_file=str(refined_path),
            library_type="RF",
            threads=2,
            contig_map={"contig_1": "NC_001"},
            enable_novel_gene_detection=False,
        )
        assert ref["genes_processed"] == 2
        assert ref["genes_failed"] == 0
        assert ref["transcripts_with_5utr_extension"] == 2
        assert ref["transcripts_with_3utr_extension"] == 2
        by_id = {g.id: g for g in ref["gene_models"]}
        assert by_id["g_fwd"].chromosome == "contig_1"
        assert (by_id["g_fwd"].start, by_id["g_fwd"].end) == (81, 400)
        assert by_id["g_rev"].chromosome == "contig_1"
        assert (by_id["g_rev"].start, by_id["g_rev"].end) == (481, 700)
        assert refined_path.stat().st_size > 0

    def test_config_parameter_types(self):
        """Test that config parameters accept correct types"""
        config = annorefine.RefinementConfig(min_coverage=10)
        assert config.min_coverage == 10

        config = annorefine.RefinementConfig(enable_novel_gene_detection=True)
        assert config.enable_novel_gene_detection is True

        config = annorefine.RefinementConfig(validate_splice_sites=False)
        assert config.validate_splice_sites is False

    def test_strand_detection_config(self):
        """Test strand detection configuration parameters"""
        config = annorefine.RefinementConfig()
        assert config.strand_bias_threshold == 0.65
        assert config.max_reads_for_strand_detection == 10000

        config = annorefine.RefinementConfig(
            strand_bias_threshold=0.8, max_reads_for_strand_detection=5000
        )
        assert config.strand_bias_threshold == 0.8
        assert config.max_reads_for_strand_detection == 5000

    def test_refine_novel_gene_detection_multi_exon_and_intronless(self, tmp_path):
        """End-to-end Python test for novel multi-exon and intronless gene model building."""
        seq = bytearray(b"C" * 1600)
        orf = b"ATG" + b"GCA" * 78 + b"TAA"  # 240 bp complete ORF (multi-exon >= 150 bp)
        orf_single = b"ATG" + b"GCA" * 98 + b"TAA"  # 300 bp complete ORF (single-exon >= 300 bp)

        # Novel 2-exon '+' gene: 101..=260, intron 261..=320 (GT-AG), 321..=480
        seq[140:260] = orf[:120]
        seq[260:262] = b"GT"
        seq[318:320] = b"AG"
        seq[320:440] = orf[120:]

        # Novel intronless '+' gene: 701..=1080 (CDS 731..=1030)
        seq[730:1030] = orf_single

        fasta_path = tmp_path / "genome.fa"
        fasta_path.write_text(f">chr1\n{seq.decode()}\n")

        gff_path = tmp_path / "empty.gff3"
        gff_path.write_text("##gff-version 3\n")

        bam_path = tmp_path / "reads.bam"
        out_path = tmp_path / "refined.gff3"

        records = []
        for i in range(12):
            # PairedRF R1 reverse => Forward transcript strand
            records.append(
                _bam_record(
                    f"m{i}".encode(), 0, 100, 0x1 | 0x10 | 0x40, 60, [(160, "M"), (60, "N"), (160, "M")]
                )
            )
            records.append(
                _bam_record(
                    f"s{i}".encode(), 0, 700, 0x1 | 0x10 | 0x40, 60, [(380, "M")]
                )
            )
        _write_indexed_bam(bam_path, [("chr1", 1600)], records)

        result = annorefine.refine(
            fasta_file=str(fasta_path),
            gff3_file=str(gff_path),
            bam_file=str(bam_path),
            output_file=str(out_path),
            enable_novel_gene_detection=True,
            min_novel_gene_coverage=10,
            min_novel_gene_length=300,
            min_exon_length=50,
            library_type="RF",
        )
        assert result["novel_genes_detected"] == 2
        gff_lines = [l for l in out_path.read_text().splitlines() if not l.startswith("#")]
        feature_types = {l.split("\t")[2] for l in gff_lines}
        assert {"gene", "mRNA", "exon", "CDS", "five_prime_UTR", "three_prime_UTR"}.issubset(
            feature_types
        )
        exon_coords = [
            (int(cols[3]), int(cols[4]))
            for l in gff_lines
            if (cols := l.split("\t"))[2] == "exon"
        ]
        assert exon_coords == [(101, 260), (321, 480), (701, 1080)]

    def test_denovo_standalone_and_with_existing_gff3(self, tmp_path):
        """Test standalone annorefine.denovo() without and with exclusion GFF3."""
        seq = bytearray(b"C" * 1600)
        orf = b"ATG" + b"GCA" * 78 + b"TAA"  # 240 bp complete ORF
        orf_single = b"ATG" + b"GCA" * 98 + b"TAA"  # 300 bp complete ORF

        # 2-exon '+' gene: 101..=260, intron 261..=320 (GT-AG), 321..=480
        seq[140:260] = orf[:120]
        seq[260:262] = b"GT"
        seq[318:320] = b"AG"
        seq[320:440] = orf[120:]

        # Intronless '+' gene: 701..=1080 (CDS 731..=1030)
        seq[730:1030] = orf_single

        fasta_path = tmp_path / "genome.fa"
        fasta_path.write_text(f">chr1\n{seq.decode()}\n")

        bam_path = tmp_path / "reads.bam"
        out_pure = tmp_path / "denovo_pure.gff3"
        out_excl = tmp_path / "denovo_excl.gff3"
        existing_gff = tmp_path / "existing.gff3"
        existing_gff.write_text(
            "##gff-version 3\n"
            "chr1\ttest\tgene\t701\t1080\t.\t+\t.\tID=g_exist\n"
            "chr1\ttest\tmRNA\t701\t1080\t.\t+\t.\tID=t_exist;Parent=g_exist\n"
            "chr1\ttest\texon\t701\t1080\t.\t+\t.\tID=e_exist;Parent=t_exist\n"
            "chr1\ttest\tCDS\t731\t1030\t.\t+\t0\tID=c_exist;Parent=t_exist\n"
        )

        records = []
        for i in range(12):
            records.append(
                _bam_record(
                    f"m{i}".encode(),
                    0,
                    100,
                    0x1 | 0x10 | 0x40,
                    60,
                    [(160, "M"), (60, "N"), (160, "M")],
                )
            )
            records.append(
                _bam_record(
                    f"s{i}".encode(), 0, 700, 0x1 | 0x10 | 0x40, 60, [(380, "M")]
                )
            )
        _write_indexed_bam(bam_path, [("chr1", 1600)], records)

        # Pure de novo (no gff3_file)
        res_pure = annorefine.denovo(
            fasta_file=str(fasta_path),
            bam_file=str(bam_path),
            output_file=str(out_pure),
            library_type="RF",
        )
        assert res_pure["novel_genes_detected"] == 2
        assert res_pure["multi_exon_genes"] == 1
        assert res_pure["single_exon_genes"] == 1
        assert res_pure["library_type"] == "RF"
        assert len(res_pure["gene_models"]) == 2
        assert out_pure.stat().st_size > 0

        # With existing GFF3 exclusion and library_type="auto"
        res_excl = annorefine.denovo(
            fasta_file=str(fasta_path),
            bam_file=str(bam_path),
            output_file=str(out_excl),
            gff3_file=str(existing_gff),
            library_type="auto",
        )
        assert res_excl["novel_genes_detected"] == 1
        assert res_excl["multi_exon_genes"] == 1
        assert res_excl["single_exon_genes"] == 0
        assert res_excl["library_type"] == "RF"
        gff_text = out_excl.read_text()
        assert "g_exist" not in gff_text
        assert "novel_chr1_101_480_plus" in gff_text

    def test_denovo_long_reads(self, tmp_path):
        """Test RefinementConfig.long_reads and annorefine.denovo(..., long_reads=True)."""
        assert annorefine.RefinementConfig().long_reads is False
        cfg = annorefine.RefinementConfig(long_reads=True)
        assert cfg.long_reads is True
        assert "long_reads=true" in repr(cfg)

        seq = bytearray(b"C" * 1800)
        orf = b"ATG" + b"GCA" * 78 + b"TAA"  # 240 bp complete ORF
        orf_single = b"ATG" + b"GCA" * 98 + b"TAA"  # 300 bp complete ORF

        # 2-exon '+' gene: 101..=260, intron 261..=320 (GT-AG), 321..=480
        seq[140:260] = orf[:120]
        seq[260:262] = b"GT"
        seq[318:320] = b"AG"
        seq[320:440] = orf[120:]

        # Single-exon '+' gene without ts tag: 901..=1280 (CDS 931..=1230)
        seq[930:1230] = orf_single

        fasta_path = tmp_path / "ont_genome.fa"
        fasta_path.write_text(f">chr1\n{seq.decode()}\n")
        bam_path = tmp_path / "ont_reads.bam"
        out_path = tmp_path / "ont_denovo.gff3"

        records = []
        # 3x depth long reads with ts:A:+ (one shifted -2 bp on intron to exercise snapping)
        for i in range(2):
            records.append(
                _bam_record(
                    f"m{i}".encode(),
                    0,
                    100,
                    0,
                    60,
                    [(160, "M"), (60, "N"), (160, "M")],
                    ts="+",
                )
            )
        records.append(
            _bam_record(
                b"m_jit",
                0,
                100,
                0,
                60,
                [(158, "M"), (60, "N"), (162, "M")],
                ts="+",
            )
        )
        for i in range(3):
            records.append(_bam_record(f"s{i}".encode(), 0, 900, 0, 60, [(380, "M")]))

        _write_indexed_bam(bam_path, [("chr1", 1800)], records)

        res = annorefine.denovo(
            fasta_file=str(fasta_path),
            bam_file=str(bam_path),
            output_file=str(out_path),
            long_reads=True,
        )
        assert res["novel_genes_detected"] == 2
        assert res["multi_exon_genes"] == 1
        assert res["single_exon_genes"] == 1
        assert res["library_type"] == "U"
        gff_text = out_path.read_text()
        assert "novel_chr1_101_480_plus" in gff_text
        assert "novel_chr1_901_1280_plus" in gff_text


if __name__ == "__main__":
    pytest.main([__file__])
