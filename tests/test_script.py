"""Tests for rename-and-orient CLI."""
import subprocess
import sys
import tempfile
from pathlib import Path

HEADER = (
    "query\ttarget\trenamed_to\tquery_length\talignment_length\t"
    "coverage\tplus_strand\tminus_strand\tneeds_reverse_complement\n"
)
TEST_DATA = Path(__file__).parent / "test_data"

# Use 'python -m rename_and_orient.cli' so tests work regardless of PATH.
CLI_CMD = [sys.executable, "-m", "rename_and_orient.cli"]


def _run(cmd):
    return subprocess.run(cmd, capture_output=True, text=True)


def test_script_runs_on_test_data(paf_file, fasta_file):
    """Test that CLI runs successfully on test data."""
    with tempfile.TemporaryDirectory() as temp_dir:
        output_dir = Path(temp_dir) / "output"
        output_dir.mkdir()

        result = _run(
            CLI_CMD + [
                "--fasta", str(fasta_file),
                "--paf", str(paf_file),
                "--output-dir", str(output_dir),
                "--output-prefix", "test",
                "--min-coverage", "0.5",
            ]
        )

        assert result.returncode == 0, f"CLI failed with stderr: {result.stderr}"
        assert (output_dir / "test.fa").exists()
        assert (output_dir / "test.chromosome.list.csv").exists()
        assert (output_dir / "test.mapping.tsv").exists()

        content = (output_dir / "test.fa").read_text()
        assert '>' in content
        assert len(content) > 100


def test_mapping_table_mode_produces_output(tmp_path):
    """--mapping-table mode renames FASTA using a pre-built TSV, no PAF needed."""
    fasta = tmp_path / "hap2.fa"
    fasta.write_text(">SUPER_9\nATCGATCGATCG\n>SUPER_3\nGCTAGCTAGCTA\n")

    table = tmp_path / "mapping.tsv"
    table.write_text(
        HEADER
        + "SUPER_9\tchr_1\tSUPER_1\t12\t11\t0.92\t2\t9\tyes\n"
        + "SUPER_3\tchr_2\tSUPER_2\t12\t11\t0.92\t9\t2\tno\n"
    )

    out_dir = tmp_path / "out"
    result = _run(
        CLI_CMD + [
            "--fasta", str(fasta),
            "--mapping-table", str(table),
            "--output-dir", str(out_dir),
            "--output-prefix", "result",
        ]
    )

    assert result.returncode == 0, f"CLI failed:\n{result.stderr}"
    assert (out_dir / "result.fa").exists()
    assert (out_dir / "result.chromosome.list.csv").exists()

    headers = [
        line.strip()[1:]
        for line in (out_dir / "result.fa").read_text().splitlines()
        if line.startswith(">")
    ]
    assert "SUPER_1" in headers
    assert "SUPER_2" in headers


def test_mapping_table_mode_applies_rc(tmp_path):
    """Chromosome with needs_reverse_complement=yes must be RC'd in output FASTA."""
    seq = "AAAAACCCCC"  # RC = GGGGTTTTT
    fasta = tmp_path / "hap2.fa"
    fasta.write_text(f">SUPER_1\n{seq}\n")

    table = tmp_path / "mapping.tsv"
    table.write_text(HEADER + "SUPER_1\tchr_1\tSUPER_1\t10\t9\t0.9\t1\t8\tyes\n")

    out_dir = tmp_path / "out"
    _run(
        CLI_CMD + [
            "--fasta", str(fasta),
            "--mapping-table", str(table),
            "--output-dir", str(out_dir),
            "--output-prefix", "result",
        ]
    )

    content = (out_dir / "result.fa").read_text()
    assert "GGGGTTTTT" in content, f"Expected RC sequence in output, got:\n{content}"


def test_mapping_table_mode_unloc_follow_parent(tmp_path):
    """Unloc contigs unique to haplotype 2 appear right after their parent in output."""
    fasta = tmp_path / "hap2.fa"
    fasta.write_text(
        ">SUPER_5\nAAAAA\n>SUPER_5_unloc_1\nCCCCC\n>SUPER_3\nGGGGG\n"
    )

    table = tmp_path / "mapping.tsv"
    table.write_text(
        HEADER
        + "SUPER_5\tchr_1\tSUPER_1\t5\t5\t1.0\t5\t0\tno\n"
        + "SUPER_3\tchr_2\tSUPER_2\t5\t5\t1.0\t5\t0\tno\n"
    )

    out_dir = tmp_path / "out"
    _run(
        CLI_CMD + [
            "--fasta", str(fasta),
            "--mapping-table", str(table),
            "--output-dir", str(out_dir),
            "--output-prefix", "result",
        ]
    )

    headers = [
        line.strip()[1:]
        for line in (out_dir / "result.fa").read_text().splitlines()
        if line.startswith(">")
    ]
    assert headers.index("SUPER_1_unloc_1") == headers.index("SUPER_1") + 1, (
        f"Unloc must immediately follow parent. Got order: {headers}"
    )


def test_mapping_table_mode_with_hap_suffixed_names(tmp_path):
    """Hap-tagged assembly with a partial mapping table renames without crashing."""
    fasta = tmp_path / "hap1.fa"
    fasta.write_text(
        ">SUPER_1_HAP1\nAAAAA\n"
        ">SUPER_21_HAP1\nCCCCC\n"
        ">SUPER_25_HAP1\nGGGGG\n"
        ">SUPER_Z_HAP1\nTTTTT\n"
    )

    # Only the micros are in the table, as in the real bFalPun1 case.
    table = tmp_path / "micros.rename.tsv"
    table.write_text(
        HEADER
        + "SUPER_25_HAP1\tchr_21\tSUPER_21_HAP1\t5\t5\t1.0\t0\t5\tyes\n"
        + "SUPER_21_HAP1\tchr_23\tSUPER_23_HAP1\t5\t5\t1.0\t5\t0\tno\n"
    )

    out_dir = tmp_path / "out"
    result = _run(
        CLI_CMD + [
            "--fasta", str(fasta),
            "--mapping-table", str(table),
            "--output-dir", str(out_dir),
            "--output-prefix", "result",
        ]
    )

    assert result.returncode == 0, f"CLI failed:\n{result.stdout}\n{result.stderr}"
    headers = [
        line.strip()[1:]
        for line in (out_dir / "result.fa").read_text().splitlines()
        if line.startswith(">")
    ]
    assert headers == ["SUPER_1_HAP1", "SUPER_21_HAP1", "SUPER_23_HAP1", "SUPER_Z_HAP1"]


def test_mapping_table_mode_hap_unloc_keeps_hap_tag(tmp_path):
    """Unloc of a hap-tagged parent is renamed with the new number, keeping _HAPn."""
    fasta = tmp_path / "hap1.fa"
    fasta.write_text(
        ">SUPER_25_HAP1\nAAAAA\n>SUPER_25_unloc_1_HAP1\nCCCCC\n"
    )

    table = tmp_path / "mapping.tsv"
    table.write_text(
        HEADER + "SUPER_25_HAP1\tchr_21\tSUPER_21_HAP1\t5\t5\t1.0\t5\t0\tno\n"
    )

    out_dir = tmp_path / "out"
    result = _run(
        CLI_CMD + [
            "--fasta", str(fasta),
            "--mapping-table", str(table),
            "--output-dir", str(out_dir),
            "--output-prefix", "result",
        ]
    )

    assert result.returncode == 0, f"CLI failed:\n{result.stdout}\n{result.stderr}"
    headers = [
        line.strip()[1:]
        for line in (out_dir / "result.fa").read_text().splitlines()
        if line.startswith(">")
    ]
    assert headers == ["SUPER_21_HAP1", "SUPER_21_unloc_1_HAP1"]


def test_mapping_table_and_paf_are_mutually_exclusive(tmp_path):
    """Passing both --paf and --mapping-table must produce an error."""
    fasta = tmp_path / "hap.fa"
    fasta.write_text(">SUPER_1\nAAAA\n")
    dummy = tmp_path / "dummy.tsv"
    dummy.write_text("")

    result = _run(
        CLI_CMD + [
            "--fasta", str(fasta),
            "--paf", str(dummy),
            "--mapping-table", str(dummy),
            "--output-dir", str(tmp_path / "out"),
            "--output-prefix", "x",
        ]
    )
    assert result.returncode != 0


def test_output_colliding_with_input_fasta_is_refused(tmp_path):
    """Default prefix + output dir = input dir must not truncate the input FASTA."""
    fasta = tmp_path / "genome.fa"
    fasta.write_text(">SUPER_1\nATCGATCGATCG\n")
    table = tmp_path / "mapping.tsv"
    table.write_text(HEADER + "SUPER_1\tchr_1\tSUPER_1\t12\t11\t0.92\t2\t9\tno\n")

    result = _run(
        CLI_CMD + ["--fasta", str(fasta), "--mapping-table", str(table),
                   "--output-dir", str(tmp_path)]
    )

    assert result.returncode != 0
    assert "overwrite input" in result.stderr
    assert "Traceback" not in result.stderr
    assert fasta.read_text() == ">SUPER_1\nATCGATCGATCG\n"


def _cov_run(paf_file, fasta_file, tmp_path, cov):
    return _run(CLI_CMD + [
        "--fasta", str(fasta_file), "--paf", str(paf_file),
        "--output-dir", str(tmp_path / "out"), "-c", cov,
    ])


def test_min_coverage_out_of_range_rejected(paf_file, fasta_file, tmp_path):
    result = _cov_run(paf_file, fasta_file, tmp_path, "50")
    assert result.returncode == 2
    assert "--min-coverage" in result.stderr


def test_min_coverage_in_range_accepted(paf_file, fasta_file, tmp_path):
    for cov in ("0", "0.5", "1"):
        result = _cov_run(paf_file, fasta_file, tmp_path, cov)
        assert result.returncode == 0, result.stderr


def test_value_error_reported_without_traceback(paf_file, tmp_path):
    fasta = tmp_path / "dup.fa"
    fasta.write_text(">SUPER_1\nACGT\n>SUPER_1\nACGT\n")
    result = _run(CLI_CMD + [
        "--fasta", str(fasta), "--paf", str(paf_file),
        "--output-dir", str(tmp_path / "out"),
    ])
    assert result.returncode == 1
    assert "Traceback" not in result.stderr


def test_malformed_paf_reported_without_traceback(fasta_file, tmp_path):
    paf = tmp_path / "bad.paf"
    paf.write_text("SUPER_1\tx\t0\t10\t+\tchr_1\t10\t0\t10\t10\t10\t60\n")
    result = _run(CLI_CMD + [
        "--fasta", str(fasta_file), "--paf", str(paf),
        "--output-dir", str(tmp_path / "out"),
    ])
    assert result.returncode == 1
    assert "Traceback" not in result.stderr


def _named_ref_inputs(tmp_path, extra_fasta=""):
    """Two scaffolds on non-numeric reference names chr_1A / chr_2A (SUPER_2 reversed)."""
    fasta = tmp_path / "asm.fa"
    fasta.write_text(">SUPER_1\nAAAAACCCCC\n>SUPER_2\nAAAAACCCCC\n" + extra_fasta)
    paf = tmp_path / "asm.paf"
    paf.write_text(
        "SUPER_1\t10\t0\t10\t+\tchr_2A\t10\t0\t10\t10\t10\t60\n"
        "SUPER_2\t10\t0\t10\t-\tchr_1A\t10\t0\t10\t10\t10\t60\n"
    )
    return fasta, paf


def test_paf_mode_non_numeric_reference_names(tmp_path):
    """chr_1A / chr_2A targets are renamed and RC'd instead of silently dropped."""
    fasta, paf = _named_ref_inputs(tmp_path)
    out_dir = tmp_path / "out"
    result = _run(CLI_CMD + ["--fasta", str(fasta), "--paf", str(paf),
                             "--output-dir", str(out_dir), "--output-prefix", "r"])

    assert result.returncode == 0, result.stderr
    assert (out_dir / "r.fa").read_text().split() == [
        ">SUPER_1A", "GGGGGTTTTT", ">SUPER_2A", "AAAAACCCCC",
    ]
    assert (out_dir / "r.chromosome.list.csv").read_text() == (
        "SUPER_1A,1A,yes\nSUPER_2A,2A,yes\n"
    )


def test_paf_mode_duplicate_output_name_fails(tmp_path):
    """Two queries on chr_1A: loser keeps its name; an unmapped SUPER_1A then clashes."""
    paf = tmp_path / "split.paf"
    paf.write_text(
        "SUPER_1\t10\t0\t6\t+\tchr_1A\t10\t0\t6\t6\t6\t60\n"
        "SUPER_2\t10\t0\t10\t-\tchr_1A\t10\t0\t10\t10\t10\t60\n"
    )
    out_dir = tmp_path / "out"
    args = ["--paf", str(paf), "--output-dir", str(out_dir), "--output-prefix", "r"]

    fasta, _ = _named_ref_inputs(tmp_path)
    result = _run(CLI_CMD + ["--fasta", str(fasta)] + args)
    assert result.returncode == 0, result.stderr
    assert ">SUPER_1\n" in (out_dir / "r.fa").read_text()
    assert "lost to SUPER_2" in result.stderr

    (out_dir / "r.fa").unlink()
    fasta, _ = _named_ref_inputs(tmp_path, ">SUPER_1A\nGGGG\n")
    result = _run(CLI_CMD + ["--fasta", str(fasta)] + args)
    assert result.returncode == 1
    assert "Traceback" not in result.stderr
    assert "SUPER_1A <- " in result.stderr and "--mapping-table" in result.stderr
    assert (out_dir / "r.mapping.tsv").exists()
    assert not (out_dir / "r.fa").exists()


def test_mapping_table_duplicate_renamed_to_fails(tmp_path):
    """Two rows with the same renamed_to are refused before writing output."""
    fasta = tmp_path / "hap2.fa"
    fasta.write_text(">SUPER_1\nAAAA\n>SUPER_2\nCCCC\n")
    table = tmp_path / "mapping.tsv"
    table.write_text(
        HEADER
        + "SUPER_1\tchr_1A\tSUPER_1A\t4\t4\t1.0\t4\t0\tno\n"
        + "SUPER_2\tchr_1A\tSUPER_1A\t4\t4\t1.0\t4\t0\tno\n"
    )
    out_dir = tmp_path / "out"
    result = _run(CLI_CMD + ["--fasta", str(fasta), "--mapping-table", str(table),
                             "--output-dir", str(out_dir), "--output-prefix", "r"])

    assert result.returncode == 1
    assert "SUPER_1A <- SUPER_1, SUPER_2" in result.stderr
    assert not (out_dir / "r.fa").exists()
