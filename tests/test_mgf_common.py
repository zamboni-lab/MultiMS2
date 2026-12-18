"""Deterministic unit tests for shared MultiMS2 MGF/TSV and release-check helpers."""

from __future__ import annotations

import sys
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
NOTEBOOKS = ROOT / "notebooks"
if str(NOTEBOOKS) not in sys.path:
    sys.path.insert(0, str(NOTEBOOKS))

import _mgf_common
import check_release


def _write_sample_mgf(path: Path) -> None:
    path.write_text(
        "BEGIN IONS\n"
        "FILENAME=sample_a.mzML\n"
        "COMPOUND_NAME=Caffeine\n"
        "FRAGMENTATION_METHOD=CID\n"
        "COLLISION_ENERGY=[20.0]\n"
        "CHARGE=1+\n"
        "IONMODE=positive\n"
        "INSTRUMENT_TYPE=QTOF\n"
        "DATA_COLLECTOR=UserA\n"
        "DATA_CURATOR=UserB\n"
        "INCHIAUX=RYYVLZVUVIJVGH-UHFFFAOYSA-N\n"
        "ADDUCT=[M+H]+\n"
        "PRECURSOR_PURITY=0.95\n"
        "FEATURE_MS1_HEIGHT=5000.0\n"
        "NUM_PEAKS=3\n"
        "QUALITY_EXPLAINED_SIGNALS=0.5\n"
        "QUALITY_EXPLAINED_INTENSITY=0.8\n"
        "QUALITY_CHIMERIC=PASSED\n"
        "SPECTRUM_ID=1\n"
        "100.1 1000\n"
        "138.1 500\n"
        "195.1 200\n"
        "END IONS\n",
        encoding="utf-8",
    )


def test_parse_mgf_blocks_and_format_tsv_row(tmp_path: Path) -> None:
    mgf = tmp_path / "sample.mgf"
    _write_sample_mgf(mgf)

    blocks = _mgf_common.parse_mgf_blocks(mgf)
    assert len(blocks) == 1
    meta, peak_count = blocks[0]
    assert peak_count == 3
    assert meta["DATACOLLECTOR"] == "UserA"
    assert meta["DATACURATOR"] == "UserB"

    row_mzxml = _mgf_common.format_tsv_row(meta, change_mzml_to_mzxml=True)
    fields = row_mzxml.rstrip("\n").split("\t")
    assert len(fields) == len(_mgf_common.TSV_COLUMNS)
    by_col = dict(zip(_mgf_common.TSV_COLUMNS, fields, strict=True))
    assert by_col["FILENAME"] == "sample_a.mzXML"
    assert by_col["COMPOUND_NAME"] == "Caffeine_CID_[20.0]"
    assert by_col["COMPOUND_NAME_ORIGINAL"] == "Caffeine"
    assert by_col["CHARGE"] == "1"
    assert by_col["IONMODE"] == "Positive"
    assert by_col["INSTRUMENT"] == "QTOF"
    assert by_col["LIBQUALITY"] == "1"
    assert by_col["SPECIES"] == "N/A"

    row_mzml = _mgf_common.format_tsv_row(meta, change_mzml_to_mzxml=False)
    assert row_mzml.startswith("sample_a.mzML\t")


def test_read_text_fallback_latin1(tmp_path: Path) -> None:
    p = tmp_path / "latin1.txt"
    p.write_bytes(b"caf\xe9\n")
    assert _mgf_common.read_text_fallback(p) == ["café\n"]


def test_compute_stats_and_validate_detects_threshold_failures(tmp_path: Path) -> None:
    mgf = tmp_path / "low_qual.mgf"
    mgf.write_text(
        "BEGIN IONS\n"
        "FILENAME=a.mzML\n"
        "INCHIAUX=AAAAAAAAAAAAAA-BBBBBBBBBB-C\n"
        "ADDUCT=[M+H]+\n"
        "FRAGMENTATION_METHOD=CID\n"
        "COLLISION_ENERGY=[20.0]\n"
        "IONMODE=positive\n"
        "PRECURSOR_PURITY=0.5\n"
        "FEATURE_MS1_HEIGHT=500.0\n"
        "NUM_PEAKS=2\n"
        "QUALITY_EXPLAINED_SIGNALS=0.01\n"
        "QUALITY_EXPLAINED_INTENSITY=0.1\n"
        "100.0 10\n"
        "END IONS\n",
        encoding="utf-8",
    )
    stats, tsv_lines, failures = check_release.compute_stats_and_validate(mgf)
    assert stats["total_spectra"] == 1
    assert len(tsv_lines) == 1
    assert len(failures) >= 6


def test_safe_extract_zip_accepts_safe_and_rejects_traversal(tmp_path: Path) -> None:
    good_zip = tmp_path / "good.zip"
    with zipfile.ZipFile(good_zip, "w") as zf:
        zf.writestr("sub/ok.txt", "hello")
    good_out = tmp_path / "good_out"
    _mgf_common.safe_extract_zip(good_zip, good_out)
    assert (good_out / "sub" / "ok.txt").read_text(encoding="utf-8") == "hello"

    bad_zip = tmp_path / "evil.zip"
    with zipfile.ZipFile(bad_zip, "w") as zf:
        zf.writestr("../../outside.txt", "boom")

    dest = tmp_path / "out"
    dest.mkdir()
    with pytest.raises(ValueError, match="Unsafe zip entry"):
        _mgf_common.safe_extract_zip(bad_zip, dest)
