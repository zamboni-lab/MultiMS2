"""Shared stdlib-only MGF parsing and GNPS TSV formatting helpers for MultiMS2 notebooks."""

from __future__ import annotations

import re
import zipfile
from pathlib import Path

TSV_COLUMNS: list[str] = [
    "FILENAME",
    "SEQ",
    "COMPOUND_NAME",
    "COMPOUND_NAME_ORIGINAL",
    "MOLECULEMASS",
    "INSTRUMENT",
    "IONSOURCE",
    "EXTRACTSCAN",
    "SMILES",
    "SELFIES",
    "INCHI",
    "INCHIAUX",
    "CHARGE",
    "IONMODE",
    "FRAGMENTATION_METHOD",
    "COLLISION_ENERGY",
    "ACQUISITION",
    "EXACTMASS",
    "DATACOLLECTOR",
    "DATACURATOR",
    "ADDUCT",
    "LIBQUALITY",
    "PI",
    "SPECIES",
    "CASNUMBER",
    "PUBMED",
    "STRAIN",
    "INTEREST",
    "GENUS",
]

NA_DEFAULTS: frozenset[str] = frozenset(
    {"SPECIES", "CASNUMBER", "PUBMED", "STRAIN", "INTEREST", "GENUS"},
)


def read_text_fallback(path: str | Path) -> list[str]:
    """Read text lines using UTF-8 with Latin-1 fallback."""
    file_path = Path(path)
    try:
        return file_path.read_text(encoding="utf-8").splitlines(keepends=True)
    except UnicodeDecodeError:
        return file_path.read_text(encoding="latin-1").splitlines(keepends=True)


def normalize_mgf_key(key: str) -> str:
    """Normalize an MGF header key to the canonical uppercase GNPS/MultiMS2 key."""
    upper = key.strip().upper()
    if upper == "DATA_COLLECTOR":
        return "DATACOLLECTOR"
    if upper == "DATA_CURATOR":
        return "DATACURATOR"
    return upper


def parse_mgf_blocks(mgf_path: str | Path) -> list[tuple[dict[str, str], int]]:
    """Parse MGF blocks into (normalized_metadata_dict, peak_count) pairs."""
    blocks: list[tuple[dict[str, str], int]] = []
    meta: dict[str, str] = {}
    peak_count = 0
    inside = False

    for raw_line in read_text_fallback(mgf_path):
        line = raw_line.strip()
        if line.startswith("BEGIN IONS"):
            inside = True
            meta = {}
            peak_count = 0
        elif line.startswith("END IONS"):
            if inside:
                inside = False
                blocks.append((meta, peak_count))
        elif inside and line:
            if "=" in line:
                k, v = line.split("=", 1)
                meta[normalize_mgf_key(k)] = v.strip()
            else:
                peak_count += 1
    return blocks


def format_tsv_row(
    meta: dict[str, str],
    *,
    change_mzml_to_mzxml: bool = True,
) -> str:
    """Format one normalized MGF metadata dict as a GNPS TSV data line (with trailing newline)."""
    frag = meta.get("FRAGMENTATION_METHOD", "")
    ce = meta.get("COLLISION_ENERGY", "")
    row: list[str] = []
    for col in TSV_COLUMNS:
        if col == "LIBQUALITY":
            val = "1"
        elif col == "SEQ":
            val = "*..*"
        elif col == "FILENAME":
            val = meta.get("FILENAME", "")
            if change_mzml_to_mzxml and val.lower().endswith(".mzml"):
                val = val[:-5] + ".mzXML"
        elif col == "INSTRUMENT":
            val = meta.get("INSTRUMENT_TYPE", meta.get("INSTRUMENT", ""))
        elif col == "CHARGE":
            m = re.search(r"-?\d+", meta.get("CHARGE", ""))
            val = m.group(0) if m else ""
        elif col == "IONMODE":
            raw_val = meta.get("IONMODE", "")
            val = raw_val.strip().capitalize() if raw_val else ""
            if val not in {"Positive", "Negative"}:
                val = ""
        elif col == "COMPOUND_NAME":
            val = f"{meta.get('COMPOUND_NAME', '')}_{frag}_{ce}"
        elif col == "COMPOUND_NAME_ORIGINAL":
            val = meta.get("COMPOUND_NAME", "")
        elif col in NA_DEFAULTS:
            val = meta.get(col, "N/A")
        else:
            val = meta.get(col, "")
        row.append(val)
    return "\t".join(row) + "\n"


def safe_extract_zip(zip_path: str | Path, output_dir: str | Path) -> None:
    """Safely extract zip contents, rejecting any path-traversal entries."""
    dest_root = Path(output_dir).resolve()
    with zipfile.ZipFile(zip_path, "r") as zip_ref:
        for member in zip_ref.infolist():
            member_path = (dest_root / member.filename).resolve()
            if not member_path.is_relative_to(dest_root):
                raise ValueError(
                    f"Unsafe zip entry escapes target directory: {member.filename}",
                )
        zip_ref.extractall(dest_root)
