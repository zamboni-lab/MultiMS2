"""Validate released MultiMS2 MGF/TSV artifacts and compute canonical stats JSON."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_MGF = ROOT / "data" / "multims2_spectra.mgf"
DEFAULT_STATS = ROOT / "data" / "stats.json"

TSV_COLUMNS = [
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
NA_DEFAULTS = {"SPECIES", "CASNUMBER", "PUBMED", "STRAIN", "INTEREST", "GENUS"}
POS_ALL_6 = (
    ("CID", "[20.0]", "positive"),
    ("CID", "[40.0]", "positive"),
    ("CID", "[60.0]", "positive"),
    ("EAD", "[12.0]", "positive"),
    ("EAD", "[16.0]", "positive"),
    ("EAD", "[24.0]", "positive"),
)


def parse_mgf_blocks(mgf_path: Path) -> list[tuple[dict[str, str], int]]:
    """Parse MGF blocks into (uppercase_metadata_dict, peak_count) pairs."""
    blocks: list[tuple[dict[str, str], int]] = []
    meta: dict[str, str] = {}
    peak_count = 0
    inside = False

    with mgf_path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if line.startswith("BEGIN IONS"):
                inside = True
                meta = {}
                peak_count = 0
            elif line.startswith("END IONS"):
                inside = False
                blocks.append((meta, peak_count))
            elif inside and line:
                if "=" in line:
                    k, v = line.split("=", 1)
                    key = k.strip().upper()
                    if key == "DATA_COLLECTOR":
                        key = "DATACOLLECTOR"
                    elif key == "DATA_CURATOR":
                        key = "DATACURATOR"
                    meta[key] = v.strip()
                else:
                    peak_count += 1
    return blocks


def compute_stats_and_validate(
    mgf_path: Path,
    min_precursor_height: float = 1000.0,
    min_precursor_purity: float = 0.9,
    min_signals: int = 3,
    min_explained_intensity: float = 0.4,
    min_explained_signals: float = 0.05,
    min_modalities: int = 3,
) -> tuple[dict, list[str], list[str]]:
    """Validate MGF thresholds, format GNPS TSV rows, and compute dataset stats."""
    blocks = parse_mgf_blocks(mgf_path)
    failures: list[str] = []

    ik14_set: set[str] = set()
    ik_full_set: set[str] = set()
    adduct_ik14: set[tuple[str, str]] = set()
    adduct_ik_full: set[tuple[str, str]] = set()
    triplet_ik14: set[tuple[str, str, str]] = set()
    triplet_ik_full: set[tuple[str, str, str]] = set()
    modalities_per_pair: dict[tuple[str, str], set[tuple[str, str]]] = defaultdict(set)
    pos_modalities_per_ik14: dict[str, set[tuple[str, str, str]]] = defaultdict(set)
    chimeric_counts: Counter[str] = Counter()
    spectrum_ids: list[str] = []
    file_spectrum_ids: set[tuple[str, str]] = set()
    fragmentation_counts: Counter[str] = Counter()
    ionmode_counts: Counter[str] = Counter()
    tsv_lines: list[str] = []

    for idx, (meta, peak_count) in enumerate(blocks):
        purity = float(meta.get("PRECURSOR_PURITY", "nan"))
        height = float(meta.get("FEATURE_MS1_HEIGHT", "nan"))
        num_peaks_hdr = int(meta.get("NUM_PEAKS", "-1"))
        exp_sig = float(meta.get("QUALITY_EXPLAINED_SIGNALS", "nan"))
        exp_int = float(meta.get("QUALITY_EXPLAINED_INTENSITY", "nan"))

        if not (purity >= min_precursor_purity):
            failures.append(f"spectrum {idx}: PRECURSOR_PURITY={purity} < {min_precursor_purity}")
        if not (height >= min_precursor_height):
            failures.append(f"spectrum {idx}: FEATURE_MS1_HEIGHT={height} < {min_precursor_height}")
        if peak_count < min_signals or num_peaks_hdr < min_signals:
            failures.append(
                f"spectrum {idx}: peaks={peak_count}/NUM_PEAKS={num_peaks_hdr} < {min_signals}",
            )
        if not (exp_sig >= min_explained_signals):
            failures.append(
                f"spectrum {idx}: QUALITY_EXPLAINED_SIGNALS={exp_sig} < {min_explained_signals}",
            )
        if not (exp_int >= min_explained_intensity):
            failures.append(
                f"spectrum {idx}: QUALITY_EXPLAINED_INTENSITY={exp_int} < {min_explained_intensity}",
            )

        ik_full = meta.get("INCHIAUX", "").strip()
        ik14 = ik_full[:14]
        adduct = meta.get("ADDUCT", "").strip()
        frag = meta.get("FRAGMENTATION_METHOD", "").strip()
        ce = meta.get("COLLISION_ENERGY", "").strip()
        ionmode = meta.get("IONMODE", "").strip().lower()

        chimeric_counts[meta.get("QUALITY_CHIMERIC", "MISSING")] += 1
        sid = meta.get("SPECTRUM_ID", "")
        fname = meta.get("FILENAME", "")
        spectrum_ids.append(sid)
        file_spectrum_ids.add((fname, sid))
        fragmentation_counts[frag] += 1
        ionmode_counts[ionmode] += 1

        if ik14:
            ik14_set.add(ik14)
            ik_full_set.add(ik_full)
            if adduct:
                adduct_ik14.add((adduct, ik14))
                adduct_ik_full.add((adduct, ik_full))
                modalities_per_pair[(ik_full, adduct)].add((frag, ce))
                if ce:
                    triplet_ik14.add((adduct, ik14, ce))
                    triplet_ik_full.add((adduct, ik_full, ce))
            if ionmode == "positive":
                pos_modalities_per_ik14[ik14].add((frag, ce, ionmode))

        row: list[str] = []
        for col in TSV_COLUMNS:
            if col == "LIBQUALITY":
                val = "1"
            elif col == "SEQ":
                val = "*..*"
            elif col == "FILENAME":
                val = fname
                if val.lower().endswith(".mzml"):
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
        tsv_lines.append("\t".join(row) + "\n")

    modality_hist = Counter(len(v) for v in modalities_per_pair.values())
    below_min = sum(1 for v in modalities_per_pair.values() if len(v) < min_modalities)
    if below_min > 0:
        failures.append(
            f"{below_min} (INCHIAUX, ADDUCT) groups have fewer than {min_modalities} modalities",
        )

    pos_all6_set = set(POS_ALL_6)
    compounds_all_pos_6 = sum(
        1 for mods in pos_modalities_per_ik14.values() if pos_all6_set.issubset(mods)
    )

    stats = {
        "source_mgf": str(mgf_path.relative_to(ROOT)),
        "total_spectra": len(blocks),
        "connectivity_ik14": {
            "unique_compounds": len(ik14_set),
            "unique_compound_adduct_pairs": len(adduct_ik14),
            "unique_compound_adduct_energy_triplets": len(triplet_ik14),
            "compounds_in_all_6_positive_modalities": compounds_all_pos_6,
        },
        "full_inchikey": {
            "unique_compounds": len(ik_full_set),
            "unique_compound_adduct_pairs": len(adduct_ik_full),
            "unique_compound_adduct_energy_triplets": len(triplet_ik_full),
        },
        "thresholds": {
            "min_precursor_height": min_precursor_height,
            "min_precursor_purity": min_precursor_purity,
            "min_signals": min_signals,
            "min_explained_intensity": min_explained_intensity,
            "min_explained_signals": min_explained_signals,
            "min_modalities": min_modalities,
            "modality_count_histogram": {str(k): modality_hist[k] for k in sorted(modality_hist)},
        },
        "quality_chimeric_counts": dict(sorted(chimeric_counts.items())),
        "spectrum_id_uniqueness": {
            "total_records": len(spectrum_ids),
            "unique_global_spectrum_ids": len(set(spectrum_ids)),
            "duplicate_global_spectrum_ids": len(spectrum_ids) - len(set(spectrum_ids)),
            "unique_filename_spectrum_id_pairs": len(file_spectrum_ids),
        },
        "fragmentation_method_counts": dict(sorted(fragmentation_counts.items())),
        "ionmode_counts": dict(sorted(ionmode_counts.items())),
    }
    return stats, tsv_lines, failures


def check_partitions(data_dir: Path, tsv_lines: list[str], split_size: int = 10000) -> list[str]:
    """Verify data/MULTIMS2-PARTITION-*.tsv exactly match expected split TSV output."""
    header = "\t".join(TSV_COLUMNS) + "\n"
    expected_parts = []
    for i in range(0, len(tsv_lines), split_size):
        expected_parts.append((i // split_size + 1, header + "".join(tsv_lines[i : i + split_size])))

    actual_paths = sorted(data_dir.glob("MULTIMS2-PARTITION-*.tsv"))
    failures: list[str] = []
    if len(actual_paths) != len(expected_parts):
        failures.append(
            f"partition count mismatch: found {len(actual_paths)}, expected {len(expected_parts)}",
        )
        return failures

    for part_num, expected_content in expected_parts:
        part_path = data_dir / f"MULTIMS2-PARTITION-{part_num}.tsv"
        if not part_path.exists():
            failures.append(f"missing partition file: {part_path}")
            continue
        actual_content = part_path.read_text(encoding="utf-8")
        if actual_content != expected_content:
            failures.append(f"partition mismatch in {part_path.name}")
    return failures


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mgf", type=Path, default=DEFAULT_MGF)
    ap.add_argument("--stats-out", type=Path, default=DEFAULT_STATS)
    ap.add_argument("--write-stats", action="store_true", help="Write computed stats to --stats-out")
    ap.add_argument("--check-stats", action="store_true", help="Verify --stats-out matches computed stats")
    args = ap.parse_args()

    stats, tsv_lines, failures = compute_stats_and_validate(args.mgf)
    failures.extend(check_partitions(args.mgf.parent, tsv_lines))

    if args.write_stats:
        args.stats_out.write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")
        print(f"Wrote {args.stats_out}")
    elif args.check_stats:
        if not args.stats_out.exists():
            failures.append(f"missing stats file: {args.stats_out}")
        else:
            existing = json.loads(args.stats_out.read_text(encoding="utf-8"))
            if existing != stats:
                failures.append(f"{args.stats_out} is out of date with {args.mgf}")

    print(json.dumps(stats, indent=2))
    if failures:
        print("\nFAILURES:", file=sys.stderr)
        for f in failures[:20]:
            print(f"  - {f}", file=sys.stderr)
        return 1
    print("\nAll MultiMS2 release checks PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
