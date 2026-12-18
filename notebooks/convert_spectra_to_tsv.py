# /// script
# requires-python = "==3.12.*"
# dependencies = [
#     "marimo",
#     "simple_parsing",
# ]
# ///

import marimo

__generated_with = "0.16.5"
app = marimo.App(width="full")

with app.setup:
    import os
    import sys
    from dataclasses import dataclass, field
    from pathlib import Path

    import marimo as mo
    from simple_parsing import ArgumentParser

    _NOTEBOOKS_DIR = Path(__file__).resolve().parent
    if str(_NOTEBOOKS_DIR) not in sys.path:
        sys.path.insert(0, str(_NOTEBOOKS_DIR))

    from _mgf_common import (
        TSV_COLUMNS,
        format_tsv_row,
        parse_mgf_blocks,
    )

    @dataclass
    class Settings:
        input_mgf: str = field(
            default="data/multims2_spectra.mgf",
            metadata={"help": "Path to input MGF file."},
        )
        output_tsv: str = field(
            default="data/MULTIMS2.tsv",
            metadata={"help": "Path to output TSV."},
        )
        dry_run: bool = field(
            default=False,
            metadata={"help": "If True, do not write output file."},
        )
        change_mzml_to_mzxml: bool = field(
            default=False,
            metadata={"help": "If True, change .mzml extension to .mzxml in FILENAME."},
        )
        split: int = field(
            default=0,
            metadata={
                "help": "Split the output TSV into multiple files with up to this many data lines each.",
            },
        )

    parser = ArgumentParser()
    parser.add_arguments(Settings, dest="settings")

    def parse_args() -> Settings:
        if mo.running_in_notebook():
            return Settings()
        else:
            return parser.parse_args().settings

    settings = parse_args()


@app.function
def mgf_to_tsv(settings: Settings) -> dict:
    """Convert MGF to GNPS batch TSV format.

    Parameters
    ----------
    settings : Settings
        Settings.

    Returns
    -------
    dict
        Conversion summary containing processed spectra count and output path(s), or an ``error`` message.
    """
    if not os.path.exists(settings.input_mgf):
        return {"error": f"Input file not found: {settings.input_mgf}"}

    blocks = parse_mgf_blocks(settings.input_mgf)
    if not blocks:
        return {"error": "No spectra found in MGF."}

    header = "\t".join(TSV_COLUMNS) + "\n"
    tsv_lines = [
        format_tsv_row(meta, change_mzml_to_mzxml=settings.change_mzml_to_mzxml)
        for meta, _ in blocks
    ]

    if settings.dry_run:
        return {"spectra_total": len(blocks), "output_tsv": None}

    os.makedirs(os.path.dirname(settings.output_tsv) or ".", exist_ok=True)

    base, ext = os.path.splitext(settings.output_tsv)
    total_lines = len(tsv_lines)
    split_size = settings.split
    output_files = []

    # Disable splitting if split <= 0
    if split_size <= 0 or total_lines <= split_size:
        with open(settings.output_tsv, "w", encoding="utf-8") as f:
            f.write(header)
            f.writelines(tsv_lines)
        output_files.append(settings.output_tsv)
    else:
        num_splits = (total_lines + split_size - 1) // split_size
        for i in range(num_splits):
            start = i * split_size
            end = min((i + 1) * split_size, total_lines)
            split_path = f"{base}-PARTITION-{i + 1}{ext}"
            with open(split_path, "w", encoding="utf-8") as f:
                f.write(header)
                f.writelines(tsv_lines[start:end])
            output_files.append(split_path)

    return {
        "spectra_total": len(blocks),
        "output_tsv": output_files,
    }


@app.cell
def show_settings():
    mo.md(f"""
    ## Convert Spectra to TSV Settings

    - **Input MGF**: `{settings.input_mgf}`
    - **Output TSV**: `{settings.output_tsv}`
    - **Dry run**: {settings.dry_run}
    - **Change .mzml to .mzXML**: {settings.change_mzml_to_mzxml}

    Converts MGF spectra to GNPS batch upload TSV format.
    """)


@app.cell
def run_conversion():
    result = mgf_to_tsv(settings)

    if "error" in result:
        mo.md(f"**Error:** {result['error']}")
    else:
        mo.md(f"""
        ### Conversion Complete
        - **Spectra processed**: {result["spectra_total"]:,}
        - **Output file**: `{result["output_tsv"] or "None (dry run)"}`
        """)


if __name__ == "__main__":
    app.run()
