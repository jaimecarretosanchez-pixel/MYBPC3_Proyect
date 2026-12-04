#!/usr/bin/env python3
"""Filter rMATS splicing results to the genomic locus of each MYBPC3 variant."""

import argparse
import glob
import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

EVENT_TYPES = ("SE", "A5SS", "A3SS", "MXE", "RI")


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    default_root = Path(
        os.environ.get("PROJECT_ROOT", Path(__file__).resolve().parents[2])
    ).resolve()
    parser = argparse.ArgumentParser(
        description="Filter significant rMATS events to the genomic locus of each MYBPC3 variant."
    )
    parser.add_argument(
        "--project-root",
        type=Path,
        default=default_root,
        help="Project root directory (default: PROJECT_ROOT env var or repository root).",
    )
    parser.add_argument(
        "--window-bp",
        type=int,
        default=1500,
        help="Flanking window in bp around each variant coordinate (default: 1500).",
    )
    parser.add_argument(
        "--fdr",
        type=float,
        default=0.05,
        help="Maximum FDR significance threshold (default: 0.05).",
    )
    parser.add_argument(
        "--variants-config",
        type=Path,
        default=None,
        help="Path to public variant metadata JSON (default: config/variants_mybpc3.json).",
    )
    parser.add_argument(
        "--samples-config",
        type=Path,
        default=None,
        help="Path to private sample-mapping JSON (default: config/private/variant_samples.json).",
    )
    parser.add_argument(
        "--rmats-dir",
        type=Path,
        default=None,
        help="Input directory with per-variant rMATS results.",
    )
    parser.add_argument(
        "--sashimi-dir",
        type=Path,
        default=None,
        help="Input directory with per-variant Sashimi plots.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Output directory for locus-filtered tables, reports, and plots.",
    )
    return parser.parse_args()


def load_variant_definitions(config_path: Path, private_samples_path: Path) -> dict:
    """Load public variant metadata and merge private sample IDs when available."""
    with config_path.open("r", encoding="utf-8") as fh:
        var_defs = json.load(fh)

    private_samples = {}
    if private_samples_path.exists():
        with private_samples_path.open("r", encoding="utf-8") as fh:
            private_samples = json.load(fh)

    for var_name, info in var_defs.items():
        info["samples"] = private_samples.get(var_name, "N/A (private)")

    return var_defs


def extract_event_coords(row: pd.Series) -> list[int]:
    """Extract numeric genomic coordinates from an rMATS result row."""
    coords = []
    for col in row.index:
        if any(k in col for k in ("ES", "EE", "Start", "End")):
            try:
                coords.append(int(row[col]))
            except (ValueError, TypeError):
                pass
    return coords


def match_sashimi_pdfs(
    local_evt_df: pd.DataFrame,
    evt_type: str,
    sashimi_evt_dir: Path,
    var_plots_dir: Path,
) -> None:
    """Copy Sashimi plot PDFs matching the detected local splicing events."""
    if not sashimi_evt_dir.is_dir():
        return

    pdf_paths = glob.glob(str(sashimi_evt_dir / "*.pdf"))
    if not pdf_paths:
        return

    for _, r in local_evt_df.iterrows():
        patterns = []
        if evt_type == "SE":
            patterns.extend([
                f"{r['exonStart_0base']}_{r['exonEnd']}",
                f"{int(r['exonStart_0base']) + 1}_{r['exonEnd']}",
                f"_{r['exonEnd']}_",
            ])
        elif evt_type in ("A5SS", "A3SS"):
            patterns.extend([
                f"{r['longExonStart_0base']}_{r['longExonEnd']}",
                f"{int(r['longExonStart_0base']) + 1}_{r['longExonEnd']}",
                f"_{r['longExonEnd']}_",
            ])
        elif evt_type == "RI":
            patterns.extend([
                f"{r['riExonStart_0base']}_{r['riExonEnd']}",
                f"{int(r['riExonStart_0base']) + 1}_{r['riExonEnd']}",
                f"_{r['riExonEnd']}_",
            ])
        elif evt_type == "MXE":
            patterns.extend([
                f"{r['1stExonStart_0base']}_{r['1stExonEnd']}",
                f"{int(r['1stExonStart_0base']) + 1}_{r['1stExonEnd']}",
                f"{r['2ndExonStart_0base']}_{r['2ndExonEnd']}",
                f"{int(r['2ndExonStart_0base']) + 1}_{r['2ndExonEnd']}",
            ])

        for pdf_path in pdf_paths:
            pdf_name = os.path.basename(pdf_path)
            if any(pat in pdf_name for pat in patterns):
                dest_pdf = var_plots_dir / pdf_name
                if not dest_pdf.exists():
                    shutil.copy2(pdf_path, dest_pdf)


def format_coord_desc(row: pd.Series, evt_type: str) -> str:
    """Format a human-readable coordinate summary for a splicing event."""
    if evt_type == "SE":
        return (
            f"Exon {row['exonStart_0base']}-{row['exonEnd']} "
            f"(Flanking: {row['upstreamEE']} / {row['downstreamES']})"
        )
    if evt_type in ("A5SS", "A3SS"):
        return (
            f"Long: {row['longExonStart_0base']}-{row['longExonEnd']} "
            f"| Short: {row['shortES']}-{row['shortEE']}"
        )
    if evt_type == "RI":
        return f"Retained Intron: {row['riExonStart_0base']}-{row['riExonEnd']}"
    if evt_type == "MXE":
        return (
            f"Exon 1: {row['1stExonStart_0base']}-{row['1stExonEnd']} "
            f"vs Exon 2: {row['2ndExonStart_0base']}-{row['2ndExonEnd']}"
        )
    return "chr11"


def write_locus_report(
    var_out_dir: Path,
    var_name: str,
    info: dict,
    variant_local_events: list[dict],
    window_bp: int,
    fdr_cutoff: float,
) -> None:
    """Write a plain-text locus splicing report for a single variant."""
    report_path = var_out_dir / "locus_report.txt"
    with report_path.open("w", encoding="utf-8") as fh:
        fh.write("================================================================================\n")
        fh.write(f" LOCAL SPLICING REPORT: VARIANT {var_name}\n")
        fh.write("================================================================================\n")
        fh.write("Gene:                   MYBPC3 (chr11)\n")
        fh.write(f"HGVS Variant:           {info['hgvs']}\n")
        fh.write(f"Genomic Region:         {info['region']}\n")
        fh.write(f"GRCh38 Coordinate(s):   {', '.join(str(c) for c in info['coords'])}\n")
        fh.write(f"Analysis Window:        +/- {window_bp} bp around variant\n")
        fh.write(f"Study Design:           {info['design']}\n")
        fh.write(f"Carrier Samples:        {info['samples']}\n")
        fh.write(f"Expected Mechanism:     {info['expected_mechanism']}\n")
        fh.write("--------------------------------------------------------------------------------\n\n")

        if variant_local_events:
            fh.write(f"SIGNIFICANT LOCAL EVENTS DETECTED (FDR <= {fdr_cutoff}):\n\n")
            for evt in sorted(variant_local_events, key=lambda x: (x["FDR"], -x["abs_dPSI"])):
                fh.write(f" * [{evt['Event_Type']}] (rMATS ID: {evt['rMATS_Event_ID']})\n")
                fh.write(f"   - Coordinates:      {evt['Coordinates_Detail']}\n")
                fh.write(f"   - Control Inclusion:{evt['Control_IncLevel']} ({float(evt['Control_IncLevel']) * 100:.1f}%)\n")
                fh.write(f"   - Patient Inclusion:{evt['Patient_IncLevel']} ({float(evt['Patient_IncLevel']) * 100:.1f}%)\n")
                fh.write(f"   - Delta PSI (dPSI): {evt['dPSI_IncLevelDifference']:+.3f} ({float(evt['dPSI_IncLevelDifference']) * 100:+.1f}%)\n")
                fh.write(f"   - FDR:              {evt['FDR']:.2e}\n\n")
        else:
            fh.write(f"No statistically significant local events detected at FDR <= {fdr_cutoff}.\n")
            fh.write("(Basal locus splicing appears preserved, or the primary effect is global transcript destabilization.)\n")


def main() -> None:
    """Entry point for locus-level rMATS event filtering."""
    args = parse_args()
    project_root = args.project_root.resolve()
    rmats_dir = args.rmats_dir or (project_root / "results" / "splicing" / "rmats_by_variant")
    sashimi_dir = args.sashimi_dir or (project_root / "results" / "splicing" / "sashimi_by_variant")
    out_dir = args.out_dir or (project_root / "results" / "splicing" / "filtered_by_locus")
    variants_cfg = args.variants_config or (project_root / "config" / "variants_mybpc3.json")
    samples_cfg = args.samples_config or (project_root / "config" / "private" / "variant_samples.json")

    var_definitions = load_variant_definitions(variants_cfg, samples_cfg)
    out_dir.mkdir(parents=True, exist_ok=True)

    all_local_records = []
    top_summary_records = []

    for var_name, info in var_definitions.items():
        var_rmats_dir = rmats_dir / var_name
        if not var_rmats_dir.is_dir():
            continue

        var_out_dir = out_dir / var_name
        var_plots_dir = var_out_dir / "local_sashimi_plots"
        var_plots_dir.mkdir(parents=True, exist_ok=True)

        var_coords = info["coords"]
        variant_local_events = []

        for evt_type in EVENT_TYPES:
            jc_file = var_rmats_dir / f"{evt_type}.MATS.JC.txt"
            if not jc_file.exists():
                continue

            df = pd.read_csv(jc_file, sep="\t")
            sig_df = df[df["FDR"] <= args.fdr].copy()
            if sig_df.empty:
                continue

            local_mask = [
                any(
                    any(abs(rc - vc) <= args.window_bp for vc in var_coords)
                    for rc in extract_event_coords(row)
                )
                for _, row in sig_df.iterrows()
            ]
            local_evt_df = sig_df[local_mask].copy()

            if not local_evt_df.empty:
                out_table = var_out_dir / f"{evt_type}_local.txt"
                local_evt_df.to_csv(out_table, sep="\t", index=False)

                sashimi_evt_dir = sashimi_dir / var_name / f"sashimi_plots_{evt_type}" / "Sashimi_plot"
                match_sashimi_pdfs(local_evt_df, evt_type, sashimi_evt_dir, var_plots_dir)

                for _, r in local_evt_df.iterrows():
                    inc1_vals = [float(x) for x in str(r["IncLevel1"]).split(",") if x not in ("NA", "null", "")]
                    inc2_vals = [float(x) for x in str(r["IncLevel2"]).split(",") if x not in ("NA", "null", "")]
                    inc1_mean = np.mean(inc1_vals) if inc1_vals else np.nan
                    inc2_mean = np.mean(inc2_vals) if inc2_vals else np.nan

                    rec = {
                        "Variant": var_name,
                        "HGVS": info["hgvs"],
                        "Genomic_Region": info["region"],
                        "Design": info["design"],
                        "Patient_Samples": info["samples"],
                        "Event_Type": evt_type,
                        "rMATS_Event_ID": r["ID"],
                        "Coordinates_Detail": format_coord_desc(r, evt_type),
                        "FDR": r["FDR"],
                        "PValue": r["PValue"],
                        "Control_IncLevel": f"{inc1_mean:.3f}",
                        "Patient_IncLevel": f"{inc2_mean:.3f}",
                        "dPSI_IncLevelDifference": r["IncLevelDifference"],
                        "abs_dPSI": abs(r["IncLevelDifference"]),
                    }
                    all_local_records.append(rec)
                    variant_local_events.append(rec)

        write_locus_report(var_out_dir, var_name, info, variant_local_events, args.window_bp, args.fdr)

        local_pdfs = sorted(glob.glob(str(var_plots_dir / "*.pdf")))
        if local_pdfs and shutil.which("pdfunite"):
            merged_pdf = var_out_dir / f"sashimi_plots_{var_name}_locus_merged.pdf"
            subprocess.run(["pdfunite", *local_pdfs, str(merged_pdf)], check=False, stderr=subprocess.DEVNULL)

        if variant_local_events:
            top_evt = sorted(variant_local_events, key=lambda x: (-x["abs_dPSI"], x["FDR"]))[0]
            top_summary_records.append(top_evt)
        else:
            top_summary_records.append({
                "Variant": var_name,
                "HGVS": info["hgvs"],
                "Genomic_Region": info["region"],
                "Design": info["design"],
                "Patient_Samples": info["samples"],
                "Event_Type": "N/A",
                "rMATS_Event_ID": "-",
                "Coordinates_Detail": f"No local events at FDR <= {args.fdr}",
                "FDR": "-",
                "PValue": "-",
                "Control_IncLevel": "-",
                "Patient_IncLevel": "-",
                "dPSI_IncLevelDifference": 0.0,
                "abs_dPSI": 0.0,
            })

    df_top = pd.DataFrame(top_summary_records).drop(columns=["abs_dPSI"], errors="ignore")
    df_all = pd.DataFrame(all_local_records).drop(columns=["abs_dPSI"], errors="ignore")

    master_tsv_path = out_dir / "global_splicing_locus_summary.tsv"
    df_top.to_csv(master_tsv_path, sep="\t", index=False)

    all_tsv_path = out_dir / "all_local_splicing_events.tsv"
    df_all.to_csv(all_tsv_path, sep="\t", index=False)

    master_xlsx_path = out_dir / "global_splicing_locus_summary.xlsx"
    with pd.ExcelWriter(master_xlsx_path, engine="openpyxl") as writer:
        df_top.to_excel(writer, sheet_name="Variant_Summary", index=False)
        df_all.to_excel(writer, sheet_name="All_Local_Events", index=False)

    print("Filtering completed successfully.")
    print(f"Output directory: {out_dir}")
    print(f"Summary Excel: {master_xlsx_path}")


if __name__ == "__main__":
    main()
