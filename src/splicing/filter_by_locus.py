#!/usr/bin/env python3
"""Filtra los resultados de rMATS al locus exacto de cada variante en MYBPC3."""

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
    """Analiza los argumentos de línea de comandos."""
    default_root = Path(
        os.environ.get("PROJECT_ROOT", Path(__file__).resolve().parents[2])
    ).resolve()
    parser = argparse.ArgumentParser(
        description="Filtra eventos significativos de rMATS al locus de cada variante en MYBPC3."
    )
    parser.add_argument(
        "--project-root",
        type=Path,
        default=default_root,
        help="Raíz del proyecto (por defecto: variable PROJECT_ROOT o raíz del repo).",
    )
    parser.add_argument(
        "--window-bp",
        type=int,
        default=1500,
        help="Ventana +/- en pb alrededor de la variante (por defecto: 1500).",
    )
    parser.add_argument(
        "--fdr",
        type=float,
        default=0.05,
        help="Umbral máximo de FDR (por defecto: 0.05).",
    )
    parser.add_argument(
        "--variants-config",
        type=Path,
        default=None,
        help="Ruta al JSON público de variantes (por defecto: config/variants_mybpc3.json).",
    )
    parser.add_argument(
        "--samples-config",
        type=Path,
        default=None,
        help="Ruta al JSON privado de muestras por variante (por defecto: config/private/variant_samples.json).",
    )
    parser.add_argument(
        "--rmats-dir",
        type=Path,
        default=None,
        help="Directorio de entrada con salidas de rMATS por variante.",
    )
    parser.add_argument(
        "--sashimi-dir",
        type=Path,
        default=None,
        help="Directorio de entrada con Sashimi Plots por variante.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Directorio de salida para eventos filtrados y resúmenes.",
    )
    return parser.parse_args()


def load_variant_definitions(config_path: Path, private_samples_path: Path) -> dict:
    """Carga metadatos de variantes públicos y fusiona IDs locales si existen."""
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
    """Extrae las coordenadas genómicas numéricas de una fila de rMATS."""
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
    """Copia los PDFs de Sashimi correspondientes a los eventos locales detectados."""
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
    """Formatea una descripción legible de las coordenadas del evento."""
    if evt_type == "SE":
        return (
            f"Exón {row['exonStart_0base']}-{row['exonEnd']} "
            f"(Flanqueantes: {row['upstreamEE']} / {row['downstreamES']})"
        )
    if evt_type in ("A5SS", "A3SS"):
        return (
            f"Largo: {row['longExonStart_0base']}-{row['longExonEnd']} "
            f"| Corto: {row['shortES']}-{row['shortEE']}"
        )
    if evt_type == "RI":
        return f"Intrón Retenido: {row['riExonStart_0base']}-{row['riExonEnd']}"
    if evt_type == "MXE":
        return (
            f"Exón 1: {row['1stExonStart_0base']}-{row['1stExonEnd']} "
            f"vs Exón 2: {row['2ndExonStart_0base']}-{row['2ndExonEnd']}"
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
    """Escribe el informe de texto resumen para una variante."""
    informe_txt_path = var_out_dir / "informe_locus.txt"
    with informe_txt_path.open("w", encoding="utf-8") as f_inf:
        f_inf.write("================================================================================\n")
        f_inf.write(f" INFORME LOCAL DE SPLICING: VARIANTE {var_name}\n")
        f_inf.write("================================================================================\n")
        f_inf.write("Gen:                    MYBPC3 (chr11)\n")
        f_inf.write(f"Variante HGVS:          {info['hgvs']}\n")
        f_inf.write(f"Región Génica:          {info['region']}\n")
        f_inf.write(f"Coordenada(s) GRCh38:   {', '.join(str(c) for c in info['coords'])}\n")
        f_inf.write(f"Ventana analizada:      +/- {window_bp} bp de la mutación\n")
        f_inf.write(f"Diseño del Análisis:    {info['design']}\n")
        f_inf.write(f"Pacientes Portadores:   {info['samples']}\n")
        f_inf.write(f"Mecanismo Biológico:    {info['mechanism_esperado']}\n")
        f_inf.write("--------------------------------------------------------------------------------\n\n")

        if variant_local_events:
            f_inf.write(f"EVENTOS LOCALES SIGNIFICATIVOS ENCONTRADOS (FDR <= {fdr_cutoff}):\n\n")
            for evt in sorted(variant_local_events, key=lambda x: (x["FDR"], -x["abs_dPSI"])):
                f_inf.write(f" * [{evt['Tipo_Evento']}] (ID rMATS: {evt['ID_Evento_rMATS']})\n")
                f_inf.write(f"   - Coordenadas:      {evt['Coordenadas_Detalle']}\n")
                f_inf.write(f"   - Inclusión Ctrl:   {evt['IncLevel_Controles']} ({float(evt['IncLevel_Controles']) * 100:.1f}%)\n")
                f_inf.write(f"   - Inclusión Pac:    {evt['IncLevel_Pacientes']} ({float(evt['IncLevel_Pacientes']) * 100:.1f}%)\n")
                f_inf.write(f"   - Diferencia (dPSI):{evt['dPSI_IncLevelDifference']:+.3f} ({float(evt['dPSI_IncLevelDifference']) * 100:+.1f}%)\n")
                f_inf.write(f"   - FDR:              {evt['FDR']:.2e}\n\n")
        else:
            f_inf.write(f"No se detectaron eventos locales estadísticamente significativos con FDR <= {fdr_cutoff}.\n")
            f_inf.write("(El procesamiento basal del locus se mantiene o el efecto es predominantemente de degradación transcriptómica global).\n")


def main() -> None:
    """Punto de entrada principal del filtrado por locus."""
    args = parse_args()
    project_root = args.project_root.resolve()
    rmats_dir = args.rmats_dir or (project_root / "results" / "splicing" / "rMATS_Por_Variante")
    sashimi_dir = args.sashimi_dir or (project_root / "results" / "splicing" / "Sashimi_Plots_Por_Variante")
    out_dir = args.out_dir or (project_root / "results" / "splicing" / "Filtrados_Por_Locus")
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
        var_plots_dir = var_out_dir / "Sashimi_Plots_Locales"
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

                sashimi_evt_dir = sashimi_dir / var_name / f"Sashimi_Plots_{evt_type}" / "Sashimi_plot"
                match_sashimi_pdfs(local_evt_df, evt_type, sashimi_evt_dir, var_plots_dir)

                for _, r in local_evt_df.iterrows():
                    inc1_vals = [float(x) for x in str(r["IncLevel1"]).split(",") if x not in ("NA", "null", "")]
                    inc2_vals = [float(x) for x in str(r["IncLevel2"]).split(",") if x not in ("NA", "null", "")]
                    inc1_mean = np.mean(inc1_vals) if inc1_vals else np.nan
                    inc2_mean = np.mean(inc2_vals) if inc2_vals else np.nan

                    rec = {
                        "Variante": var_name,
                        "HGVS": info["hgvs"],
                        "Region_Genica": info["region"],
                        "Diseno": info["design"],
                        "Muestras_Pacientes": info["samples"],
                        "Tipo_Evento": evt_type,
                        "ID_Evento_rMATS": r["ID"],
                        "Coordenadas_Detalle": format_coord_desc(r, evt_type),
                        "FDR": r["FDR"],
                        "PValue": r["PValue"],
                        "IncLevel_Controles": f"{inc1_mean:.3f}",
                        "IncLevel_Pacientes": f"{inc2_mean:.3f}",
                        "dPSI_IncLevelDifference": r["IncLevelDifference"],
                        "abs_dPSI": abs(r["IncLevelDifference"]),
                    }
                    all_local_records.append(rec)
                    variant_local_events.append(rec)

        write_locus_report(var_out_dir, var_name, info, variant_local_events, args.window_bp, args.fdr)

        local_pdfs = sorted(glob.glob(str(var_plots_dir / "*.pdf")))
        if local_pdfs and shutil.which("pdfunite"):
            unif_pdf = var_out_dir / f"Sashimi_Plots_{var_name}_Locus_Unificado.pdf"
            subprocess.run(["pdfunite", *local_pdfs, str(unif_pdf)], check=False, stderr=subprocess.DEVNULL)

        if variant_local_events:
            top_evt = sorted(variant_local_events, key=lambda x: (-x["abs_dPSI"], x["FDR"]))[0]
            top_summary_records.append(top_evt)
        else:
            top_summary_records.append({
                "Variante": var_name,
                "HGVS": info["hgvs"],
                "Region_Genica": info["region"],
                "Diseno": info["design"],
                "Muestras_Pacientes": info["samples"],
                "Tipo_Evento": "N/A",
                "ID_Evento_rMATS": "-",
                "Coordenadas_Detalle": f"Sin eventos locales FDR < {args.fdr}",
                "FDR": "-",
                "PValue": "-",
                "IncLevel_Controles": "-",
                "IncLevel_Pacientes": "-",
                "dPSI_IncLevelDifference": 0.0,
                "abs_dPSI": 0.0,
            })

    df_top = pd.DataFrame(top_summary_records).drop(columns=["abs_dPSI"], errors="ignore")
    df_all = pd.DataFrame(all_local_records).drop(columns=["abs_dPSI"], errors="ignore")

    master_tsv_path = out_dir / "RESUMEN_GLOBAL_SPLICING_POR_LOCUS.tsv"
    df_top.to_csv(master_tsv_path, sep="\t", index=False)

    all_tsv_path = out_dir / "TODOS_LOS_EVENTOS_LOCALES.tsv"
    df_all.to_csv(all_tsv_path, sep="\t", index=False)

    master_xlsx_path = out_dir / "RESUMEN_GLOBAL_SPLICING_POR_LOCUS.xlsx"
    with pd.ExcelWriter(master_xlsx_path, engine="openpyxl") as writer:
        df_top.to_excel(writer, sheet_name="Resumen_Variantes", index=False)
        df_all.to_excel(writer, sheet_name="Todos_Eventos_Locales", index=False)

    print("Proceso completado exitosamente.")
    print(f"Salida organizada en: {out_dir}")
    print(f"Master Excel: {master_xlsx_path}")


if __name__ == "__main__":
    main()
