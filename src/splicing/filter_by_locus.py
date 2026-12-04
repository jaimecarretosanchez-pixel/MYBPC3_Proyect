#!/usr/bin/env python3
# ==============================================================================
# Script para filtrar los resultados de rMATS al locus exacto de cada variante
# Genera una estructura limpia y comprensible en results/splicing/Filtrados_Por_Locus/
# ==============================================================================

import glob
import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(os.environ.get("PROJECT_ROOT", Path(__file__).resolve().parents[2])).resolve()
RMATS_DIR = PROJECT_ROOT / "results" / "splicing" / "rMATS_Por_Variante"
SASHIMI_DIR = PROJECT_ROOT / "results" / "splicing" / "Sashimi_Plots_Por_Variante"
OUT_DIR = PROJECT_ROOT / "results" / "splicing" / "Filtrados_Por_Locus"

VARIANTS_CONFIG_PATH = PROJECT_ROOT / "config" / "variants_mybpc3.json"
PRIVATE_SAMPLES_PATH = PROJECT_ROOT / "config" / "private" / "variant_samples.json"

WINDOW_BP = 1500  # Ventana de +/- 1.5 kb alrededor de la variante


def load_variant_definitions(config_path: Path, private_samples_path: Path) -> dict:
    """Carga metadatos de variantes públicos y fusiona IDs de muestras locales si existen."""
    with config_path.open("r", encoding="utf-8") as fh:
        var_defs = json.load(fh)

    private_samples = {}
    if private_samples_path.exists():
        with private_samples_path.open("r", encoding="utf-8") as fh:
            private_samples = json.load(fh)

    for var_name, info in var_defs.items():
        info["samples"] = private_samples.get(var_name, "N/A (private)")

    return var_defs


VAR_DEFINITIONS = load_variant_definitions(VARIANTS_CONFIG_PATH, PRIVATE_SAMPLES_PATH)

os.makedirs(OUT_DIR, exist_ok=True)

all_local_records = []
top_summary_records = []

for var_name, info in VAR_DEFINITIONS.items():
    var_rmats_dir = RMATS_DIR / var_name
    if not var_rmats_dir.is_dir():
        continue

    var_out_dir = OUT_DIR / var_name
    var_plots_dir = var_out_dir / "Sashimi_Plots_Locales"
    os.makedirs(var_plots_dir, exist_ok=True)

    var_coords = info["coords"]
    variant_local_events = []

    for evt_type in ["SE", "A5SS", "A3SS", "MXE", "RI"]:
        jc_file = var_rmats_dir / f"{evt_type}.MATS.JC.txt"
        if not jc_file.exists():
            continue

        df = pd.read_csv(jc_file, sep="\t")
        sig_df = df[df["FDR"] <= 0.05].copy()
        if len(sig_df) == 0:
            continue

        local_mask = []
        for _, row in sig_df.iterrows():
            row_coords = []
            for col in row.index:
                if any(k in col for k in ["ES", "EE", "Start", "End"]):
                    try:
                        row_coords.append(int(row[col]))
                    except (ValueError, TypeError):
                        pass

            is_local = any(
                any(abs(rc - vc) <= WINDOW_BP for vc in var_coords)
                for rc in row_coords
            )
            local_mask.append(is_local)

        local_evt_df = sig_df[local_mask].copy()

        if len(local_evt_df) > 0:
            out_table = var_out_dir / f"{evt_type}_local.txt"
            local_evt_df.to_csv(out_table, sep="\t", index=False)

            sashimi_evt_dir = SASHIMI_DIR / var_name / f"Sashimi_Plots_{evt_type}" / "Sashimi_plot"
            if sashimi_evt_dir.is_dir():
                for _, r in local_evt_df.iterrows():
                    all_patterns = []
                    if evt_type == "SE":
                        all_patterns.extend([
                            f"{r['exonStart_0base']}_{r['exonEnd']}",
                            f"{int(r['exonStart_0base']) + 1}_{r['exonEnd']}",
                            f"_{r['exonEnd']}_",
                        ])
                    elif evt_type in ["A5SS", "A3SS"]:
                        all_patterns.extend([
                            f"{r['longExonStart_0base']}_{r['longExonEnd']}",
                            f"{int(r['longExonStart_0base']) + 1}_{r['longExonEnd']}",
                            f"_{r['longExonEnd']}_",
                        ])
                    elif evt_type == "RI":
                        all_patterns.extend([
                            f"{r['riExonStart_0base']}_{r['riExonEnd']}",
                            f"{int(r['riExonStart_0base']) + 1}_{r['riExonEnd']}",
                            f"_{r['riExonEnd']}_",
                        ])
                    elif evt_type == "MXE":
                        all_patterns.extend([
                            f"{r['1stExonStart_0base']}_{r['1stExonEnd']}",
                            f"{int(r['1stExonStart_0base']) + 1}_{r['1stExonEnd']}",
                            f"{r['2ndExonStart_0base']}_{r['2ndExonEnd']}",
                            f"{int(r['2ndExonStart_0base']) + 1}_{r['2ndExonEnd']}",
                        ])

                    for pdf_path in glob.glob(str(sashimi_evt_dir / "*.pdf")):
                        pdf_name = os.path.basename(pdf_path)
                        if any(pat in pdf_name for pat in all_patterns):
                            dest_pdf = var_plots_dir / pdf_name
                            if not dest_pdf.exists():
                                shutil.copy2(pdf_path, dest_pdf)

            for _, r in local_evt_df.iterrows():
                if evt_type == "SE":
                    coord_desc = f"Exón {r['exonStart_0base']}-{r['exonEnd']} (Flanqueantes: {r['upstreamEE']} / {r['downstreamES']})"
                elif evt_type in ["A5SS", "A3SS"]:
                    coord_desc = f"Largo: {r['longExonStart_0base']}-{r['longExonEnd']} | Corto: {r['shortES']}-{r['shortEE']}"
                elif evt_type == "RI":
                    coord_desc = f"Intrón Retenido: {r['riExonStart_0base']}-{r['riExonEnd']}"
                elif evt_type == "MXE":
                    coord_desc = f"Exón 1: {r['1stExonStart_0base']}-{r['1stExonEnd']} vs Exón 2: {r['2ndExonStart_0base']}-{r['2ndExonEnd']}"
                else:
                    coord_desc = "chr11"

                inc1_mean = np.mean([float(x) for x in str(r["IncLevel1"]).split(",") if x not in ["NA", "null", ""]])
                inc2_mean = np.mean([float(x) for x in str(r["IncLevel2"]).split(",") if x not in ["NA", "null", ""]])

                rec = {
                    "Variante": var_name,
                    "HGVS": info["hgvs"],
                    "Region_Genica": info["region"],
                    "Diseno": info["design"],
                    "Muestras_Pacientes": info["samples"],
                    "Tipo_Evento": evt_type,
                    "ID_Evento_rMATS": r["ID"],
                    "Coordenadas_Detalle": coord_desc,
                    "FDR": r["FDR"],
                    "PValue": r["PValue"],
                    "IncLevel_Controles": f"{inc1_mean:.3f}",
                    "IncLevel_Pacientes": f"{inc2_mean:.3f}",
                    "dPSI_IncLevelDifference": r["IncLevelDifference"],
                    "abs_dPSI": abs(r["IncLevelDifference"]),
                }
                all_local_records.append(rec)
                variant_local_events.append(rec)

    informe_txt_path = var_out_dir / "informe_locus.txt"
    with informe_txt_path.open("w", encoding="utf-8") as f_inf:
        f_inf.write("================================================================================\n")
        f_inf.write(f" INFORME LOCAL DE SPLICING: VARIANTE {var_name}\n")
        f_inf.write("================================================================================\n")
        f_inf.write("Gen:                    MYBPC3 (chr11)\n")
        f_inf.write(f"Variante HGVS:          {info['hgvs']}\n")
        f_inf.write(f"Región Génica:          {info['region']}\n")
        f_inf.write(f"Coordenada(s) GRCh38:   {', '.join(str(c) for c in var_coords)}\n")
        f_inf.write(f"Ventana analizada:      +/- {WINDOW_BP} bp de la mutación\n")
        f_inf.write(f"Diseño del Análisis:    {info['design']}\n")
        f_inf.write(f"Pacientes Portadores:   {info['samples']}\n")
        f_inf.write(f"Mecanismo Biológico:    {info['mechanism_esperado']}\n")
        f_inf.write("--------------------------------------------------------------------------------\n\n")

        if len(variant_local_events) > 0:
            f_inf.write("EVENTOS LOCALES SIGNIFICATIVOS ENCONTRADOS (FDR <= 0.05):\n\n")
            for e in sorted(variant_local_events, key=lambda x: (x["FDR"], -x["abs_dPSI"])):
                f_inf.write(f" * [{e['Tipo_Evento']}] (ID rMATS: {e['ID_Evento_rMATS']})\n")
                f_inf.write(f"   - Coordenadas:      {e['Coordenadas_Detalle']}\n")
                f_inf.write(f"   - Inclusión Ctrl:   {e['IncLevel_Controles']} ({float(e['IncLevel_Controles']) * 100:.1f}%)\n")
                f_inf.write(f"   - Inclusión Pac:    {e['IncLevel_Pacientes']} ({float(e['IncLevel_Pacientes']) * 100:.1f}%)\n")
                f_inf.write(f"   - Diferencia (dPSI):{e['dPSI_IncLevelDifference']:+.3f} ({float(e['dPSI_IncLevelDifference']) * 100:+.1f}%)\n")
                f_inf.write(f"   - FDR:              {e['FDR']:.2e}\n\n")
        else:
            f_inf.write("No se detectaron eventos locales estadísticamente significativos con FDR <= 0.05.\n")
            f_inf.write("(El procesamiento basal del locus se mantiene o el efecto es predominantemente de degradación transcriptómica global).\n")

    local_pdfs = sorted(glob.glob(str(var_plots_dir / "*.pdf")))
    if len(local_pdfs) > 0 and shutil.which("pdfunite"):
        unif_pdf = var_out_dir / f"Sashimi_Plots_{var_name}_Locus_Unificado.pdf"
        subprocess.run(["pdfunite", *local_pdfs, str(unif_pdf)], check=False, stderr=subprocess.DEVNULL)

    if len(variant_local_events) > 0:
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
            "Coordenadas_Detalle": "Sin eventos locales FDR < 0.05",
            "FDR": "-",
            "PValue": "-",
            "IncLevel_Controles": "-",
            "IncLevel_Pacientes": "-",
            "dPSI_IncLevelDifference": 0.0,
            "abs_dPSI": 0.0,
        })

df_top = pd.DataFrame(top_summary_records).drop(columns=["abs_dPSI"], errors="ignore")
df_all = pd.DataFrame(all_local_records).drop(columns=["abs_dPSI"], errors="ignore")

master_tsv_path = OUT_DIR / "RESUMEN_GLOBAL_SPLICING_POR_LOCUS.tsv"
df_top.to_csv(master_tsv_path, sep="\t", index=False)

all_tsv_path = OUT_DIR / "TODOS_LOS_EVENTOS_LOCALES.tsv"
df_all.to_csv(all_tsv_path, sep="\t", index=False)

master_xlsx_path = OUT_DIR / "RESUMEN_GLOBAL_SPLICING_POR_LOCUS.xlsx"
with pd.ExcelWriter(master_xlsx_path, engine="openpyxl") as writer:
    df_top.to_excel(writer, sheet_name="Resumen_Variantes", index=False)
    df_all.to_excel(writer, sheet_name="Todos_Eventos_Locales", index=False)

print("Proceso completado exitosamente.")
print(f"Salida organizada en: {OUT_DIR}")
print(f"Master Excel: {master_xlsx_path}")
