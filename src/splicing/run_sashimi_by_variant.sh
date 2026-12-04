#!/bin/bash
# ==============================================================================
# Generación de Sashimi Plots estratificados por variante en MYBPC3
#
# Entradas:
#   - results/splicing/rMATS_Por_Variante/<VARIANTE>/*.MATS.JC.txt
#   - config/private/cohorts_bam/grupos_variantes/bam_<VARIANTE>.txt
#   - config/private/cohorts_bam/grupos_variantes/controles_equilibrados/controles_<VARIANTE>.txt
#
# Salidas:
#   - results/splicing/Sashimi_Plots_Por_Variante/<VARIANTE>/
#
# Uso:
#   ./src/splicing/run_sashimi_by_variant.sh                  -> Procesa todas las variantes
#   ./src/splicing/run_sashimi_by_variant.sh E258K            -> Procesa solo E258K
#   ./src/splicing/run_sashimi_by_variant.sh E258K SE         -> Procesa solo el evento SE de E258K
# ==============================================================================

set -euo pipefail

# 1. RUTAS Y CONFIGURACIÓN
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="${PROJECT_ROOT:-$(cd "${SCRIPT_DIR}/../.." && pwd)}"

if [[ -f "${PROJECT_ROOT}/.env" ]]; then
    while IFS= read -r line || [[ -n "$line" ]]; do
        [[ "$line" =~ ^[[:space:]]*(#|$) ]] && continue
        if [[ "$line" =~ ^([A-Za-z_][A-Za-z0-9_]*)=(.*)$ ]]; then
            key="${BASH_REMATCH[1]}"
            val="${BASH_REMATCH[2]}"
            val="${val%\"}" ; val="${val#\"}"
            val="${val%\'}" ; val="${val#\'}"
            if [[ -z "${!key:-}" ]]; then
                export "$key=$val"
            fi
        fi
    done < "${PROJECT_ROOT}/.env"
fi

if [[ -n "${SASHIMI_CONDA_ENV:-}" && -x "${SASHIMI_CONDA_ENV}/bin/rmats2sashimiplot" ]]; then
    export PATH="${SASHIMI_CONDA_ENV}/bin:${PATH}"
    RMATS_SASHIMI="${SASHIMI_CONDA_ENV}/bin/rmats2sashimiplot"
elif [[ -n "${RMATS_CONDA_ENV:-}" && -x "${RMATS_CONDA_ENV}/bin/rmats2sashimiplot" ]]; then
    export PATH="${RMATS_CONDA_ENV}/bin:${PATH}"
    RMATS_SASHIMI="${RMATS_CONDA_ENV}/bin/rmats2sashimiplot"
else
    RMATS_SASHIMI="$(command -v rmats2sashimiplot || true)"
fi

if [[ -z "${RMATS_SASHIMI}" ]]; then
    echo "Error: No se encontró rmats2sashimiplot en PATH, SASHIMI_CONDA_ENV ni RMATS_CONDA_ENV." >&2
    exit 1
fi

# Directorios de entrada y salida
RESULTADOS_RMATS="${PROJECT_ROOT}/results/splicing/rMATS_Por_Variante"
GRUPOS_DIR="${PROJECT_ROOT}/config/private/cohorts_bam/grupos_variantes"
CTRL_EQ_DIR="${GRUPOS_DIR}/controles_equilibrados"
OUT_SASHIMI_BASE="${PROJECT_ROOT}/results/splicing/Sashimi_Plots_Por_Variante"

# 2. PARÁMETROS DE FILTRADO Y VISUALIZACIÓN
FDR_CUTOFF="${FDR_CUTOFF:-0.05}"

EXON_S=1
INTRON_S=5
FONT_SIZE=10
COLOR_PALETTE="#1f77b4,#d62728"   # Azul = Controles, Rojo = Pacientes

EVENT_TYPES=("SE" "A5SS" "A3SS" "MXE" "RI")

FILTRO_VAR="${1:-}"
FILTRO_EVENT="${2:-}"

mkdir -p "$OUT_SASHIMI_BASE"

# 4. BUCLE PRINCIPAL POR VARIANTE
for VAR_DIR in "${RESULTADOS_RMATS}"/*; do
    [ -d "$VAR_DIR" ] || continue
    VARIANTE=$(basename "$VAR_DIR")

    if [[ -n "$FILTRO_VAR" && "$VARIANTE" != "$FILTRO_VAR" ]]; then
        continue
    fi

    B2_FILE="${GRUPOS_DIR}/bam_${VARIANTE}.txt"
    B1_FILE="${CTRL_EQ_DIR}/controles_${VARIANTE}.txt"

    if [[ ! -f "$B2_FILE" ]]; then
        echo " [AVISO] No se encontró la lista de pacientes: ${B2_FILE}. Omitiendo ${VARIANTE}..."
        continue
    fi

    if [[ ! -f "$B1_FILE" ]]; then
        echo " [AVISO] No se encontró la lista de controles: ${B1_FILE}. Omitiendo ${VARIANTE}..."
        continue
    fi

    N_CTRL=$(awk -F',' '{print NF}' "$B1_FILE" | head -n 1)
    N_PAC=$(awk -F',' '{print NF}' "$B2_FILE" | head -n 1)
    TOTAL_SAMPLES=$(( N_CTRL + N_PAC ))
    START_PAC=$(( N_CTRL + 1 ))

    VAR_OUT="${OUT_SASHIMI_BASE}/${VARIANTE}"
    GF_DIR="${VAR_OUT}/group_info"
    mkdir -p "$VAR_OUT" "$GF_DIR"

    GF_FILE="${GF_DIR}/grupos_${VARIANTE}.gf"
    if (( N_CTRL == 1 )); then
        RANGE_CTRL="1"
    else
        RANGE_CTRL="1-${N_CTRL}"
    fi

    if (( N_PAC == 1 )); then
        RANGE_PAC="${START_PAC}"
    else
        RANGE_PAC="${START_PAC}-${TOTAL_SAMPLES}"
    fi

    cat <<EOF > "$GF_FILE"
Controles:${RANGE_CTRL}
Pacientes_${VARIANTE}:${RANGE_PAC}
EOF

    # 5. BUCLE POR TIPO DE EVENTO DE SPLICING
    for EVENT in "${EVENT_TYPES[@]}"; do
        if [[ -n "$FILTRO_EVENT" && "$EVENT" != "$FILTRO_EVENT" ]]; then
            continue
        fi

        EVENT_FILE="${VAR_DIR}/${EVENT}.MATS.JC.txt"
        if [[ ! -f "$EVENT_FILE" ]]; then
            continue
        fi

        FILTERED_DIR="${VAR_OUT}/eventos_filtrados"
        mkdir -p "$FILTERED_DIR"
        FILTERED_EVENT_FILE="${FILTERED_DIR}/${EVENT}_FDR_${FDR_CUTOFF}.txt"

        awk -F'\t' -v fdr="$FDR_CUTOFF" '
            NR==1 {
                for (i=1; i<=NF; i++) {
                    if ($i == "FDR") col=i
                }
                print $0;
                next
            }
            col && $col != "" && $col != "NA" && $col <= fdr {
                print $0
            }
        ' "$EVENT_FILE" > "$FILTERED_EVENT_FILE"

        N_EVENTOS=$(wc -l < "$FILTERED_EVENT_FILE")
        N_EVENTOS=$(( N_EVENTOS - 1 ))

        if (( N_EVENTOS <= 0 )); then
            rm -f "$FILTERED_EVENT_FILE"
            continue
        fi

        EVENT_OUT_DIR="${VAR_OUT}/Sashimi_Plots_${EVENT}"
        mkdir -p "$EVENT_OUT_DIR"

        "$RMATS_SASHIMI" \
            --b1 "$B1_FILE" \
            --b2 "$B2_FILE" \
            --l1 "Controles" \
            --l2 "Pacientes_${VARIANTE}" \
            --event-type "$EVENT" \
            -e "$FILTERED_EVENT_FILE" \
            --group-info "$GF_FILE" \
            --exon_s "$EXON_S" \
            --intron_s "$INTRON_S" \
            --font-size "$FONT_SIZE" \
            --color "$COLOR_PALETTE" \
            --keep-event-chr-prefix \
            -o "$EVENT_OUT_DIR"

        if command -v pdfunite &>/dev/null && [ -d "${EVENT_OUT_DIR}/Sashimi_plot" ]; then
            PDF_COUNT=$(find "${EVENT_OUT_DIR}/Sashimi_plot" -maxdepth 1 -name "*.pdf" | wc -l)
            if (( PDF_COUNT > 0 )); then
                UNIFIED_PDF="${VAR_OUT}/Sashimi_Plots_${VARIANTE}_${EVENT}_Unificado.pdf"
                pdfunite "${EVENT_OUT_DIR}/Sashimi_plot"/*.pdf "$UNIFIED_PDF" 2>/dev/null || true
                if [[ -f "$UNIFIED_PDF" ]]; then
                    echo "    [PDF Creado] -> $(basename "$UNIFIED_PDF") (${PDF_COUNT} gráficos)"
                fi
            fi
        fi
    done
done

echo " Proceso de generación de Sashimi Plots completado."
