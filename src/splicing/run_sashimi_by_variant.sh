#!/bin/bash
# ==============================================================================
# Generation of stratified Sashimi plots per MYBPC3 variant
#
# Inputs:
#   - results/splicing/rmats_by_variant/<VARIANT>/*.MATS.JC.txt
#   - config/private/cohorts_bam/variant_groups/bam_<VARIANT>.txt
#   - config/private/cohorts_bam/variant_groups/balanced_controls/controls_<VARIANT>.txt
#
# Outputs:
#   - results/splicing/sashimi_by_variant/<VARIANT>/
#
# Usage:
#   ./src/splicing/run_sashimi_by_variant.sh                  -> Process all variants
#   ./src/splicing/run_sashimi_by_variant.sh E258K            -> Process only E258K
#   ./src/splicing/run_sashimi_by_variant.sh E258K SE         -> Process only SE events for E258K
# ==============================================================================

set -euo pipefail

# 1. PATHS AND CONFIGURATION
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
    echo "Error: rmats2sashimiplot not found in PATH, SASHIMI_CONDA_ENV, or RMATS_CONDA_ENV." >&2
    exit 1
fi

RMATS_RESULTS_DIR="${PROJECT_ROOT}/results/splicing/rmats_by_variant"
GROUPS_DIR="${PROJECT_ROOT}/config/private/cohorts_bam/variant_groups"
BALANCED_CTRL_DIR="${GROUPS_DIR}/balanced_controls"
OUT_SASHIMI_BASE="${PROJECT_ROOT}/results/splicing/sashimi_by_variant"

# 2. FILTERING AND VISUALIZATION PARAMETERS
FDR_CUTOFF="${FDR_CUTOFF:-0.05}"

EXON_S=1
INTRON_S=5
FONT_SIZE=10
COLOR_PALETTE="#1f77b4,#d62728"   # Blue = Controls, Red = Patients

EVENT_TYPES=("SE" "A5SS" "A3SS" "MXE" "RI")

VARIANT_FILTER="${1:-}"
EVENT_FILTER="${2:-}"

mkdir -p "$OUT_SASHIMI_BASE"

# 3. MAIN LOOP PER VARIANT
for VAR_DIR in "${RMATS_RESULTS_DIR}"/*; do
    [ -d "$VAR_DIR" ] || continue
    VARIANT=$(basename "$VAR_DIR")

    if [[ -n "$VARIANT_FILTER" && "$VARIANT" != "$VARIANT_FILTER" ]]; then
        continue
    fi

    B2_FILE="${GROUPS_DIR}/bam_${VARIANT}.txt"
    B1_FILE="${BALANCED_CTRL_DIR}/controls_${VARIANT}.txt"

    if [[ ! -f "$B2_FILE" ]]; then
        echo "[WARN] Patient BAM list not found: ${B2_FILE}. Skipping ${VARIANT}..."
        continue
    fi

    if [[ ! -f "$B1_FILE" ]]; then
        echo "[WARN] Control BAM list not found: ${B1_FILE}. Skipping ${VARIANT}..."
        continue
    fi

    N_CTRL=$(awk -F',' '{print NF}' "$B1_FILE" | head -n 1)
    N_PAT=$(awk -F',' '{print NF}' "$B2_FILE" | head -n 1)
    TOTAL_SAMPLES=$(( N_CTRL + N_PAT ))
    START_PAT=$(( N_CTRL + 1 ))

    VAR_OUT="${OUT_SASHIMI_BASE}/${VARIANT}"
    GF_DIR="${VAR_OUT}/group_info"
    mkdir -p "$VAR_OUT" "$GF_DIR"

    GF_FILE="${GF_DIR}/groups_${VARIANT}.gf"
    if (( N_CTRL == 1 )); then
        RANGE_CTRL="1"
    else
        RANGE_CTRL="1-${N_CTRL}"
    fi

    if (( N_PAT == 1 )); then
        RANGE_PAT="${START_PAT}"
    else
        RANGE_PAT="${START_PAT}-${TOTAL_SAMPLES}"
    fi

    cat <<EOF > "$GF_FILE"
Controls:${RANGE_CTRL}
Patients_${VARIANT}:${RANGE_PAT}
EOF

    # 4. LOOP PER SPLICING EVENT TYPE
    for EVENT in "${EVENT_TYPES[@]}"; do
        if [[ -n "$EVENT_FILTER" && "$EVENT" != "$EVENT_FILTER" ]]; then
            continue
        fi

        EVENT_FILE="${VAR_DIR}/${EVENT}.MATS.JC.txt"
        if [[ ! -f "$EVENT_FILE" ]]; then
            continue
        fi

        FILTERED_DIR="${VAR_OUT}/filtered_events"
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

        N_EVENTS=$(wc -l < "$FILTERED_EVENT_FILE")
        N_EVENTS=$(( N_EVENTS - 1 ))

        if (( N_EVENTS <= 0 )); then
            rm -f "$FILTERED_EVENT_FILE"
            continue
        fi

        EVENT_OUT_DIR="${VAR_OUT}/sashimi_plots_${EVENT}"
        mkdir -p "$EVENT_OUT_DIR"

        "$RMATS_SASHIMI" \
            --b1 "$B1_FILE" \
            --b2 "$B2_FILE" \
            --l1 "Controls" \
            --l2 "Patients_${VARIANT}" \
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
                MERGED_PDF="${VAR_OUT}/sashimi_plots_${VARIANT}_${EVENT}_merged.pdf"
                pdfunite "${EVENT_OUT_DIR}/Sashimi_plot"/*.pdf "$MERGED_PDF" 2>/dev/null || true
                if [[ -f "$MERGED_PDF" ]]; then
                    echo "  [PDF created] -> $(basename "$MERGED_PDF") (${PDF_COUNT} plots)"
                fi
            fi
        fi
    done
done

echo "Sashimi plot generation completed."
