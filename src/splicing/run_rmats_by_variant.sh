#!/bin/bash
# ==============================================================================
# Stratified rMATS splicing analysis per MYBPC3 variant (balanced cohort design)
#
# Inputs:
#   - references/MYBPC3.gtf
#   - config/private/cohorts_bam/variant_groups/bam_<VARIANT>.txt
#   - config/private/prioritized_controls.txt
#
# Outputs:
#   - results/splicing/rmats_by_variant/<VARIANT>/
#
# Usage:
#   ./src/splicing/run_rmats_by_variant.sh            -> Run all variants
#   ./src/splicing/run_rmats_by_variant.sh E258K      -> Run only the specified variant
# ==============================================================================

set -euo pipefail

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

if [[ -n "${RMATS_CONDA_ENV:-}" && -d "${RMATS_CONDA_ENV}/bin" ]]; then
    export PATH="${RMATS_CONDA_ENV}/bin:${PATH}"
    PYTHON_BIN="${RMATS_CONDA_ENV}/bin/python"
    RMATS_PY="${RMATS_CONDA_ENV}/bin/rmats.py"
else
    PYTHON_BIN="$(command -v python3 || command -v python)"
    RMATS_PY="$(command -v rmats.py || true)"
fi

if [[ -z "${RMATS_PY}" || ! -f "${RMATS_PY}" ]]; then
    echo "Error: rmats.py not found in PATH or RMATS_CONDA_ENV." >&2
    exit 1
fi

GTF="${PROJECT_ROOT}/references/MYBPC3.gtf"
GROUPS_DIR="${PROJECT_ROOT}/config/private/cohorts_bam/variant_groups"
BALANCED_CTRL_DIR="${GROUPS_DIR}/balanced_controls"
CONTROLS_LIST_FILE="${CONTROLS_LIST_FILE:-${PROJECT_ROOT}/config/private/prioritized_controls.txt}"

OUT_BASE="${PROJECT_ROOT}/results/splicing/rmats_by_variant"
TMP_BASE="${PROJECT_ROOT}/results/splicing/tmp_rmats"

# ------------------------------------------------------------------------------
# CONTROL BALANCING CONFIGURATION:
#   MIN_CONTROLS=1 -> Strict N vs N matching (1 vs 1, 2 vs 2, 3 vs 3)
#   MIN_CONTROLS=3 -> Ensure single-patient variants use at least 3 controls (1 vs 3)
# ------------------------------------------------------------------------------
MIN_CONTROLS="${MIN_CONTROLS:-1}"
NTHREADS="${NTHREADS:-16}"
READ_LENGTH="${READ_LENGTH:-150}"

if [[ ! -f "${CONTROLS_LIST_FILE}" ]]; then
    echo "Error: ${CONTROLS_LIST_FILE} not found." >&2
    echo "Copy config/prioritized_controls.example.txt to config/private/prioritized_controls.txt with your local BAM paths." >&2
    exit 1
fi

PRIORITIZED_CONTROLS=()
while IFS= read -r line || [[ -n "$line" ]]; do
    line="${line%%#*}"
    line="$(echo "$line" | xargs)"
    [[ -z "$line" ]] && continue
    if [[ "$line" != /* ]]; then
        line="${PROJECT_ROOT}/${line}"
    fi
    PRIORITIZED_CONTROLS+=("$line")
done < "${CONTROLS_LIST_FILE}"

if (( ${#PRIORITIZED_CONTROLS[@]} == 0 )); then
    echo "Error: ${CONTROLS_LIST_FILE} contains no valid control BAM paths." >&2
    exit 1
fi

mkdir -p "$BALANCED_CTRL_DIR" "$OUT_BASE" "$TMP_BASE"

# Optional variant filter argument (e.g., ./src/splicing/run_rmats_by_variant.sh E258K)
VARIANT_FILTER="${1:-}"

shopt -s nullglob
for B2_FILE in "${GROUPS_DIR}"/bam_*.txt; do
    FILENAME=$(basename "$B2_FILE")
    VARIANT="${FILENAME#bam_}"
    VARIANT="${VARIANT%.txt}"

    if [[ -n "$VARIANT_FILTER" && "$VARIANT" != "$VARIANT_FILTER" ]]; then
        continue
    fi

    # Count how many patient BAMs (comma-separated) belong to this variant
    N_PATIENTS=$(awk -F',' '{print NF}' "$B2_FILE" | head -n 1)

    # Determine number of controls to use (N vs N, respecting MIN_CONTROLS)
    N_CTRL=$N_PATIENTS
    if (( N_CTRL < MIN_CONTROLS )); then
        N_CTRL=$MIN_CONTROLS
    fi

    # Write balanced control list for this variant
    B1_FILE="${BALANCED_CTRL_DIR}/controls_${VARIANT}.txt"
    SELECTED_CTRLS=("${PRIORITIZED_CONTROLS[@]:0:$N_CTRL}")
    (IFS=','; echo "${SELECTED_CTRLS[*]}") > "$B1_FILE"

    OD="${OUT_BASE}/${VARIANT}"
    if [[ -s "${OD}/summary.txt" ]]; then
        echo "Variant ${VARIANT} already processed. Skipping..."
        continue
    fi

    TMP="${TMP_BASE}/${VARIANT}"
    mkdir -p "$OD" "$TMP"

    "$PYTHON_BIN" "$RMATS_PY" \
        --gtf "$GTF" \
        --b1 "$B1_FILE" \
        --b2 "$B2_FILE" \
        --od "$OD" \
        --tmp "$TMP" \
        -t paired \
        --readLength "$READ_LENGTH" \
        --variable-read-length \
        --nthread "$NTHREADS" \
        --cstat 0.0001 \
        --novelSS

    # Clean up temporary folder once the variant finishes
    rm -rf "$TMP"
done

echo "Analysis completed. Results saved to: ${OUT_BASE}"
