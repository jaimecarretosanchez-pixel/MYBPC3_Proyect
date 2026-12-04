#!/bin/bash
# ==============================================================================
# Ejecución de rMATS estratificada por variante en MYBPC3 (diseño equilibrado)
#
# Entradas:
#   - references/MYBPC3.gtf
#   - config/private/cohorts_bam/grupos_variantes/bam_<VARIANTE>.txt
#   - config/private/controles_priorizados.txt
#
# Salidas:
#   - results/splicing/rMATS_Por_Variante/<VARIANTE>/
#
# Uso:
#   ./src/splicing/run_rmats_by_variant.sh            -> Ejecuta todas las variantes
#   ./src/splicing/run_rmats_by_variant.sh E258K      -> Ejecuta solo la variante indicada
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
    echo "Error: No se encontró rmats.py en PATH ni en RMATS_CONDA_ENV." >&2
    exit 1
fi

GTF="${PROJECT_ROOT}/references/MYBPC3.gtf"
GRUPOS_DIR="${PROJECT_ROOT}/config/private/cohorts_bam/grupos_variantes"
CTRL_EQ_DIR="${GRUPOS_DIR}/controles_equilibrados"
CONTROLS_LIST_FILE="${CONTROLS_LIST_FILE:-${PROJECT_ROOT}/config/private/controles_priorizados.txt}"

OUT_BASE="${PROJECT_ROOT}/results/splicing/rMATS_Por_Variante"
TMP_BASE="${PROJECT_ROOT}/results/splicing/tmp_rMATS"

# ------------------------------------------------------------------------------
# CONFIGURACIÓN DE EQUILIBRADO DE CONTROLES:
#   MIN_CONTROLES=1 -> Equilibrado estricto N vs N (1 vs 1, 2 vs 2, 3 vs 3)
#   MIN_CONTROLES=3 -> Si se prefiere que las variantes de 1 paciente tengan
#                      al menos 3 controles (1 vs 3) para mayor potencia
# ------------------------------------------------------------------------------
MIN_CONTROLES="${MIN_CONTROLES:-1}"
NTHREADS="${NTHREADS:-16}"
READ_LENGTH="${READ_LENGTH:-150}"

if [[ ! -f "${CONTROLS_LIST_FILE}" ]]; then
    echo "Error: No se encontró ${CONTROLS_LIST_FILE}." >&2
    echo "Copia config/controles_priorizados.example.txt a config/private/controles_priorizados.txt con tus BAMs locales." >&2
    exit 1
fi

CONTROLES_PRIORIZADOS=()
while IFS= read -r line || [[ -n "$line" ]]; do
    line="${line%%#*}"
    line="$(echo "$line" | xargs)"
    [[ -z "$line" ]] && continue
    if [[ "$line" != /* ]]; then
        line="${PROJECT_ROOT}/${line}"
    fi
    CONTROLES_PRIORIZADOS+=("$line")
done < "${CONTROLS_LIST_FILE}"

if (( ${#CONTROLES_PRIORIZADOS[@]} == 0 )); then
    echo "Error: ${CONTROLS_LIST_FILE} no contiene rutas de controles válidas." >&2
    exit 1
fi

mkdir -p "$CTRL_EQ_DIR" "$OUT_BASE" "$TMP_BASE"

# Filtro opcional por argumento (ej: ./src/splicing/run_rmats_by_variant.sh E258K)
FILTRO_VAR="${1:-}"

shopt -s nullglob
for B2_FILE in "${GRUPOS_DIR}"/bam_*.txt; do
    FILENAME=$(basename "$B2_FILE")
    VARIANTE="${FILENAME#bam_}"
    VARIANTE="${VARIANTE%.txt}"

    if [[ -n "$FILTRO_VAR" && "$VARIANTE" != "$FILTRO_VAR" ]]; then
        continue
    fi

    # Contar cuántos pacientes (BAMs separados por coma) tiene esta variante
    N_PACIENTES=$(awk -F',' '{print NF}' "$B2_FILE" | head -n 1)

    # Determinar el número de controles a usar (N vs N, respetando MIN_CONTROLES)
    N_CTRL=$N_PACIENTES
    if (( N_CTRL < MIN_CONTROLES )); then
        N_CTRL=$MIN_CONTROLES
    fi

    # Generar archivo de controles equilibrado para esta variante
    B1_FILE="${CTRL_EQ_DIR}/controles_${VARIANTE}.txt"
    SELECTED_CTRLS=("${CONTROLES_PRIORIZADOS[@]:0:$N_CTRL}")
    (IFS=','; echo "${SELECTED_CTRLS[*]}") > "$B1_FILE"

    OD="${OUT_BASE}/${VARIANTE}"
    if [[ -s "${OD}/summary.txt" ]]; then
        echo " Variante ${VARIANTE} ya procesada anteriormente. Omitiendo..."
        continue
    fi

    TMP="${TMP_BASE}/${VARIANTE}"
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

    # Limpiar carpeta temporal tras terminar la variante
    rm -rf "$TMP"
done

echo "Análisis completado. Resultados guardados en: ${OUT_BASE}"
