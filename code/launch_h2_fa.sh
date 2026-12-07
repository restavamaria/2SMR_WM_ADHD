#!/usr/bin/env bash
# Run the remaining 21 FA phenotypes; ACR is included only in the summary.
set -euo pipefail
for variable in LDSC_H2_RUNNER LDSC_H2_SUMMARIZER LDSC_H2_OUTPUT_DIR \
                LDSC_LOG_DIR WM_ADHD_SUMSTATS_DIR LDSC_CONDA_EXE LDSC_CONDA_ENV; do
    [[ -n "${!variable:-}" ]] || {
        printf 'ERRO: defina %s na configuracao e carregue-a com source.\n' "$variable" >&2
        exit 2
    }
done
runner="$LDSC_H2_RUNNER"
summarizer="$LDSC_H2_SUMMARIZER"
for file in "$runner" "$summarizer"; do
    [[ -r "$file" ]] || { echo "ERRO: script ausente: $file" >&2; exit 1; }
done
command -v "$LDSC_CONDA_EXE" >/dev/null || { echo "ERRO: conda nao encontrado." >&2; exit 1; }
export PYTHONNOUSERSITE=1
mkdir -p "$LDSC_LOG_DIR"
batch_log=$(mktemp "$LDSC_LOG_DIR/launch_h2_$(date +%Y%m%d_%H%M%S).XXXXXX.log")
exec > >(tee -a "$batch_log") 2>&1
printf 'Log do lote: %s\nACR ja executado: omitido deste loop.\n' "$batch_log"

regions=(ALIC avgFA BCC CGC CGH CST EC FX FXST GCC IFO PCR PLIC PTR RLIC SCC SCR SFO SLF SS UNC)
for region in "${regions[@]}"; do
    name="whitematter_${region}_ZHAO2021"
    prefix="$LDSC_H2_OUTPUT_DIR/${name}_h2"
    if [[ -s "${prefix}.h2.finished" && -s "${prefix}.log" ]] && awk '
        /Total Observed scale h2:/ { h2=1 }
        /Analysis finished at/ { finished=1 }
        /ERROR|Traceback/ { error=1 }
        END { exit !(h2 && finished && !error) }
    ' "${prefix}.log"; then
        printf 'Execucao anterior concluida: %s; pulando.\n' "$region"
        continue
    fi
    printf '\nExecutando: %s\n' "$region"
    if ! bash "$runner" "$name" "$WM_ADHD_SUMSTATS_DIR/$name.sumstats.gz"; then
        printf 'LOTE INTERROMPIDO: falha em %s. Revise os logs antes de repetir.\n' "$region" >&2
        exit 1
    fi
done

"$LDSC_CONDA_EXE" run --no-capture-output -n "$LDSC_CONDA_ENV" python "$summarizer" --h2-dir "$LDSC_H2_OUTPUT_DIR"
echo "Lote concluido. A tabela inclui ACR e os outros 21 fenotipos."
