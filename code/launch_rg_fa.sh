#!/usr/bin/env bash
# Run the remaining 21 FA-ADHD pairs; retain ACR in the 22-test summary.
set -euo pipefail
for variable in LDSC_RG_RUNNER LDSC_RG_SUMMARIZER LDSC_RG_OUTPUT_DIR LDSC_LOG_DIR \
                WM_ADHD_SUMSTATS_DIR LDSC_ADHD_SUMSTATS LDSC_CONDA_EXE LDSC_CONDA_ENV; do
    [[ -n "${!variable:-}" ]] || {
        printf 'ERRO: defina %s na configuracao e carregue-a com source.\n' "$variable" >&2
        exit 2
    }
done
for file in "$LDSC_RG_RUNNER" "$LDSC_RG_SUMMARIZER" "$LDSC_ADHD_SUMSTATS"; do
    [[ -r "$file" && -s "$file" ]] || { printf 'ERRO: arquivo ausente/vazio: %s\n' "$file" >&2; exit 1; }
done
command -v "$LDSC_CONDA_EXE" >/dev/null || { echo "ERRO: conda nao encontrado." >&2; exit 1; }
export PYTHONNOUSERSITE=1
mkdir -p "$LDSC_LOG_DIR"
batch_log=$(mktemp "$LDSC_LOG_DIR/launch_rg_$(date +%Y%m%d_%H%M%S).XXXXXX.log")
exec > >(tee -a "$batch_log") 2>&1
printf 'Log do lote: %s\nACR ja executado: omitido deste loop.\n' "$batch_log"
regions=(ALIC avgFA BCC CGC CGH CST EC FX FXST GCC IFO PCR PLIC PTR RLIC SCC SCR SFO SLF SS UNC)
for region in "${regions[@]}"; do
    name="${region}_ADHD"
    prefix="$LDSC_RG_OUTPUT_DIR/${name}_rg"
    if [[ -s "${prefix}.rg.finished" && -s "${prefix}.log" ]] && awk '
        /^Genetic Correlation:/ { rg=1 }
        /Summary of Genetic Correlation Results/ { summary=1 }
        /Analysis finished at/ { finished=1 }
        /ERROR|Traceback/ { error=1 }
        END { exit !(rg && summary && finished && !error) }
    ' "${prefix}.log"; then
        printf 'Execucao anterior concluida: %s; pulando.\n' "$name"
        continue
    fi
    printf '\nExecutando: %s\n' "$name"
    if ! bash "$LDSC_RG_RUNNER" "$name" \
        "$WM_ADHD_SUMSTATS_DIR/whitematter_${region}_ZHAO2021.sumstats.gz" "$LDSC_ADHD_SUMSTATS"; then
        printf 'LOTE INTERROMPIDO: falha em %s. Revise os logs.\n' "$name" >&2
        exit 1
    fi
done
"$LDSC_CONDA_EXE" run --no-capture-output -n "$LDSC_CONDA_ENV" \
    python "$LDSC_RG_SUMMARIZER" --rg-dir "$LDSC_RG_OUTPUT_DIR"
echo "Lote concluido. A tabela inclui ACR e os outros 21 fenotipos."
