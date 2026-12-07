#!/usr/bin/env bash
# Generic pairwise LDSC. Source the external configuration before running.
# Both h2 intercepts and the genetic covariance intercept are freely estimated.
set -euo pipefail
[[ $# -eq 3 ]] || {
    echo "Uso: bash run_one_rg.sh NOME_ANALISE trait1.sumstats.gz trait2.sumstats.gz" >&2
    exit 2
}
name="$1"
source1="$2"
source2="$3"
[[ "$name" =~ ^[A-Za-z0-9][A-Za-z0-9_-]*$ ]] || {
    echo "ERRO: nome deve conter letras, numeros, sublinhado ou hifen." >&2; exit 2;
}
for variable in LDSC_SCRIPT LDSC_MODULE_PATH LDSC_REF_PREFIX LDSC_WEIGHT_PREFIX \
                LDSC_RG_INPUT_DIR LDSC_RG_OUTPUT_DIR LDSC_CONDA_EXE LDSC_CONDA_ENV; do
    [[ -n "${!variable:-}" ]] || {
        printf 'ERRO: defina %s na configuracao e carregue-a com source.\n' "$variable" >&2
        exit 2
    }
done
[[ "$LDSC_RG_INPUT_DIR" != *,* ]] || {
    echo "ERRO: o diretorio de inputs nao pode conter virgula (separador de --rg)." >&2; exit 2;
}
[[ ! "$source1" -ef "$source2" ]] || {
    echo "ERRO: as duas summaries apontam para o mesmo arquivo." >&2; exit 2;
}
export PYTHONNOUSERSITE=1
export PYTHONPATH="$LDSC_MODULE_PATH"
command -v "$LDSC_CONDA_EXE" >/dev/null || { echo "ERRO: conda nao encontrado." >&2; exit 1; }
for file in "$source1" "$source2" "$LDSC_SCRIPT"; do
    [[ -r "$file" && -s "$file" ]] || { printf 'ERRO: arquivo ausente/vazio: %s\n' "$file" >&2; exit 1; }
done
prefix="$LDSC_RG_OUTPUT_DIR/${name}_rg"
mkdir -p "$LDSC_RG_OUTPUT_DIR" "$LDSC_RG_INPUT_DIR"
for file in "${prefix}.log" "${prefix}.console.log" "${prefix}.rg.finished" "${prefix}.sources.tsv"; do
    [[ ! -e "$file" ]] || { printf 'ERRO: resultado anterior existente: %s\n' "$file" >&2; exit 1; }
done
for chr in {1..22}; do
    for file in "${LDSC_REF_PREFIX}${chr}.l2.ldscore.gz" \
                "${LDSC_REF_PREFIX}${chr}.l2.M_5_50" \
                "${LDSC_WEIGHT_PREFIX}${chr}.l2.ldscore.gz"; do
        [[ -r "$file" && -s "$file" ]] || { printf 'ERRO: referencia ausente/vazia: %s\n' "$file" >&2; exit 1; }
    done
    gzip -t "${LDSC_REF_PREFIX}${chr}.l2.ldscore.gz" "${LDSC_WEIGHT_PREFIX}${chr}.l2.ldscore.gz"
done
"$LDSC_CONDA_EXE" run --no-capture-output -n "$LDSC_CONDA_ENV" python "$LDSC_SCRIPT" --help > /dev/null

# Unique input directory per pair/run prevents accidental reuse of a stale copy.
input_dir=$(mktemp -d "$LDSC_RG_INPUT_DIR/${name}.XXXXXX")
input1="$input_dir/trait1.sumstats"
input2="$input_dir/trait2.sumstats"
# Preserve these copies for reproducibility, including when LDSC fails.
gzip -dc -- "$source1" > "$input1"
gzip -dc -- "$source2" > "$input2"
[[ -s "$input1" && -s "$input2" ]] || { echo "ERRO: summary descompactada vazia." >&2; exit 1; }
printf 'trait\tsource\tanalysis_input\n1\t%s\t%s\n2\t%s\t%s\n' \
    "$source1" "$input1" "$source2" "$input2" > "${prefix}.sources.tsv"

"$LDSC_CONDA_EXE" run --no-capture-output -n "$LDSC_CONDA_ENV" \
    python "$LDSC_SCRIPT" \
    --rg "$input1,$input2" \
    --ref-ld-chr "$LDSC_REF_PREFIX" \
    --w-ld-chr "$LDSC_WEIGHT_PREFIX" \
    --out "$prefix" 2>&1 | tee "${prefix}.console.log"
[[ -s "${prefix}.log" ]] || { echo "ERRO: log de LDSC ausente." >&2; exit 1; }
awk '
/^Genetic Correlation:/ { rg=1 }
/Summary of Genetic Correlation Results/ { summary=1 }
/Analysis finished at/ { finished=1 }
/ERROR|Traceback/ { error=1 }
END { exit !(rg && summary && finished && !error) }
' "${prefix}.log" || {
    echo "ERRO: log incompleto ou com erro. Revise antes de repetir." >&2; exit 1;
}
# Completion marker is not a scientific QC verdict; review NA/out-of-bounds rg.
printf 'analysis=%s\ncompleted=%s\nsource1=%s\nsource2=%s\nref_prefix=%s\nweight_prefix=%s\n' \
    "$name" "$(date -Is)" "$source1" "$source2" "$LDSC_REF_PREFIX" "$LDSC_WEIGHT_PREFIX" > "${prefix}.rg.finished"
echo "LDSC terminou. Revisar rg, EP, p e interceptos: ${prefix}.log"
tail -n 65 "${prefix}.log"
