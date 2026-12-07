#!/usr/bin/env bash
# Generic univariate LDSC; load the external configuration before running.
# Observed-scale h2, N from the summary, freely estimated intercept.
set -euo pipefail

[[ $# -eq 2 ]] || {
    echo "Uso: bash run_one_h2.sh NOME_ANALISE arquivo.sumstats.gz" >&2; exit 2;
}
name="$1"
compressed="$2"
[[ "$name" =~ ^[A-Za-z0-9][A-Za-z0-9_-]*$ ]] || {
    echo "ERRO: nome deve conter letras, numeros, sublinhado ou hifen." >&2; exit 2;
}
for variable in LDSC_SCRIPT LDSC_MODULE_PATH LDSC_REF_PREFIX LDSC_WEIGHT_PREFIX \
                LDSC_H2_INPUT_DIR LDSC_H2_OUTPUT_DIR LDSC_CONDA_EXE LDSC_CONDA_ENV; do
    [[ -n "${!variable:-}" ]] || {
        printf 'ERRO: defina %s na configuracao e carregue-a com source.\n' "$variable" >&2
        exit 2
    }
done
ref_prefix="$LDSC_REF_PREFIX"
weight_prefix="$LDSC_WEIGHT_PREFIX"
input="$LDSC_H2_INPUT_DIR/$name.sumstats"
prefix="$LDSC_H2_OUTPUT_DIR/${name}_h2"
export PYTHONNOUSERSITE=1
export PYTHONPATH="$LDSC_MODULE_PATH"
command -v "$LDSC_CONDA_EXE" >/dev/null || { echo "ERRO: conda nao encontrado." >&2; exit 1; }
[[ -r "$compressed" && -s "$compressed" && -r "$LDSC_SCRIPT" ]] || {
    printf 'ERRO: confira a summary (%s) e LDSC (%s).\n' "$compressed" "$LDSC_SCRIPT" >&2; exit 1;
}

# Prefixes must include the filename stem and final dot, not just directories.
for chr in {1..22}; do
    for file in "${ref_prefix}${chr}.l2.ldscore.gz" \
                "${ref_prefix}${chr}.l2.M_5_50" \
                "${weight_prefix}${chr}.l2.ldscore.gz"; do
        [[ -r "$file" && -s "$file" ]] || {
            echo "ERRO: referencia ausente, vazia ou sem acesso: $file" >&2; exit 1;
        }
    done
    gzip -t "${ref_prefix}${chr}.l2.ldscore.gz" "${weight_prefix}${chr}.l2.ldscore.gz"
done

mkdir -p "$LDSC_H2_INPUT_DIR" "$LDSC_H2_OUTPUT_DIR"
for file in "${prefix}.log" "${prefix}.console.log" "${prefix}.h2.finished"; do
    [[ ! -e "$file" ]] || {
        echo "ERRO: resultado anterior existente; inspecione antes de repetir: $file" >&2; exit 1;
    }
done

"$LDSC_CONDA_EXE" run --no-capture-output -n "$LDSC_CONDA_ENV" python "$LDSC_SCRIPT" --help > /dev/null

# Use an uncompressed analysis copy; the canonical munged file stays compressed.
temporary=$(mktemp "$LDSC_H2_INPUT_DIR/.${name}.XXXXXX")
trap 'if [[ -n "${temporary:-}" ]]; then rm -f -- "$temporary"; fi' EXIT
gzip -dc -- "$compressed" > "$temporary"
[[ -s "$temporary" ]] || { echo "ERRO: summary descompactada vazia." >&2; exit 1; }
mv -- "$temporary" "$input"
temporary=""

# N is read from the munged summary. No liability conversion or fixed intercept.
"$LDSC_CONDA_EXE" run --no-capture-output -n "$LDSC_CONDA_ENV" \
    python "$LDSC_SCRIPT" \
    --h2 "$input" \
    --ref-ld-chr "$ref_prefix" \
    --w-ld-chr "$weight_prefix" \
    --out "$prefix" 2>&1 | tee "${prefix}.console.log"

[[ -s "${prefix}.log" ]] || { echo "ERRO: log de LDSC ausente." >&2; exit 1; }
awk '
/Total Observed scale h2:/ { h2=1 }
/Analysis finished at/ { finished=1 }
/ERROR|Traceback/ { error=1 }
END { exit !(h2 && finished && !error) }
' "${prefix}.log" || {
    echo "ERRO: log sem resultado h2 e conclusao esperados; confira o log." >&2; exit 1;
}

printf 'analysis=%s\ncompleted=%s\nsource=%s\nref_prefix=%s\nweight_prefix=%s\n' \
    "$name" "$(date -Is)" "$compressed" "$ref_prefix" "$weight_prefix" > "${prefix}.h2.finished"
echo "LDSC terminou. Revisar estimativa, erro-padrao e intercepto: ${prefix}.log"
tail -n 35 "${prefix}.log"
