#!/usr/bin/env bash
# Prepare and munge one Zhao FA phenotype. Requires the existing ldsc39 environment.
set -euo pipefail

region="${1:-}"
case "$region" in
    ACR|ALIC|avgFA|BCC|CGC|CGH|CST|EC|FX|FXST|GCC|IFO|PCR|PLIC|PTR|RLIC|SCC|SCR|SFO|SLF|SS|UNC) ;;
    *) echo "Uso: bash run_one_munge.sh REGIAO (ex.: ALIC ou avgFA)" >&2; exit 2 ;;
esac
[[ $# -eq 1 ]] || { echo "Informe somente uma regiao." >&2; exit 2; }

project="${WM_ADHD_PROJECT:-/opt/ProDAH/meatavares/WM_ADHD}"
qc_dir="${WM_ADHD_QC_DIR:-/opt/ProDAH/summaries/QC/whitematter_ZHAO2021}"
ldsc_dir="${WM_ADHD_LDSC_DIR:-/opt/ProDAH/PsychGenLab/ldsc}"
sumstats_dir="${WM_ADHD_SUMSTATS_DIR:-/opt/ProDAH/summaries/LDSC}"
work="$project/LDSC"
name="whitematter_${region}_ZHAO2021"
source_file="$qc_dir/$name.csv"
input="$work/inputs/$name.tsv"
prefix="$work/munge/$name"
final_sumstats="$sumstats_dir/$name.sumstats.gz"
donefile="${prefix}.munge.ok"

export PYTHONNOUSERSITE=1
export PYTHONPATH="$project/code/ldsc_modules:$ldsc_dir"
mkdir -p "$work/inputs" "$work/munge" "$sumstats_dir"

# Publish only a successfully generated, gzip-validated summary.
publish_sumstats() {
    gzip -t "${prefix}.sumstats.gz"
    mv -n -- "${prefix}.sumstats.gz" "$final_sumstats"
    [[ ! -e "${prefix}.sumstats.gz" ]] || {
        echo "ERRO: destino ja existe; resultado local preservado: $final_sumstats" >&2
        exit 1
    }
    gzip -t "$final_sumstats"
}

# Only this script's validated success marker permits skipping a phenotype.
if [[ -f "$donefile" ]]; then
    # Migrate successes produced by the earlier version without rerunning munge.
    if [[ ! -e "$final_sumstats" && -s "${prefix}.sumstats.gz" && -s "${prefix}.log" ]]; then
        publish_sumstats
    fi
    [[ -s "$final_sumstats" && -s "${prefix}.log" ]] || {
        echo "ERRO: marcador de sucesso sem resultados completos: $region" >&2; exit 1;
    }
    gzip -t "$final_sumstats"
    echo "SKIP: $region ja foi concluido por este script."
    exit 0
fi

for file in "$source_file" "$ldsc_dir/munge_sumstats.py" "$ldsc_dir/w_hm3.snplist"; do
    [[ -r "$file" ]] || { echo "ERRO: arquivo sem acesso: $file" >&2; exit 1; }
done

# Preserve earlier runs. A failed run needs inspection before retrying.
for file in "$final_sumstats" "${prefix}.log" "${prefix}.sumstats.gz" "${prefix}.console.log"; do
    [[ ! -e "$file" ]] || {
        echo "ERRO: resultado anterior sem marcador de sucesso: $file" >&2
        echo "Inspecione e arquive essa tentativa antes de repetir." >&2
        exit 1
    }
done

temporary=$(mktemp "$work/inputs/.${name}.XXXXXX")
trap 'if [[ -n "${temporary:-}" ]]; then rm -f -- "$temporary"; fi' EXIT

# Preserve original number strings and the per-SNP N. INFO is unavailable.
awk -F',' '
BEGIN { OFS="\t" }
{ sub(/\r$/, "") }
NR == 1 {
    if ($0 != "SNP,CHR,BP,A1,A2,BETA,SE,P,EAF,MAF,N,INFO") {
        print "ERRO: cabecalho inesperado." > "/dev/stderr"
        bad=1; exit 1
    }
}
NF != 12 {
    print "ERRO: numero de colunas inesperado na linha " NR > "/dev/stderr"
    bad=1; exit 1
}
{ print $1, $4, $5, $11, $6, $8 }
END {
    if (!bad && NR < 2) {
        print "ERRO: entrada vazia ou sem variantes." > "/dev/stderr"
        exit 1
    }
}
' "$source_file" > "$temporary"
mv -- "$temporary" "$input"
temporary=""

conda run --no-capture-output -n ldsc39 \
    python "$ldsc_dir/munge_sumstats.py" \
    --sumstats "$input" \
    --snp SNP --a1 A1 --a2 A2 --N-col N --p P \
    --signed-sumstats BETA,0 \
    --merge-alleles "$ldsc_dir/w_hm3.snplist" \
    --chunksize 500000 \
    --out "$prefix" 2>&1 | tee "${prefix}.console.log"

[[ -s "${prefix}.sumstats.gz" && -s "${prefix}.log" ]] || {
    echo "ERRO: munge terminou sem produzir os resultados esperados." >&2; exit 1;
}
publish_sumstats
printf 'region=%s\ncompleted=%s\ninput=%s\noutput=%s\n' \
    "$region" "$(date -Is)" "$source_file" "$final_sumstats" > "$donefile"
echo "OK: $region concluido: $final_sumstats"
