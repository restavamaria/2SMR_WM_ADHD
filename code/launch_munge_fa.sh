#!/usr/bin/env bash
# Sequential launcher: 21 remaining FA phenotypes; ACR was already munged.
set -euo pipefail

project="${WM_ADHD_PROJECT:-/opt/ProDAH/meatavares/WM_ADHD}"
runner="$project/code/run_one_munge.sh"
[[ -r "$runner" ]] || { echo "ERRO: script nao encontrado: $runner" >&2; exit 1; }
command -v conda >/dev/null || { echo "ERRO: conda nao encontrado." >&2; exit 1; }

mkdir -p "$project/LDSC/logs"
batch_log=$(mktemp "$project/LDSC/logs/launch_munge_$(date +%Y%m%d_%H%M%S).XXXXXX.log")
exec > >(tee -a "$batch_log") 2>&1

regions=(ALIC avgFA BCC CGC CGH CST EC FX FXST GCC IFO PCR PLIC PTR RLIC SCC SCR SFO SLF SS UNC)
echo "ACR ja concluido: excluido deste lote."
printf 'Log do lote: %s\n' "$batch_log"

for i in "${!regions[@]}"; do
    region="${regions[$i]}"
    printf '\n[%d/%d] %s\n' "$((i + 1))" "${#regions[@]}" "$region"
    if bash "$runner" "$region"; then
        printf 'Concluido ou previamente validado: %s\n' "$region"
    else
        printf 'LOTE INTERROMPIDO: falha em %s. Consulte os logs.\n' "$region" >&2
        exit 1
    fi
done

echo "Lote concluido: os 21 fenotipos restantes foram processados ou previamente validados."
