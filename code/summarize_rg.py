#!/usr/bin/env python3
"""Summarize the 22 FA-ADHD pairs; apply Benjamini-Hochberg FDR across all 22 tests."""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import tempfile

REGIONS = "ACR ALIC avgFA BCC CGC CGH CST EC FX FXST GCC IFO PCR PLIC PTR RLIC SCC SCR SFO SLF SS UNC".split()
METRICS = "rg se z p h2_obs h2_obs_se h2_int h2_int_se gcov_int gcov_int_se".split()
FIELDS = ["fenotipo", "status", "rg", "se", "IC95_inferior", "IC95_superior", "z", "p",
          "p_FDR_BH_22", "significativo_FDR_BH_005", "h2_ADHD", "h2_ADHD_SE",
          "intercepto_ADHD", "intercepto_ADHD_SE", "intercepto_gencov", "intercepto_gencov_SE",
          "avisos", "log"]


def adjust_bh(pvalues):
    """BH adjusted p-values, in input order; includes the reverse cumulative minimum."""
    pvalues = [float(p) for p in pvalues]
    if not pvalues or any(not math.isfinite(p) or not 0 <= p <= 1 for p in pvalues):
        raise ValueError("BH requires finite p-values between 0 and 1.")
    order = sorted(range(len(pvalues)), key=pvalues.__getitem__)
    adjusted = [0.0] * len(pvalues)
    running = 1.0
    for rank in range(len(order), 0, -1):
        index = order[rank - 1]
        running = min(running, pvalues[index] * len(order) / rank)
        adjusted[index] = running
    return adjusted


def apply_fdr(rows):
    """Keep the full planned family; incomplete analyses receive no adjusted values."""
    if len(rows) != len(REGIONS) or {r["fenotipo"] for r in rows} != set(REGIONS):
        raise ValueError("Expected exactly the 22 distinct FA phenotypes.")
    for row in rows:
        row["p_FDR_BH_22"] = "NA"
        row["significativo_FDR_BH_005"] = "NA"
    complete = all(r["status"] == "CONCLUIDO" for r in rows)
    if complete:
        for row, adjusted in zip(rows, adjust_bh([r["p"] for r in rows])):
            row["p_FDR_BH_22"] = f"{adjusted:.10g}"
            row["significativo_FDR_BH_005"] = "SIM" if adjusted < 0.05 else "NAO"
    return complete


def parse_log(region, path):
    row = dict.fromkeys(FIELDS, "NA")
    row.update(fenotipo=region, status="AUSENTE", avisos="", log=str(path))
    if not path.is_file():
        return row
    text = path.read_text(encoding="utf-8", errors="replace")
    row["status"] = "INCOMPLETO"
    row["avisos"] = " | ".join(line.strip() for line in text.splitlines()
                                if re.search(r"warning|error|traceback", line, re.I))
    if "Analysis finished at" not in text or re.search(r"ERROR|Traceback", text):
        return row
    row["status"] = "REVISAR_METRICAS"
    # Rightmost numeric columns are independent of spaces in the input paths.
    table = text.rsplit("Summary of Genetic Correlation Results", 1)
    if len(table) != 2:
        return row
    lines = [line.strip() for line in table[1].splitlines() if line.strip()]
    headers = [i for i, line in enumerate(lines) if line.split() == ["p1", "p2"] + METRICS]
    if len(headers) != 1 or headers[0] + 1 >= len(lines):
        return row
    tokens = lines[headers[0] + 1].split()
    if len(tokens) < 12:
        return row
    try:
        values = dict(zip(METRICS, map(float, tokens[-10:])))
    except ValueError:
        return row
    mapping = dict(zip(METRICS, ["rg", "se", "z", "p", "h2_ADHD", "h2_ADHD_SE",
                                "intercepto_ADHD", "intercepto_ADHD_SE",
                                "intercepto_gencov", "intercepto_gencov_SE"]))
    for key, value in values.items():
        if math.isfinite(value):
            row[mapping[key]] = f"{value:.10g}"
    if not all(math.isfinite(v) for v in values.values()):
        return row
    if values["se"] <= 0 or not 0 <= values["p"] <= 1 or values["h2_obs"] <= 0:
        return row
    row["IC95_inferior"] = f"{values['rg'] - 1.96 * values['se']:.6f}"
    row["IC95_superior"] = f"{values['rg'] + 1.96 * values['se']:.6f}"
    if abs(values["rg"]) > 1:
        row["avisos"] = (row["avisos"] + " | rg fora de [-1,1]; revisar").strip(" |")
        return row
    row["status"] = "CONCLUIDO"
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rg-dir", default=os.environ.get("LDSC_RG_OUTPUT_DIR"))
    args = parser.parse_args()
    if not args.rg_dir:
        parser.error("Set LDSC_RG_OUTPUT_DIR or pass --rg-dir.")
    directory = Path(args.rg_dir)
    if not directory.is_dir():
        parser.error(f"Directory not found: {directory}")
    rows = [parse_log(r, directory / f"{r}_ADHD_rg.log") for r in REGIONS]
    complete = apply_fdr(rows)
    output = directory / "rg_FA_ADHD_summary.tsv"
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=directory,
                                     prefix=".rg_summary_", delete=False) as handle:
        temporary = Path(handle.name)
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, output)
    print(f"Tabela: {output}")
    columns = ["fenotipo", "status", "rg", "se", "p", "p_FDR_BH_22"]
    print("\t".join(columns))
    for row in rows:
        print("\t".join(row[key] for key in columns))
    print("CONCLUIDO indica execucao e metricas disponiveis; nao substitui a revisao cientifica.")
    print("Correcao: FDR Benjamini-Hochberg, 22 testes, limiar p ajustado < 0.05.")
    if not complete:
        print("Revisar pares ausentes/incompletos/invalidos. Correcao multipla ainda nao calculada.")
    return 0 if complete else 1


if __name__ == "__main__":
    raise SystemExit(main())
