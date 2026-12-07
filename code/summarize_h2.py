#!/usr/bin/env python3
"""Summarize univariate LDSC logs; CONCLUIDO is not a scientific QC verdict."""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import tempfile

REGIONS = "ACR ALIC avgFA BCC CGC CGH CST EC FX FXST GCC IFO PCR PLIC PTR RLIC SCC SCR SFO SLF SS UNC".split()
NUMBER = r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?|nan|inf|-inf)"
FIELDS = ["fenotipo", "status", "SNPs_regressao", "h2", "h2_SE", "h2_Z",
          "h2_IC95_inferior", "h2_IC95_superior", "Lambda_GC", "Mean_chi2",
          "intercepto", "intercepto_SE", "ratio", "ratio_SE", "avisos", "log"]


def parse_log(region, path):
    row = dict.fromkeys(FIELDS, "NA")
    row.update(fenotipo=region, log=str(path), status="AUSENTE", avisos="")
    if not path.is_file():
        return row
    text = path.read_text(encoding="utf-8", errors="replace")
    row["status"] = "INCOMPLETO"
    if "Analysis finished at" in text and not re.search(r"ERROR|Traceback", text):
        row["status"] = "CONCLUIDO"
    row["avisos"] = " | ".join(line.strip() for line in text.splitlines()
                                if re.search(r"warning|error|traceback", line, re.I))
    patterns = {
        "SNPs_regressao": r"After merging with regression SNP LD, (\d+) SNPs remain",
        "Lambda_GC": r"^Lambda GC:\s*" + NUMBER,
        "Mean_chi2": r"^Mean Chi\^2:\s*" + NUMBER,
    }
    for field, pattern in patterns.items():
        match = re.search(pattern, text, re.M | re.I)
        if match:
            row[field] = match.group(1)
    for label, field in [("Total Observed scale h2", "h2"),
                         ("Intercept", "intercepto"), ("Ratio", "ratio")]:
        match = re.search(r"^" + label + r":\s*" + NUMBER + r"\s*\(" + NUMBER + r"\)",
                          text, re.M | re.I)
        if match:
            row[field], row[field + "_SE"] = match.groups()
    # Ratio may legitimately be NA when the mean chi-square is <= 1.
    required = ["SNPs_regressao", "h2", "h2_SE", "Lambda_GC", "Mean_chi2",
                "intercepto", "intercepto_SE"]
    valid = all(row[k] != "NA" and math.isfinite(float(row[k])) for k in required)
    if row["status"] == "CONCLUIDO" and not valid:
        row["status"] = "REVISAR_METRICAS"
    if valid and float(row["h2_SE"]) > 0:
        h2, se = float(row["h2"]), float(row["h2_SE"])
        row.update(h2_Z=f"{h2 / se:.4f}", h2_IC95_inferior=f"{h2 - 1.96 * se:.6f}",
                   h2_IC95_superior=f"{h2 + 1.96 * se:.6f}")
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", help="Legacy option: project containing LDSC/h2")
    parser.add_argument("--h2-dir", help="Directory containing the h2 logs")
    args = parser.parse_args()
    if args.h2_dir:
        directory = Path(args.h2_dir)
    elif args.project:
        directory = Path(args.project) / "LDSC" / "h2"
    elif os.environ.get("LDSC_H2_OUTPUT_DIR"):
        directory = Path(os.environ["LDSC_H2_OUTPUT_DIR"])
    else:
        parser.error("Set LDSC_H2_OUTPUT_DIR in the configuration or pass --h2-dir.")
    directory.mkdir(parents=True, exist_ok=True)
    rows = [parse_log(r, directory / f"whitematter_{r}_ZHAO2021_h2.log") for r in REGIONS]
    output = directory / "h2_summary.tsv"
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=directory,
                                     prefix=".h2_summary_", delete=False) as handle:
        temporary = Path(handle.name)
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, output)
    print(f"Tabela: {output}")
    print("fenotipo\tstatus\th2\th2_SE\tintercepto\tratio")
    for row in rows:
        print("\t".join(row[k] for k in ["fenotipo", "status", "h2", "h2_SE", "intercepto", "ratio"]))
    print("CONCLUIDO indica execucao completa; a interpretacao cientifica exige revisar as metricas.")
    return 0 if all(row["status"] == "CONCLUIDO" for row in rows) else 1


if __name__ == "__main__":
    raise SystemExit(main())
