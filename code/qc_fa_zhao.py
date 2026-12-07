#!/usr/bin/env python3
"""Batch FA QC for Zhao files, adapted from POP QC. Python 3, standard library only.

Input: original CHR SNP POS A1 A2 N AF1 BETA SE P columns (optional Z).
Output: comma-separated SNP CHR BP A1 A2 BETA SE P EAF MAF N INFO.
INFO is unavailable in these inputs: written as NA, never filtered or fabricated.
Raw files are never edited. Existing outputs cause a preflight error.
Global FA requires an explicit file via --avgfa; corrected reformatted input
with N (not mislabeled INFO) is accepted, with its prior processing flagged.
"""
import argparse
from collections import Counter
import csv
from decimal import Decimal, InvalidOperation
import json
import math
from pathlib import Path
import re
import sys

TRACTS = 'ACR ALIC BCC CGC CGH CST EC FX FXST GCC IFO PCR PLIC PTR RLIC SCC SCR SFO SLF SS UNC'.split()
REQUIRED = 'CHR SNP POS A1 A2 N AF1 BETA SE P'.split()
HEADER = 'SNP CHR BP A1 A2 BETA SE P EAF MAF N INFO'.split()
REFORMATTED = 'SNP CHR BP A1 A2 BETA SE P EAF MAF N'.split()
STAGES = ['input', 'numeric_valid', 'single_base_alleles', 'autosomal',
          'valid_rsid', 'unique_rsid', 'nonpalindromic', 'maf_ge_0_01']


def rows(handle):
    first = handle.readline()
    if not first:
        raise ValueError('Empty input')
    handle.seek(0)
    if ',' in first:
        yield from csv.reader(handle, strict=True)
    else:
        for line in handle:
            yield line.split()


def read_header(reader, path):
    header = [v.strip().lstrip('\ufeff') for v in next(reader)]
    if len(header) == len(set(header)) and set(header) == set(REFORMATTED):
        return header
    if len(header) != len(set(header)) or not set(REQUIRED).issubset(header):
        raise ValueError('{}: expected original Zhao columns; got {}'.format(path, header))
    if set(header) - set(REQUIRED + ['Z']):
        raise ValueError('{}: unexpected extra columns; inspect before QC'.format(path))
    return header


def positive_p(value):
    try:
        p = float(value)
        if 0 < p <= 1:
            return True
        # Preserve positive P values too small for float; never replace with zero.
        if p == 0:
            return Decimal(value) > 0
    except (ValueError, InvalidOperation):
        pass
    return False


def process(source, target, logpath):
    counts = Counter({stage: 0 for stage in STAGES})
    seen = set()
    nmin, nmax = None, None
    temporary = target.with_suffix(target.suffix + '.partial')
    try:
        with source.open('r', encoding='utf-8-sig', newline='') as src, temporary.open('x', encoding='utf-8', newline='') as dst:
            reader = rows(src)
            header = read_header(reader, source)
            writer = csv.writer(dst, lineterminator='\n')
            writer.writerow(HEADER)
            for line, values in enumerate(reader, 2):
                if len(values) != len(header):
                    raise ValueError('{} line {}: wrong number of fields'.format(source, line))
                counts['input'] += 1
                d = dict(zip(header, (x.strip() for x in values)))
                if 'POS' not in d:
                    d['POS'], d['AF1'] = d['BP'], d['EAF']
                try:
                    chrom = int(d['CHR'])
                    bp = int(d['POS'])
                    n = int(d['N'])
                    eaf = float(d['AF1'])
                    beta, se = float(d['BETA']), float(d['SE'])
                    valid = (bp > 0 and n > 0 and 0 <= eaf <= 1 and
                             math.isfinite(beta) and math.isfinite(se) and
                             se > 0 and positive_p(d['P']))
                except (ValueError, OverflowError):
                    valid = False
                if not valid:
                    continue
                counts['numeric_valid'] += 1
                a1, a2 = d['A1'].upper(), d['A2'].upper()
                if a1 not in {'A', 'C', 'G', 'T'} or a2 not in {'A', 'C', 'G', 'T'} or a1 == a2:
                    continue
                counts['single_base_alleles'] += 1
                if not 1 <= chrom <= 22:
                    continue
                counts['autosomal'] += 1
                snp = d['SNP']
                if not re.fullmatch(r'rs[0-9]+', snp):
                    continue
                counts['valid_rsid'] += 1
                if snp in seen:
                    continue
                seen.add(snp)  # POP policy: keep first occurrence at this stage.
                counts['unique_rsid'] += 1
                if a1 + a2 in {'AT', 'TA', 'CG', 'GC'}:
                    continue
                counts['nonpalindromic'] += 1
                maf = min(eaf, 1 - eaf)
                if maf < 0.01:
                    continue
                counts['maf_ge_0_01'] += 1
                writer.writerow([snp, chrom, bp, a1, a2, d['BETA'], d['SE'],
                                 d['P'], d['AF1'], format(maf, '.12g'), n, 'NA'])
                nmin = n if nmin is None else min(nmin, n)
                nmax = n if nmax is None else max(nmax, n)
        if counts['maf_ge_0_01'] == 0:
            raise ValueError('{}: no variants passed; partial output retained for inspection'.format(source))
        report = {'source': str(source.resolve()), 'output': str(target.resolve()),
                  'retained_after_stage': dict(counts), 'retained_N_min': nmin,
                  'retained_N_max': nmax, 'INFO_filter': 'SKIPPED: absent in source',
                  'INFO_output': 'NA', 'duplicate_policy': 'first occurrence after valid rsID filter',
                  'input_format': 'previously reformatted; earlier filtering unknown' if 'BP' in header else 'Zhao columns',
                  'checksum_verification': 'not performed; verify original archive against publisher separately'}
        report['removed_at_stage'] = {stage: counts[STAGES[i-1]] - counts[stage]
                                      for i, stage in enumerate(STAGES) if i}
        with logpath.open('x', encoding='utf-8') as handle:
            json.dump(report, handle, indent=2)
            handle.write('\n')
        temporary.rename(target)
        print('{}: {:,} -> {:,} variants; INFO unavailable'.format(source.name, counts['input'], counts['maf_ge_0_01']), flush=True)
    except Exception:
        print('FAILED: {}. Inspect any .partial output and log before retrying.'.format(source), file=sys.stderr)
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw', type=Path, default=Path('/opt/ProDAH/summaries/Raw'))
    parser.add_argument('--out', type=Path, default=Path('/opt/ProDAH/summaries/QC'))
    parser.add_argument('--avgfa', type=Path, help='Global FA: original columns, or reformatted with corrected N header')
    args = parser.parse_args()
    if args.raw.resolve() == args.out.resolve():
        parser.error('Raw and output directories must differ')
    jobs = []
    for tract in TRACTS:
        stem = 'whitematter_{}_ZHAO2021'.format(tract)
        candidates = [args.raw / (stem + ext) for ext in ('', '.csv', '.txt')]
        candidates = [p for p in candidates if p.is_file()]
        if len(candidates) != 1:
            parser.error('{}: expected exactly one input, found {}'.format(tract, candidates))
        jobs.append((stem, candidates[0]))
    if args.avgfa:
        jobs.append(('whitematter_avgFA_ZHAO2021', args.avgfa))
    # Validate every input and output name before writing any results.
    for stem, source in jobs:
        with source.open('r', encoding='utf-8-sig', newline='') as handle:
            read_header(rows(handle), source)
        for suffix in ('.csv', '.csv.partial', '.qc.json'):
            if (args.out / (stem + suffix)).exists():
                parser.error('Output already exists: {}'.format(args.out / (stem + suffix)))
    args.out.mkdir(parents=True, exist_ok=True)
    if not args.avgfa:
        print('avgFA DEFERRED: supply an original or header-corrected file with --avgfa.', flush=True)
    print('Processing {} phenotypes sequentially. INFO filtering is unavailable.'.format(len(jobs)), flush=True)
    for stem, source in jobs:
        process(source, args.out / (stem + '.csv'), args.out / (stem + '.qc.json'))


if __name__ == '__main__':
    main()
