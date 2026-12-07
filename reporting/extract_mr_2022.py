from pathlib import Path
import csv, io, re, json, math

import argparse
p = argparse.ArgumentParser(description='Extract manuscript ADHD2022 MR outputs; does not rerun MR.')
p.add_argument('--results-dir', type=Path, required=True)
p.add_argument('--output-dir', type=Path, required=True)
args = p.parse_args()
BASE = args.results_dir
if not BASE.is_dir(): p.error('Results directory does not exist')
if args.output_dir.exists(): p.error('Output directory already exists')
OUT = args.output_dir
TRAITS = ['avgFA','ACR','ALIC','BCC','CGC','CGH','CST','EC','FX','FXST','GCC','IFO','PCR','PLIC','PTR','RLIC','SCC','SCR','SFO','SLF','SS','UNC']
METHODS = ['IVW','MR-Egger','Weighted median','MR-RAPS','MR-CONMIX']
MAP = {'Inverse variance weighted':'IVW','MR Egger':'MR-Egger','Weighted median':'Weighted median'}

def slots(path):
    text = path.read_text(encoding='utf-8-sig')
    return {m.group(1):m.group(2).strip() for m in re.finditer(r'^\$([^\r\n]+)\r?\n(.*?)(?=^\$|\Z)', text, re.M|re.S)}

def numbers(value):
    value = re.sub(r'\[\d+\]', '', value)
    return [float(v) for v in value.split() if re.fullmatch(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?',v)]

def scalar(s, key):
    vals = numbers(s[key])
    assert len(vals)==1, (key,vals)
    return vals[0]

data = {}
for direction, folder in [('forward','WM Exposures ADHD2022 Outcome'),('reverse','ADHD2022 Exposure WM Outcome')]:
    records = []
    for trait in TRAITS:
        d = BASE / folder / (f'{trait}_ADHD2022' if direction=='forward' else f'ADHD2022_{trait}')
        if not d.is_dir() and not (direction=='reverse' and trait=='CST'):
            raise FileNotFoundError(f'Missing expected result directory: {d}')
        found = {}
        for p in d.glob('res*.csv'):
            text = p.read_text(encoding='utf-8-sig')
            delim = ';' if ';' in text.splitlines()[0] else ','
            for row in csv.DictReader(io.StringIO(text), delimiter=delim):
                if row.get('method') not in MAP: continue
                meth = MAP[row['method']]
                assert meth not in found, (d,meth)
                b, se, pv = [float(row[k]) for k in ['b','se','pval']]
                n = int(row['nsnp'])
                assert all(math.isfinite(x) for x in [b,se,pv]), (d,row)
                z = 1.959963984540054
                found[meth] = dict(trait=trait,method=meth,n=n,b=b,se=se,lo=None if meth=='MR-Egger' else b-z*se,hi=None if meth=='MR-Egger' else b+z*se,p=pv,source=p.as_posix(),ci='t distribution, n-2 df' if meth=='MR-Egger' else 'normal approximation')
        for glob, meth in [('mr_raps*.txt','MR-RAPS'),('mr_conmix*.txt','MR-CONMIX')]:
            paths=list(d.glob(glob))
            assert len(paths)<=1, (d,paths)
            if not paths: continue
            p=paths[0]; s=slots(p)
            if meth=='MR-RAPS':
                b,se,pv=scalar(s,'beta.hat'),scalar(s,'beta.se'),scalar(s,'beta.p.value')
                n=len(numbers(s['std.resid']))
                loo=len(numbers(s.get('beta.hat.loo','')))
                assert n>0 and (loo==0 or n==loo), (p,n,loo)
                rec=dict(n=n,b=b,se=se,lo=b-1.959963984540054*se,hi=b+1.959963984540054*se,p=pv,ci='normal approximation',n_source='number of residuals in MR-RAPS output')
            else:
                lows, highs = numbers(s['CILower']), numbers(s['CIUpper'])
                assert len(lows)==len(highs) and len(lows)>0, p
                rec=dict(n=int(scalar(s,'SNPs')),b=scalar(s,'Estimate'),se=None,lo=lows[0],hi=highs[0],intervals=list(zip(lows,highs)),p=scalar(s,'Pvalue'),ci='reported MR-CONMIX confidence set',valid_n=len(numbers(s['Valid'])))
            found[meth]=dict(trait=trait,method=meth,source=p.as_posix(),**rec)
        for meth in METHODS:
            rec=found.get(meth,dict(trait=trait,method=meth,n=None,b=None,se=None,lo=None,hi=None,p=None,source=None,ci=None))
            if rec['p'] is not None:
                assert 0<=rec['p']<=1 and (rec['se'] is None or rec['se']>=0)
                if rec['lo'] is not None:
                    assert any(lo<=rec['b']<=hi for lo,hi in rec.get('intervals',[(rec['lo'],rec['hi'])])),rec
            records.append(rec)
    data[direction]=records
OUT.mkdir(parents=True,exist_ok=True)
(OUT/'data.json').write_text(json.dumps(data,indent=2,allow_nan=False),encoding='utf-8')
print(json.dumps({k:{'available':sum(r['p'] is not None for r in rows),'missing':[(r['trait'],r['method']) for r in rows if r['p'] is None],'significant_22':[{key:r[key] for key in ['trait','method','n','b','p']} for r in rows if r['p'] is not None and r['p']*22<.05],'n_ranges':{m:sorted(set(r['n'] for r in rows if r['method']==m and r['n'] is not None)) for m in METHODS}} for k,rows in data.items()},indent=2))

# Reporting additions: fixed test families, complete missing rows and confidence sets.
columns = ['direction','trait','method','n','b','se','lo','hi','p',
           'p_bonferroni_22','p_bonferroni_220','confidence_set','ci','source']
with (OUT/'mr_all2022_intermediate.csv').open('w',encoding='utf-8',newline='') as f:
    writer = csv.DictWriter(f,fieldnames=columns)
    writer.writeheader()
    for direction, records in data.items():
        for rec in records:
            out = {key:rec.get(key) for key in columns}
            out['direction'] = direction
            if rec['p'] is not None:
                out['p_bonferroni_22'] = min(1,rec['p']*22)
                out['p_bonferroni_220'] = min(1,rec['p']*220)
            if rec.get('intervals'):
                out['confidence_set'] = ' U '.join(f'[{lo}, {hi}]' for lo,hi in rec['intervals'])
            writer.writerow(out)
import hashlib
sources = sorted({r['source'] for rows in data.values() for r in rows if r['source']})
with (OUT/'source_checksums.tsv').open('w',encoding='utf-8',newline='') as f:
    writer=csv.writer(f,delimiter='\t'); writer.writerow(['source','sha256'])
    for name in sources: writer.writerow([name,hashlib.sha256(Path(name).read_bytes()).hexdigest()])
