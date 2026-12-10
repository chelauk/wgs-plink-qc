#!/usr/bin/env python3
import csv,html
from pathlib import Path
from collections import defaultdict,Counter

def rows(p):
    with open(p) as f:
        h=f.readline().split(); h=[x.lstrip('#') for x in h]
        for line in f:
            if line.strip(): yield dict(zip(h,line.split()))
def key(r): return tuple(r.get(x,'') for x in ('FID','IID','SID'))
def write(p,h,rs):
    with open(p,'w') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(h);w.writerows(rs)
miss=defaultdict(Counter); counts=defaultdict(Counter); seen=None; cols=None
for c in range(1,23):
    q=Path(f'chr{c}.qc'); rr=list(rows(q/'missing.smiss')); ids={key(r) for r in rr}
    if seen is None: seen=ids
    if ids!=seen: raise ValueError('Selected samples differ by chromosome')
    for r in rr:
        for x in ('MISSING_CT','OBS_CT'): miss[key(r)][x]+=int(r[x])
    for r in rows(q/'sample.scount'):
        cc=[x for x in r if x.endswith('_CT')]
        if cols is None: cols=cc
        if cc!=cols: raise ValueError('Sample count schema changed')
        for x in cc: counts[key(r)][x]+=int(r[x])
write('sample_missingness.tsv',['FID','IID','SID','MISSING_CT','OBS_CT','F_MISS'],[(*k,v['MISSING_CT'],v['OBS_CT'],v['MISSING_CT']/v['OBS_CT'] if v['OBS_CT'] else 'NA') for k,v in sorted(miss.items())])
write('sample_counts.tsv',['FID','IID','SID',*cols],[(*k,*(v[x] for x in cols)) for k,v in sorted(counts.items())])
kin=Counter()
for r in rows('king.kin0'):
    v=float(r['KINSHIP']); kin['all_pairs']+=1
    for name,t in [('repeat_candidates',.354),('first_or_closer',.177),('second_or_closer',.0884)]: kin[name]+=v>=t
summary=[('selected_samples',len(miss)),('panel_markers',sum(1 for _ in open('ld.prune.in'))),*kin.items()]
write('summary.tsv',['metric','value'],summary)
Path('report.html').write_text('<!doctype html><meta charset="utf-8"><title>Capello QC</title><h1>Capello genotype QC</h1><p>Restricted research output. Candidate relationships are not confirmed identities. Counts are cumulative across kinship thresholds.</p><table border="1">'+''.join(f'<tr><th>{html.escape(str(k))}</th><td>{v}</td></tr>' for k,v in summary)+'</table><p>Per-sample tables and raw PLINK outputs are supplied separately. Sample count columns involving cohort-defined singletons are not directly comparable across sample sizes.</p>')
