#!/usr/bin/env python3
import sys,csv
from pathlib import Path
expected=int(sys.argv[1]); baseline=None
w=csv.writer(sys.stdout,delimiter='\t'); w.writerow(['chromosome','samples','records','biallelic_acgt_snps','multiallelic_records'])
for c in range(1,23):
    with open(f'chr{c}.psam') as f:
        h=f.readline().split(); h=[x.lstrip('#') for x in h]; keys=[h.index(x) for x in ('FID','IID','SID') if x in h]; assert 'IID' in h
        ids=[tuple(r[i] for i in keys) for line in f if (r:=line.split())]
    if len(ids)!=expected or len(set(ids))!=len(ids): raise ValueError(f'chr{c}: unexpected or duplicate sample IDs')
    if baseline is None: baseline=(keys,ids)
    if baseline!=(keys,ids): raise ValueError(f'chr{c}: inconsistent sample header/order')
    n=snp=multi=0
    with open(f'chr{c}.pvar') as f:
        for line in f:
            if line.startswith('#'): continue
            chrom,pos,vid,ref,alt,*_=line.split()
            if chrom.removeprefix('chr')!=str(c): raise ValueError(f'Unexpected chromosome in chr{c}')
            n+=1; multi+=',' in alt; snp+=ref in ('A','C','G','T') and alt in ('A','C','G','T')
    w.writerow([c,len(ids),n,snp,multi])

# Explicit header required to prevent accidental FID/IID interpretation.
if sys.argv[3] != 'D0':
    with open(sys.argv[2]) as f:
        h=f.readline().split()
        if h not in (['#IID'],['#FID','IID'],['#FID','IID','SID']): raise ValueError('Keep file requires explicit #IID or #FID IID [SID] header')
        h=[x.lstrip('#') for x in h]; keys0=baseline[0]
        with open('chr1.psam') as g: source_header=[x.lstrip('#') for x in g.readline().split()]
        fields=[x for x in ('FID','IID','SID') if x in source_header]
        if any(x not in fields for x in h): raise ValueError('Keep header not present in PSAM')
        eligible=[tuple(k[fields.index(x)] for x in h) for k in baseline[1]]
        requested=[tuple(line.split()) for line in f if line.strip()]
        if not requested or len(set(requested))!=len(requested): raise ValueError('Empty or duplicate keep list')
        ec=__import__('collections').Counter(eligible)
        if any(ec[k]!=1 for k in requested): raise ValueError('Unknown or ambiguous keep ID')
