#!/usr/bin/env python3
import gzip,sys
from itertools import zip_longest
from pathlib import Path
vcf,prefix,chrom,n=sys.argv[1:]; n=int(n)
with open(prefix+'.psam') as f:
    h=f.readline().split(); i=[x.lstrip('#') for x in h].index('IID')
    ids=[r.split()[i] for r in f if r.strip()]
with gzip.open(vcf,'rt') as v, open(prefix+'.pvar') as p:
    for line in v:
        if line.startswith('#CHROM\t'):
            samples=line.rstrip('\r\n').split('\t')[9:]; break
    else: raise ValueError('Missing VCF header')
    if len(samples)!=n or len(set(samples))!=n or samples!=ids: raise ValueError('Sample count/order mismatch')
    def sites(stream):
        for line in stream:
            if line.startswith('#'): continue
            c,pos,vid,ref,alt,*_=line.split('\t',5)
            if c.removeprefix('chr')!=chrom: raise ValueError('Unexpected chromosome')
            yield (chrom,int(pos),ref,alt.rstrip('\r\n'))
    count=0
    for a,b in zip_longest(sites(v),sites(p)):
        if a!=b: raise ValueError(f'Site/allele mismatch at record {count+1}')
        count+=1
    if not count: raise ValueError('No variant records')
print('chromosome\tsamples\tmatched_records\tstatus')
print(f'{chrom}\t{n}\t{count}\tPASS')
