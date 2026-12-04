# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=2,<3", "pysam==0.24.1", "google-crc32c==1.8.0", "isal==1.9.1", "numba==0.68.1"]
# ///
"""Build the Workbench per-allele introgression table and called-genotype AFS."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
import csv
import fcntl
import gzip
import json
import os
from pathlib import Path
import shutil

import numpy as np
from aou_hmmix.analysis.phase13_common import ccre_features, gene_features
from aou_hmmix.introgression import supported_introgressed_segment
from sv_autosomes import AUTOSOMES
from build_unified_sv_panel import info_dict, profile, write_tsv
from introgressed_sv_burden import (STRIDE, carrier_slots, merge_intervals, read_cohort, sample_header,
                                    sv_lines, tract_arrays, tract_candidates)
from introgressed_sv_segments import GROUP, hash_value
from median_sv_per_person import genotype_counts
from phase_singletons import digest, identity, json_write

POPS = ('eas','sas','amr','eur','mid','afr','oth')
SCOPES = ('all', *POPS)
SOURCES = ('nea','den','shared')
LOC = ['chrom','start','end','svtype','bp']
ANNO = ['gene','exon','intron','ccre']
WIDE = [*LOC, *ANNO, *(f'{k}_{p}' for p in SCOPES for k in ('sv_count','introgression_count','freq')),
        'sv_samples_all', *(f'sv_{s}_count_all' for s in SOURCES), *(f'{s}_count_all' for s in SOURCES),
        *(f'{k}_{p}' for p in POPS for k in ('sv_samples','nea_count','den_count','shared_count')),
        'nea_frac','den_frac','shared_frac','spec_pop','max_loc_frac','afr_excess','pops_above_floor',
        'n_pops_above_floor','informative','is_best_allele_at_locus','n_alleles_at_locus',
        'nearest_gene','nearest_dist_bp','panel_key']
AF_SCOPES = ('full_panel', *SCOPES)
AF_FIELDS = ['panel_key','vcf_id','original_class', *LOC,
             *(f'{k}_{p}' for p in AF_SCOPES for k in ('ac','an','af'))]
BINS = ('AN=0','0','(0,0.001)','[0.001,0.01)','[0.01,0.05)','[0.05,0.5)','[0.5,1)','1')
TABLES = ('sv_introgression','sv_allele_frequencies')
VERSION = 1


def ratio(n, d):
    return n/d if d else 'NA'


def afbin(ac, an):
    if not an:
        return BINS[0]
    if not ac:
        return BINS[1]
    for i, upper in enumerate((.001,.01,.05,.5,1),2):
        if ac/an < upper:
            return BINS[i]
    return BINS[-1]


def frequencies(fmt, tail, n, order, pops):
    copies, calls = genotype_counts(fmt, tail, n)
    ac = np.bincount(pops, weights=copies[order], minlength=len(POPS)).astype('i8')
    an = np.bincount(pops, weights=calls[order], minlength=len(POPS)).astype('i8')
    pairs = [(copies.sum(),calls.sum()), (ac.sum(),an.sum()), *zip(ac,an)]
    row, bins = {}, {}
    for p, (x,y) in zip(AF_SCOPES,pairs):
        row.update({f'ac_{p}':int(x), f'an_{p}':int(y), f'af_{p}':ratio(int(x),int(y))})
        bins[p] = afbin(int(x),int(y))
    return row, bins


class TractIndex:
    """Query a genomic interval across every haplotype; packed inputs are unioned within hap."""
    def __init__(self, packed):
        a,b = packed
        order = np.argsort(a%STRIDE)
        self.start = a[order]%STRIDE
        self.end = b[order]%STRIDE
        self.hap = a[order]//STRIDE
        self.maxend = np.maximum.accumulate(self.end)

    def query(self, a, b):
        lo = self.maxend.searchsorted(a, 'right')
        hi = self.start.searchsorted(b, 'left')
        h = self.hap[lo:hi]
        starts, ends = self.start[lo:hi], self.end[lo:hi]
        return h[(starts<=a) & (ends>=b)], np.unique(h[ends>a])


def donor_indexes(paths, chrom, matched, population, threshold, pooled):
    by_name = {s:i for i,s in enumerate(matched)}
    intervals = {s:([],[]) for s in SOURCES}
    for path in paths:
        with gzip.open(path,'rt') as handle:
            for r in csv.DictReader(handle,delimiter='\t'):
                if r['sample_id'] not in by_name or not supported_introgressed_segment(r,threshold):
                    continue
                i = by_name[r['sample_id']]
                if (r['chrom']!=chrom or r['haplotype'] not in ('hap1','hap2')
                        or r['population'].strip().lower()!=POPS[population[i]]):
                    raise ValueError(f'Segment identity differs from manifest: {path}')
                a,b = int(r['start']),int(r['end'])
                if not 0 <= a < b < STRIDE:
                    raise ValueError(f'Invalid segment coordinates: {path}')
                off=(2*i+int(r['haplotype'][-1])-1)*STRIDE
                x,y=intervals[r['INT_source'].strip().lower()]
                x.append(off+a)
                y.append(off+b)
    arrays = {s:merge_intervals(np.asarray(x,dtype='i8'),np.asarray(y,dtype='i8'))
              for s,(x,y) in intervals.items()}
    union = merge_intervals(*(np.concatenate([v[i] for v in arrays.values()]) for i in (0,1)))
    if any(not np.array_equal(x,y) for x,y in zip(union,pooled)):
        raise ValueError(f'{chrom}: source-labeled tracts do not reproduce the saved haplotype tracts')
    return {s:TractIndex(v) for s,v in arrays.items()}


def count_columns(a,b,hits,den,donors,pops):
    def per_pop(ids):
        by = np.bincount(pops[ids],minlength=len(POPS))
        return [len(ids), *map(int,by)]
    num = per_pop(hits//2)
    denom = per_pop(den//2)
    people = per_pop(np.unique(hits//2))
    row = {}
    for i,p in enumerate(SCOPES):
        row.update({f'sv_count_{p}':num[i],f'introgression_count_{p}':denom[i],
                    f'freq_{p}':ratio(num[i],denom[i]),f'sv_samples_{p}':people[i]})
    evidence = {s:idx.query(a,b) for s,idx in donors.items()}
    for s,(covered,_) in evidence.items():
        conflict = np.concatenate([touch for other,(_,touch) in evidence.items() if other!=s])
        clean = np.setdiff1d(covered,conflict)
        carried = len(np.intersect1d(hits,clean,assume_unique=True))
        row[f'sv_{s}_count_all']=carried
        row[f'{s}_frac']=ratio(carried,len(hits))
        for p,x in zip(SCOPES,per_pop(clean//2)):
            row[f'{s}_count_{p}']=x
    passed=[p for i,p in enumerate(POPS,1) if num[i]>=40 and people[i]>=20]
    row.update(pops_above_floor=','.join(passed) or '-',n_pops_above_floor=len(passed),
               informative=bool(passed))
    maximum=max((row[f'freq_{p}'] for p in passed),default='NA')
    other=[row[f'freq_{p}'] for p in passed if p!='afr']
    row.update(spec_pop=','.join(p for p in passed if row[f'freq_{p}']==maximum) or '-',
               max_loc_frac=maximum, afr_excess=(row['freq_afr']-max(other) if 'afr' in passed and other else 'NA'))
    return row


class Annotation:
    def __init__(self, gtf, ccre):
        features=set()
        for r in gene_features(gtf):
            features.add((r['start'],r['end'],r['kind'],r['gene_name']))
        for r in ccre_features(ccre):
            features.add((r['start'],r['end'],'ccre',r['feature_id']+(':'+r['class'] if r['class'] else '')))
        self.features=sorted(features)
        self.starts=np.array([x[0] for x in self.features],dtype='i8')
        self.maxend=np.maximum.accumulate(np.array([x[1] for x in self.features],dtype='i8'))
        self.borders=[]
        genes=[f for f in self.features if f[2]=='gene']
        for ix in (0,1):
            ordered=sorted((f[ix],f[3]) for f in genes)
            self.borders.append((np.array([x for x,_ in ordered],dtype='i8'),[s for _,s in ordered]))

    def query(self,a,b):
        overlap=defaultdict(set)
        lo=self.maxend.searchsorted(a,'right')
        hi=self.starts.searchsorted(b,'left')
        for _,end,kind,label in self.features[lo:hi]:
            if end>a:
                overlap[kind].add(label)
        row={k:';'.join(sorted(overlap[k])) or '-' for k in ANNO}
        if overlap['gene']:
            return dict(row,nearest_gene=row['gene'],nearest_dist_bp=0)
        neighbors=defaultdict(set)
        for side,(coords,names) in enumerate(self.borders):
            i = coords.searchsorted(b,'left') if side==0 else coords.searchsorted(a,'right')-1
            if 0<=i<len(coords):
                pos=coords[i]
                dist=int(pos-b if side==0 else a-pos)
                neighbors[dist].update(names[coords.searchsorted(pos):coords.searchsorted(pos,'right')])
        dist=min(neighbors,default=None)
        return dict(row,nearest_gene=';'.join(sorted(neighbors[dist])) if dist is not None else '-',
                    nearest_dist_bp=dist if dist is not None else 'NA')


def split_public(path, label, folder, chroms):
    folder.mkdir(exist_ok=True)
    key=dict(sha256=digest(path),chromosomes=chroms)
    marker=folder/f'{label}.json'
    files={c:folder/f'{c}.{label}.gz' for c in chroms}
    pending=files.copy()
    if marker.is_file():
        saved=json.loads(marker.read_text())
        if saved['inputs'].get('sha256') == key['sha256']:
            pending={c:p for c,p in files.items() if not p.exists() or saved['outputs'].get(c)!=digest(p)}
            if not pending and saved['inputs']==key:
                return files
    with ExitStack() as stack:
        handles={c.encode():stack.enter_context(gzip.open(str(p)+'.partial','wb',compresslevel=1)) for c,p in pending.items()}
        with gzip.open(path,'rb') as source:
            for line in source:
                handle=handles.get(line.partition(b'\t')[0])
                if handle is not None:
                    handle.write(line)
    for p in pending.values():
        Path(str(p)+'.partial').replace(p)
    json_write(marker,dict(inputs=key,outputs={c:digest(p) for c,p in files.items()}))
    return files


def scan_chromosome(task):
    panel,ashg,out,chrom,matched,pops,cohort,paths,gtf,ccre,threshold,hashes,cohort_sha=task
    root=panel/chrom
    dest=out/chrom
    dest.mkdir(exist_ok=True)
    path=root/f'{chrom}.unified.vcf.gz'
    stats=root/'stats.json'
    pooled_path=ashg/f'01_hotspots/arrays/{chrom}.tracts.tsv.gz'
    cert=json.loads((root/'done.json').read_text())['artifacts']
    if digest(stats)!=cert[stats.name] or digest(pooled_path)!=hashes['pooled']:
        raise ValueError(f'{chrom}: stats or tracts checksum mismatch')
    if any(digest(p)!=sha for p,sha in zip(paths,hashes['sources'])):
        raise ValueError(f'{chrom}: source shard checksum mismatch')
    signature=dict(schema=VERSION,panel=identity(path),vcf=cert[path.name],stats=cert[stats.name],
                   tract_inputs=hashes,cohort=cohort_sha,threshold=threshold,gtf=digest(gtf),ccre=digest(ccre))
    marker=dest/'done.json'
    files=[dest/(name+'.tsv.gz') for name in TABLES]
    if marker.exists():
        old=json.loads(marker.read_text())
        if old['inputs']==signature and all(p.exists() and old['outputs'].get(p.name)==digest(p) for p in files):
            print(f'Reused {chrom}',flush=True)
            return old['bins']
    names=sample_header(path)
    if set(names).intersection(cohort.values())!=set(matched):
        raise ValueError('Matched cohort differs across chromosomes')
    by_name={s:i for i,s in enumerate(names)}
    order=np.array([by_name[s] for s in matched])
    pooled=tract_arrays(pooled_path,chrom,cohort,matched)
    donors=donor_indexes(paths,chrom,matched,pops,threshold,pooled)
    index=TractIndex(pooled)
    annotation=Annotation(gtf,ccre)
    print(f'Scanning {chrom}',flush=True)
    observed=Counter()
    loci=Counter()
    records=[]
    hist=defaultdict(Counter)
    seen_keys=set()
    for line in sv_lines(path,chrom,cert[path.name]):
        fields=line.split(b'\t',8)
        tags=info_dict(fields[7].decode())
        key=tags.get('UP_KEY')
        if key is None:
            continue
        if fields[0].decode()!=chrom or key in seen_keys:
            raise ValueError('Unexpected chromosome or duplicate UP_KEY')
        seen_keys.add(key)
        kind,size,span,payload,allele=profile(int(fields[1]),fields[3].decode(),fields[4].decode(),tags,already_sv=True)
        observed[kind]+=1
        if not (span or payload or kind=='symbolic_INS'):
            continue
        a,b=span or (allele[0],allele[0]+1)
        typ=GROUP.get(kind,kind)
        locus=(a,b,typ)
        loci[locus]+=1
        fmt,tail=fields[8].split(b'\t',1)
        haps,_=carrier_slots(fmt,tail,len(names),order)
        cand,_,inside=tract_candidates(haps,a,b,pooled)
        hits=cand[inside]
        if not len(hits):
            continue
        den,_=index.query(a,b)
        row=dict(chrom=chrom,start=a,end=b,svtype=typ,bp=size if size is not None else 'NA')
        af,bins=frequencies(fmt,tail,len(names),order,pops)
        af.update(row,panel_key=key,vcf_id=fields[2].decode(),original_class=kind)
        for pop,bucket in bins.items():
            for group in ('ALL',typ):
                hist[group+'|'+pop][bucket]+=1
        row.update(count_columns(a,b,hits,den,donors,pops),**annotation.query(a,b))
        records.append((locus,key,row,af))
    expected={r['sv_class']:r['allele_records'] for r in json.loads(stats.read_text())['rows']
              if r['source']=='combined' and r['sv_class']!='ALL' and not r['sv_class'].endswith('_literal_and_symbolic')}
    if observed!=Counter(expected):
        raise ValueError(f'{chrom}: SV inventory differs from unified panel')
    previous=panel/'introgressed_sv_segment_summary'/f'{chrom}.json'
    if previous.exists():
        saved=json.loads(previous.read_text())
        prior=saved['inputs']
        if (prior.get('vcf_sha'),prior.get('tract_sha'),prior.get('cohort_sha'),prior.get('matched_sha')) == (
                cert[path.name],hashes['pooled'],cohort_sha,hash_value(matched)):
            if saved['checksum']!=hash_value(saved['result']):
                raise ValueError(f'{chrom}: previous segment summary checksum mismatch')
            prior_counts={k:v['introgressed_at_least_once']['alleles']
                          for k,v in saved['result']['alleles'].items() if k!='ALL'}
            if Counter(r['svtype'] for _,_,r,_ in records)!=Counter(prior_counts):
                raise ValueError(f'{chrom}: positive allele counts disagree with the saved segment summary')
    records.sort(key=lambda x:(x[0],-x[2]['sv_count_all'],x[1]))
    with ExitStack() as stack:
        writers=[]
        for p,cols in zip(files,(WIDE,AF_FIELDS)):
            f=stack.enter_context(gzip.open(str(p)+'.partial','wt',newline='',compresslevel=3))
            writer=csv.DictWriter(f,fieldnames=cols,delimiter='\t',lineterminator='\n')
            writer.writeheader()
            writers.append(writer)
        last=None
        for locus,key,row,af in records:
            row.update(panel_key=key,is_best_allele_at_locus=locus!=last,n_alleles_at_locus=loci[locus])
            last=locus
            writers[0].writerow(row)
            writers[1].writerow(af)
    for p in files:
        Path(str(p)+'.partial').replace(p)
    json_write(marker,dict(inputs=signature,outputs={p.name:digest(p) for p in files},bins=hist,rows=len(records)))
    print(f'Completed {chrom}: {len(records):,} introgressed SV alleles',flush=True)
    return hist


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--panel',type=Path,default=Path.home()/'unified_popped_lenient_p70')
    parser.add_argument('--ashg',type=Path,default=Path.home()/'ashg_revised')
    parser.add_argument('--out',type=Path)
    parser.add_argument('--gtf',type=Path,required=True)
    parser.add_argument('--ccre-bed',type=Path,required=True)
    parser.add_argument('--jobs',type=int,choices=range(1,33),default=4)
    parser.add_argument('--chromosomes',nargs='+',default=AUTOSOMES)
    args=parser.parse_args()
    chroms=args.chromosomes
    if not chroms or len(set(chroms))!=len(chroms) or not set(chroms)<=set(AUTOSOMES):
        parser.error('Select distinct chromosomes from chr1 through chr22')
    os.umask(0o077)
    out=args.out or args.panel/'introgressed_sv_allele_table'
    out.mkdir(exist_ok=True,parents=True)
    with (out/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        ashg=args.ashg
        part=ashg/'00_segment_partitions'
        inventory=part/'source_inventory.tsv'
        manifest=ashg/'00_inputs/cohort.tsv'
        part_hash=json.loads((part/'complete.json').read_text())['outputs']
        pooled_hash=json.loads((ashg/'01_hotspots/complete.json').read_text())['outputs']
        cohort_sha=digest(manifest)
        if (cohort_sha!=json.loads((manifest.parent/'complete.json').read_text())['outputs'][manifest.name]
                or digest(inventory)!=part_hash[inventory.name]):
            raise ValueError('ASHG manifest checksum mismatch')
        cohort=read_cohort(manifest)
        with manifest.open() as f:
            popmap={r['sample_id']:r['population'].strip().lower() for r in csv.DictReader(f,delimiter='\t')}
        names=sample_header(args.panel/chroms[0]/f'{chroms[0]}.unified.vcf.gz')
        matched=sorted(set(names).intersection(cohort.values()))
        if not matched:
            raise ValueError('No matched people')
        pops=np.array([POPS.index(popmap[s]) for s in matched])
        with inventory.open() as f:
            keys=[r['source_key'] for r in csv.DictReader(f,delimiter='\t')]
        if not keys or len(keys)!=len(set(keys)):
            raise ValueError('Invalid ASHG shard inventory')
        threshold=float(json.loads((ashg/'config.json').read_text())['posterior_threshold'])
        print(f'{len(matched)} matched participants; {len(chroms)} chromosomes',flush=True)
        gtf=split_public(args.gtf,'gtf',out/'resources',chroms)
        ccre=split_public(args.ccre_bed,'bed',out/'resources',chroms)
        tasks=[]
        for c in chroms:
            paths=[part/k/(c+'.tsv.gz') for k in keys]
            hashes=dict(pooled=pooled_hash[f'arrays/{c}.tracts.tsv.gz'],
                        sources=[part_hash[p.relative_to(part).as_posix()] for p in paths])
            tasks.append((args.panel,ashg,out,c,matched,pops,cohort,paths,gtf[c],ccre[c],threshold,hashes,cohort_sha))
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            hists=list(pool.map(scan_chromosome,tasks))
        for name in TABLES:
            target=out/(name+'.tsv.gz')
            tmp=Path(str(target)+'.partial')
            with gzip.open(tmp,'wb',compresslevel=3) as dest:
                for i,c in enumerate(chroms):
                    with gzip.open(out/c/target.name,'rb') as src:
                        header=src.readline()
                        if i==0:
                            dest.write(header)
                        shutil.copyfileobj(src,dest)
            tmp.replace(target)
        combined=defaultdict(Counter)
        for hist in hists:
            for p,vals in hist.items():
                combined[p].update(vals)
        write_tsv(out/'sv_allele_frequency_spectrum.tsv',
                  [dict(svtype=t,population=p,af_bin=b,sv_alleles=combined[t+'|'+p][b])
                   for t in sorted({'ALL'}|{k.split('|')[0] for k in combined}) for p in AF_SCOPES for b in BINS])
        json_write(out/'run.json',dict(chromosomes=chroms, panel=str(args.panel), ashg=str(ashg), out=str(out),
                   jobs=args.jobs, matched=len(matched), posterior_threshold=threshold, script_sha=digest(__file__),
                   gtf=str(args.gtf),ccre_bed=str(args.ccre_bed), rows=sum(combined['ALL|all'].values())))
        print(f"Completed {sum(combined['ALL|all'].values()):,} rows per allele table: {out}")


if __name__=='__main__':
    main()
