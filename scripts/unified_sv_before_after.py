# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=2,<3", "pysam==0.24.1", "google-crc32c==1.8.0", "isal==1.9.1", "matplotlib>=3.9,<4"]
# ///
"""Compare original and merged alleles in the two-tier panel, including strict tract-exclusive SVs."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import fcntl
import gzip
import json
import os
from pathlib import Path

import numpy as np
import pysam

from build_unified_sv_panel import CUT, info_dict, profile, write_tsv
from introgressed_sv_burden import carrier_slots, read_cohort, sample_header, sv_lines, tract_arrays, tract_candidates
from introgressed_sv_segments import Alleles, GROUP, hash_value
from median_sv_per_person import genotype_counts
from phase_singletons import digest, identity, json_write

STAGES = ('before','after')
SCOPES = ('all_SVs','introgressed_only')
FIELDS = ('stage','chrom','source','allele_key','merged_panel_key','vcf_id','input_pos','start0','end0',
          'original_class','sv_type','event_size_bp','reference_span_bp','alt_payload_bp',
          'AC','AN','AF','carrier_people')
SCHEMA = 1


def verified(path, checksum):
    if digest(path)!=checksum:
        raise ValueError(f'Checksum mismatch: {path}')
    return path


def column_order(path, people):
    names=sample_header(path)
    if set(names)!=set(people):
        raise ValueError(f'Sample set differs from unified panel: {path}')
    cols={s:i for i,s in enumerate(names)}
    return np.array([cols[s] for s in people])


def inventory(path):
    short, long, passthrough, representatives = {}, {}, {}, set()
    with gzip.open(path,'rt') as f:
        for r in map(json.loads,f):
            pk=r['panel_key']
            if pk is None:
                continue
            representatives.add(pk)
            old=r['old']
            if r['source']=='lenient':
                target, ident = long,old['audit_ID']
            elif 'working_id' in old:
                target, ident = short,old['working_id']
            else:
                target, ident = passthrough,pk
            if ident in target:
                raise ValueError(f'Duplicate input allele: {ident}')
            target[ident]=(pk,old)
    return short,long,passthrough,representatives


class Burden:
    def __init__(self,n):
        self.people=np.zeros(n,dtype='i8')
        self.lengths=Alleles()
        self.raw=Counter()

    def add(self,person_ids,p):
        kind,size,span,alt,key=p
        self.people[person_ids]+=1
        self.lengths.add(kind,size,span,alt,key[0])
        self.raw['sum_event_size_bp']+=size or 0
        self.raw['unknown_event_size_records']+=int(size is None)
        self.raw['sum_reference_span_bp']+=(span[1]-span[0]) if span else 0
        self.raw['sum_alt_payload_bp']+=len(alt) if alt else 0
        ref_bp=(span[1]-span[0]) if span else 0
        self.raw['sum_max_affected_length_bp']+=max(ref_bp,len(alt or ''),size or 0)


def consume(stage,chrom,source,ident,pk,vid,pos,p,fmt,tail,order,nmatched,tracts,stats,writer):
    n=len(order)
    kind,size,span,alt,key=p
    group=GROUP.get(kind,kind)
    haps,unplaced=carrier_slots(fmt,tail,n,order)
    people=np.unique(np.r_[haps//2,unplaced])
    # Only test tract membership when every observed ALT copy has a matched GT slot.
    exclusive=False
    if (len(haps) and not len(unplaced) and np.max(haps)<2*nmatched
            and (span or alt or kind=='symbolic_INS')):
        a,b=span or (key[0],key[0]+1)
        _,_,inside=tract_candidates(haps,a,b,tracts)
        exclusive=int(np.count_nonzero(inside))==len(haps)
    for scope in (SCOPES if exclusive else SCOPES[:1]):
        for level,label in [('group','ALL'),('group',group),('native',kind)]:
            statkey=(stage,scope,level,label)
            if statkey not in stats:
                stats[statkey]=Burden(n)
            stats[statkey].add(people,p)
    if exclusive:
        copies,called=genotype_counts(fmt,tail,n)
        ac,an=int(copies.sum()),int(called.sum())
        if ac!=len(haps) or not 0<ac<=an:
            raise ValueError('Exclusive ALT dosage mismatch')
        writer.writerow((stage,chrom,source,ident,pk,vid,pos,a,b,kind,group,
                         size if size is not None else 'NA',b-a if span else 0,len(alt or ''),
                         ac,an,ac/an,len(people)))


def chromosome(task):
    panel,popped,parts,ashg,out,chrom,people,nmatched,cohort,part_manifest=task
    folder=panel/chrom
    path=folder/f'{chrom}.unified.vcf.gz'
    panel_done=json.loads((folder/'done.json').read_text())
    artifacts=panel_done['artifacts']
    prep=popped/chrom/'prepare'
    short_cert=json.loads((prep/'done.json').read_text())
    final=json.loads((popped/chrom/'final/done.json').read_text())
    receipts=[json.loads(p.read_text()) for p in sorted((parts.parent/'pct70').glob('*/complete.json'))]
    used={hash_value(h) for h in panel_done['key']['long']}
    original={r['recipe']['input_sha256'] for r in receipts if hash_value(r['hashes']) in used}
    required={part_manifest['hashes'][m['filename']] for m in part_manifest['partitions'].values()}
    if original!=required or not used<={hash_value(r['hashes']) for r in receipts}:
        raise ValueError(f'{chrom}: long input partitions differ from the unified p70 merge')
    if (final['key']['prepared']!=short_cert or
            final['artifacts']['old_to_new.jsonl.gz']!=panel_done['key']['map'] or
            panel_done['key']['long_source_map']!=part_manifest['hashes']['source_records.tsv'] or
            panel_done['key']['cut']!=CUT):
        raise ValueError(f'{chrom}: original inputs disagree with panel provenance')
    tract=ashg/f'01_hotspots/arrays/{chrom}.tracts.tsv.gz'
    tract_sha=json.loads((ashg/'01_hotspots/complete.json').read_text())['outputs']['arrays/'+tract.name]
    verified(tract,tract_sha)
    dest=out/chrom
    dest.mkdir(exist_ok=True)
    tab,cache,marker=dest/'introgressed_only.tsv.gz',dest/'per_person.npz',dest/'done.json'
    sig=dict(schema=SCHEMA,vcf=identity(path),panel=artifacts,short=short_cert['artifacts'],
             long=part_manifest['hashes'],tracts=tract_sha,cohort=digest(ashg/'00_inputs/cohort.tsv'),
             people=hash_value(people),matched=nmatched)
    if marker.exists():
        saved=json.loads(marker.read_text())
        if (saved['inputs']==sig and all(p.exists() and digest(p)==saved['outputs'][p.name] for p in (tab,cache))
                and saved['summary_sha']==hash_value(saved['summary'])):
            print(f'Reused {chrom}',flush=True)
            return
    print(f'Scanning {chrom}',flush=True)
    stats={}
    short,long,pass_rows,remaining=inventory(verified(folder/'sv_mapping.jsonl.gz',artifacts['sv_mapping.jsonl.gz']))
    before_n=len(short)+len(long)+len(pass_rows)
    after_n=len(remaining)
    tracts=tract_arrays(tract,chrom,cohort,people[:nmatched])
    order=column_order(path,people)
    tmp=tab.with_suffix('.partial.gz')
    with gzip.open(tmp,'wt',newline='') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(FIELDS)
        for line in sv_lines(path,chrom,artifacts[path.name]):
            fields=line.split(b'\t',8)
            tags=info_dict(fields[7].decode())
            pk=tags.get('UP_KEY')
            if pk is None:
                continue
            remaining.remove(pk)
            pos,vid,ref,alt=int(fields[1]),fields[2].decode(),fields[3].decode(),fields[4].decode()
            p=profile(pos,ref,alt,tags,already_sv=True)
            fmt,tail=fields[8].split(b'\t',1)
            source='popped' if pk.startswith('P.') else 'lenient'
            params=(p,fmt,tail,order,nmatched,tracts,stats,writer)
            consume('after',chrom,source,pk,pk,vid,pos,*params)
            if pk in pass_rows:
                _,old=pass_rows.pop(pk)
                if (old['pos'],old['id'],old['ref'],old['alt'])!=(pos,vid,ref,alt):
                    raise ValueError('Passthrough allele changed')
                consume('before',chrom,source,pk,pk,vid,pos,*params)
        for typ in ('INS','DEL'):
            src=prep/f'{typ}.vcf.gz'
            verified(src,short_cert['artifacts'][src.name])
            order=column_order(src,people)
            with pysam.BGZFile(str(src),'r') as vcf:
                for line in vcf:
                    if line.startswith(b'#'):
                        continue
                    fields=line.split(b'\t',8)
                    ident=fields[2].decode()
                    if ident not in short:
                        continue
                    pk,old=short.pop(ident)
                    pos=old['original_pos']
                    if (old['trimmed_pos'],old['trimmed_ref'],old['trimmed_alt'])!=(int(fields[1]),fields[3].decode(),fields[4].decode()):
                        raise ValueError('Popped allele disagrees with saved genotype record')
                    p=profile(pos,old['original_ref'],old['original_alt'],{},already_sv=True)
                    fmt,tail=fields[8].split(b'\t',1)
                    consume('before',chrom,'popped',chrom+'.'+ident,pk,old['original_id'],pos,p,
                            fmt,tail,order,nmatched,tracts,stats,writer)
        for m in part_manifest['partitions'].values():
            src=parts/m['filename']
            order=column_order(src,people)
            with pysam.TabixFile(str(src)) as index:
                contigs=[c for c in (chrom,chrom[3:]) if c in index.contigs]
                if len(contigs)>1:
                    raise ValueError(f'Ambiguous contigs in {src}')
                for contig in contigs:
                    for line in index.fetch(contig):
                        fields=line.split('\t',8)
                        ident=fields[2]
                        pk,old=long.pop(ident)
                        pos=int(fields[1])
                        tags=info_dict(fields[7])
                        size=int(old['length_bp'])
                        if size<=CUT:
                            raise ValueError('Lenient allele below boundary')
                        p=profile(pos,fields[3],fields[4],tags,size,already_sv=True)
                        fmt,tail=fields[8].encode().split(b'\t',1)
                        consume('before',chrom,'lenient',ident,pk,old['original_ID'],pos,p,
                                fmt,tail,order,nmatched,tracts,stats,writer)
    if remaining or pass_rows or short or long:
        raise ValueError(f'{chrom}: crosswalk members or representatives missing')
    baseline=panel/'introgressed_sv_segment_summary'/f'{chrom}.json'
    if baseline.is_file():
        prior=json.loads(baseline.read_text())
        oldsig=prior['inputs']
        if (oldsig.get('vcf_sha'),oldsig.get('tract_sha'),oldsig.get('cohort_sha'),oldsig.get('matched_sha'))==(
                artifacts[path.name],tract_sha,sig['cohort'],hash_value(people[:nmatched])):
            if hash_value(prior['result'])!=prior['checksum']:
                raise ValueError(f'{chrom}: previous segment summary checksum mismatch')
            expected=Counter({g:v['only_introgressed_full_panel']['alleles'] for g,v in prior['result']['alleles'].items()})
            observed=Counter({g:v.lengths.records for (s,k,l,g),v in stats.items()
                              if (s,k,l)==('after','introgressed_only','group')})
            if observed!=expected:
                raise ValueError(f'{chrom}: strict exclusive counts disagree with saved segment analysis')
    rows=[]
    arrays={}
    for stage in STAGES:
        total=stats.get((stage,'all_SVs','group','ALL'))
        if (total.lengths.records if total else 0)!=(before_n if stage=='before' else after_n):
            raise ValueError(f'{chrom}: input/output inventory mismatch')
    for i,(key,v) in enumerate(sorted(stats.items())):
        stage,scope,level,typ=key
        rows.append(dict(stage=stage,scope=scope,type_level=level,sv_type=typ,
                         **v.lengths.summary(),**v.raw))
        arrays[str(i)]=v.people
    tabtmp=cache.with_suffix('.partial.npz')
    np.savez_compressed(tabtmp,**arrays)
    tmp.replace(tab)
    tabtmp.replace(cache)
    json_write(marker,dict(inputs=sig,summary=rows,summary_sha=hash_value(rows),
                           outputs={p.name:digest(p) for p in (cache,tab)}))
    print(f'Completed {chrom}: {before_n:,} before, {after_n:,} after',flush=True)


def export(out,chroms,n):
    totals=defaultdict(Counter)
    persons=defaultdict(lambda:np.zeros(n,dtype='i8'))
    for c in chroms:
        rows=json.loads((out/c/'done.json').read_text())['summary']
        with np.load(out/c/'per_person.npz',allow_pickle=False) as counts:
            for i,row in enumerate(rows):
                key=tuple(row[k] for k in ('stage','scope','type_level','sv_type'))
                persons[key]+=counts[str(i)]
                totals[key].update({k:v for k,v in row.items() if k not in ('stage','scope','type_level','sv_type')})
    types=sorted({(level,typ) for _,_,level,typ in totals})
    metrics=sorted({m for vals in totals.values() for m in vals})
    rows=[]; comparison=[]
    for level,typ in types:
        for scope in SCOPES:
            contrast=dict(scope=scope,type_level=level,sv_type=typ)
            for stage in STAGES:
                key=stage,scope,level,typ
                d={m:totals[key][m] for m in metrics}
                med=float(np.median(persons[key]))
                rows.append(dict(stage=stage,scope=scope,type_level=level,sv_type=typ,people=n,
                                 median_SVs_per_sample=med,**d))
                contrast[stage+'_SVs']=d['alleles']
                contrast[stage+'_median_per_sample']=med
            before,after=contrast['before_SVs'],contrast['after_SVs']
            comparison.append(dict(contrast,reduction=before-after,percent_reduction=100*(before-after)/before if before else 'NA'))
    write_tsv(out/'before_after.tsv',comparison)
    write_tsv(out/'counts_and_lengths.tsv',rows)
    write_tsv(out/'introgressed_only_stats.tsv',[r for r in rows if r['scope']=='introgressed_only'])
    for stage in STAGES:
        target=out/f'{stage}.introgressed_only.tsv.gz'
        tmp=target.with_suffix('.partial.gz')
        with gzip.open(tmp,'wt',newline='') as handle:
            writer=csv.writer(handle,delimiter='\t',lineterminator='\n')
            writer.writerow(FIELDS)
            for c in chroms:
                with gzip.open(out/c/'introgressed_only.tsv.gz','rt') as f:
                    for r in csv.DictReader(f,delimiter='\t'):
                        if r['stage']==stage:
                            writer.writerow([r[k] for k in FIELDS])
        tmp.replace(target)


def plot(out,n):
    os.environ['MPLBACKEND']='Agg'
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
    mpl.rcParams.update({'pdf.fonttype':42,'ps.fonttype':42,'font.size':16})
    af=defaultdict(list)
    for stage in STAGES:
        with gzip.open(out/f'{stage}.introgressed_only.tsv.gz','rt') as f:
            for r in csv.DictReader(f,delimiter='\t'):
                for label in ('ALL',r['sv_type']):
                    af[stage,label].append(float(r['AF']))
    labels=['ALL',*sorted({k for _,k in af if k!='ALL'})]
    fig,axes=plt.subplots(len(labels),1,figsize=(10,2.7*len(labels)+1.6),squeeze=False,sharex=True)
    edges=np.geomspace(1/(2*n),1,21)
    bins=[]
    for ax,label in zip(axes[:,0],labels):
        for stage,color in zip(STAGES,('#22638D','#BB521B')):
            vals=af[stage,label]
            counts,_=np.histogram(vals,bins=edges)
            if counts.sum()!=len(vals):
                raise ValueError('AF outside expected diploid panel range')
            mid=np.sqrt(edges[:-1]*edges[1:])
            left,right=(edges[:-1],mid) if stage=='before' else (mid,edges[1:])
            ax.bar(left,counts,width=right-left,align='edge',label=stage.capitalize(),color=color)
            bins.extend(dict(stage=stage,sv_type=label,lower_AF=a,upper_AF=b,alleles=int(v))
                        for a,b,v in zip(edges,edges[1:],counts))
        ax.set_title(label,loc='left')
        ax.set_xscale('log')
        ax.set_ylim(bottom=0)
        ax.yaxis.set_major_locator(MaxNLocator(integer=True,nbins=4))
    fig.supylabel('Distinct SV alleles per bin')
    axes[-1,0].set_xlabel('Full-panel ALT allele frequency')
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper center',ncol=2,frameon=False)
    fig.subplots_adjust(top=1-.9/fig.get_figheight(),bottom=.95/fig.get_figheight(),left=.14,right=.97,hspace=.65)
    for ext in ('png','pdf'):
        fig.savefig(out/f'introgressed_only_AF.{ext}',dpi=220,bbox_inches='tight')
    plt.close(fig)
    write_tsv(out/'introgressed_only_AF_bins.tsv',bins)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--panel',type=Path,default=Path.home()/'unified_popped_lenient_p70')
    parser.add_argument('--popped',type=Path,default=Path.home()/'popped_full_same_original_pos_p70')
    parser.add_argument('--long',type=Path,default=Path.home()/'ashg_revised/v3_lenient_recollapse_same_start_90_70')
    parser.add_argument('--ashg',type=Path,default=Path.home()/'ashg_revised')
    parser.add_argument('--out',type=Path)
    parser.add_argument('--jobs',type=int,choices=range(1,33),default=4)
    parser.add_argument('--chromosomes',nargs='+',default=[f'chr{i}' for i in range(1,22)])
    args=parser.parse_args()
    chroms=args.chromosomes
    if len(set(chroms))!=len(chroms) or not set(chroms)<={f'chr{i}' for i in range(1,22)}:
        parser.error('Expected distinct chromosomes from chr1 to chr21')
    os.umask(0o077)
    out=args.out or args.panel/'before_after_analysis'
    out.mkdir(exist_ok=True,parents=True)
    with (out/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        parts=args.long/'partitions'
        partition=json.loads((parts/'manifest.json').read_text())
        if any(partition['skipped'].values()) or partition['input'].get('trim_version')!=1:
            raise ValueError('Expected the full same-start lenient input partitions')
        for m in partition['partitions'].values():
            for suffix in ('','.tbi'):
                name=m['filename']+suffix
                verified(parts/name,partition['hashes'][name])
        cohort_path=args.ashg/'00_inputs/cohort.tsv'
        verified(cohort_path,json.loads((cohort_path.parent/'complete.json').read_text())['outputs'][cohort_path.name])
        cohort=read_cohort(cohort_path)
        names=sample_header(args.panel/chroms[0]/f'{chroms[0]}.unified.vcf.gz')
        matched=sorted(set(names).intersection(cohort.values()))
        if not matched:
            raise ValueError('No matched tract samples')
        people=matched+sorted(set(names).difference(matched))
        params={k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()}
        json_write(out/'parameters.json',dict(params,out=str(out),panel_people=len(people),matched_people=len(matched),
                   script_sha256=digest(__file__),schema=SCHEMA,seed=1729))
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(chromosome,[(args.panel,args.popped,parts,args.ashg,out,c,people,len(matched),cohort,partition) for c in chroms]))
        export(out,chroms,len(people))
        plot(out,len(people))
        print(f'Completed {out}')


if __name__=='__main__':
    main()
