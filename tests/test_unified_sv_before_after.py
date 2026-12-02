import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pysam


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def save(p,obj):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(obj))


def vcf(p, names, lines, chrom='chr1'):
    p.parent.mkdir(parents=True,exist_ok=True)
    with pysam.BGZFile(str(p),'w') as f:
        f.write((f'##fileformat=VCFv4.2\n##contig=<ID={chrom},length=100000>\n'
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
                 '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(names)+'\n').encode())
        for pos,vid,ref,alt,info,gt in lines:
            f.write(('\t'.join([chrom,str(pos),vid,ref,alt,'.','PASS',info,'GT',*(gt[s] for s in names)])+'\n').encode())
    pysam.tabix_index(str(p),preset='vcf',force=True)


def test_two_tier_exclusivity_boundary_medians_and_resume(tmp_path):
    panel,original,long,ashg=[tmp_path/k for k in ('panel','popped','long','ashg')]
    folder=panel/'chr1'
    prep=original/'chr1/prepare'
    parts=long/'partitions'
    names=['x','b','a']
    def gt(a,b,x='0|0'):
        return dict(a=a,b=b,x=x)
    first,second=gt('1|0','0|0'),gt('0|0','1|0')
    both=gt('1|0','1|0')
    mixed=gt('1|0','0|0','0/1')
    representatives=['P.chr1.PM01','P.chr1.4','L.R1']
    # Short cluster straddles 10 kb; its representative is exactly 10 kb.
    insert1='A'+'G'*10000
    insert2='A'+'G'*10001
    members=[]
    for i,alt,call in [('PM01',insert1,first),('PM02',insert2,second)]:
        members.append(dict(source='popped',panel_key=representatives[0],old=dict(working_id=i,
           original_pos=100,original_ref='A',original_alt=alt,original_id=i,
           trimmed_pos=100,trimmed_ref='A',trimmed_alt=alt)))
    vcf(prep/'INS.vcf.gz',names,[(100,'PM01','A',insert1,'.',first),(100,'PM02','A',insert2,'.',second)])
    vcf(prep/'DEL.vcf.gz',names,[])
    short_cert=dict(artifacts={p.name:sha(p) for p in prep.glob('*.vcf.gz')})
    save(prep/'done.json',short_cert)
    save(original/'chr1/final/done.json',dict(key=dict(prepared=short_cert),artifacts={'old_to_new.jsonl.gz':'old'}))
    ref='C'*56
    members.append(dict(source='popped',panel_key=representatives[1],old=dict(id='pas',pos=104,ref=ref,alt='A')))
    # One long deletion is exclusive before collapse. The retained call has an unplaced outside carrier.
    for ident,size in [('R1',11000),('R2',12000)]:
        members.append(dict(source='lenient',panel_key=representatives[2],
                            old=dict(audit_ID=ident,original_ID=ident,length_bp=size)))
    longvcf=parts/'DEL.vcf.gz'
    vcf(longvcf,['a','x','b'],[(110,'R1','A','<DEL>','END=11110',first),
                                 (110,'R2','A','<DEL>','END=12110',mixed)],chrom='1')
    hashes={p.name:sha(p) for p in parts.iterdir()}
    hashes['source_records.tsv']='long'
    cert={'retained.vcf.gz':'retained'}
    save(long/'pct70/DEL/complete.json',dict(recipe={'input_sha256':sha(longvcf)},hashes=cert))
    save(parts/'manifest.json',dict(input=dict(trim_version=1),hashes=hashes,
                                    partitions={'d':{'filename':longvcf.name}},skipped={}))
    final=folder/'chr1.unified.vcf.gz'
    vcf(final,['b','a','x'],[(100,'short','A',insert1,'UP_KEY='+representatives[0],both),
           (104,'pas',ref,'A','UP_KEY='+representatives[1],first),
           (110,'R1','A','<DEL>','END=11110;UP_KEY='+representatives[2],mixed)])
    cross=folder/'sv_mapping.jsonl.gz'
    with gzip.open(cross,'wt') as f:
        for row in members:
            f.write(json.dumps(row)+'\n')
    save(folder/'done.json',dict(key=dict(map='old',long_source_map='long',cut=10000,long=[cert]),
                                artifacts={p.name:sha(p) for p in (cross,final)}))
    cohort=ashg/'00_inputs/cohort.tsv'
    cohort.parent.mkdir(parents=True)
    cohort.write_text('sample_id\tsample_index\na\t0\nb\t1\n')
    save(cohort.parent/'complete.json',dict(outputs={cohort.name:sha(cohort)}))
    tr=ashg/'01_hotspots/arrays/chr1.tracts.tsv.gz'
    tr.parent.mkdir(parents=True)
    with gzip.open(tr,'wt') as f:
        f.write('sample_index\thap\tchrom\tstart\tend\tlength_bp\n0\t1\tchr1\t50\t15000\t14950\n'
                '1\t1\tchr1\t50\t500\t450\n')
    save(tr.parent.parent/'complete.json',dict(outputs={'arrays/'+tr.name:sha(tr)}))
    script=Path(__file__).resolve().parents[1]/'scripts/unified_sv_before_after.py'
    cmd=[sys.executable,str(script),'--panel',str(panel),'--popped',str(original),'--long',str(long),
         '--ashg',str(ashg),'--chromosomes','chr1','--jobs','1']
    subprocess.run(cmd,check=True)
    out=panel/'before_after_analysis'
    with (out/'counts_and_lengths.tsv').open() as f:
        rows={(r['stage'],r['scope'],r['sv_type']):r for r in csv.DictReader(f,delimiter='\t') if r['type_level']=='group'}
    assert rows['before','all_SVs','ALL']['alleles']=='5'
    assert rows['after','all_SVs','ALL']['alleles']=='3'
    assert rows['before','introgressed_only','ALL']['alleles']=='4'
    assert rows['after','introgressed_only','ALL']['alleles']=='2'
    assert rows['before','introgressed_only','INS']['sum_alt_payload_bp']=='20001'
    assert rows['after','introgressed_only','complex']['unique_reference_span_bp']=='56'
    assert rows['before','introgressed_only','DEL']['unique_reference_span_bp']=='11000'
    assert float(rows['after','all_SVs','ALL']['median_SVs_per_sample'])==1
    with gzip.open(out/'after.introgressed_only.tsv.gz','rt') as f:
        exclusive={r['vcf_id']:r for r in csv.DictReader(f,delimiter='\t')}
    assert float(exclusive['short']['AF'])==2/6
    assert set(exclusive)=={'short','pas'}
    assert (out/'introgressed_only_AF.pdf').read_bytes().startswith(b'%PDF')
    assert (out/'introgressed_only_AF.png').stat().st_size>1000
    assert 'Reused chr1' in subprocess.check_output(cmd,text=True)
