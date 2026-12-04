import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pysam


def certify(folder, files, name, field):
    hashes = {p.relative_to(folder).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (folder/name).write_text(json.dumps({field:hashes}))


def test_segment_occupancy_means_and_exclusive_bp(tmp_path):
    script = Path(__file__).resolve().parents[1]/'scripts/introgressed_sv_segments.py'
    panel, ashg = tmp_path/'panel', tmp_path/'ashg'
    cohort = ashg/'00_inputs/cohort.tsv'
    cohort.parent.mkdir(parents=True)
    cohort.write_text('sample_index\tsample_id\n0\tb\n1\tc\n2\ta\n3\ty\n')
    certify(cohort.parent, [cohort], 'complete.json','outputs')
    root = ashg/'01_hotspots'
    (root/'arrays').mkdir(parents=True)
    tracts = []
    for chrom in ('chr1','chr22'):
        t = root/'arrays'/f'{chrom}.tracts.tsv.gz'
        tracts.append(t)
        with gzip.open(t,'wt') as f:
            f.write('sample_index\thap\tchrom\tstart\tend\tlength_bp\n')
            for i,h,a,b in [(0,1,400,500),(0,2,100,200),(2,1,100,200),(2,1,300,400),(2,2,100,130),(3,1,100,200)]:
                f.write(f'{i}\t{h}\t{chrom}\t{a}\t{b}\t{b-a}\n')
        folder = panel/chrom
        folder.mkdir(parents=True)
        p = folder/f'{chrom}.unified.vcf.gz'
        names = ['a','b','c','x'] if chrom=='chr1' else ['x','a','c','b']
        with pysam.BGZFile(str(p),'w') as f:
            f.write((f'##fileformat=VCFv4.2\n##contig=<ID={chrom},length=1000>\n'
                     '##INFO=<ID=UP_KEY,Number=1,Type=String,Description="key">\n'
                     '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
                     '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(names)+'\n').encode())
            def add(pos, ref, alt, info, a,b,c,x):
                gts=dict(a=a,b=b,c=c,x=x)
                f.write(('\t'.join([chrom,str(pos),'.',ref,alt,'.','PASS',f'UP_KEY=P.{pos}'+info,
                                   'GT',*(gts[s] for s in names)])+'\n').encode())
            add(100,'A','A'+'C'*60,'','1|1','0|1','0|0','./.')
            add(120,'A','<DUP>',';END=180','0|0','0|1','0|0','1/0')
            add(130,'A'+'G'*50,'A','','1|0','0|0','0|1','0|0')
            add(145,'A','<DEL>',';END=190','1|0','0|1','0|0','0|0')
            add(180,'A','<INS>',';SVLEN=77','1|0','0|0','1/0','0|0')
            add(210,'A','<DEL>','','0|0','0|1','0|0','0|0')
            add(302,'A','<INV>',';END=360','1|0','0|0','0|0','0|0')
            add(410,'A'+'G'*50,'AT','','0|0','0|0','1|0','0|0')
        pysam.tabix_index(str(p), preset='vcf', csi=True)
        stats = folder/'stats.json'
        stats.write_text(json.dumps({'rows':[dict(source='combined',sv_class=k,allele_records=v,AC_sum=ac)
            for k,v,ac in [('simple_INS',1,3),('symbolic_DUP',1,2),('simple_DEL',1,2),('symbolic_DEL',2,3),
                           ('symbolic_INS',1,2),('symbolic_INV',1,1),('complex',1,1)]]}))
        certify(folder, [p,stats],'done.json','artifacts')
    certify(root,tracts,'complete.json','outputs')
    cmd=[sys.executable,str(script),'--panel',str(panel),'--ashg',str(ashg),'--chromosomes','chr1','chr22','--jobs','2']
    subprocess.run(cmd,check=True)
    out=panel/'introgressed_sv_segment_summary'
    def table(name):
        with (out/name).open() as f:
            return list(csv.DictReader(f, delimiter='\t'))
    seg={r['sv_type']:r for r in table('segments.tsv')}
    assert (seg['ALL']['all_catalog_segments'],seg['ALL']['matched_called_segments'],
            seg['ALL']['segments_with_SV'])==('12','10','8')
    assert seg['DEL']['segments_with_SV']=='4'
    assert seg['INS']['segments_with_SV']=='6'
    means={r['sv_type']:r for r in table('mean_per_person.tsv')}
    assert float(means['DEL']['mean_SVs_per_matched_person'])==10/3
    assert float(means['DEL']['mean_introgressed_SVs_per_matched_person'])==2
    assert float(means['INS']['mean_SVs_per_full_panel_person'])==3
    assert float(means['INS']['mean_introgressed_SVs_per_matched_person'])==8/3
    alleles={(r['sv_type'],r['carrier_scope']):r for r in table('alleles_and_bp.tsv')}
    ins=alleles['INS','introgressed_at_least_once']
    assert (ins['alleles'],ins['unique_alt_payload_bp'],ins['unique_DUP_source_bp'],
            ins['symbolic_INS_reported_bp_sum'])==('6','120','120','154')
    assert alleles['INS','only_introgressed_matched']['alleles']=='4'
    assert alleles['INS','only_introgressed_full_panel']['alleles']=='2'
    assert alleles['DEL','introgressed_at_least_once']['unique_reference_span_bp']=='120'
    assert alleles['DEL','only_introgressed_full_panel']['unique_reference_span_bp']=='90'
    joint = {r['carrier_scope']:r for r in table('ins_del_counts.tsv')}
    scope = 'introgressed_at_least_once'
    assert int(joint[scope]['INS_plus_DEL']) == sum(int(alleles[k,scope]['alleles']) for k in ('INS','DEL'))
    assert 'Reused chr22' in subprocess.check_output(cmd,text=True)
