import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pysam


SCRIPT = Path(__file__).resolve().parents[1]/'scripts/introgressed_sv_burden.py'


def receipt(folder, files, field, name):
    hashes = {str(p.relative_to(folder)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (folder/name).write_text(json.dumps({field: hashes}))


def test_matching_slots_and_unique_bp_across_chromosomes(tmp_path):
    ashg = tmp_path/'ashg'
    panel = tmp_path/'panel'
    manifest = ashg/'00_inputs/cohort.tsv'
    manifest.parent.mkdir(parents=True)
    manifest.write_text('sample_index\tsample_id\n0\tb\n1\ta\n2\tc\n3\ttract_only\n')
    receipt(manifest.parent, [manifest], 'outputs', 'complete.json')
    hotspot = ashg/'01_hotspots'
    (hotspot/'arrays').mkdir(parents=True)
    tract_files = []
    for chrom in ('chr1', 'chr2'):
        tracts = hotspot/'arrays'/f'{chrom}.tracts.tsv.gz'
        tract_files.append(tracts)
        with gzip.open(tracts, 'wt') as f:
            f.write('sample_index\thap\tchrom\tstart\tend\tlength_bp\n')
            for idx, hap, a, b in [(0,2,100,180),(1,1,100,170),(1,1,165,200),(3,1,0,500)]:
                f.write(f'{idx}\t{hap}\t{chrom}\t{a}\t{b}\t{b-a}\n')
        folder = panel/chrom
        folder.mkdir(parents=True)
        path = folder/f'{chrom}.unified.vcf.gz'
        names = ['b','x','a','c'] if chrom == 'chr1' else ['a','c','b','x']
        with pysam.BGZFile(str(path), 'w') as f:
            f.write((f'##fileformat=VCFv4.2\n##contig=<ID={chrom},length=10000>\n'
                     '##INFO=<ID=UP_KEY,Number=1,Type=String,Description="key">\n'
                     '##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">\n'
                     '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'
                     +'\t'.join(names)+'\n').encode())

            def put(pos, ref, alt, info, a, b, c='0|0'):
                gts = dict(a=a,b=b,c=c,x='1|1')
                row = [chrom,str(pos),'.',ref,alt,'.','PASS',info,'GT',*(gts[s] for s in names)]
                f.write(('\t'.join(row)+'\n').encode())

            put(99,'A','ACCCC','UP_KEY=P.before','1|0','0|1')
            put(100,'A','ACCCC','UP_KEY=P.in','1|0','1/1','.')
            put(100,'A','ACCCC','UP_KEY=L.same','1|.','1/0')
            put(100,'A','AGGG','UP_KEY=P.wrongslot','0|1','1|0')
            put(100,'A','AT','.', '1|1','1|1')
            put(101,'A'+'C'*60,'A','UP_KEY=P.del','1|0','0|1')
            put(151,'A','<DEL>','UP_KEY=L.del;END=195','1|0','0|1')
            put(160,'A','<DEL>','UP_KEY=L.unknown','1|0','0|1')
            put(180,'A','<INS>','UP_KEY=L.ins','1|0','0|1')
            put(200,'A','AGG','UP_KEY=P.end','1|0','1/1')
        pysam.tabix_index(str(path), preset='vcf', csi=True)
        stats = folder/'stats.json'
        stats.write_text(json.dumps({'rows': [
            {'source':'combined','sv_class':k,'allele_records':v} for k,v in
            dict(simple_INS=5,simple_DEL=1,symbolic_INS=1,symbolic_DEL=2).items()]}))
        receipt(folder, [path, stats], 'artifacts', 'done.json')
    receipt(hotspot, tract_files, 'outputs', 'complete.json')
    cmd = [sys.executable,str(SCRIPT),'--ashg',str(ashg),'--panel',str(panel),
           '--jobs','2','--chromosomes','chr1','chr2']
    subprocess.run(cmd, check=True)
    out = panel/'introgressed_sv_burden'
    with (out/'summary.tsv').open() as f:
        summary = {(r['scope'],r['sv_class']):r for r in csv.DictReader(f, delimiter='\t')}
    row = summary['all_selected_chromosomes','ALL']
    assert int(row['matched_people']) == 3
    assert int(row['cohort_sv_alleles']) == 10
    assert int(row['cohort_sv_positions']) == 8
    assert int(row['cohort_unique_tract_bp']) == 200
    assert int(row['cohort_unique_reference_span_bp']) == 188
    assert int(row['cohort_unique_alt_payload_bp']) == 8
    assert float(row['median_SVs_per_person']) == 4
    assert float(row['median_per_hap_sv_alleles']) == 0
    with gzip.open(out/'per_haplotype.tsv.gz', 'rt') as f:
        haps = {(r['sample_id'],r['hap']):r for r in csv.DictReader(f, delimiter='\t')
                if r['scope']=='chr1' and r['sv_class']=='ALL'}
    assert [int(haps['a','1'][m]) for m in ('sv_alleles','unique_reference_span_bp',
                                             'unique_alt_payload_bp','tract_bp')] == [5,94,4,100]
    assert int(haps['b','2']['sv_alleles']) == 2
    assert int(haps['b','2']['unique_reference_bp_including_boundary_overlap']) == 79
    assert int(haps['c','1']['tract_bp']) == 0
    with (out/'placement_qc.tsv').open() as f:
        qc = {(r['chrom'],r['sv_class']):r for r in csv.DictReader(f, delimiter='\t')}
    assert int(qc['chr1','symbolic_DEL']['boundary_crossing_ALT_copies']) == 1
    assert int(qc['chr1','symbolic_DEL']['unlocated_records']) == 1
    assert int(qc['chr1','simple_INS']['unplaceable_ALT_copies']) == 1
    assert 'Reused chr2' in subprocess.check_output(cmd, text=True)

    # Exercise both paths: reuse chr1, scan chr2 directly. Compare every statistic
    # to its corresponding full-run row, including person and haplotype medians.
    (out/'chr2.json').unlink()
    simple_cmd = cmd + ['--simple-only']
    log = subprocess.check_output(simple_cmd, text=True)
    assert 'Reused full-run simple classes for chr1' in log and 'Scanning chr2' in log
    simple = out/'simple_only'
    kinds = {'simple_INS', 'simple_DEL'}
    for name in ['summary.tsv','chromosome_haplotype_medians.tsv','placement_qc.tsv','per_haplotype.tsv.gz']:
        opener = gzip.open if name.endswith('.gz') else open
        with opener(out/name,'rt') as old, opener(simple/name,'rt') as new:
            rows = list(csv.DictReader(new, delimiter='\t'))
            expected = [r for r in csv.DictReader(old, delimiter='\t') if r['sv_class'] in kinds]
            assert rows == expected
    assert 'Reused chr2' in subprocess.check_output(simple_cmd, text=True)
    assert (out/'summary.tsv').exists()


def test_complex_payload_and_boundary_spanning_disjoint_tracts():
    sys.path.insert(0, str(SCRIPT.parent))
    import numpy as np
    from introgressed_sv_burden import METRICS, STRIDE, metrics, placed_in_tracts, profile

    # Same replacement spans a gap on h1, but fits fully inside h2.
    tracts = (np.array([10,40,STRIDE+5]), np.array([30,75,STRIDE+100]))
    kind, _, span, alt, key = profile(10, 'A'+'C'*60, 'A'+'G'*53, {}, already_sv=True)
    assert kind == 'complex' and span == (10,70)
    chosen, partial, pieces = placed_in_tracts(np.array([0,1]), span, key[0], tracts)
    assert chosen.tolist() == [1] and partial == 1
    lanes, people, pos = metrics([(10,span,key[0],alt,chosen)], pieces, 1)
    assert dict(zip(METRICS, lanes.tolist())) == {
        'sv_alleles':[0,1,1], 'unique_reference_span_bp':[0,60,60],
        'unique_alt_payload_bp':[0,53,53], 'unique_reference_bp_including_boundary_overlap':[50,60,60]}
    assert pos == 1 and people.tolist() == [1]


def test_sv_reader_hashes_compressed_bytes_and_only_checks_info(tmp_path):
    sys.path.insert(0, str(SCRIPT.parent))
    import pytest
    from introgressed_sv_burden import sv_lines
    path = tmp_path/'fixture.vcf.gz'
    with pysam.BGZFile(str(path), 'w') as out:
        out.write(b'chr1\t1\tUP_KEY=ID\tA\tG\t.\tPASS\t.\tGT\t0|0\n')
        out.write(b'chr1\t2\t.\tA\tGC\t.\tPASS\tUP_KEY=P.1\tGT\t0|1\n')
    assert len(list(sv_lines(path,'chr1',hashlib.sha256(path.read_bytes()).hexdigest()))) == 1
    with pytest.raises(ValueError, match='checksum mismatch'):
        list(sv_lines(path,'chr1','incorrect'))
