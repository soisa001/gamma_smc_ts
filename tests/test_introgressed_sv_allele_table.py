import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pysam


def put(path, data):
    path.parent.mkdir(parents=True,exist_ok=True)
    if path.suffix=='.gz':
        with gzip.open(path,'wt') as f:
            f.write(data)
    else:
        path.write_text(data)
    return path


def certify(folder, files, field='outputs', name='complete.json'):
    checksums={p.relative_to(folder).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    put(folder/name,json.dumps({field:checksums}))


def test_wide_and_called_frequency_in_different_denominators(tmp_path):
    ashg=tmp_path/'ashg'
    panel=tmp_path/'panel'
    base=panel/'chr1'
    base.mkdir(parents=True)
    cohort=put(ashg/'00_inputs/cohort.tsv','sample_index\tsample_id\tpopulation\n0\tb\tEUR\n1\td\tAFR\n2\ta\tEAS\n')
    certify(cohort.parent,[cohort])
    part=ashg/'00_segment_partitions'
    inventory=put(part/'source_inventory.tsv','source_key\nx\n')
    src=put(part/'x/chr1.tsv.gz','sample_id\tpopulation\thaplotype\tchrom\tstart\tend\tstate\tINT_source\tmean_posterior_rounded5\n'
            +'a\tEAS\thap1\tchr1\t100\t130\tArchaic\tNEA\t0.98\n'
            +'a\tEAS\thap1\tchr1\t130\t250\tArchaic\tDEN\t0.98\n'
            +'b\tEUR\thap1\tchr1\t100\t120\tArchaic\tDEN\t0.98\n'
            +'b\tEUR\thap2\tchr1\t100\t120\tArchaic\tSHARED\t0.98\n')
    certify(part,[src,inventory])
    put(ashg/'config.json','{"posterior_threshold":0.9}')
    tracts=put(ashg/'01_hotspots/arrays/chr1.tracts.tsv.gz','sample_index\thap\tchrom\tstart\tend\tlength_bp\n'
               +'0\t1\tchr1\t100\t120\t20\n0\t2\tchr1\t100\t120\t20\n2\t1\tchr1\t100\t250\t150\n')
    certify(tracts.parent.parent,[tracts])
    vcf=base/'chr1.unified.vcf.gz'
    with pysam.BGZFile(str(vcf),'w') as f:
        f.write(b'##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10000>\n'
                b'##INFO=<ID=UP_KEY,Number=1,Type=String,Description="key">\n'
                b'##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
                b'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tc\tb\td\ta\n')
        def add(pos, key, ref, alt, gt):
            f.write(f'chr1\t{pos}\t{key}\t{ref}\t{alt}\t.\tPASS\tUP_KEY=P.{key}\tGT\t{gt}\n'.encode())
        add(100,'i1','A','A'+'C'*60,'1/1\t0/1\t.|.\t1|.')
        add(100,'i2','A','A'+'T'*61,'0/0\t0|1\t0|0\t1|0')
        add(100,'i3','A','A'+'G'*60,'0/1\t0|0\t0|0\t0|0')
        add(118,'del','A'+'C'*60,'A','0|0\t0|0\t0|0\t1|0')
    pysam.tabix_index(str(vcf),preset='vcf',csi=True)
    stats=put(base/'stats.json',json.dumps({'rows':[dict(source='combined',sv_class=k,allele_records=v)
        for k,v in [('simple_INS',3),('simple_DEL',1)]]}))
    certify(base,[stats,vcf],'artifacts','done.json')
    gtf=put(tmp_path/'gene.gtf.gz',''.join(f'chr1\tref\texon\t{a}\t{b}\t.\t+\t.\tgene_id "TL"; transcript_id "TX";\n'
                                          for a,b in [(91,112),(141,150)]))
    ccre=put(tmp_path/'ccre.bed.gz','chr1\t105\t115\tEH38E12345\tPLS\n')
    cmd=[sys.executable,str(Path(__file__).resolve().parents[1]/'scripts/introgressed_sv_allele_table.py'),
         '--panel',str(panel),'--ashg',str(ashg),'--chromosomes','chr1','--gtf',str(gtf),'--ccre-bed',str(ccre)]
    subprocess.run(cmd,check=True)
    out=panel/'introgressed_sv_allele_table'
    def by_key(name):
        with gzip.open(out/name,'rt') as f:
            return {r['panel_key']:r for r in csv.DictReader(f,delimiter='\t')}
    rows=by_key('sv_introgression.tsv.gz')
    af=by_key('sv_allele_frequencies.tsv.gz')
    assert rows.keys()==af.keys()=={'P.i1','P.i2','P.del'}
    r=rows['P.i1']
    assert [r[k] for k in ('sv_count_all','introgression_count_all','sv_samples_all','nea_count_all',
                           'den_count_all','shared_count_all','sv_nea_count_all')]==['1','3','1','1','1','1','1']
    assert float(r['freq_all'])==1/3 and r['freq_afr']=='NA'
    assert (r['n_alleles_at_locus'],r['is_best_allele_at_locus'])==('3','False')
    assert rows['P.i2']['is_best_allele_at_locus']=='True'
    assert (rows['P.i2']['gene'],rows['P.i2']['nearest_gene'],rows['P.i2']['nearest_dist_bp'])==('TL','TL','0')
    d=rows['P.del']
    assert (d['sv_count_all'],d['sv_shared_count_all'],d['nea_count_all'],d['den_count_all'])==('1','0','0','0')
    assert d['intron']=='TL'
    assert (af['P.i1']['ac_all'],af['P.i1']['an_all'],af['P.i1']['af_afr'])==('2','3','NA')
    assert float(af['P.i1']['af_full_panel'])==4/5
    with (out/'sv_allele_frequency_spectrum.tsv').open() as f:
        bins={(r['svtype'],r['population'],r['af_bin']):int(r['sv_alleles']) for r in csv.DictReader(f,delimiter='\t')}
    assert bins['INS','afr','AN=0']==1 and sum(v for (t,p,b),v in bins.items() if t=='ALL' and p=='all')==3
    assert 'Reused chr1' in subprocess.check_output(cmd,text=True)


def test_extending_annotation_set_preserves_completed_chromosome(tmp_path):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
    from introgressed_sv_allele_table import split_public
    source = put(tmp_path/'ccre.gz', 'chr1\t100\t200\nchr22\t300\t400\n')
    dest = tmp_path/'resources'
    short = split_public(source, 'ccre', dest, ['chr1'])
    stamp = short['chr1'].stat().st_mtime_ns
    files = split_public(source, 'ccre', dest, ['chr1','chr22'])
    assert files['chr1'].stat().st_mtime_ns == stamp
    with gzip.open(files['chr22'], 'rt') as f:
        assert f.read() == 'chr22\t300\t400\n'
