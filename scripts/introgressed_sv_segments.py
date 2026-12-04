# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=2,<3", "pysam==0.24.1", "google-crc32c==1.8.0", "isal==1.9.1"]
# ///
"""Count occupied haplotype tracts, mean SV carriage, and observed tract-exclusive alleles."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import fcntl
import hashlib
import json
import os
from pathlib import Path

import numpy as np

from sv_autosomes import AUTOSOMES
from build_unified_sv_panel import info_dict, profile, union_bp, write_tsv
from introgressed_sv_burden import (STRIDE, carrier_slots, read_cohort, sample_header, sv_lines,
                                    tract_arrays, tract_candidates)
from phase_singletons import digest, identity, json_write

GROUP = {'simple_DEL': 'DEL', 'symbolic_DEL': 'DEL', 'simple_INS': 'INS',
         'symbolic_INS': 'INS', 'symbolic_DUP': 'INS', 'symbolic_INV': 'INV'}
STRATA = ('panel_catalog', 'observed_in_matched', 'introgressed_at_least_once',
          'only_introgressed_matched', 'only_introgressed_full_panel')
SCHEMA = 1


class Alleles:
    def __init__(self):
        self.records = 0
        self.spans = []
        self.dup_spans = []
        self.payloads = set()
        self.symbolic_ins = 0
        self.symbolic_ins_known_size = 0
        self.symbolic_ins_bp = 0

    def add(self, kind, size, span, payload, point):
        self.records += 1
        if span:
            self.spans.append(span)
            if kind == 'symbolic_DUP':
                self.dup_spans.append(span)
        if payload:
            self.payloads.add((point, payload))
        if kind == 'symbolic_INS':
            self.symbolic_ins += 1
            if size:
                self.symbolic_ins_known_size += 1
                self.symbolic_ins_bp += size

    def summary(self):
        return dict(alleles=self.records, unique_reference_span_bp=union_bp(self.spans),
                    unique_alt_payload_bp=sum(len(seq) for _, seq in self.payloads),
                    unique_DUP_source_bp=union_bp(self.dup_spans),
                    symbolic_INS_records=self.symbolic_ins,
                    symbolic_INS_records_with_size=self.symbolic_ins_known_size,
                    symbolic_INS_reported_bp_sum=self.symbolic_ins_bp)


def hash_value(data):
    return hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()


def scan(path, vcfsum, chrom, order, matched_n, tracts, rows):
    counts = defaultdict(Counter)
    occupied = {}
    alleles = defaultdict(Alleles)
    seen, alt_copies = Counter(), Counter()
    nsegments = len(tracts[0])
    for line in sv_lines(path, chrom, vcfsum):
        fields = line.split(b'\t', 8)
        tags = info_dict(fields[7].decode())
        if 'UP_KEY' not in tags:
            continue
        if fields[0].decode() != chrom:
            raise ValueError(f'{path}: unexpected contig')
        kind, size, span, payload, key = profile(int(fields[1]), fields[3].decode(),
                                                 fields[4].decode(), tags, already_sv=True)
        if kind == 'symbolic_INS' and tags.get('SVLEN') in (None, '.'):
            size = None  # END can locate the anchor without measuring inserted sequence.
        point = key[0]
        fmt, tail = fields[8].split(b'\t', 1)
        haps, unresolved = carrier_slots(fmt, tail, len(order), order)
        seen[kind] += 1
        alt_copies[kind] += len(haps) + len(unresolved)
        persons = np.unique(np.r_[haps//2, unresolved])
        matched_persons = int(np.searchsorted(persons, matched_n))
        matched_haps = haps[haps < 2*matched_n]
        unknown = int(np.count_nonzero(unresolved < matched_n))
        located = bool(span or payload or kind == 'symbolic_INS')
        if located:
            a, b = span or (point, point+1)
            candidates, ids, inside = tract_candidates(matched_haps, a, b, tracts)
            hits, segments = candidates[inside], ids[inside]
        else:
            hits = segments = haps[:0]

        inside_persons = len(np.unique(hits//2))
        strata = ['panel_catalog']
        if matched_persons:
            strata.append('observed_in_matched')
        if len(hits):
            strata.append('introgressed_at_least_once')
            if len(hits) == len(matched_haps) and unknown == 0:
                strata.append('only_introgressed_matched')
                if len(persons) == matched_persons:
                    strata.append('only_introgressed_full_panel')

        for group in (GROUP.get(kind, kind), 'ALL'):
            c = counts[group]
            c['panel_carrier_person_records'] += len(persons)
            c['matched_carrier_person_records'] += matched_persons
            c['introgressed_carrier_person_records'] += inside_persons
            c['unresolved_matched_ALT_copies'] += unknown
            c['records_without_usable_location'] += int(not located)
            if group not in occupied:
                occupied[group] = np.zeros(nsegments, dtype=bool)
            occupied[group][segments] = True
            for stratum in strata:
                alleles[group, stratum].add(kind, size, span, payload, point)

    if seen != Counter({k: r['allele_records'] for k,r in rows.items()}):
        raise ValueError(f'{chrom}: SV record counts differ from the completed panel')
    for k,r in rows.items():
        if 'AC_sum' in r and alt_copies[k] != r['AC_sum']:
            raise ValueError(f'{chrom}: called ALT copies differ from the completed panel for {k}')
    counts['ALL']['segments_with_SV'] = 0
    for group, flags in occupied.items():
        counts[group]['segments_with_SV'] = int(flags.sum())
    return dict(segments=nsegments, counts=dict(counts),
                alleles={group:{s:alleles[group,s].summary() for s in STRATA} for group in counts})


def chromosome(task):
    panel, ashg, out, chrom, cohort, matched, panel_names = task
    folder = panel/chrom
    path = folder/f'{chrom}.unified.vcf.gz'
    cert = json.loads((folder/'done.json').read_text())['artifacts']
    stats = folder/'stats.json'
    tract = ashg/'01_hotspots/arrays'/f'{chrom}.tracts.tsv.gz'
    tract_sum = json.loads((ashg/'01_hotspots/complete.json').read_text())['outputs']['arrays/'+tract.name]
    if digest(stats) != cert[stats.name] or digest(tract) != tract_sum:
        raise ValueError(f'{chrom}: panel stats or tract checksum mismatch')
    names = sample_header(path)
    if sorted(names) != panel_names:
        raise ValueError(f'{chrom}: panel sample set changed')
    columns = {s:i for i,s in enumerate(names)}
    order = np.array([columns[s] for s in matched + sorted(set(names).difference(matched))])
    sig = dict(schema=SCHEMA, panel=identity(path), vcf_sha=cert[path.name], stats_sha=cert[stats.name],
               tract=str(tract), tract_sha=tract_sum, cohort_sha=digest(ashg/'00_inputs/cohort.tsv'),
               matched_sha=hash_value(matched))
    checkpoint = out/f'{chrom}.json'
    if checkpoint.is_file():
        old = json.loads(checkpoint.read_text())
        if old['inputs'] == sig and old['checksum'] == hash_value(old['result']):
            print(f'Reused {chrom}', flush=True)
            return old['result']
    print(f'Scanning {chrom}', flush=True)
    rows = {r['sv_class']:r for r in json.loads(stats.read_text())['rows'] if r['source']=='combined'
            and r['sv_class']!='ALL' and not r['sv_class'].endswith('_literal_and_symbolic')}
    tract_people = matched + sorted(set(cohort.values()).difference(matched))
    starts, ends = tract_arrays(tract, chrom, cohort, tract_people)
    stop = int(np.searchsorted(starts, 2*len(matched)*STRIDE))
    tracts = starts[:stop], ends[:stop]
    result = scan(path, cert[path.name], chrom, order, len(matched), tracts, rows)
    result['all_catalog_segments'] = len(starts)
    json_write(checkpoint, dict(inputs=sig, result=result, checksum=hash_value(result)))
    print(f'Completed {chrom}', flush=True)
    return result


def summarize(out, results, n, panel_n):
    counts, alleles = defaultdict(Counter), defaultdict(Counter)
    segments = sum(r['segments'] for r in results)
    catalog_segments = sum(r['all_catalog_segments'] for r in results)
    for result in results:
        for group, c in result['counts'].items():
            counts[group].update(c)
            for s, a in result['alleles'][group].items():
                alleles[group,s].update(a)
    segment_rows, mean_rows, allele_rows = [], [], []
    for group, c in sorted(counts.items()):
        covered = c['segments_with_SV']
        segment_rows.append(dict(sv_type=group, all_catalog_segments=catalog_segments, matched_called_segments=segments,
                                 segments_without_panel_sample=catalog_segments-segments, segments_with_SV=covered,
                                 segments_without_SV=segments-covered,
                                 percent_segments_with_SV=100*covered/segments if segments else 'NA'))
        mean_rows.append(dict(sv_type=group, matched_people=n, panel_people=panel_n,
                              mean_SVs_per_matched_person=c['matched_carrier_person_records']/n,
                              mean_introgressed_SVs_per_matched_person=c['introgressed_carrier_person_records']/n,
                              mean_SVs_per_full_panel_person=c['panel_carrier_person_records']/panel_n,
                              unresolved_matched_ALT_copies=c['unresolved_matched_ALT_copies'],
                              records_without_usable_location=c['records_without_usable_location']))
        allele_rows.extend(dict(sv_type=group, carrier_scope=s, **alleles[group,s]) for s in STRATA)
    combined_rows = []
    for scope in STRATA:
        insertions = alleles['INS',scope]['alleles']
        deletions = alleles['DEL',scope]['alleles']
        combined_rows.append(dict(carrier_scope=scope, INS_including_DUP=insertions, DEL=deletions,
                                  INS_plus_DEL=insertions+deletions, all_SVs=alleles['ALL',scope]['alleles']))
    for filename, table in [('segments.tsv',segment_rows), ('mean_per_person.tsv',mean_rows),
                            ('alleles_and_bp.tsv',allele_rows), ('ins_del_counts.tsv',combined_rows)]:
        write_tsv(out/filename, table)
        print(f'\n{filename}')
        print((out/filename).read_text().rstrip())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--panel', type=Path, default=Path.home()/'unified_popped_lenient_p70')
    parser.add_argument('--ashg', type=Path, default=Path.home()/'ashg_revised')
    parser.add_argument('--out', type=Path)
    parser.add_argument('--jobs', type=int, choices=range(1,33), default=4)
    parser.add_argument('--chromosomes', nargs='+', default=AUTOSOMES)
    args = parser.parse_args()
    chroms = args.chromosomes
    if len(set(chroms)) != len(chroms) or not set(chroms) <= set(AUTOSOMES):
        parser.error('Select distinct chromosomes from chr1 through chr22')
    os.umask(0o077)
    out = args.out or args.panel/'introgressed_sv_segment_summary'
    out.mkdir(parents=True, exist_ok=True)
    with (out/'.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        manifest = args.ashg/'00_inputs/cohort.tsv'
        cert = json.loads((manifest.parent/'complete.json').read_text())['outputs']
        if digest(manifest) != cert[manifest.name]:
            raise ValueError('ASHG cohort checksum mismatch')
        cohort = read_cohort(manifest)
        names = sorted(sample_header(args.panel/chroms[0]/f'{chroms[0]}.unified.vcf.gz'))
        matched = sorted(set(names).intersection(cohort.values()))
        if not matched:
            raise ValueError('No shared participants')
        params = dict(panel=str(args.panel), ashg=str(args.ashg), out=str(out), jobs=args.jobs,
                      chromosomes=chroms, panel_people=len(names), matched_people=len(matched),
                      grouping=GROUP, policy='full containment on observed carrying haplotype',
                      schema=SCHEMA, script_sha256=digest(__file__))
        print(json.dumps(params), flush=True)
        json_write(out/'parameters.json', params)
        tasks = [(args.panel,args.ashg,out,c,cohort,matched,names) for c in chroms]
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            results = list(pool.map(chromosome,tasks))
        summarize(out, results, len(matched), len(names))
        print(f'Results: {out}')


if __name__ == '__main__':
    main()
