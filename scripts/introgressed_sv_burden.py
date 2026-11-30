# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=2,<3", "pysam==0.24.1", "google-crc32c==1.8.0", "isal==1.9.1"]
# ///
"""Observed phased SV burden inside ASHG called introgressed tracts, GRCh38."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import fcntl
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
from time import monotonic

import numpy as np
from isal import igzip

from build_unified_sv_panel import info_dict, profile, write_tsv
from median_sv_per_person import sample_header
from phase_singletons import digest, identity, json_write

STRIDE = 1 << 32  # Disjoint chromosome-coordinate ranges for different haplotypes.
METRICS = ('sv_alleles', 'unique_reference_span_bp', 'unique_alt_payload_bp',
           'unique_reference_bp_including_boundary_overlap')
SCHEMA = 1
SIMPLE = ('simple_DEL', 'simple_INS')
INFO_FIELD = re.compile(rb'^(?:[^\t]*\t){7}([^\t]*)\t')


def read_cohort(path):
    with path.open() as handle:
        rows = {}
        names = set()
        for r in csv.DictReader(handle, delimiter='\t'):
            i, name = int(r['sample_index']), r['sample_id']
            if not name or i in rows or name in names:
                raise ValueError('Empty or duplicate cohort identity')
            rows[i] = name
            names.add(name)
    if set(rows) != set(range(len(rows))) or not rows:
        raise ValueError('Expected consecutive ASHG sample indices')
    return rows


def tract_arrays(path, chrom, cohort, matched):
    # The ASHG writer sorts and unions intervals within sample_index and hap.
    indices = {name: i for i, name in enumerate(matched)}
    starts, ends = [], []
    with gzip.open(path, 'rt') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            name = cohort[int(row['sample_index'])]
            a, b, slot = int(row['start']), int(row['end']), int(row['hap'])
            if (row['chrom'] != chrom or slot not in (1, 2) or not 0 <= a < b < STRIDE
                    or int(row['length_bp']) != b-a):
                raise ValueError(f'Invalid tract in {path}')
            if name in indices:
                offset = (2*indices[name]+slot-1) * STRIDE
                starts.append(offset+a)
                ends.append(offset+b)
    return merge_intervals(np.array(starts, dtype='i8'), np.array(ends, dtype='i8'))


def merge_intervals(starts, ends):
    if not starts.size:
        return starts, ends
    order = starts.argsort(kind='stable')
    starts = starts[order]
    ends = np.maximum.accumulate(ends[order])
    new = np.r_[True, starts[1:] > ends[:-1]]
    return starts[new], ends[np.r_[new[1:], True]]


def carrier_slots(fmt, tail, n, order):
    """Return placed ALT slots and sample indices for unplaceable ALT copies."""
    if fmt.split(b':', 1)[0] != b'GT':
        raise ValueError('Expected leading GT')
    raw = re.sub(rb':[^\t]*', b'', tail) if b':' in fmt else tail
    data = np.frombuffer(raw, dtype='u1')
    if len(data) == 4*n-1 and np.all(data[3::4] == 9):
        left, sep, right = data[::4][order], data[1::4][order], data[2::4][order]
        if (not np.all((sep == 124) | (sep == 47))
                or not np.all((left == 46) | (left == 48) | (left == 49))
                or not np.all((right == 46) | (right == 48) | (right == 49))):
            raise ValueError('Invalid diploid biallelic GT')
        resolved = (sep == 124) | (left == right)
        a, b = left == 49, right == 49
        return (np.r_[2*np.flatnonzero(a & resolved), 2*np.flatnonzero(b & resolved)+1],
                np.flatnonzero((a | b) & ~resolved))
    fields = raw.split(b'\t')
    if len(fields) != n:
        raise ValueError('GT sample count mismatch')
    haps, unknown = [], []
    for i, col in enumerate(order):
        gt = fields[col]
        if gt in (b'.', b'0', b'1'):
            if gt == b'1':
                unknown.append(i)
            continue
        if not re.fullmatch(rb'[.01][|/][.01]', gt):
            raise ValueError('Unexpected ploidy or allele index')
        if gt[1] == 124 or gt[0] == gt[2]:
            if gt[0] == 49:
                haps.append(2*i)
            if gt[2] == 49:
                haps.append(2*i+1)
        elif b'1' in gt:
            unknown.append(i)
    return np.asarray(haps, dtype='i8'), np.asarray(unknown, dtype='i8')


def phased_carriers(fmt, tail, n, order):
    haps, unresolved = carrier_slots(fmt, tail, n, order)
    return haps, len(unresolved)


def tract_candidates(haps, a, b, tracts):
    """First overlapping tract ID per carrier, with a full-containment flag."""
    starts, ends = tracts
    offsets = haps * STRIDE
    first = np.searchsorted(ends, offsets+a, side='right')
    valid = first < len(ends)
    haps, offsets, first = haps[valid], offsets[valid], first[valid]
    overlap = starts[first] < offsets+b
    haps, offsets, first = haps[overlap], offsets[overlap], first[overlap]
    contained = (starts[first] <= offsets+a) & (ends[first] >= offsets+b)
    return haps, first, contained


def placed_in_tracts(haps, span, point, tracts):
    starts, ends = tracts
    a, b = span if span else (point, point+1)
    haps, first, contained = tract_candidates(haps, a, b, tracts)
    offsets = haps * STRIDE
    partial = ~contained
    fragments = []
    idx, off = first[partial], offsets[partial]
    while len(idx):
        fragments.append((np.maximum(off+a, starts[idx]), np.minimum(off+b, ends[idx])))
        idx += 1
        valid = idx < len(starts)
        idx, off = idx[valid], off[valid]
        more = starts[idx] < off+b
        idx, off = idx[more], off[more]
    return haps[contained], int(partial.sum()), fragments


def reference_bp(starts, ends, nlanes):
    starts, ends = merge_intervals(starts, ends)
    lengths = np.zeros(nlanes, dtype='i8')
    np.add.at(lengths, starts//STRIDE, ends-starts)
    return lengths


def metrics(events, fragments, n):
    # One additional lane contains a cohort-wide union, irrespective of carrier count.
    lanes = np.zeros((len(METRICS), 2*n+1), dtype='i8')
    people = np.zeros(n, dtype='i8')
    span_starts, span_ends = [], []
    payloads = defaultdict(list)
    positions = set()
    for pos, span, point, payload, haps in events:
        lanes[0, haps] += 1
        people[np.unique(haps//2)] += 1
        positions.add(pos)
        if span:
            offsets = np.r_[haps, 2*n] * STRIDE
            span_starts.append(offsets + span[0])
            span_ends.append(offsets + span[1])
        if payload:
            payloads[point, payload].append(haps)
    lanes[0, -1] = len(events)
    full_starts = full_ends = np.empty(0, dtype='i8')
    if span_starts:
        full_starts, full_ends = merge_intervals(np.concatenate(span_starts), np.concatenate(span_ends))
        np.add.at(lanes[1], full_starts//STRIDE, full_ends-full_starts)
    lanes[3] = lanes[1]
    if fragments:
        start = np.concatenate([a for a, _ in fragments])
        end = np.concatenate([b for _, b in fragments])
        lanes[3] = reference_bp(np.r_[full_starts, start, 2*n*STRIDE + start%STRIDE],
                                np.r_[full_ends, end, 2*n*STRIDE + end%STRIDE], 2*n+1)
    for (_, sequence), carriers in payloads.items():
        haps = carriers[0] if len(carriers) == 1 else np.unique(np.concatenate(carriers))
        lanes[2, haps] += len(sequence)
        lanes[2, -1] += len(sequence)
    return lanes, people, len(positions)


class VerifiedInput(io.RawIOBase):
    """Hash compressed bytes as the gzip decoder consumes them."""
    def __init__(self, source, chrom):
        super().__init__()
        self.source = source
        self.chrom = chrom
        self.size = os.fstat(source.fileno()).st_size
        self.checksum = hashlib.sha256()
        self.bytes_read = 0
        self.last_report = monotonic()

    def readable(self):
        return True

    def readinto(self, buf):
        count = self.source.readinto(buf)
        self.checksum.update(memoryview(buf)[:count])
        self.bytes_read += count
        if monotonic() - self.last_report >= 60:
            print(f'{self.chrom}: read {100*self.bytes_read/self.size:.1f}% of compressed VCF', flush=True)
            self.last_report = monotonic()
        return count


def sv_lines(path, chrom, expected_sha):
    with path.open('rb') as source:
        reader = VerifiedInput(source, chrom)
        with io.BufferedReader(reader, buffer_size=1024*1024) as compressed, igzip.open(compressed, 'rb') as vcf:
            for line in vcf:
                if line.startswith(b'#'):
                    continue
                info = INFO_FIELD.match(line)
                if info and line.find(b'UP_KEY=', *info.span(1)) >= 0:
                    yield line.rstrip(b'\r\n')
        if reader.bytes_read != reader.size or reader.checksum.hexdigest() != expected_sha:
            raise ValueError(f'{chrom}: unified VCF checksum mismatch')


def scan(path, chrom, names, order, tracts, expected, expected_sha, simple_only):
    observed = Counter()
    qc = defaultdict(Counter)
    groups = defaultdict(list)
    fragments = defaultdict(list)
    for line in sv_lines(path, chrom, expected_sha):
        fields = line.split(b'\t', 8)
        tags = info_dict(fields[7].decode())
        if 'UP_KEY' not in tags:
            continue
        pos = int(fields[1])
        if fields[0].decode() != chrom:
            raise ValueError(f'Unexpected contig in {path}')
        kind, _, span, payload, key = profile(pos, fields[3].decode(), fields[4].decode(),
                                              tags, already_sv=True)
        observed[kind] += 1
        if simple_only and kind not in SIMPLE:
            continue
        fmt, tail = fields[8].split(b'\t', 1)
        haps, unknown = phased_carriers(fmt, tail, len(names), order)
        counts = qc[kind]
        counts['panel_records'] += 1
        counts['unplaceable_ALT_copies'] += unknown
        if not span and not payload and kind != 'symbolic_INS':
            counts['unlocated_records'] += 1
            counts['unlocated_placed_ALT_copies'] += len(haps)
            continue
        point = key[0]
        hits, partial, pieces = placed_in_tracts(haps, span, point, tracts)
        fragments[kind].extend(pieces)
        counts['boundary_crossing_ALT_copies'] += partial
        if len(hits):
            groups[kind].append((pos, span, point, payload, hits))
    if observed != Counter(expected):
        raise ValueError(f'{chrom}: scanned SV class counts disagree with completed panel')
    return groups, fragments, qc


def chromosome(task):
    panel, ashg, out, chrom, cohort, matched, simple_only = task
    path = panel/chrom/f'{chrom}.unified.vcf.gz'
    cert = json.loads((path.parent/'done.json').read_text())['artifacts']
    stats = path.parent/'stats.json'
    if digest(stats) != cert[stats.name]:
        raise ValueError(f'{chrom}: panel stats checksum mismatch')
    names = sample_header(path)
    columns = {s: i for i, s in enumerate(names)}
    if set(columns).intersection(cohort.values()) != set(matched):
        raise ValueError(f'{chrom}: matched sample set differs from chr1')
    order = np.array([columns[s] for s in matched])
    tract = ashg/'01_hotspots'/'arrays'/f'{chrom}.tracts.tsv.gz'
    sha = digest(tract)
    tract_cert = json.loads((ashg/'01_hotspots/complete.json').read_text())['outputs']
    if sha != tract_cert['arrays/'+tract.name]:
        raise ValueError(f'{chrom}: tract checksum mismatch')
    signature = dict(schema=SCHEMA, panel=identity(path), panel_sha=cert[path.name],
                     panel_stats_sha=cert[stats.name], tracts=str(tract), tracts_sha=sha,
                     cohort_sha=digest(ashg/'00_inputs/cohort.tsv'))
    full_signature = signature
    if simple_only:
        signature = dict(signature, classes=list(SIMPLE))
    cache, marker = out/f'{chrom}.npz', out/f'{chrom}.json'
    if cache.is_file() and marker.is_file():
        saved = json.loads(marker.read_text())
        if saved['signature'] == signature and saved['sha256'] == digest(cache):
            print(f'Reused {chrom}', flush=True)
            return
    if simple_only:
        full_marker = out.parent/marker.name
        full_cache = out.parent/cache.name
        if full_marker.is_file() and full_cache.is_file():
            saved = json.loads(full_marker.read_text())
            if saved['signature'] == full_signature and saved['sha256'] == digest(full_cache):
                with np.load(full_cache, allow_pickle=False) as data:
                    select = np.isin(data['labels'], SIMPLE)
                    arrays = {k: data[k][select] for k in ('labels','lanes','people','positions')}
                    arrays.update(tract_bp=data['tract_bp'], cohort_tract_bp=data['cohort_tract_bp'])
                tmp = cache.with_suffix('.tmp.npz')
                np.savez_compressed(tmp, **arrays)
                tmp.replace(cache)
                qc = {k:v for k,v in saved['qc'].items() if k in SIMPLE}
                json_write(marker, dict(signature=signature, sha256=digest(cache), qc=qc))
                print(f'Reused full-run simple classes for {chrom}', flush=True)
                return
    print(f'Scanning {chrom}', flush=True)
    expected = {r['sv_class']: r['allele_records'] for r in json.loads(stats.read_text())['rows']
                if r['source'] == 'combined' and r['sv_class'] != 'ALL'
                and not r['sv_class'].endswith('_literal_and_symbolic')}
    tracts = tract_arrays(tract, chrom, cohort, matched)
    groups, fragments, qc = scan(path, chrom, names, order, tracts, expected, cert[path.name], simple_only)
    print(f'{chrom}: verified VCF, summarizing SVs', flush=True)
    keys = sorted(expected)
    categories = {k: [k] for k in keys}
    if simple_only:
        categories = {k:[k] for k in SIMPLE if k in expected}
    else:
        categories['ALL'] = keys
        for typ in ('DEL', 'INS'):
            kinds = [k for k in keys if k in ('simple_'+typ, 'symbolic_'+typ)]
            if kinds:
                categories[typ+'_literal_and_symbolic'] = kinds
    labels = sorted(categories)
    n = len(matched)
    results = []
    for label in labels:
        kinds = categories[label]
        results.append(metrics([e for k in kinds for e in groups[k]],
                               [piece for k in kinds for piece in fragments[k]], n))
    tract_bp = reference_bp(*tracts, 2*n)
    cohort_tract_bp = int(reference_bp(tracts[0]%STRIDE, tracts[1]%STRIDE, 1)[0])
    tmp = cache.with_suffix('.tmp.npz')
    np.savez_compressed(tmp, labels=labels, lanes=np.asarray([v[0] for v in results], dtype='i8').reshape(len(labels),len(METRICS),2*n+1),
                        people=np.asarray([v[1] for v in results], dtype='i8').reshape(len(labels),n), positions=[v[2] for v in results],
                        tract_bp=tract_bp, cohort_tract_bp=cohort_tract_bp)
    tmp.replace(cache)
    json_write(marker, dict(signature=signature, sha256=digest(cache), qc=qc))
    print(f'Completed {chrom}', flush=True)


def reduce_results(out, chroms, matched, simple_only):
    n = len(matched)
    sums = defaultdict(lambda: np.zeros((len(METRICS), 2*n+1), dtype='i8'))
    people = defaultdict(lambda: np.zeros(n, dtype='i8'))
    positions = Counter()
    total_tracts = np.zeros(2*n, dtype='i8')
    total_cohort_bp = 0
    summary, qc = [], []
    all_classes = set(SIMPLE) if simple_only else set()
    for chrom in chroms:
        with np.load(out/f'{chrom}.npz', allow_pickle=False) as data:
            all_classes.update(data['labels'].tolist())
    all_classes = sorted(all_classes)
    pooled_values = defaultdict(list)
    tract_masks = []
    details = out/'per_haplotype.tsv.gz'
    tmp = out/'per_haplotype.partial.tsv.gz'
    with gzip.open(tmp, 'wt', compresslevel=3) as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['scope', 'sample_id', 'hap', 'sv_class', 'tract_bp', *METRICS])

        def report(scope, kind, lanes, persons, pos, tracts, covered):
            row = dict(scope=scope, sv_class=kind, matched_people=n, hap_slots=2*n,
                       hap_slots_with_tract=int((tracts>0).sum()), cohort_unique_tract_bp=covered,
                       cohort_sv_positions=int(pos), median_SVs_per_person=float(np.median(persons)),
                       median_tract_bp_per_hap=float(np.median(tracts)),
                       median_SVs_per_hap_with_tract=(float(np.median(lanes[0, :-1][tracts > 0]))
                                                      if np.any(tracts > 0) else 'NA'))
            for metric, values in zip(METRICS, lanes):
                row['cohort_'+metric] = int(values[-1])
                for label, v in zip(('p25','median','p75'), np.percentile(values[:-1], [25,50,75])):
                    row[label+'_per_hap_'+metric] = float(v)
            summary.append(row)
            writer.writerows((scope, matched[i//2], i%2+1, kind, int(tracts[i]),
                              *lanes[:,i].tolist()) for i in range(2*n))

        for chrom in chroms:
            with np.load(out/f'{chrom}.npz', allow_pickle=False) as data:
                tracts = data['tract_bp']
                covered = int(data['cohort_tract_bp'])
                total_tracts += tracts
                total_cohort_bp += covered
                tract_masks.append(tracts > 0)
                records = dict(zip(data['labels'], zip(data['lanes'], data['people'], data['positions'])))
                for k in all_classes:
                    if k in records:
                        lanes, persons, pos = records[k]
                    else:
                        lanes, persons, pos = np.zeros_like(sums[k]), np.zeros(n, dtype='i8'), 0
                    pooled_values[k].append(lanes[:, :-1])
                    sums[k] += lanes
                    people[k] += persons
                    positions[k] += int(pos)
                    report(chrom, k, lanes, persons, pos, tracts, covered)
            for k, counts in json.loads((out/f'{chrom}.json').read_text())['qc'].items():
                qc.append(dict(chrom=chrom, sv_class=k,
                               **{'unlocated_records': 0, 'unlocated_placed_ALT_copies': 0, **counts}))
        for k in sorted(sums):
            report('all_selected_chromosomes', k, sums[k], people[k], positions[k], total_tracts, total_cohort_bp)
    tmp.replace(details)
    positive = np.concatenate(tract_masks)
    pooled = []
    for k, parts in pooled_values.items():
        values = np.concatenate(parts, axis=1)
        for label, selected in [('all_matched', values), ('with_called_tract', values[:, positive])]:
            row = dict(sv_class=k, denominator=label, chromosome_haplotypes=selected.shape[1])
            for metric, observed in zip(METRICS, selected):
                quantiles = np.percentile(observed, [25, 50, 75]) if len(observed) else ['NA']*3
                for q, value in zip(('p25','median','p75'), quantiles):
                    row[q+'_'+metric] = value
            pooled.append(row)
    write_tsv(out/'chromosome_haplotype_medians.tsv', pooled)
    write_tsv(out/'summary.tsv', summary)
    write_tsv(out/'placement_qc.tsv', qc)
    print('Median across chromosome haplotypes; denominator with_called_tract excludes copies with zero tract bp.')
    columns = ['sv_class','denominator','chromosome_haplotypes', *['median_'+m for m in METRICS]]
    print('\t'.join(columns))
    for row in pooled:
        print('\t'.join(str(row[k]) for k in columns))
    print('Totals across the selected chromosomes')
    columns = ['sv_class','cohort_sv_alleles','median_SVs_per_person',
               'cohort_unique_reference_span_bp','cohort_unique_alt_payload_bp']
    print('\t'.join(columns))
    for row in summary:
        if row['scope'] == 'all_selected_chromosomes':
            print('\t'.join(str(row[k]) for k in columns))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--panel', type=Path, default=Path.home()/'unified_popped_lenient_p70')
    parser.add_argument('--ashg', type=Path, default=Path.home()/'ashg_revised')
    parser.add_argument('--out', type=Path, help='Full-run output root; simple-only results go in its simple_only subdirectory')
    parser.add_argument('--simple-only', action='store_true',
                        help='Summarize simple_DEL and simple_INS, reusing validated full-scan checkpoints')
    parser.add_argument('--jobs', type=int, choices=range(1,33), default=4)
    parser.add_argument('--chromosomes', nargs='+', default=[f'chr{i}' for i in range(1,22)])
    args = parser.parse_args()
    os.umask(0o077)
    chroms = args.chromosomes
    if len(set(chroms)) != len(chroms) or not set(chroms) <= {f'chr{i}' for i in range(1,22)}:
        parser.error('Expected distinct chromosomes from chr1 to chr21')
    out = args.out or args.panel/'introgressed_sv_burden'
    if args.simple_only:
        out = out/'simple_only'
    out.mkdir(parents=True, exist_ok=True)
    with (out/'.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        manifest = args.ashg/'00_inputs/cohort.tsv'
        cert = json.loads((manifest.parent/'complete.json').read_text())['outputs']
        if digest(manifest) != cert[manifest.name]:
            raise ValueError('ASHG cohort checksum mismatch')
        cohort = read_cohort(manifest)
        panel_names = sample_header(args.panel/chroms[0]/f'{chroms[0]}.unified.vcf.gz')
        matched = sorted(set(panel_names).intersection(cohort.values()))
        if not matched:
            raise ValueError('No shared sample IDs in panel and tract cohort')
        params = dict(panel=str(args.panel), ashg=str(args.ashg), out=str(out), chromosomes=chroms,
                      jobs=args.jobs, simple_only=args.simple_only, schema=SCHEMA, script_sha256=digest(__file__),
                      tract_manifest_people=len(cohort), panel_people=len(panel_names),
                      matched_people=len(matched), method='full containment on ALT-carrying GT slot')
        print(json.dumps(params), flush=True)
        json_write(out/'parameters.json', params)
        tasks = [(args.panel,args.ashg,out,c,cohort,matched,args.simple_only) for c in chroms]
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(chromosome, tasks))
        reduce_results(out, chroms, matched, args.simple_only)
        print(f'Results: {out}')


if __name__ == '__main__':
    main()
