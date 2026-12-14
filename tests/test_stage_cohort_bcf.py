from contextlib import ExitStack
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import pysam
from pysam import bcftools

from test_cohort_gp_sites import fixture
import stage_cohort_bcf as stage


# Only the cloud transport is replaced. Real BGZF, BCF, HTSlib and the
# production subprocess pipeline are exercised on the mixed six-file fixture.
GCLOUD = '''#!/usr/bin/env python3
import base64, json, os, sys, time
from pathlib import Path
import google_crc32c
root = Path(__file__).parent / "objects"
def path(uri):
    return root / uri.removeprefix("gs://").split("#")[0]
def payload(name):
    if name == "-":
        return sys.stdin.buffer.read()
    return (path(name) if name.startswith("gs://") else Path(name)).read_bytes()
def describe(p):
    if not p.exists():
        sys.exit("404 not found")
    data = p.read_bytes()
    print(json.dumps(dict(size=len(data), generation="123", crc32c=base64.b64encode(
        google_crc32c.Checksum(data).digest()).decode())))
args = sys.argv[2:]
if (root/"expect-overlap").exists():
    assert sorted(os.sched_getaffinity(0)) == json.loads((root/"expect-overlap").read_text())
    if args[0] == "cp" and args[-1] == "-" and ".chr2." in args[-2]:
        # The second chromosome cannot finish until the first has been
        # published. This would deadlock under the former wait-for-all rule.
        deadline = time.monotonic() + 60
        while not (root/"long-reads-phase-2-imputation-vwb/merged_100001/chr1.complete.json").exists():
            if time.monotonic() > deadline:
                sys.exit("first merge did not overlap sites generation")
            time.sleep(0.1)
if args[:2] == ["objects", "describe"]:
    describe(path(args[2]))
elif args[0] == "cat":
    assert args[1] == "--range=12345-" and args[2].endswith("#123")
    sys.stdout.buffer.write(payload(args[2])[12345:])
elif args[0] == "cp":
    src, dst = args[-2:]
    data = payload(src)
    if dst == "-":
        if (root/"expect-overlap").exists() and src.endswith((".chr1.bcf#123", "_0.chr1.vcf.gz#123")):
            sys.stdout.buffer.write(data[:12345])
            sys.exit("ERROR: (gcloud.storage.cp) Connection broken: IncompleteRead")
        sys.stdout.buffer.write(data)
    else:
        p = path(dst)
        assert "--if-generation-match=0" in args and not p.exists()
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
elif args[0] == "rm":
    assert "/_pending/" in args[1] and args[1].endswith("#123")
    path(args[1]).unlink()
else:
    raise ValueError(args)
'''


class StageCohort(unittest.TestCase):
    def test_follow_existing_sites_while_an_earlier_chromosome_is_pending(self):
        with tempfile.TemporaryDirectory() as dirname:
            root = Path(dirname)
            args = SimpleNamespace(sites=root)
            (root/"chr2.complete.json").write_text(json.dumps(dict(method=stage.sites.METHOD, sources=["pinned"])))
            pending = [1, 2]
            with (root/".lock").open("a") as lock:
                stage.fcntl.flock(lock, stage.fcntl.LOCK_EX)
                with patch.object(stage.sites, "inventory", return_value=["pinned"]):
                    stream = stage.existing_sites(args, pending, os.sched_getaffinity(0))
                    self.assertEqual(next(stream), 2)
                    self.assertEqual(pending, [1])
            self.assertEqual(list(stream), [])

    def test_combined_launcher_overlaps_and_limits_both_process_trees(self):
        with tempfile.TemporaryDirectory() as dirname:
            root = Path(dirname)
            cli = root/"gcloud"
            cli.write_text(GCLOUD.replace("/usr/bin/env python3", sys.executable))
            cli.chmod(0o700)
            objects = root/"objects"
            objects.mkdir()
            cpus = sorted(os.sched_getaffinity(0))[:8]
            (objects/"expect-overlap").write_text(json.dumps(cpus))
            for chrom in (1, 2):
                for i, uri in enumerate(stage.sites.uris(chrom)):
                    size = stage.sites.EXPECTED[i]
                    path = objects/uri[5:]
                    path.parent.mkdir(parents=True, exist_ok=True)
                    raw = root/"input.vcf"
                    raw.write_text(f"##fileformat=VCFv4.3\n##contig=<ID=chr{chrom},length=10000>\n"
                                   '##FORMAT=<ID=GP,Number=G,Type=Float,Description="Probabilities">\n'
                                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                                   + "\t".join(f"s{i}_{j}" for j in range(size))
                                   + f"\nchr{chrom}\t100\tx\tA\tG\t.\t.\t.\tGP" + "\t0,1,0"*size + "\n")
                    bcftools.view("-Ob" if i == 0 else "-Oz", "-o", str(path), str(raw), catch_stdout=False)
            cmd = [sys.executable, stage.__file__, "--run-sites", "--cpus", "8", "--sites", str(root/"sites"),
                   "--work", str(root/"work"), "--chromosomes", "1", "2"]
            env = dict(os.environ, PATH=f"{root}:{os.environ['PATH']}", OPENBLAS_NUM_THREADS="1")
            # Exercise a running wait-only launcher from the previous notebook cell.
            waiter_cmd = [*cmd[:2], "--wait", *cmd[3:]]
            with subprocess.Popen(waiter_cmd, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                                  text=True) as waiter:
                try:
                    deadline = time.monotonic() + 60
                    log = root/"work"/"run.log"
                    while not (log.exists() and "Waiting for the next sites receipt" in log.read_text()):
                        if waiter.poll() is not None or time.monotonic() > deadline:
                            self.fail("wait-only launcher did not start")
                        time.sleep(.1)
                    run = subprocess.run([*cmd, "--replace-idle-waiter"], env=env, capture_output=True,
                                         text=True, timeout=120)
                    self.assertIsNotNone(waiter.poll(), run.stderr)
                finally:
                    if waiter.poll() is None:
                        waiter.terminate()
            self.assertEqual(run.returncode, 0, run.stderr)
            # BCF and VCF.gz both recover once during summarization and once during merging.
            self.assertEqual(run.stderr.count("Recovered and verified"), 4, run.stderr)
            for chrom in (1, 2):
                receipt = json.loads((objects/stage.DEST[5:]/f"chr{chrom}.complete.json").read_text())
                self.assertEqual((receipt["samples"], receipt["records"]), (100001, 1))
            run = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=60)
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertEqual(run.stderr.count("reusing verified staged BCF"), 2, run.stderr)
            self.assertEqual(run.stderr.count("reusing verified sites VCF"), 2, run.stderr)

    def test_wait_skips_earlier_unfinished_chromosomes(self):
        with tempfile.TemporaryDirectory() as dirname:
            root = Path(dirname)
            args = SimpleNamespace(sites=root, chromosomes=[22, 1, 2], wait=True)
            (root/"chr2.complete.json").touch()
            stream = stage.ready_sites(args)
            self.assertEqual(next(stream), 2)
            (root/"chr1.complete.json").touch()
            (root/"chr22.complete.json").touch()
            self.assertEqual(list(stream), [22, 1])

    def test_full_sample_width(self):
        with tempfile.TemporaryDirectory() as dirname, ExitStack() as stack:
            root = Path(dirname)
            readers = []
            batches = {}
            for i, (label, size) in enumerate(zip(stage.sites.LABELS, stage.sites.EXPECTED)):
                names = [f"person_{i}_{j}" for j in range(size)]
                path = root/f"batch{i}.vcf"
                gt = "1|0" if i % 2 else "0|1"
                path.write_text("##fileformat=VCFv4.3\n##contig=<ID=chr1>\n"
                                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                                + "\t".join(names) + "\nchr1\t700\tx\tA\tG\t.\t.\t.\tGT" + ("\t"+gt)*size+"\n")
                readers.append(stack.enter_context(pysam.VariantFile(path)))
                hashes = sorted(hashlib.sha256(n.encode()).digest() for n in names)
                batches[label] = dict(records=1, contig="chr1", samples=size,
                                      sample_digest=hashlib.sha256(b"".join(hashes)).hexdigest())
            template = root/"sites.vcf"
            template.write_text('##fileformat=VCFv4.3\n##contig=<ID=chr1>\n'
                                '##INFO=<ID=N_BATCH,Number=1,Type=Integer,Description="Batches">\n'
                                '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t700\tx\tA\tG\t.\t.\tN_BATCH=6\n')
            bcf = root/"test.bcf"
            with pysam.VariantFile(template) as source:
                stats = stage.merge(readers, source, dict(batches=batches, sites_by_n_batch={6:1}),
                                    bcf, str(bcf)+".csi", 2)
            self.assertEqual(stats["samples"], 100001)
            with pysam.VariantFile(bcf) as file:
                row = next(file.fetch("chr1", 699, 700))
                self.assertEqual(len(row.samples), 100001)
                for i, size in enumerate(stage.sites.EXPECTED):
                    for j in [0, size-1]:
                        call = row.samples[f"person_{i}_{j}"]
                        self.assertTrue(call.phased)
                        self.assertEqual(call["GT"], (1,0) if i % 2 else (0,1))

    def test_stream_validate_publish_resume(self):
        with tempfile.TemporaryDirectory() as dirname, ExitStack() as stack:
            root = Path(dirname)
            cli = root/"gcloud"
            cli.write_text(GCLOUD.replace("/usr/bin/env python3", sys.executable))
            cli.chmod(0o700)
            stack.enter_context(patch.dict(os.environ, PATH=f"{root}:{os.environ['PATH']}"))
            stack.enter_context(patch.object(stage.sites, "EXPECTED", [1]*6))
            parts = []
            sources = []
            originals = {}
            for i, (label, uri) in enumerate(zip(stage.sites.LABELS, stage.sites.uris(1))):
                fixture(root, i)
                raw = root/f"input{i}.vcf"
                data = raw.read_text().splitlines()
                j = next(j for j, line in enumerate(data) if line.startswith("#CHROM"))
                data[j:j] = ['##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
                             '##FORMAT=<ID=DS,Number=A,Type=Float,Description="Dosage">',
                             '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Depth">',
                             '##FORMAT=<ID=FT,Number=1,Type=String,Description="Filter">']
                for j, line in enumerate(data):
                    if not line.startswith("#"):
                        cols = line.split("\t")
                        gt = ["1|0", "0/1", "./.", "0", "0|0", "1/1"][i]
                        cols[8:] = ["GT:GP:DS:FT", f"{gt}:{cols[9]}:0.{i}23456789:q" + "a"*i]
                        if i % 2:
                            cols[8] += ":AD"
                            cols[9] += ":1,123456"
                        data[j] = "\t".join(cols)
                raw.write_text("\n".join(data)+"\n")
                obj = root/"objects"/uri[5:]
                obj.parent.mkdir(parents=True, exist_ok=True)
                bcftools.view("-Ob" if i == 0 else "-Oz", "-o", str(obj), str(raw), catch_stdout=False)
                originals[i] = obj
                with obj.open("rb") as f:
                    meta = dict(uri=uri, generation="123", **stage.fingerprint(f))
                sources.append(meta)
                stats, hashes = root/f"{i}.gz", root/f"{i}.hashes"
                batch = stage.sites.summarize(obj, 1, stats, hashes, label, 1)
                parts.append((stats, hashes, dict(source=meta, **batch)))
            template = root/"chr1.cohort.sites.vcf.gz"
            hist = stage.sites.combine(parts, template)
            receipt = dict(sites_by_n_batch=hist, sources=sources, method=stage.sites.METHOD,
                           batches={k: p[2] for k, p in zip(stage.sites.LABELS, parts)},
                           output_sha256=stage.sites.checksum(template),
                           index_sha256=stage.sites.checksum(Path(str(template)+".csi")))
            (root/"chr1.complete.json").write_text(json.dumps(receipt))
            args = SimpleNamespace(sites=root, work=root, compression_threads=2)
            # A bad pinned source checksum can surface after all its rows have
            # been decoded. It must prevent publication even at that point.
            valid = json.dumps(receipt)
            receipt["sources"][0]["crc32c"] = "corrupt"
            (root/"chr1.complete.json").write_text(json.dumps(receipt))
            bucket = root/"objects"/stage.DEST[5:]
            with self.assertRaises(subprocess.CalledProcessError):
                stage.stage(args, 1, None)
            self.assertFalse((bucket/"chr1.complete.json").exists())
            self.assertFalse(list(bucket.rglob("*.bcf")))
            (root/"chr1.complete.json").write_text(valid)
            # Interrupt after promoting the validated BCF, before uploading
            # its index. Resume from the checked stream without reading inputs.
            publish = stage.publish
            def interrupt(source, uri, expected):
                if uri.endswith(".bcf.csi"):
                    raise OSError("interrupted index upload")
                return publish(source, uri, expected)
            with patch.object(stage, "publish", side_effect=interrupt):
                with self.assertRaisesRegex(OSError, "interrupted index"):
                    stage.stage(args, 1, None)
            self.assertFalse((bucket/"chr1.complete.json").exists())
            with patch.object(stage, "build", side_effect=AssertionError("unexpected rebuild")):
                order = stage.stage(args, 1, None)
            self.assertEqual(order, stage.stage(args, 1, order))
            merged = bucket/"cohort_100001.chr1.bcf"
            self.assertFalse(list((bucket/"_pending").rglob("*.bcf")))
            with pysam.VariantFile(merged) as out, pysam.VariantFile(template) as sites:
                rows = {r.id: r for r in out.fetch("chr1")}
                self.assertEqual(len(rows), 5)
                self.assertEqual(list(out.header.samples), [f"s{i}" for i in range(6)])
                for r in sites:
                    got = rows[r.id]
                    self.assertEqual((got.alleles, got.stop, dict(got.info)), (r.alleles, r.stop, dict(r.info)))
                for i, obj in originals.items():
                    name = f"s{i}"
                    with pysam.VariantFile(obj) as orig:
                        for r in orig:
                            old, new = r.samples[name], rows[r.id].samples[name]
                            self.assertEqual(old.phased, new.phased)
                            for k in r.format:
                                self.assertEqual(old[k], new[k], (i, r.id, k))
                for i in [0, 1, 2, 3, 5]:
                    self.assertEqual(rows["unique"].samples[f"s{i}"]["GT"], (None, None))
                self.assertEqual(rows["del_A"].samples["s0"]["AD"], (None,))
                self.assertEqual([r.id for r in out.fetch("chr1", 129, 130) if r.pos == 130], ["unique"])
            with merged.open("ab") as f:
                f.write(b"bad")
            with self.assertRaisesRegex(ValueError, "integrity mismatch"):
                stage.stage(args, 1, order)
