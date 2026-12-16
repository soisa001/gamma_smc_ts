from contextlib import ExitStack
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import pysam
from pysam import bcftools

from test_stage_cohort_bcf import GCLOUD, fixture, stage, checkpoint
import indexed_bgzf
import indexed_cohort_bcf as indexed


class IndexedWindows(unittest.TestCase):
    def test_bounded_range_recovers_after_incomplete_read(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cli = root/"gcloud"
            cli.write_text("""#!/usr/bin/env python3
import sys
assert sys.argv[4] == 'gs://mock/a.bcf#75'
if sys.argv[3] == '--range=100-109':
    sys.stdout.buffer.write(b'1234')
    sys.exit(1)
assert sys.argv[3] == '--range=104-109'
sys.stdout.buffer.write(b'567890')
""")
            cli.chmod(0o700)
            meta = dict(uri="gs://mock/a.bcf", generation="75", size=300)
            with patch.dict(os.environ, PATH=f"{root}:{os.environ['PATH']}"), patch.object(indexed_bgzf.time, "sleep"):
                self.assertEqual(b"".join(indexed_bgzf.byte_range(meta, 100, 110)), b"1234567890")

    def test_partial_blocks_and_pinned_ranges(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"blocks.gz"
            raw = bytes(range(256))*900
            with pysam.BGZFile(str(path), "wb") as f:
                f.write(raw)
            data = path.read_bytes()
            with pysam.BGZFile(str(path), "rb") as f:
                for start, stop in [(0, 12), (10, 30), (75, 200000), (65537, 210000)]:
                    f.seek(0)
                    f.read(start)
                    lo = f.tell()
                    f.read(stop-start)
                    hi = f.tell()
                    out = io.BytesIO()
                    def split_range(src, a, b):
                        return [data[a:min(a+9,b)], data[min(a+9,b):b]]
                    with patch.object(indexed_bgzf, "byte_range", side_effect=split_range):
                        indexed_bgzf.copy_span({"size": len(data)}, lo, hi, out)
                    self.assertEqual(gzip.decompress(out.getvalue()), raw[start:stop])

    def test_scratch_estimates_include_queued_and_active_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = dict(folder=str(root/"chr1"/"indexed"/"key"), windows=[dict(count=10)])
            for number, size in enumerate([25, 50]):
                part = indexed.window_dir(plan, number)
                part.mkdir(parents=True)
                (part/"part.bgzf").write_bytes(b"x"*size)
            states = {1: dict(plan=plan)}
            running = {0: ("merge", 1, 0), 1: ("upload", 1, 1)}
            self.assertEqual(indexed.disk_reservations(root, states, running, 10), (150, 75))

    def test_legacy_prefix_and_out_of_order_windows_survive_restart(self):
        with tempfile.TemporaryDirectory() as tmp, ExitStack() as stack:
            root = Path(tmp)
            cli = root/"gcloud"
            cli.write_text(GCLOUD.replace("/usr/bin/env python3", sys.executable))
            cli.chmod(0o700)
            stack.enter_context(patch.dict(os.environ, PATH=f"{root}:{os.environ['PATH']}"))
            stack.enter_context(patch.object(stage.sites, "EXPECTED", [1]*6))
            order = hashlib.sha256()
            for i, uri in enumerate(stage.sites.uris(1)):
                obj = root/"objects"/uri[5:]
                obj.parent.mkdir(exist_ok=True, parents=True)
                fixture(root, i)
                raw = root/f"input{i}.vcf"
                content = raw.read_text().replace("length=100000>", "length=90000000>")
                for old, new in [(110, 20000000), (120, 20000001), (130, 60000001)]:
                    content = content.replace(f"chr1\t{old}\t", f"chr1\t{new}\t")
                raw.write_text(content.replace("END=300;", "END=35000000;"))
                bcftools.view("-Ob" if not i else "-Oz", "-o", str(obj), str(raw), catch_stdout=False)
                bcftools.index("-c" if not i else "-t", str(obj), catch_stdout=False)
                order.update(hashlib.sha256(f"s{i}".encode()).digest())
            args = SimpleNamespace(work=root, sites=root, out=root, compression_threads=4,
                                   reserve_bytes=0, reserve_gib=0, project=None, workers=6)
            stage.sites.run_chrom(args, 1)
            save = checkpoint.save_part
            def stop_at_first(prefix, folder, part):
                save(prefix, folder, part)
                raise InterruptedError("simulate change of launcher")
            with patch.object(checkpoint, "save_part", side_effect=stop_at_first):
                with self.assertRaises(InterruptedError):
                    checkpoint.checkpoint_chrom(args, 1, order.hexdigest())
            plan, parts = indexed.prepare(args, 1, order.hexdigest())
            self.assertEqual(list(parts), [0])
            self.assertEqual([w["window"] for w in plan["windows"]], [0, 1, 3])
            indexed.merge_window(plan, 2)
            indexed.validate_upload(plan, 2)
            plan, parts = indexed.prepare(args, 1, order.hexdigest())
            self.assertEqual(list(parts), [0, 2])
            indexed.merge_window(plan, 1)
            self.assertTrue(indexed.resume_upload(plan, 1))
            with patch.object(stage, "publish", side_effect=OSError("upload interrupted")):
                with self.assertRaisesRegex(OSError, "upload interrupted"):
                    indexed.validate_upload(plan, 1)
            indexed.validate_upload(plan, 1)
            parts[1] = indexed.load_window(plan, plan["windows"][1])
            indexed.finalize(plan, parts)
            bucket = root/"objects"/stage.DEST[5:]
            self.assertFalse(any(p.is_file() for p in (bucket/"_checkpoints").rglob("*")))
            self.assertEqual(json.loads((bucket/"chr1.complete.json").read_text())["records"], 5)
            with pysam.VariantFile(bucket/"cohort_100001.chr1.bcf") as f:
                self.assertEqual([r.id for r in f], ["del_A", "del_B", "ins", "tri", "unique"])
                self.assertEqual([r.id for r in f.fetch("chr1", 20000000, 20000001)], ["del_B", "tri"])
                row, = f.fetch("chr1", 60000000, 60000001)
                self.assertEqual(row.samples["s4"]["GP"], (0, 1, 0))
                self.assertIsNone(row.samples["s1"]["GP"][0])
            self.assertIsNone(indexed.prepare(args, 1, order.hexdigest()))
