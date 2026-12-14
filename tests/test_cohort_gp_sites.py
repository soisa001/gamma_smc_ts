import base64
import contextlib
import fcntl
import gzip
import io
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import google_crc32c
import numpy as np
import pysam
from pysam import bcftools

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import cohort_gp_sites as sites


def fixture(folder, index):
    header = [
        "##fileformat=VCFv4.3", "##contig=<ID=chr1,length=100000>",
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">',
        '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Length">',
        '##INFO=<ID=ID,Number=1,Type=String,Description="Atomic">',
        '##FORMAT=<ID=GP,Number=G,Type=Float,Description="Probabilities">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts" + str(index)]
    gp = ["1,0,0", "0,1,0", "0,0,1", "0,0.5,0.5", "0.25,0.5,0.25", "."][index]
    suffix = "END=200;SVTYPE=DEL;SVLEN=-100;ID=event1" if index else "."
    rows = [[100, "del_A", "N", "<DEL>", ".", "PASS", suffix, "GP", gp],
            [100, "del_B", "N", "<DEL>", ".", "PASS", "END=300;SVTYPE=DEL;SVLEN=-200;ID=event2", "GP", "1,0,0"]]
    if index % 2:
        rows.reverse()
    rows.extend([[110, "ins", "A", "A" + "T"*9000, ".", ".", "SVTYPE=INS;SVLEN=9000", "GP", "."],
                 [120, "tri", "C", "A,G", ".", ".", ".", "GP", "0,0,0,0,1,0"]])
    if index == 4:
        rows.append([130, "unique", "G", "A", ".", ".", ".", "GP", "0,1,0"])
    file = folder / f"input{index}.vcf"
    file.write_text("\n".join(header + ["chr1\t"+"\t".join(map(str,row)) for row in rows])+"\n")
    out = folder / ("cohort.bcf" if index == 0 else f"ts{index}.vcf.gz")
    bcftools.view("-Ob" if index == 0 else "-Oz", "-o", str(out), str(file), catch_stdout=False)
    return out.read_bytes()


class CohortSitesTest(unittest.TestCase):
    def test_resume_incomplete_read_at_exact_compressed_offset(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            data = fixture(root, 0)
            (root/"object").write_bytes(data)
            meta = dict(uri="gs://fixture/input.bcf", generation="123", size=len(data),
                        crc32c=base64.b64encode(google_crc32c.Checksum(data).digest()).decode())
            cli = root/"gcloud"
            cli.write_text("""#!/usr/bin/env python3
from pathlib import Path
import sys
data = Path(__file__).with_name("object").read_bytes()
args = sys.argv[1:]
source = "gs://fixture/input.bcf#123"
if args == ["storage", "cp", "--do-not-decompress", source, "-"]:
    sys.stdout.buffer.write(data[:37])
    sys.exit("ERROR: (gcloud.storage.cp) Connection broken: IncompleteRead(37 bytes read)")
if args == ["storage", "cat", "--range=37-", source]:
    sys.stdout.buffer.write(data[37:-7])
    sys.exit(0)  # Short success is still a truncated read.
assert args == ["storage", "cat", f"--range={len(data)-7}-", source], args
sys.stdout.buffer.write(data[-7:])
""")
            cli.chmod(0o700)
            sink = io.BytesIO()
            with patch.dict(os.environ, PATH=f"{root}:{os.environ['PATH']}"), patch.object(sites.time, "sleep"):
                sites.stream_object(meta, None, sink)
            self.assertEqual(sink.getvalue(), data)

    def test_stalled_download_stops_after_bounded_retries(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cli = root/"gcloud"
            cli.write_text("#!/bin/sh\nexit 1\n")
            cli.chmod(0o700)
            meta = dict(uri="gs://fixture/input.bcf", generation="123", size=100, crc32c="unused")
            with patch.dict(os.environ, PATH=f"{root}:{os.environ['PATH']}"), patch.object(sites.time, "sleep") as sleep:
                with self.assertRaisesRegex(OSError, "retries exhausted"):
                    sites.stream_object(meta, None, io.BytesIO())
            self.assertEqual([call.args[0] for call in sleep.call_args_list], [2, 4, 8, 16, 32, 60])

    def test_handoff_leaves_an_unrelated_output_lock_owner_alone(self):
        with tempfile.TemporaryDirectory() as tmp:
            args = SimpleNamespace(out=Path(tmp), workers=8, handoff=True)
            path = args.out / ".lock"
            with path.open("a") as owner, path.open("a") as replacement:
                fcntl.flock(owner, fcntl.LOCK_EX)
                with patch.object(sites, "interrupt_coordinator") as send:
                    with self.assertRaisesRegex(RuntimeError, "another program"):
                        sites.acquire_run_lock(replacement, args)
                    send.assert_not_called()

    def test_interrupt_without_python_pidfd_bindings(self):
        program = ("import signal, sys; signal.signal(signal.SIGINT, lambda *_: sys.exit(23)); "
                   "print('ready', flush=True); signal.pause()")
        with subprocess.Popen([sys.executable, "-c", program], stdout=subprocess.PIPE) as child:
            try:
                self.assertEqual(child.stdout.readline(), b"ready\n")
                fd = os.open(f"/proc/{child.pid}", os.O_RDONLY | os.O_DIRECTORY)
                try:
                    with patch.object(sites.signal, "pidfd_send_signal", None, create=True):
                        sites.interrupt_coordinator(fd)
                    self.assertEqual(child.wait(timeout=5), 23)
                finally:
                    os.close(fd)
            finally:
                if child.poll() is None:
                    child.kill()

    @unittest.skipUnless(shutil.which("cc"), "optional fast reader requires a C compiler")
    def test_fast_text_reader_matches_htslib(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rng = random.Random(20261202)
            data = gzip.decompress(fixture(root, 2)).decode()
            header = data.split("#CHROM")[0] + '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
            header += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\n"
            raw = root/"diff.vcf"
            with raw.open("w") as out:
                out.write(header)
                for i in range(1, 1001):
                    a = rng.randrange(1001)
                    b = rng.randrange(1001-a)
                    gp = ",".join(f"{t/1000:.3f}" for t in (a,b,1000-a-b))
                    print("chr1", i, "name", "A", "G", ".", "PASS", "ID=atom", "GT:GP",
                          "0|1:"+gp, "0|0:1,0,0", "./.:.", sep="\t", file=out)
                print("chr1",1001,"sv","A","<DEL>",".",".","END=1100;SVTYPE=DEL;SVLEN=-99",
                      "GP:GT","0,0.0001,0.9999:1/1","0,1e0,0:0/1",".:./.", sep="\t",file=out)
                print("chr1",1002,"tri","A","G,T",".",".",".","GP","0,0,0,0,1,0",".",".",sep="\t",file=out)
                print("chr1",1003,"noGP","A","G",".",".",".","GT","0/0","0/1","1/1",sep="\t",file=out)
            gz = root/"diff.vcf.gz"
            pysam.tabix_compress(str(raw),str(gz))
            src = Path(sites.__file__).with_name("cohort_gp_decode.c")
            with patch.object(sites, "__file__", str(root/"runner.py")):
                def run(name):
                    out = root/(name+".gz")
                    meta = sites.summarize(gz, 1, out, root/(name+".hashes"), "teaspoons_0", 3)
                    return meta, gzip.decompress(out.read_bytes())
                expected = run("hts")
                subprocess.run(["cc","-std=c11","-O3","-ffp-contract=off","-shared","-fPIC",str(src),
                                "-o",str(root/"cohort_gp_decode_v1.so")],check=True)
                self.assertEqual(run("fast"), expected)

    def test_posterior_mass_and_allele_specific_moments(self):
        def record(alts, matrix):
            return SimpleNamespace(ALT=alts, FORMAT=["GP"], format=lambda _:np.array(matrix, dtype=np.float32))
        matrix = [[0.2,0.3,0.499], [0.1,0.1,0.1], [float("nan")]*3, [0,0,1]]
        n, ds, var = sites.moments(record(["G"], matrix), 4)
        self.assertEqual(n, 2)
        weights = np.array(matrix[0]) / sum(matrix[0])
        dosage = weights @ [0,1,2]
        self.assertAlmostEqual(ds[0], dosage+2)
        self.assertAlmostEqual(var[0], (weights @ [0,1,4])-dosage**2)
        n, ds, var = sites.moments(record(["G","T"], [[0.05,0.10,0.15,0.2,0.25,0.25]]), 1)
        self.assertEqual(n, 1)
        for j, v in enumerate(([0,1,2,0,1,0], [0,0,0,1,1,2])):
            p = np.array([.05,.10,.15,.20,.25,.25])
            self.assertAlmostEqual(ds[j], p @ v)
            self.assertAlmostEqual(var[j], p @ np.square(v) - (p @ v)**2)

    def test_streamed_six_batch_output_and_recovery(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = SimpleNamespace(out=root, workers=4, project=None)
            for i in range(6):
                data = fixture(root, i)
                (root/f"{i}.bytes").write_bytes(data)
                crc = base64.b64encode(google_crc32c.Checksum(data).digest()).decode()
                (root/f"{i}.meta").write_text(json.dumps(dict(size=str(len(data)), generation="234", crc32c=crc)))
            (root/"bad").touch()
            cli = root/"gcloud"
            cli.write_text("""#!/usr/bin/env python3
import json, sys
from pathlib import Path
root = Path(__file__).parent
args = sys.argv[1:]
if args[:3] == ["storage", "objects", "describe"]:
    uri, raw, fmt = args[3:]
    assert raw == "--raw" and fmt == "--format=json(size,generation,crc32c)"
    data = json.loads((root/(uri.split("/")[-1]+".meta")).read_text())
    if uri.endswith("/0") and (root/"bad").exists():
        data["crc32c"] = "broken"
    print(json.dumps(data))
else:
    command, cp, option, source, dest = args
    uri, generation = source.split("#")
    assert [command, cp, option, generation, dest] == ["storage", "cp", "--do-not-decompress", "234", "-"]
    key = uri.split("/")[-1]
    with (root/(key+".hits")).open("a") as hits:
        print("copy", file=hits)
    sys.stdout.buffer.write((root/(key+".bytes")).read_bytes())
""")
            cli.chmod(0o700)
            def copies():
                return [(root/f"{i}.hits").read_text().count("copy") for i in range(6)]
            with contextlib.ExitStack() as stack:
                stack.enter_context(patch.dict(os.environ, {"PATH": str(root)+os.pathsep+os.environ["PATH"]}))
                os.environ.pop("GOOGLE_PROJECT", None)
                stack.enter_context(patch.object(sites, "uris", lambda chrom: [f"gs://fixture/{i}" for i in range(6)]))
                stack.enter_context(patch.object(sites, "EXPECTED", [1]*6))
                with self.assertRaisesRegex(ValueError, "CRC32C"):
                    sites.run_chrom(args, 1)
                self.assertFalse((root / "chr1.complete.json").exists())
                (root/"bad").unlink()
                args.workers = 8  # Upgrade a four-reader run with five verified checkpoints.
                receipt = sites.run_chrom(args, 1)
                self.assertEqual(copies(), [2,1,1,1,1,1])
                self.assertEqual(receipt["sites_by_n_batch"], {6:4,1:1})
                self.assertFalse((root / ".chr1.work").exists())
                vcf = root / "chr1.cohort.sites.vcf.gz"
                with pysam.VariantFile(vcf) as f:
                    self.assertEqual(len(f.header.samples),0)
                    rows = {r.id:r for r in f.fetch("chr1")}
                    a = rows["del_A"]
                    self.assertEqual((a.stop,a.info["ID"],a.info["SVTYPE"],a.info["SVLEN"]), (200,("event1",),"DEL",(-100,)))
                    self.assertEqual(a.info["N_GP"],5)
                    p = 5.5/10
                    self.assertAlmostEqual(a.info["AF"][0],p,places=6)
                    self.assertAlmostEqual(a.info["INFO"][0],1-0.75/(10*p*(1-p)),places=6)
                    self.assertEqual(rows["ins"].alts,("A"+"T"*9000,))
                    self.assertEqual(rows["ins"].info["AF"],(None,))
                    self.assertEqual(rows["del_B"].info["INFO"],(None,))
                    self.assertEqual(rows["tri"].info["AF"],(0.5,0.5))
                    self.assertEqual(rows["tri"].info["INFO"],(1.0,1.0))
                    self.assertEqual(rows["unique"].info["N_BATCH"],1)
                    self.assertEqual(rows["unique"].info["N_GP"],1)
                sites.run_chrom(args, 1)
                self.assertEqual(sum(copies()),7)


if __name__ == "__main__":
    unittest.main()
