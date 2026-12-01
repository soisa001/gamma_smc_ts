import base64
from collections import Counter
import contextlib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
from pathlib import Path
import sys
import tempfile
import threading
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from urllib.parse import parse_qs, urlparse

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
            args = SimpleNamespace(out=root, workers=4, project="fixture")
            sources = [fixture(root, i) for i in range(6)]
            hits = Counter()
            bad = {3}
            class Storage(BaseHTTPRequestHandler):
                def log_message(self, *args):
                    pass

                def do_GET(self):
                    url = urlparse(self.path)
                    i = int(url.path[1:])
                    data = sources[i]
                    query = parse_qs(url.query)
                    if (query.get("userProject") != ["fixture"] or
                            self.headers.get("Authorization") != "Bearer synthetic"):
                        self.send_error(403)
                        return
                    if "alt" in query:
                        if query.get("generation") != ["234"] or self.headers["Range"] != f"bytes=0-{len(data)-1}":
                            self.send_error(416)
                            return
                        hits[i] += 1
                        self.send_response(206)
                        self.send_header("Content-Range",f"bytes 0-{len(data)-1}/{len(data)}")
                    else:
                        crc = google_crc32c.Checksum(data).digest()
                        data = json.dumps(dict(generation="234", size=len(data),
                                               crc32c=base64.b64encode(crc).decode() if i not in bad else "broken")).encode()
                        self.send_response(200)
                    self.send_header("Content-Length", str(len(data)))
                    self.end_headers()
                    self.wfile.write(data)
            server = ThreadingHTTPServer(("127.0.0.1", 0), Storage)
            threading.Thread(target=server.serve_forever, daemon=True).start()
            self.addCleanup(server.server_close)
            self.addCleanup(server.shutdown)
            with contextlib.ExitStack() as stack:
                urls = {u:f"http://127.0.0.1:{server.server_port}/{i}" for i,u in enumerate(sites.uris(1))}
                stack.enter_context(patch.object(sites, "object_url", urls.__getitem__))
                stack.enter_context(patch.object(sites, "token", return_value="synthetic"))
                stack.enter_context(patch.object(sites, "EXPECTED", [1]*6))
                with self.assertRaisesRegex(ValueError, "CRC32C"):
                    sites.run_chrom(args, 1)
                self.assertFalse((root / "chr1.complete.json").exists())
                bad.clear()
                receipt = sites.run_chrom(args, 1)
                self.assertEqual(hits, {0:1,1:1,2:1,3:2,4:1,5:1})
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
                self.assertEqual(sum(hits.values()),7)


if __name__ == "__main__":
    unittest.main()
