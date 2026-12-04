import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from plot_workbench_tmrca_4500 import digest
from tmrca_sv_pli import annotate_genes, local_tmrca, write_pli


def test_nested_genes_missing_scores_and_long_sv_windows():
    genes = pd.DataFrame({"gene_id": ["g1","g2","g3"], "gene_name": ["A","B","C"],
                          "start": [5000,6000,14000], "end": [14000,7000,30001], "pLI": [0,.99,np.nan]})
    sv = pd.DataFrame({"start": [4999,5000,13500,22000], "end": [5000,8500,26000,22001]})
    annotated = annotate_genes(sv, genes)
    np.testing.assert_equal(annotated.sv_pli.to_numpy(), [np.nan,.99,0,np.nan])
    assert annotated.gene_ids.tolist() == ["","g1|g2","g1|g3","g3"]
    assert annotated.n_scored_genes.tolist() == [0,2,1,0]
    grid = pd.DataFrame({"position_0based": [0,10000,20000,30000],
                         "frac_recent_4500": [.015,.035,np.nan,.06]})
    bp, mean = local_tmrca(annotated, grid)
    np.testing.assert_equal(bp, [1,3500,2500,0])
    np.testing.assert_allclose(mean, [.015,.035,(1500*.035+1000*.06)/2500,np.nan])


def test_local_only_population_stats_and_cache(tmp_path, monkeypatch):
    import tmrca_sv_pli as mod
    ref = tmp_path/"ref.tsv"
    ref.write_text("chrom\tstart\tend\tgene_id\tgene_name\tpLI\n1\t4999\t20000\tg1\tA\t0.95\n")
    monkeypatch.setattr(mod, "REFERENCE", ref)
    afdir = tmp_path/"unified_sv_af"
    afdir.mkdir()
    shard = afdir/"chr1.sv_af.tsv.gz"
    pd.DataFrame(dict(chrom=["chr1"]*5, start=[0,4999,5000,15000,10500],
        end=[1,5000,5001,15001,10501], panel_key=list("abcde"), af_eur=[.1,.2,0,.3,np.nan])
        ).to_csv(shard, sep="\t", index=False)
    dest = tmp_path/"EUR"
    dest.mkdir()
    tmrca = dest/"tmrca_4500.tsv.gz"
    pd.DataFrame(dict(chromosome=[1,1,1], position_0based=[0,10000,20000],
                      frac_recent_4500=[.01,.02,.08])).to_csv(tmrca,sep="\t",index=False)
    (dest/"sv_plot_manifest.json").write_text(json.dumps({"inputs": {
        "tmrca_sha256":digest(tmrca), "sv_shards": {str(shard):digest(shard)}}}))
    write_pli(tmp_path, None, 2, digest)
    result = pd.read_csv(dest/"sv_pli_summary.tsv", sep="\t").iloc[0]
    assert (result.observed_svs,result.genic_svs,result.svs_in_plot,result.n_pli_ge_0_9) == (3,2,2,2)
    assert np.isnan(result.spearman_rho)
    assert pd.read_csv(dest/"genic_sv_pli.tsv.gz", sep="\t").panel_key.tolist() == ["b","d"]
    stamp = (dest/"sv_pli_manifest.json").stat().st_mtime_ns
    write_pli(tmp_path, None, 2, digest)
    assert (dest/"sv_pli_manifest.json").stat().st_mtime_ns == stamp
