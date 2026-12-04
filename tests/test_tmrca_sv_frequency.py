import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from tmrca_sv_frequency import annotate_chromosome, read_sv_table


def test_maximum_is_population_specific_and_respects_half_open_windows(tmp_path):
    # The long SV spans three windows, two point events straddle the 5-kb boundary.
    path = tmp_path / "sv.tsv"
    path.write_text("chrom\tstart\tend\tpanel_key\taf_eur\taf_afr\n"
                    "chr1\t4999\t5000\tleft\t0.8\t0.1\n"
                    "chr1\t5000\t5001\tright\t0.9\t0.1\n"
                    "chr1\t100\t25000\tlong\t0.3\t0.7\n"
                    "chr1\t25000\t25001\tzero\t0\t0\n"
                    "chr1\t35000\t35001\tmissing\tNA\tNA\n"
                    "chr1\t5000\t5001\talso_right\t0.9\t0.2\n")
    sv = read_sv_table(path, ["EUR", "AFR"])
    grid = pd.DataFrame({"position_0based": np.arange(6) * 10000})
    eur = annotate_chromosome(grid, sv, "af_eur")
    afr = annotate_chromosome(grid, sv, "af_afr")
    np.testing.assert_allclose(eur.max_sv_af, [.8, .9, .3, 0, np.nan, np.nan])
    np.testing.assert_allclose(afr.max_sv_af, [.7, .7, .7, 0, np.nan, np.nan])
    assert eur.max_sv_panel_key[:4].tolist() == ["left", "also_right", "long", "zero"]
    assert eur.n_overlapping_sv.tolist() == [2, 3, 1, 1, 1, 0]
    assert eur.sv_status.tolist() == ["measured"] * 4 + ["missing_af", "no_overlap"]
    absent = annotate_chromosome(grid, sv.iloc[:0], "af_eur")
    assert absent.n_overlapping_sv.isna().all()
    assert absent.sv_status.eq("chromosome_absent_from_table").all()
