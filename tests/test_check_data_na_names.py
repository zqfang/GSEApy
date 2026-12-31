import numpy as np
import pandas as pd

import gseapy as gp
from gseapy.base import GSEAbase


def test_check_data_drops_rows_without_gene_name():
    df = pd.DataFrame(
        {
            "gene": ["G1", None, "G2", np.nan, "G3"],
            "s1": [3.0, 2.5, 1.0, -0.5, -2.0],
            "s2": [1.0, 8.0, 2.0, 6.0, 3.0],
        }
    )
    res = GSEAbase(outdir=None)._check_data(df)

    expected = pd.DataFrame(
        {"s1": [3.0, 1.0, -2.0], "s2": [1.0, 2.0, 3.0]},
        index=pd.Index(["G1", "G2", "G3"], name="gene"),
    )
    pd.testing.assert_frame_equal(res, expected, check_index_type=False)


def test_ssgsea_ignores_rows_without_gene_name():
    genes = [f"G{i}" for i in range(1, 21)]
    df_clean = pd.DataFrame(
        {
            "gene": genes,
            "s1": np.linspace(5.0, 2.0, 20),
            "s2": np.linspace(10.0, 30.0, 20),
        }
    )
    unnamed = pd.DataFrame({"gene": [None, np.nan], "s1": [9.0, 7.0], "s2": [40.0, 1.0]})
    df_na = pd.concat([df_clean, unnamed], ignore_index=True)
    gs = {"TOP": genes[:5], "BOT": genes[-5:]}

    kwargs = dict(gene_sets=gs, sample_norm_method=None, min_size=3, outdir=None, no_plot=True)
    res_na = gp.ssgsea(data=df_na, **kwargs)
    res_clean = gp.ssgsea(data=df_clean, **kwargs)

    pd.testing.assert_frame_equal(res_na.ranking, res_clean.ranking, check_index_type=False)
    pd.testing.assert_frame_equal(res_na.res2d, res_clean.res2d)
