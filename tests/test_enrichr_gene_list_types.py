import pandas as pd
import pytest

import gseapy as gp


@pytest.mark.parametrize(
    "gene_list",
    [
        ("1", "2"),
        [1, 2],
        pd.Series([1, 2]),
        pd.DataFrame({"gene": [1, 2]}),
    ],
    ids=["tuple", "int-list", "int-series", "int-frame"],
)
def test_enrich_gene_list_types(gene_list):
    res = gp.enrich(gene_list, {"set1": ["1", "2", "3"]}, background=100, outdir=None, no_plot=True).res2d
    assert res["Overlap"].tolist() == ["2/3"]


@pytest.mark.parametrize("gene_list", [pd.Series(["A"]), pd.DataFrame({"gene": ["A"]})], ids=["series", "frame"])
def test_enrich_one_gene(gene_list):
    res = gp.enrich(gene_list, {"set1": ["A", "B", "C"]}, background=100, outdir=None, no_plot=True).res2d
    assert res["Overlap"].tolist() == ["1/3"]
