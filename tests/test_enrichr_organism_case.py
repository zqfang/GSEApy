import pytest

import gseapy as gp


@pytest.mark.parametrize("organism", ["human", "Human", "Yeast "])
def test_enrich_organism_is_case_insensitive(organism):
    enr = gp.enrichr(
        gene_list=["A", "B"],
        gene_sets={"set1": ["A", "B", "C"]},
        organism=organism,
        background=100,
        outdir=None,
        no_plot=True,
    )
    assert enr.res2d["Overlap"].tolist() == ["2/3"]
    expected = "YeastEnrichr" if organism.startswith("Yeast") else "Enrichr"
    assert enr.base_url.endswith("/" + expected)
