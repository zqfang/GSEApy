import pytest
from scipy.stats import hypergeom

import gseapy as gp


@pytest.mark.parametrize("kind", ["int", "str", "file"])
def test_enrich_entrez_ids_with_background(kind, tmp_path):
    background = list(range(1, 101))
    if kind != "int":
        background = [str(g) for g in background]
    if kind == "file":
        path = tmp_path / "background.txt"
        path.write_text("\n".join(background) + "\n")
        background = str(path)

    res = gp.enrich(
        gene_list=["1", "2", "3", "50", "900"],
        gene_sets={"set1": ["1", "2", "3", "4", "5"]},
        background=background,
        outdir=None,
        no_plot=True,
    ).res2d

    assert res is not None
    assert res["Overlap"].tolist() == ["3/5"]
    # 900 is not in the background, so 4 query genes remain
    assert res["P-value"].iloc[0] == pytest.approx(hypergeom.sf(2, 100, 5, 4))
