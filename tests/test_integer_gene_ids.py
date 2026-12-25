import numpy as np
import pandas as pd
import pytest

import gseapy as gp

IDS = list(range(1000, 1100))
SCORES = np.linspace(3, -3, len(IDS))


def _prerank(rnk, gene_set, method="permutation"):
    res = gp.prerank(rnk, {"set1": gene_set}, outdir=None, permutation_num=20, no_plot=True, method=method)
    return res.res2d


@pytest.mark.parametrize("method", ["permutation", "multilevel"])
@pytest.mark.parametrize("cast", [str, int])
@pytest.mark.parametrize("kind", ["series", "frame", "sorted frame", "file"])
def test_prerank_integer_gene_ids(kind, cast, method, tmp_path):
    rnk = pd.DataFrame({"gene": IDS, "score": SCORES})
    if kind == "series":
        rnk = rnk.set_index("gene")["score"]
    elif kind == "sorted frame":
        rnk = rnk.sort_values("score")
    elif kind == "file":
        path = tmp_path / "entrez.rnk"
        rnk.to_csv(path, sep="\t", header=False, index=False)
        rnk = str(path)
    res = _prerank(rnk, [cast(i) for i in IDS[:20]], method)

    # the set holds the 20 top ranked genes, so the running sum reaches 1
    assert res["ES"].iloc[0] == pytest.approx(1.0)
    assert res["Lead_genes"].iloc[0].split(";")[0] == "1000"
    # the same ids as strings give the same table
    expected = _prerank(pd.Series(SCORES, index=[str(i) for i in IDS]), [str(i) for i in IDS[:20]], method)
    pd.testing.assert_frame_equal(res, expected)


def test_prerank_duplicated_integer_gene_ids():
    ids = IDS.copy()
    ids[60] = ids[59]
    res = _prerank(pd.Series(SCORES, index=ids), [str(i) for i in IDS[:20]])
    assert res["ES"].iloc[0] == pytest.approx(1.0)


@pytest.mark.parametrize("tool", ["ssgsea", "gsva", "gsea"])
def test_expression_table_with_integer_gene_column(tool):
    rng = np.random.default_rng(0)
    samples = list("abcdef")
    values = pd.DataFrame(rng.lognormal(2, 0.3, (len(IDS), len(samples))), columns=samples)

    def run(ids):
        data = pd.concat([pd.Series(ids, name="gene"), values], axis=1)
        kwargs = dict(outdir=None, min_size=5)
        gene_sets = {"set1": [str(i) for i in IDS[:20]]}
        if tool == "gsea":
            res = gp.gsea(data, gene_sets, list("PPPNNN"), permutation_num=20, no_plot=True, **kwargs)
        else:
            res = getattr(gp, tool)(data, gene_sets, **kwargs)
        return res.res2d.sort_values(["Name", "Term"])["ES"].astype(float)

    np.testing.assert_allclose(run(IDS), run([str(i) for i in IDS]))


@pytest.mark.parametrize("tool", ["ssgsea", "gsva"])
def test_counts_are_not_used_as_gene_ids(tool):
    # the ids are in the index, and the counts of sample "a" equal ids of the gene set
    counts = pd.DataFrame({"a": IDS[::-1], "b": IDS}, index=pd.Index(IDS))
    with pytest.raises(LookupError):
        getattr(gp, tool)(counts, {"set1": [str(i) for i in IDS[:20]]}, outdir=None)
