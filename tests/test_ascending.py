"""Regression tests for ascending parameter handling across gsea, ssgsea, and prerank (#385)."""

import numpy as np
import pandas as pd
import pytest

import gseapy as gp


def _fixture():
    genes = [f"G{i}" for i in range(200)]
    gene_sets = {"s1": genes[:20], "s2": genes[50:90]}
    rng = np.random.default_rng(1)
    samples = [f"x{i}" for i in range(10)]
    expr = pd.DataFrame(rng.lognormal(2.0, 0.2, (200, 10)), index=genes, columns=samples)
    expr.iloc[:20, :5] *= 4.0
    rnk = pd.DataFrame(
        np.random.default_rng(2).normal(size=(200, 2)),
        index=genes,
        columns=["r1", "r2"],
    )
    return genes, gene_sets, expr, rnk


def test_gsea_phenotype_respects_ascending():
    _, gene_sets, expr, _ = _fixture()
    classes = ["T"] * 5 + ["C"] * 5
    kw = dict(outdir=None, min_size=5, permutation_num=20, no_plot=True, seed=7)

    pheno_false = gp.gsea(expr, gene_sets, classes, permutation_type="phenotype", ascending=False, **kw)
    pheno_true = gp.gsea(expr, gene_sets, classes, permutation_type="phenotype", ascending=True, **kw)
    gset_true = gp.gsea(expr, gene_sets, classes, permutation_type="gene_set", ascending=True, **kw)

    es_pheno_false = pheno_false.res2d.set_index("Term")["ES"].astype(float).sort_index()
    es_pheno_true = pheno_true.res2d.set_index("Term")["ES"].astype(float).sort_index()
    es_gset_true = gset_true.res2d.set_index("Term")["ES"].astype(float).sort_index()

    # Observed ES does not depend on permutation_type, so phenotype and gene_set must match.
    pd.testing.assert_series_equal(es_pheno_true, es_gset_true)
    assert np.all(np.sign(es_pheno_true) == -np.sign(es_pheno_false))
    assert pheno_true.ranking.is_monotonic_increasing


@pytest.mark.parametrize("permutation_num", [0, 10])
@pytest.mark.parametrize("correl_norm_type", ["rank", "symrank", "zscore"])
def test_ssgsea_respects_ascending(permutation_num, correl_norm_type):
    genes, gene_sets, expr, _ = _fixture()
    kw = dict(
        outdir=None,
        min_size=5,
        permutation_num=permutation_num,
        correl_norm_type=correl_norm_type,
        no_plot=True,
        seed=7,
    )
    res_false = gp.ssgsea(expr[["x0"]], gene_sets, ascending=False, **kw)
    res_true = gp.ssgsea(expr[["x0"]], gene_sets, ascending=True, **kw)

    es_false = res_false.res2d.set_index("Term")["ES"].astype(float).sort_index()
    es_true = res_true.res2d.set_index("Term")["ES"].astype(float).sort_index()

    # Reversing the rank order of n genes maps 1-based position p -> n + 1 - p,
    # which negates the ssGSEA ECDF difference (step_cdf_in - step_cdf_out) exactly.
    pd.testing.assert_series_equal(es_true, -es_false, atol=1e-10, rtol=1e-10)
    assert not es_true.equals(es_false)


@pytest.mark.parametrize("ascending", [False, True, None])
def test_prerank_multicolumn_matches_single_column(ascending):
    _, gene_sets, _, rnk = _fixture()
    kw = dict(outdir=None, min_size=5, permutation_num=20, ascending=ascending, no_plot=True, seed=7)

    multi = gp.prerank(rnk, gene_sets, **kw).res2d
    for col in ("r1", "r2"):
        single = gp.prerank(rnk[col], gene_sets, **kw).res2d
        es_multi = multi.loc[multi["Name"] == col].set_index("Term")["ES"].astype(float).sort_index()
        es_single = single.set_index("Term")["ES"].astype(float).sort_index()
        pd.testing.assert_series_equal(es_multi, es_single)
