"""Check ssgsea(correl_norm_type="symrank") against the formula of ssGSEA2.0.R."""

import numpy as np
import pandas as pd
import pytest

from gseapy import ssgsea

WEIGHT = 0.75


def _expected_es(values, in_set, symrank):
    order = np.argsort(-values)
    ranked, hits = values[order], in_set[order]
    if symrank:
        mid = ranked[(len(ranked) + 1) // 2 - 1]  # R: ceiling(n / 2), 1-based
        ranked = np.where(ranked > mid, ranked, 2 * ranked - mid)
    weights = np.abs(ranked) ** WEIGHT * hits
    return np.sum(np.cumsum(weights) / weights.sum() - np.cumsum(~hits) / np.sum(~hits))


@pytest.mark.parametrize("permutation_num", [0, 10])
@pytest.mark.parametrize("n_genes", [200, 201])
@pytest.mark.parametrize("correl_norm_type", ["rank", "symrank"])
def test_ssgsea_correl_norm_type(correl_norm_type, n_genes, permutation_num):
    genes = [f"G{i}" for i in range(n_genes)]
    values = np.random.default_rng(1).permutation(n_genes) + 1.0
    gene_sets = {"s1": genes[:20], "s2": genes[50:90], "s3": genes[100:130]}
    res = ssgsea(
        pd.DataFrame({"sample": values}, index=genes),
        gene_sets,
        outdir=None,
        sample_norm_method="custom",
        correl_norm_type=correl_norm_type,
        weight=WEIGHT,
        min_size=5,
        permutation_num=permutation_num,
        threads=1,
    )
    observed = res.res2d.set_index("Term")["ES"].astype(float)
    for term, members in gene_sets.items():
        expected = _expected_es(values, np.isin(genes, members), correl_norm_type == "symrank")
        assert observed[term] == pytest.approx(expected)
