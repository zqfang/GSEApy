import numpy as np
import pandas as pd
import pytest

import gseapy as gp


# the first class is larger or smaller, so that no rule based on class size passes both
@pytest.mark.parametrize("n_t, n_c", [(5, 4), (4, 5)])
@pytest.mark.parametrize("permutation_type", ["phenotype", "gene_set"])
def test_gsea_dict_classes_match_list(permutation_type, n_t, n_c):
    genes = [f"G{i}" for i in range(100)]
    samples = [f"T{i}" for i in range(n_t)] + [f"C{i}" for i in range(n_c)]
    labels = [s[0] for s in samples]
    rng = np.random.default_rng(0)
    data = pd.DataFrame(rng.lognormal(2, 0.2, (100, 9)), index=genes, columns=samples)
    data.iloc[:10, :n_t] *= 4

    def run(cls):
        return gp.gsea(
            data,
            {"up_in_T": genes[:10]},
            cls,
            outdir=None,
            min_size=5,
            permutation_num=20,
            permutation_type=permutation_type,
            no_plot=True,
            threads=1,
        )

    from_list = run(labels)
    from_dict = run(dict(zip(samples, labels)))

    assert (from_dict.pheno_pos, from_dict.pheno_neg) == ("T", "C")
    assert (from_list.pheno_pos, from_list.pheno_neg) == ("T", "C")
    np.testing.assert_allclose(from_dict.res2d["ES"].astype(float), from_list.res2d["ES"].astype(float))
    assert from_dict.res2d["ES"].iloc[0] > 0
