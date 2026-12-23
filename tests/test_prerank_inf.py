import numpy as np
import pandas as pd
import pytest

import gseapy as gp


@pytest.mark.parametrize("ascending", [False, True, None])
def test_prerank_clips_inf_to_finite_bounds(ascending):
    genes = [f"G{i}" for i in range(100)]
    rnk = pd.Series(np.random.default_rng(0).normal(size=100), index=genes)
    rnk["G0"], rnk["G50"] = np.inf, -np.inf
    finite = rnk[np.isfinite(rnk)]

    def run(ranking):
        return gp.prerank(
            ranking.copy(),
            {"set1": genes[:10]},
            outdir=None,
            min_size=5,
            permutation_num=20,
            ascending=ascending,
            no_plot=True,
            threads=1,
        )

    res = run(rnk)

    assert np.isfinite(res.ranking).all()
    assert res.ranking["G0"] == finite.max()
    assert res.ranking["G50"] == finite.min()
    # with ascending=True the clipped values are ties, and tie order changes the ES
    if ascending is not True:
        expected = run(rnk.clip(finite.min(), finite.max()))
        assert float(res.res2d["ES"].iloc[0]) == pytest.approx(float(expected.res2d["ES"].iloc[0]))
