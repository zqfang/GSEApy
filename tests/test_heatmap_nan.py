import numpy as np
import pandas as pd
import pytest

import gseapy as gp


def test_heatmap_color_limits_ignore_constant_row():
    df = pd.DataFrame([[1, 2, 3], [5, 5, 5], [3, 1, 9]], index=list("abc"), columns=list("xyz"))
    norm = gp.heatmap(df, z_score=0).collections[0].norm

    # z-scores of the two rows that vary; the constant row is NaN
    z = np.array([(row - row.mean()) / row.std(ddof=1) for row in df.values[[0, 2]].astype(float)])
    assert norm.vmin == pytest.approx(np.percentile(z, 2))
    assert norm.vmax == pytest.approx(np.percentile(z, 98))


def test_dotplot_color_limits_ignore_nan_nes():
    # prerank(method="multilevel") returns a NaN NES for unbalanced gene sets
    df = pd.DataFrame({"Term": list("abcd"), "NES": [2.0, 1.5, np.nan, -1.0], "Tag %": "3/10"})
    norm = gp.dotplot(df, column="NES").collections[0].norm

    assert norm.vmin == pytest.approx(np.percentile([2.0, 1.5, -1.0], 2))
    assert norm.vmax == pytest.approx(np.percentile([2.0, 1.5, -1.0], 98))
