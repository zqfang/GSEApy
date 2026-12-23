import numpy as np

from gseapy.stats import multiple_testing_correction


def test_bonferroni_bounds_with_missing_values():
    adjusted, rejected = multiple_testing_correction(
        [0.01, np.nan, 0.4, 0.9], method="bonferroni"
    )
    np.testing.assert_allclose(adjusted, [0.03, np.nan, 1.0, 1.0])
    np.testing.assert_allclose(rejected, [1, np.nan, 0, 0])
