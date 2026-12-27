import unittest

import numpy as np

from main import _fit_zip_coefficients


class ZipFitTests(unittest.TestCase):
    def test_recovers_feasible_interior_coefficients(self):
        design = np.array([
            [1.0, 0.0],
            [0.0, 1.0],
            [1.0, 1.0],
        ])
        expected = np.array([0.25, 0.25])

        estimate = _fit_zip_coefficients(design, design @ expected)

        np.testing.assert_allclose(estimate, expected, atol=1e-12)

    def test_enforces_sum_to_one_boundary(self):
        design = np.eye(2)
        observation = np.array([0.8, 0.8])

        estimate = _fit_zip_coefficients(design, observation)

        np.testing.assert_allclose(estimate, [0.5, 0.5], atol=1e-12)
        self.assertLessEqual(estimate.sum(), 1.0)

    def test_zero_excitation_returns_finite_feasible_coefficients(self):
        estimate = _fit_zip_coefficients(np.zeros((4, 2)), np.zeros(4))

        self.assertTrue(np.all(np.isfinite(estimate)))
        self.assertTrue(np.all(estimate >= 0.0))
        self.assertLessEqual(estimate.sum(), 1.0)


if __name__ == "__main__":
    unittest.main()
