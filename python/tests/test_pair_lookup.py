from __future__ import annotations

import unittest

import numpy as np

from mf12_python.spectral import spectral_coefficients


class PairLookupTests(unittest.TestCase):
    def test_n4_triplet_matches_isolated_n3_subset(self) -> None:
        g = 9.81
        h = 2.4
        a4 = np.array([0.021, -0.016, 0.012, 0.009])
        b4 = np.array([0.004, 0.006, -0.003, 0.005])
        kx4 = np.array([0.71, 1.17, 1.89, 2.77])
        ky4 = np.zeros_like(kx4)
        subset = np.array([0, 1, 3])

        full = spectral_coefficients(3, g, h, a4, b4, kx4, ky4, 0.0, 0.0)
        isolated = spectral_coefficients(
            3,
            g,
            h,
            a4[subset],
            b4[subset],
            kx4[subset],
            ky4[subset],
            0.0,
            0.0,
        )

        target = float(np.sum(kx4[subset]))
        idx_full = self._unique_target(full["kx_npmpp"], target)
        idx_isolated = self._unique_target(isolated["kx_npmpp"], target)
        for name in ("G_npmpp", "F_npmpp", "mu_npmpp", "A_npmpp", "B_npmpp"):
            self.assertAlmostEqual(
                float(full[name][idx_full]),
                float(isolated[name][idx_isolated]),
                places=12,
                msg=f"{name} depends on an unrelated fourth mode",
            )

    @staticmethod
    def _unique_target(values: np.ndarray, target: float) -> int:
        indices = np.flatnonzero(np.abs(np.asarray(values) - target) < 5.0e-13)
        if indices.size != 1:
            raise AssertionError(f"expected one branch at K={target}, found {indices.size}")
        return int(indices[0])


if __name__ == "__main__":
    unittest.main()
