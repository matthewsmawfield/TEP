import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent / "steps"))
import step_88_microscopic_disformal_eft_closure as step88


class GaussFluxHolonomyTest(unittest.TestCase):
    def test_field_gradient_is_not_the_algebraic_proxy_derivative(self):
        for mass, radius, sample in (
            (step88.M_EARTH, step88.R_EARTH, 1.01 * step88.R_EARTH),
            (step88.M_SUN, step88.R_SUN, step88.AU),
        ):
            u, proxy_derivative, y, _ = step88.two_branch_body_profile(
                np.array([sample]), mass, radius
            )
            physical_derivative = -2 * step88.G_SI * mass * y[0] / (
                step88.C_SI**2 * sample**2
            )
            self.assertLess(physical_derivative, 0)
            self.assertGreater(proxy_derivative[0], 0)
            self.assertAlmostEqual(physical_derivative, -u[0] / sample, delta=1e-32)

    def test_gauss_flux_loop_converges_and_reverses_proxy_sign(self):
        coarse = step88.direct_two_branch_triangle_holonomy(
            gradient_mode="gauss_flux", npts=128
        )
        fine = step88.direct_two_branch_triangle_holonomy(
            gradient_mode="gauss_flux", npts=256
        )
        proxy = step88.direct_two_branch_triangle_holonomy(
            gradient_mode="algebraic_proxy", npts=256
        )
        self.assertAlmostEqual(coarse, fine, delta=1e-27)
        self.assertLess(fine, 0)
        self.assertGreater(proxy, 0)


if __name__ == "__main__":
    unittest.main()
