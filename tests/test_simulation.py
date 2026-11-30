import unittest

import numpy as np

from Etch_package.epitaxy_code import run_epitaxy
from Etch_package.error_calculations import compare_profile
from Etch_package.etch3D import extruded_etch_profile
from Etch_package.etch_code import run_etch
from Etch_package.etch_geometry import etch_initial_profile, signed_distance_profile
from Etch_package.etch_rates import epitaxy_speed, qin_crystal_speed, qin_etch_speed
from Etch_package.numerics import evolve


class LevelSetTests(unittest.TestCase):
    def test_affine_field_translates_in_both_directions(self):
        dy, dx = 0.15, 0.3
        y, x = np.ogrid[:11, :16]
        initial = 8 * (0.6 * x * dx + 0.8 * y * dy - 2.0)
        original = initial.copy()
        for speed in (-0.75, 0.75):
            with self.subTest(speed=speed):
                result = evolve(
                    initial, 1.7, (dy, dx),
                    lambda nx, ny: speed, (abs(speed), abs(speed)), gamma=3,
                )
                np.testing.assert_allclose(result.field, initial - 8 * speed * 1.7, atol=1e-12)
                self.assertEqual(result.elapsed_time, 1.7)
        np.testing.assert_array_equal(initial, original)

    def test_zero_flux_and_zero_duration(self):
        initial = np.arange(20).reshape(4, 5) - 10
        for duration, flux in ((5.0, 0), (0.0, 1)):
            result = evolve(initial, duration, 1.0, lambda nx, ny: 1, (1, 1), flux=flux)
            self.assertEqual(result.steps, 0)
            np.testing.assert_array_equal(result.field, initial)

    def test_qin_rate_axes_and_recession(self):
        nx = np.array([1, 0, 1 / np.sqrt(2)])
        ny = np.array([0, -1, 1 / np.sqrt(2)])
        np.testing.assert_allclose(-60 * qin_etch_speed(nx, ny), [24, 30, 0.5])
        initial = np.broadcast_to(2 - np.arange(18)[:, None] * 0.25, (18, 9))
        result = run_etch(initial, duration=1)
        np.testing.assert_allclose(result.field, initial + 0.5, atol=1e-12)

    def test_crystal_slice_places_lowest_rate_on_projected_111(self):
        nx, ny = np.sqrt(2 / 3), 1 / np.sqrt(3)
        self.assertAlmostEqual(-60 * qin_crystal_speed(nx, ny), 0.5)

    def test_epitaxy_preserves_polarity_and_grows_into_void(self):
        np.testing.assert_allclose(
            3600 * epitaxy_speed(np.zeros(2), np.array([-1.0, 1.0])), [6, 3.36],
        )
        # The plasma flux varies across the pillar, but a plane still advances
        # at every node on its initial interface.
        initial = np.broadcast_to(9 - np.arange(20)[:, None], (20, 11))
        result = run_epitaxy(initial, duration=1, spacing=1, environment="plasma")
        self.assertTrue(np.all(result.field[9] < 0))

    def test_default_initial_profile_has_solid_and_void(self):
        profile = etch_initial_profile()
        self.assertEqual(profile.shape, (200, 200))
        self.assertLess(profile[-1, -1], 0)
        self.assertGreater(profile[0, -1], 0)

    def test_closed_profile_preserves_vertical_segments_and_sign(self):
        points = [[1, 1], [3, 1], [3, 3], [1, 3], [1, 3]]
        initial = signed_distance_profile(points, (9, 9), 0.5)
        self.assertEqual(initial[4, 4], -1.0)
        self.assertEqual(initial[4, 2], 0.0)
        self.assertEqual(initial[4, 1], 0.5)
        self.assertAlmostEqual(initial[0, 0], np.sqrt(2))

    def test_extrusion_has_identical_cross_sections(self):
        profile = extruded_etch_profile()
        self.assertEqual(profile.shape, (50, 50, 50))
        np.testing.assert_array_equal(profile, np.broadcast_to(profile[:, :, :1], profile.shape))
        self.assertLess(profile[-1, -1, 0], 0)
        self.assertGreater(profile[0, -1, 0], 0)

    def test_comparison_measures_physical_contour_distance(self):
        field = np.broadcast_to(np.arange(9) * 0.25 - 1, (7, 9))
        reference = [[1.5, 0], [1.5, 2.4]]
        error = compare_profile(
            field, reference, (0.4, 0.25), bounds=(None, None, 0.4, 2.0)
        )
        np.testing.assert_allclose(
            [error.mean, error.rms, error.p95, error.hausdorff], 0.5, atol=1e-12
        )
