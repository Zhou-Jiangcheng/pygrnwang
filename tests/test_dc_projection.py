"""Regression coverage for stable double-couple projection."""
import unittest
import warnings

import numpy as np

from pygrnwz.focal_mechanism import mt2plane, plane2mt, tensor2full_tensor_matrix
from pygrnwz.geo import create_rotate_z_mat


def projected(mt, plane=0):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', UserWarning)
        return plane2mt(1, *mt2plane(mt)[plane])


class DoubleCoupleProjectionTests(unittest.TestCase):
    def test_real_principal_axes_and_ascending_eigenvalues(self):
        mt = [2, 1, 0, 2, 0, -2]
        result = mt2plane(mt)
        self.assertTrue(np.isrealobj(result))
        t, b, p, values = result[-4:]
        np.testing.assert_allclose(values, [-2, 1, 3])
        axes = np.column_stack((p, b, t))
        np.testing.assert_allclose(tensor2full_tensor_matrix(mt) @ axes, axes * values)

    def test_roundoff_in_rotated_strike_slip(self):
        mt = plane2mt(1, 90, 90, 180)
        a = create_rotate_z_mat(np.deg2rad(30.0))
        matrix = a.T @ tensor2full_tensor_matrix(mt) @ a
        scalar = matrix[(0, 0, 0, 1, 1, 2), (0, 1, 2, 1, 2, 2)]
        c, s = np.cos(np.deg2rad(30.0)), np.sin(np.deg2rad(30.0))
        x, y, z, u, v, w = mt
        batch = np.array([c*c*x+2*c*s*y+s*s*u, -c*s*x+(c*c-s*s)*y+c*s*u,
                          c*z+s*v, s*s*x-2*c*s*y+c*c*u, -s*z+c*v, w])
        self.assertLess(np.max(np.abs(scalar-batch)), 1e-15)
        for tensor in (scalar, batch, np.nextafter(batch, np.inf), np.nextafter(batch, -np.inf)):
            for plane in (0, 1):
                with self.subTest(tensor=tensor, plane=plane):
                    np.testing.assert_allclose(projected(tensor, plane), tensor, rtol=0, atol=2e-14)

    def test_roundtrip_axis_aligned_and_near_horizontal_planes(self):
        for strike in (0, 30, 90, 180, 270, 359.9):
            for dip in (0, 1e-8, 45, 90-1e-8, 90):
                for rake in (-180, -90, -45, 0, 45, 90, 180):
                    mt = plane2mt(1, strike, dip, rake)
                    for plane in (0, 1):
                        with self.subTest(strike=strike, dip=dip, rake=rake, plane=plane):
                            np.testing.assert_allclose(projected(mt, plane), mt, rtol=0, atol=2e-12)

    def test_roundtrip_random_double_couples_preserves_unit_moment(self):
        rng = np.random.default_rng(20261029)
        for _ in range(200):
            strike, dip, rake = rng.uniform(0,360), rng.uniform(0,90), rng.uniform(-180,180)
            expected = plane2mt(1, strike, dip, rake)
            for scale in (1e-12, 1, 1e20):
                for plane in (0, 1):
                    np.testing.assert_allclose(projected(expected*scale, plane), expected, rtol=0, atol=3e-12)

    def test_non_double_couple_projection_retains_principal_axes(self):
        rng = np.random.default_rng(19)
        for _ in range(20):
            q, _ = np.linalg.qr(rng.standard_normal((3,3)))
            matrix = q @ np.diag([-3.0,-1.0,4.0]) @ q.T
            expected = np.outer(q[:,2],q[:,2])-np.outer(q[:,0],q[:,0])
            mt = matrix[(0,0,0,1,1,2),(0,1,2,1,2,2)]
            for plane in (0,1):
                np.testing.assert_allclose(tensor2full_tensor_matrix(projected(mt,plane)),expected,rtol=0,atol=2e-14)
