"""Finite-source geometry, interpolation and absolute-time alignment."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from pygrnwang import finite_fault as ff


POINT = dict(center=(0, 0, 10), moment_nm=1e16, strike_deg=0, dip_deg=30, rake_deg=90)


class FaultGeometry(unittest.TestCase):
    def test_rectangle_slip_delay_and_rake(self):
        fault = dict(
            shape="rectangle", top=(1, 2, 3), length_km=8, width_km=4,
            n_strike=2, n_dip=2, strike_deg=90, dip_deg=30,
            shear_modulus_pa=30e9, slip_m=[[1, 0], [0, 2]], rake_deg=[[10, 20], [30, 40]],
            onset_s=[[0, 0], [0, 1]], hypocenter_km=(2, 1), rupture_velocity_km_s=2,
        )
        a, b = ff._cells(fault, 1, False)
        np.testing.assert_allclose(a[0], [1 - np.sqrt(3)/2, 4, 3.5])
        np.testing.assert_allclose(b[0], [1 - 3*np.sqrt(3)/2, 8, 4.5])
        np.testing.assert_allclose([a[1], b[1]], [[2.4e17, 90, 30, 10], [4.8e17, 90, 30, 40]])
        np.testing.assert_allclose([a[2], b[2]], [0, 1 + np.sqrt(5)])

    def test_radial_sources_conserve_moment_and_have_zero_first_moment(self):
        for spec in (dict(shape="disk", radius_km=3), dict(shape="gaussian", sigma_km=1)):
            fault = dict(POINT, **spec, n_radius=3, n_azimuth=8)
            cells = list(ff._cells(fault, 1, False))
            self.assertEqual(len(cells), 24)
            self.assertAlmostEqual(sum(c[1][0] for c in cells) / 1e16, 1)
            np.testing.assert_allclose(np.mean([c[0] for c in cells], axis=0),
                                       POINT["center"], atol=1e-12)
        spec = dict(shape="gaussian", sigma_km=1, shear_modulus_pa=1e10,
                    slip_m=1, center=(0, 0, 10), strike_deg=0, dip_deg=0, rake_deg=0)
        total = sum(c[1][0] for c in ff._cells(spec, 1, False))
        self.assertAlmostEqual(total / 1e16, 2*np.pi*(1-np.exp(-8)))

    def test_relative_weights_and_individual_durations(self):
        segment = dict(shape="rectangle", top=(0, 0, 10), length_km=3, width_km=2,
                       n_strike=3, n_dip=1, strike_deg=0, dip_deg=30, rake_deg=90,
                       moment_nm=8e16, weights=[1, 0, 3], rise_time_s=[0, 1, 2])
        a, b = ff._cells(segment, 1, False)
        self.assertEqual([a[1][0], b[1][0]], [2e16, 6e16])
        self.assertIsNone(a[3])
        self.assertAlmostEqual(np.dot(b[3], np.arange(len(b[3]))), 1.)
        for params in (dict(weights=[0, 0, 0]), dict(moment_rate=[1, 2])):
            with self.assertRaises(ValueError):
                list(ff._cells(dict(segment, **params), 1, False))

    def test_rise_time_centroid_and_mass(self):
        for t in (0.2, 1., 3.4, 20.123):
            h = ff._extra_kernel(dict(rise_time_s=t), .5)
            self.assertAlmostEqual(h.sum(), 1.)
            self.assertAlmostEqual(np.dot(h, .5*np.arange(len(h))), t/2)

    def test_great_circle_bearings_and_enu_tensor_rotation(self):
        distance, start, end = ff._path((45, 0, 10), (45, 90, 3), True)
        self.assertAlmostEqual(distance, np.pi*6371/3)
        self.assertAlmostEqual(start, np.degrees(np.arctan(np.sqrt(2))))
        self.assertAlmostEqual(end, 180-start)
        angle = np.deg2rad(start)
        dest = ff._offset((45, 0, 10), distance*np.cos(angle), distance*np.sin(angle), 0, True)
        np.testing.assert_allclose(dest, [45, 90, 10])
        v = np.array([np.sin(angle), np.cos(angle), 1.])
        expected = v * [1., -1., 1.]
        ij = np.triu_indices(3)
        np.testing.assert_allclose(ff._rotate(v[:, None], end - start).ravel(), expected)
        actual = ff._rotate(np.outer(v, v)[ij][:, None], end - start)
        np.testing.assert_allclose(actual.ravel(), np.outer(expected, expected)[ij])
        with self.assertRaisesRegex(ValueError, "antipode"):
            ff._path((0, 0, 10), (0, 180, 3), True)


class FaultWaveforms(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.info = dict(
            backend="qseis2027", source_shape="point", sampling_num=8,
            time_window=7, sampling_interval=1, time_reduction_velo=1,
            time_reduction=-2, event_depth_list=[10], receiver_depth_list=[3],
            grn_dist_range=[0, 2], grn_delta_dist=2,
        )

    def synthesize(self, source, **opts):
        (self.folder / "green_lib_info.json").write_text(json.dumps(self.info), encoding="utf-8")
        return ff.synthesize_finite_fault(self.folder, source, (1, 0, 3), **opts)

    @patch.object(ff, "seek_qseis2027")
    def test_reduced_time_before_spatial_interpolation(self, seek):
        seek.return_value = np.eye(1, 8)
        t, wave = self.synthesize(dict(POINT, onset_s=.5), output_type="volume")
        np.testing.assert_array_equal(t, np.arange(8))
        np.testing.assert_array_equal(wave, [[.25]*4 + [0]*4])
        self.assertEqual(wave.dtype, np.float32)
        self.assertEqual(seek.call_count, 2)
        self.assertEqual(seek.call_args.kwargs["output_type"], "volume")

    @patch.object(ff, "seek_qssp2027")
    def test_tensor_point_and_causal_moment_rate(self, seek):
        self.info.update(backend="qssp2027")
        seek.return_value = np.tile(np.eye(1, 8) + np.eye(1, 8, 7), (6, 1))
        point = dict(center=(0, 0, 10), tensor_nm=[1, 2, 3, 4, 5, 6],
                     onset_s=1, moment_rate=[1, 3])
        t, wave = self.synthesize([point, point], interpolate_type=0, output_type="stress")
        np.testing.assert_array_equal(t, np.arange(-2, 6))
        np.testing.assert_array_equal(wave, [[0, .5, 1.5, 0, 0, 0, 0, 0]] * 6)
        np.testing.assert_array_equal(seek.call_args.args[5], point["tensor_nm"])
        self.assertEqual(seek.call_count, 2)

    @patch.object(ff, "seek_qssp2027")
    def test_all_spatial_dimensions_and_cropped_start(self, seek):
        self.info.update(backend="qssp2027", event_depth_list=[14, 8], receiver_depth_list=[0, 4])
        seek.side_effect = lambda _, z, h, az, r, *args, **kw: (z + 2*h + 3*r)*np.arange(8.)[None]
        t, wave = self.synthesize(POINT, start_time_s=0, sampling_num=5)
        self.assertEqual(seek.call_count, 8)
        np.testing.assert_array_equal(t, np.arange(5))
        np.testing.assert_allclose(wave[0], 19*np.arange(2, 7))

    def test_reject_missing_coverage_double_smoothing_and_invalid_sources(self):
        with self.assertRaisesRegex(ValueError, "radius_km"):
            self.synthesize(dict(POINT, shape="disk"))
        with self.assertRaisesRegex(ValueError, "outside"):
            self.synthesize(dict(POINT, center=(0, 0, 15)))
        with self.assertRaisesRegex(ValueError, "time window"):
            self.synthesize(POINT, start_time_s=1)
        with self.assertRaisesRegex(ValueError, "moment_rate"):
            self.synthesize(dict(POINT, moment_rate=[0, 0]))
        with self.assertRaisesRegex(ValueError, "Unexpected"):
            self.synthesize(dict(POINT, slip_m=.1))
        self.info.update(source_shape="disk")
        with self.assertRaisesRegex(ValueError, "unsmoothed"):
            self.synthesize(dict(POINT, shape="rectangle"))
        self.info.update(source_shape="legacy", source_radius_ratio=.05)
        with self.assertRaisesRegex(ValueError, "unsmoothed"):
            self.synthesize(dict(POINT, shape="disk", radius_km=.1))
        self.info.update(event_depth_list=[3])
        with self.assertRaisesRegex(ValueError, "coincident"):
            self.synthesize(dict(POINT, center=(1, 0, 3)))


class StaticFaults(unittest.TestCase):
    """Verify unit conversion, axes, fault quadrature and static-only controls."""

    @classmethod
    def setUpClass(cls):
        from pygrnwang.edstat2027 import run_edstat2027
        from pygrnwang.wrappers import _get_binary_path
        if not Path(_get_binary_path("edstat2027")).is_file():
            raise unittest.SkipTest("Build EDSTAT2027 first")
        tmp = TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.folder = Path(tmp.name)
        run_edstat2027(cls.folder, model=[(0, 5800, 3300, 2700), (12000, 5800, 3300, 2700)],
                       receiver_depth_m=2000, distances_m=(121, 0, 12000),
                       source_depths_m=(5, 5000, 7000))

    def test_tilted_uniform_and_nonuniform_fault(self):
        from pygrnwang.edstat2027 import run_edstat2027
        from pygrnwang.focal_mechanism import plane2mt
        # A 2 by 2 grid. Independent coordinates at strike zero and dip 30.
        fault = dict(shape="rectangle", center=(0, 0, 6), length_km=4, width_km=2,
                     n_strike=2, n_dip=2, strike_deg=0, dip_deg=30,
                     rake_deg=[[0, 12], [-30, 90]], slip_m=[[1, 0], [.2, .4]],
                     shear_modulus_pa=30e9, onset_s=3, rise_time_s=5, rupture_velocity_km_s=2)
        points = []
        for x, sign, slip, rake in [(-1000, -1, 1, 0), (-1000, 1, .2, -30), (1000, 1, .4, 90)]:
            points.append(dict(position_m=(x, sign*250*np.sqrt(3), 6000+sign*250),
                               moment_tensor_nm=plane2mt(6e16*slip, 0, 30, rake)))
        xy = np.array([[0., 0.], [3., 4.], [-1., 2.]])
        ref = run_edstat2027(self.folder, receivers_m=1000*xy, sources=points)
        station = np.column_stack((xy, np.full(len(xy), 2.)))
        for key, idx, signs in (("disp", [1, 0, 2], [1, 1, -1]),
                                 ("tilt", [1, 0], [1, 1]),
                                 ("stress", [1, 3, 4, 0, 5, 2], [1, 1, -1, 1, -1, 1]),
                                 ("strain", [1, 3, 4, 0, 5, 2], [1, 1, -1, 1, -1, 1])):
            t, got = ff.synthesize_finite_fault(self.folder, fault, station, output_type=key)
            self.assertIsNone(t)
            self.assertEqual(got.dtype, np.float32)
            expected = ref[key][:, idx] * signs
            self.assertLess(np.linalg.norm(got-expected)/np.linalg.norm(expected), 4e-7)
            top = dict(fault, top=(-2, -np.sqrt(3)/2, 5.5))
            del top["center"], top["onset_s"], top["rise_time_s"], top["rupture_velocity_km_s"]
            _, single = ff.synthesize_finite_fault(self.folder, top, station[1], output_type=key)
            np.testing.assert_array_equal(got[1], single)

    def test_force_tensor_and_geographic_crossing(self):
        from pygrnwang.edstat2027 import seek_edstat2027
        src = dict(center=(0, 179.999, 6), tensor_nm=[1e15, 0, 0, 1e15, 0, 1e15],
                   force_n=[1e11, -2e11, 3e11])
        _, disp = ff.synthesize_finite_fault(self.folder, [src], [[0, -179.999, 2]],
                                             coordinates="geographic")
        expected = seek_edstat2027(self.folder, [dict(position_m=[0, 0, 6000],
            moment_tensor_nm=src["tensor_nm"], force_n=src["force_n"])],
            [[0, 6371000*np.deg2rad(.002)]])["disp"]
        np.testing.assert_allclose(disp, expected[:, [1, 0, 2]]*[1, 1, -1], rtol=2e-7)
        pure = dict(center=(0, 0, 6), force_n=[0, 0, 1])
        _, value = ff.synthesize_finite_fault(self.folder, pure, [0, 0, 2])
        self.assertLess(value[2], 0)

    def test_nearest_and_shapes(self):
        base = dict(POINT, center=(0, 0, 6))
        _, a = ff.synthesize_finite_fault(self.folder, dict(base, center=(0, 0, 6.05)),
                                          (1.02, 0, 2), interpolate_type=0)
        _, b = ff.synthesize_finite_fault(self.folder, base, (1, 0, 2))
        np.testing.assert_array_equal(a, b)
        for spec in (dict(shape="disk", radius_km=.5), dict(shape="gaussian", sigma_km=.1)):
            src = dict(base, **spec, n_azimuth=4, n_radius=1)
            _, normal = ff.synthesize_finite_fault(self.folder, src, (2., 1., 2))
            _, delayed = ff.synthesize_finite_fault(self.folder, dict(src, moment_rate=[.2, .8]),
                                                    (2., 1., 2))
            np.testing.assert_array_equal(normal, delayed)

    def test_reject_mismatches(self):
        src = dict(POINT, center=(0, 0, 6))
        for opts in [dict(receiver=(0, 2, 1)), dict(receiver=(0, 2, 2), sampling_num=4),
                     dict(receiver=(0, 2, 2), start_time_s=0),
                     dict(receiver=(0, 2, 2), output_type="velo"), dict(receiver=(20, 0, 2))]:
            with self.assertRaises(ValueError):
                ff.synthesize_finite_fault(self.folder, src, **opts)
        with self.assertRaisesRegex(ValueError, "either top or center"):
            ff.synthesize_finite_fault(self.folder, dict(src, shape="rectangle", top=(0, 0, 5)),
                                       (0, 2, 2))
        with self.assertRaisesRegex(ValueError, "Ambiguous"):
            ff.synthesize_finite_fault(self.folder, src, (0, 180, 2), coordinates="geographic")


if __name__ == "__main__":
    unittest.main()
