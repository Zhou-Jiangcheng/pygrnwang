"""Regression coverage for shared waveform, model and tensor calculations."""

from io import StringIO
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from pygrnwang import focal_mechanism as fm, geo, pytaup, signal_process, utils
from pygrnwang.create_nd_by_crust1_ak135 import create_nd_by_crust1_ak135


class ArrivalTests(unittest.TestCase):
    def correct(self, arrivals, start=0, table=(10, 20), length=40):
        trace = np.zeros((2, length), dtype=int)
        for i, amplitude in [(5, 1), (10, 2), (20, 3), (25, 4)]:
            if 0 <= i - start < length:
                trace[:, i - start] = [amplitude, -amplitude]
        with patch.object(utils, "cal_first_p_s", return_value=arrivals):
            data, p, s = utils.shift_green2real_tpts(
                trace, dict(p_onset=table[0], s_onset=table[1]),
                10 - start, 1, 10, 100,
            )
        np.testing.assert_allclose([p, s], arrivals)
        np.testing.assert_allclose(data[0], -data[1])
        return data[0]

    def test_shifts_both_arrivals_without_stretching_coda(self):
        data = self.correct((12, 23))
        np.testing.assert_array_equal(data[[7, 12, 23, 28]], [1, 2, 3, 4])
        self.assertEqual(data[10], 0)
        self.assertEqual(data[21], 0)

    def test_earlier_arrivals_and_window_boundaries(self):
        data = self.correct((8, 16), start=4)
        np.testing.assert_array_equal(data[[4, 12, 17]], [2, 3, 4])
        np.testing.assert_array_equal(data[-4:], 0)
        np.testing.assert_array_equal(self.correct((100, 110)), 0)
        self.assertEqual(self.correct((12, 23), length=15)[12], 2)

    def test_missing_s_shifts_by_p_only(self):
        data = self.correct((12, np.nan), table=(10, np.nan))
        np.testing.assert_array_equal(data[[7, 12, 22, 27]], [1, 2, 3, 4])
        with self.assertRaisesRegex(ValueError, "finite P"):
            self.correct((np.nan, 30))

    def test_shift_model_prefers_library_and_allows_override(self):
        with tempfile.TemporaryDirectory() as folder:
            self.assertEqual(utils.resolve_shift_model(folder, None), "ak135")
            path = Path(folder, "noQ.nd")
            path.touch()
            self.assertEqual(utils.resolve_shift_model(folder, None), str(path))
            self.assertEqual(utils.resolve_shift_model(folder, "iasp91"), "iasp91")


class NumericTests(unittest.TestCase):
    def test_scalar_moment_for_large_integer_and_single_precision(self):
        for dtype, amplitude in [(np.int64, 10**18), (np.float32, 1e20)]:
            tensor = np.array([0, amplitude, 0, 0, 0, 0], dtype=dtype)
            with np.errstate(over="raise", invalid="raise"):
                for function in (fm.moment_from_moment_tensor, fm.cal_m0_from_mt):
                    self.assertEqual(function(tensor), float(tensor[1]))
                    batch = np.column_stack([tensor, -tensor])
                    np.testing.assert_allclose(function(batch), [amplitude, amplitude])
                scaled = fm.check_convert_fm(np.array([1, *tensor], dtype=dtype))
                np.testing.assert_allclose(scaled, [0, 1, 0, 0, 0, 0])
        with self.assertRaises(ValueError):
            fm.check_convert_fm([1, 0, 0, 0, 0, 0, 0])

    def test_integer_rotation_and_taper(self):
        tensor = np.array([[1, 0, 0, 0, 0, 0]])
        result = geo.rotate_symmetric_tensor_series(tensor, np.pi / 4)
        np.testing.assert_allclose(result, [[0.5, -0.5, 0, 0.5, 0, 0]])
        values = np.ones(8, dtype=int)
        tapered = signal_process.taper(values, taper_length=3)
        np.testing.assert_allclose(tapered[:3], np.hanning(6)[:3], atol=1e-15)
        np.testing.assert_allclose(tapered, tapered[::-1])
        np.testing.assert_array_equal(values, 1)

    def test_dateline_in_both_directions(self):
        for sign in (1, -1):
            source = np.array([0, sign * 179.9, 0])
            cells = np.array([[0, -sign * 179.9, 0]])
            ned = geo.convert_sub_faults_geo2ned(cells, source)
            exact = geo.convert_sub_faults_geo2ned(cells, source, approximate=False)
            self.assertAlmostEqual(ned[0, 1], sign * 0.2 * geo.d2m, places=5)
            self.assertAlmostEqual(ned[0, 1], exact[0, 1], delta=0.1)


class ModelTests(unittest.TestCase):
    def test_model_rows_and_single_layer(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder, "model.nd")
            path.write_text("0 6 3 2.7 600 300\nmantle\n10 8 4 3 900 400\n")
            with self.assertRaisesRegex(ValueError, "line 1"):
                utils.read_nd(path)
            self.assertEqual(utils.read_nd(path, with_Q=True).shape, (2, 6))
            path.write_text("0 6 3 2.7\n10\n")
            with self.assertRaisesRegex(ValueError, "line 2"):
                utils.read_nd(path)
        row = utils.read_layerd_material(StringIO("1000 2700 6000 3000 600 300"), 3)
        np.testing.assert_array_equal(row, [1000, 2700, 6000, 3000, 600, 300])

    def test_crust_mantle_join(self):
        ak = ("0 5.8 3.4 2.6 600 300\n35 6.5 3.8 2.9 600 300\n"
              "mantle\n35 8.04 4.48 3.5 600 300\n80 8.1 4.5 3.5 600 300\n"
              "2891 13 7 5 600 300\nouter-core\n2891 8 0 10 600 0\n"
              "5153 10 0 12 600 0\ninner-core\n5153 11 3 13 600 300\n")
        with tempfile.TemporaryDirectory() as folder, patch(
            "pygrnwang.create_nd_by_crust1_ak135.CrustModel"
        ) as crust:
            source, result = Path(folder, "ak.nd"), Path(folder, "output.nd")
            for moho in (25, 35, 45):
                source.write_text(ak)
                crust.return_value.get_point.return_value = {
                    "lower_crust": [6.5, 3.8, 2.9, moho, 0],
                    "mantle": [8.0, 4.5, 3.5, 0, -moho],
                }
                model = create_nd_by_crust1_ak135(0, 0, folder, source, result)
                self.assertEqual(np.count_nonzero(model[:, 0] == moho), 2)
                self.assertTrue(np.all(model[2:4, 1] >= 8))
                self.assertEqual(result.read_text().splitlines()[2], "mantle")
                np.testing.assert_allclose(utils.read_nd(result, True), model)

    def test_rebuilt_obspy_model_invalidates_both_path_aliases(self):
        import obspy.taup
        model = Path(obspy.taup.__file__).parent / "data" / "ak135f_no_mud.nd"
        with tempfile.TemporaryDirectory() as folder, patch.object(
            pytaup, "_USE_JAVA", False
        ), patch.object(pytaup, "_MODEL_CACHE", {}):
            nd = Path(folder, "custom.nd")
            nd.write_bytes(model.read_bytes())
            npz = pytaup.taup_create_npz_file(str(nd))
            first = pytaup._get_model(npz)
            self.assertIs(first, pytaup._get_model(nd))
            pytaup.taup_create_npz_file(str(nd))
            second = pytaup._get_model(nd)
            self.assertIsNot(first, second)
            self.assertIs(second, pytaup._get_model(npz))
            self.assertIsNot(second, pytaup._get_model(nd, rebuild_npz=True))
