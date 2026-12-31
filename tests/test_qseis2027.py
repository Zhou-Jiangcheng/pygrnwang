"""Check QSEIS2027 dispatch and compatibility with existing QSEIS readers."""

from pathlib import Path
import json
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from pygrnwang import create_qseis2025 as shared
from pygrnwang import create_qseis2025_bulk as shared_bulk
from pygrnwang import create_qseis2027_bulk as bulk
from pygrnwang.create_qseis2027 import call_qseis2027
from pygrnwang.read_qseis2025 import seek_qseis2025
from pygrnwang.read_qseis2027 import seek_qseis2027
from pygrnwang.read_syn import read_syn
from pygrnwang.wrappers import _get_binary_path


class Qseis2027Tests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.green = str(self.root)
        model = self.root / "model.nd"
        model.write_text("0 5.8 3.46 2.6 927 600\n20 5.8 3.46 2.6 927 600\n"
                         "20 6.5 3.85 2.9 927 600\n35 6.5 3.85 2.9 927 600\n")
        with patch.object(shared_bulk, "create_tpts_table"):
            bulk.pre_process_qseis2027(
                processes_num=1, path_green=self.green, event_depth_list=[10],
                receiver_depth_list=[0, 4], dist_range=[10, 20], delta_dist=10,
                N_each_group=2, time_window=15.5, sampling_interval=0.5,
                output_observables=[1] * 5, wavelet_duration=4, path_nd=str(model),
            )
        for depth in ("0.00", "4.00"):
            for phase in ("tp", "ts"):
                np.zeros(2, np.float32).tofile(self.root / "10.00" / depth / f"{phase}_table.bin")

    def test_prepared_waveform_format(self):
        info = json.loads((self.root / "green_lib_info.json").read_text())
        self.assertEqual(info["backend"], "qseis2027")
        self.assertEqual(info["waveform_dtype"], "float32")
        self.assertEqual(info["waveform_digits"], 9)

    def test_backend_choice_is_local_to_each_call(self):
        with patch.object(shared, "call_exe", return_value=False) as run:
            self.assertFalse(call_qseis2027(10, 0, 0, self.green))
            self.assertEqual(run.call_args.kwargs["name"], "qseis2027")
            self.assertFalse(shared.call_qseis2025(10, 0, 0, self.green))
            self.assertEqual(run.call_args.kwargs["name"], "qseis2025")
            task, = sum(shared_bulk._tasks(self.green, False), [])
            self.assertTrue(bulk._run_job(task))
            self.assertEqual(run.call_args.kwargs["name"], "qseis2027")

    @unittest.skipUnless(Path(_get_binary_path("qseis2027")).is_file(), "requires QSEIS2027")
    def test_native_multidepth_roundtrip(self):
        bulk.create_grnlib_qseis2027_sequential(self.green, convert_pd2bin=False, max_retries=0)
        self.assertEqual(bulk.check_grnlib_qseis2027(self.green), [])
        for depth in ("0.00", "4.00"):
            job = self.root / "10.00" / depth / "0_0"
            log = (job / ".finished").read_text(encoding="utf-8")
            self.assertIn("Version 2027", log)
            self.assertIn("Waveform output: float32 (9 digits)", log)
            self.assertTrue((job / "ex.szz").is_file())
        args = (self.green, 10, 4, 37, 20, [1, 2, 3, 4, 5, 6], 2)
        traces = {k: seek_qseis2027(*args, output_type=k)
                  for k in ("disp", "volume", "strain", "stress", "rota")}
        self.assertTrue(np.any(traces["stress"]))
        for wave in traces.values():
            self.assertEqual(wave.dtype, np.float32)
        # The separate volume and strain records should agree to single precision.
        tensor = traces["strain"].astype(np.float64)
        volume = traces["volume"].astype(np.float64).ravel()
        residual = volume - tensor[[0, 3, 5]].sum(axis=0)
        self.assertLess(np.linalg.norm(residual) / np.linalg.norm(volume), 3e-6)
        raw = np.loadtxt(job / "ex.tv", skiprows=1, dtype=np.float32)
        self.assertEqual(len((job / "ex.tv").read_text().splitlines()[1].split()[1]
                             .split("E")[0].split(".")[1]), 8)
        bulk.convert_pd2bin_qseis2027_all(self.green, remove=True)
        self.assertEqual(bulk.check_grnlib_qseis2027(self.green, check_values=True), [])
        disk = np.fromfile(job / "grn_tv.bin", np.float32).reshape(2, 4, -1)
        np.testing.assert_array_equal(disk[:, 0, :], raw[:, 1:].T)
        for kind, expected in traces.items():
            with self.subTest(kind=kind):
                np.testing.assert_array_equal(
                    expected, seek_qseis2025(*args, output_type=kind).astype(np.float32)
                )
                np.testing.assert_array_equal(
                    expected, read_syn("qseis2027", *args, output_type=kind)
                )

        for kind in ("disp", "velo", "acce", "volume", "strain", "strain_rate",
                     "stress", "stress_rate", "rota", "rota_rate"):
            result = read_syn("qseis2027", *args, output_type=kind, only_seismograms=False)
            self.assertEqual(result[0].dtype, np.float32)
        run = bulk.create_grnlib_qseis2027_sequential
        with patch.object(shared, "call_exe", side_effect=AssertionError("unexpected solver")):
            run(self.green, check_finished=True, max_retries=0)
        # A four-digit job can have exactly the same .bin size as a new one.
        (job / ".finished").write_text("Version 2027")
        run(self.green, check_finished=True, max_retries=0)
        self.assertIn("float32 (9 digits)", (job / ".finished").read_text(encoding="utf-8"))

    @unittest.skipUnless(Path(_get_binary_path("qseis2027")).is_file(), "requires QSEIS2027")
    def test_native_8193_sample_roundtrip(self):
        # A homogeneous half-space and a fixed slowness band keep this
        # odd-length, two-depth FFT regression small.
        nt = 8193
        with patch.object(shared_bulk, "create_tpts_table"):
            bulk.pre_process_qseis2027(
                processes_num=1, path_green=self.green, event_depth_list=[10],
                receiver_depth_list=[0, 4], dist_range=[5, 7], delta_dist=2,
                N_each_group=2, time_window=nt - 1, sampling_interval=1,
                output_observables=[0, 1, 0, 0, 0], wavelet_duration=5, wavelet_type=2,
                slowness_window=[0.01, 0.02, 0.30, 0.40], wavenumber_sampling_rate=4,
                flat_earth_transform=False, earth_model_layer_num=1,
                path_nd=str(self.root / "model.nd"),
            )
        bulk.create_grnlib_qseis2027_sequential(self.green, convert_pd2bin=False, max_retries=0)
        # A unit isotropic source reproduces the explosion basis directly.
        job = self.root / "10.00" / "4.00" / "0_0"
        raw = np.loadtxt(job / "ex.tv", skiprows=1, dtype=np.float32)
        self.assertEqual(raw.shape, (nt, 3))
        self.assertEqual(raw[-1, 0], nt - 1)
        self.assertTrue(np.any(raw[:, 2]))
        bulk.convert_pd2bin_qseis2027_all(self.green, remove=True)
        self.assertEqual(bulk.check_grnlib_qseis2027(self.green, check_values=True), [])
        self.assertEqual((job / "grn_tv.bin").stat().st_size, 2 * 4 * nt * 4)
        y = read_syn("qseis2027", self.green, 10, 4, 0, 7, [1, 0, 0, 1, 0, 1],
                     1, output_type="volume")
        self.assertEqual(y.dtype, np.float32)
        self.assertEqual(y.shape, (1, nt))
        np.testing.assert_array_equal(y[0], raw[:, 2])


if __name__ == "__main__":
    unittest.main()
