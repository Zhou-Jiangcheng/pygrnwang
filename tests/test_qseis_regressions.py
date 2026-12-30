"""Regression tests for QSEIS input grids, storage, timing and finite differences."""

import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from pygrnwang import create_qseis06_bulk as bulk06
from pygrnwang import create_qseis2025_bulk as bulk25
from pygrnwang.create_qseis2025 import (
    check_output_qseis2025,
    convert_qseis_ascii,
    qseis2025_output_coms,
)
from pygrnwang.read_qseis06 import seek_qseis06
from pygrnwang.read_qseis06_diff import (
    seek_qseis06_strain_rate_diff,
    seek_qseis06_stress_rate_diff,
)
from pygrnwang.read_qseis2025 import seek_qseis2025


READERS = (seek_qseis06, seek_qseis2025)
ISO = [1, 0, 0, 1, 0, 1]


def metadata(count, dt=1, receiver=0):
    return dict(
        sampling_num=count, sampling_interval=dt, time_window=(count - 1) * dt,
        event_depth_list=[10], receiver_depth_list=[receiver], wavelet_type=1,
        grn_dist_range=[1, 3], grn_delta_dist=1, N_each_group=3,
        flat_earth_transform=True, time_reduction_velo=0,
    )


def write_binary(folder, radial, n_dist=1):
    folder.mkdir(parents=True, exist_ok=True)
    tr = np.zeros((n_dist, 4, len(radial)), dtype=np.float32)
    tr[:, 0] = tr[:, 3] = radial
    tr.tofile(folder / "grn_tr.bin")
    np.zeros_like(tr).tofile(folder / "grn_tz.bin")
    np.zeros_like(tr[:, :2]).tofile(folder / "grn_tt.bin")


def write_times(folder):
    np.array([1, 2, 3], dtype=np.float32).tofile(folder / "tp_table.bin")
    np.array([2, 4, 6], dtype=np.float32).tofile(folder / "ts_table.bin")


class QseisRegressionTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_input_grids_match_backend_and_preserve_small_tolerance(self):
        model = self.root / "model.nd"
        model.write_text("0 6 3 2.5 500 250\n20 6 3 2.5 500 250\n")
        for prepare, extra in (
            (bulk25.pre_process_qseis2025,
             dict(output_observables=[1, 0, 0, 0, 0], eps_estimate_wavenumber=1e-8)),
            (bulk06.pre_process_qseis06, {}),
            (bulk06.pre_process_qseis06_strain_rate, dict(path_bin="unused")),
        ):
            with self.subTest(prepare=prepare.__name__):
                dest = self.root / prepare.__name__
                with patch.object(bulk25, "create_tpts_table"), \
                        patch.object(bulk06, "create_tpts_table"), \
                        patch.object(bulk06, "taup_create_npz_file"):
                    prepare(
                        processes_num=1, path_green=str(dest), event_depth_list=[10],
                        receiver_depth_list=[0], dist_range=[1, 3], delta_dist=1,
                        N_each_group=3, time_window=10, sampling_interval=0.3,
                        path_nd=str(model), **extra,
                    )
                info = json.loads((dest / "green_lib_info.json").read_text(encoding="utf8"))
                lines = (dest / "10.00/0.00/0_0/grn.inp").read_text().splitlines()
                _, window, count = lines[46].split()
                self.assertEqual(info["sampling_num"], int(count))
                self.assertEqual(int(count), 34)
                self.assertEqual(info["requested_sampling_interval"], 0.3)
                self.assertEqual(info["sampling_interval"], float(window) / (int(count) - 1))
                if prepare is bulk25.pre_process_qseis2025:
                    self.assertEqual(float(lines[74].split()[0]), 1e-8)

    def test_old_metadata_uses_actual_grid_for_integration(self):
        write_binary(self.root / "10.00/0.00/0_0", np.ones(34))
        info = dict(metadata(34, 0.3), time_window=10)
        for reader in READERS:
            with self.subTest(reader=reader.__name__):
                disp = reader(self.root, 10, 0, 0, 1, ISO, 3.3, rotate=False, green_info=info)
                np.testing.assert_allclose(disp[0], np.arange(1, 35) / 3.3, atol=1e-6)

    def test_reduction_uses_distance_written_for_stored_receiver(self):
        folder = self.root / "10.00/100.00"
        write_binary(folder / "0_0", np.eye(1, 1001)[0])
        write_times(folder)
        info = dict(metadata(1001, 0.1, 100), grn_dist_range=[600, 600],
                    time_reduction_velo=8)
        for reader in READERS:
            for flatten, expected in ((True, 738), (False, 750)):
                with self.subTest(reader=reader.__name__, flatten=flatten):
                    info["flat_earth_transform"] = flatten
                    vel = reader(self.root, 10, 95, 0, 600, ISO, 10, output_type="velo",
                                 pad_zeros=True, rotate=False, green_info=info)
                    np.testing.assert_array_equal(np.flatnonzero(vel[0]), [expected])

    def test_mixed_storage_for_both_readers(self):
        folder = self.root / "10.00/0.00/0_0"
        folder.mkdir(parents=True)
        flags = [1, 0, 0, 0, 0]
        components = qseis2025_output_coms(flags)
        for value, (component, sources) in enumerate(components, 1):
            for source in sources:
                data = np.tile([0, 10, value, 30], (8, 1))
                np.savetxt(folder / f"{source}.{component}", data, header="t a b c", comments="")
        # Convert one component at a time and discard its original ASCII files.
        for component in [None] + components:
            if component:
                convert_qseis_ascii(folder, [component], remove=True)
            self.assertEqual(check_output_qseis2025(folder, flags, 8, 3, True), [])
            for reader in READERS:
                with self.subTest(reader=reader.__name__, component=component):
                    vel = reader(self.root, 10, 0, 0, 2, [1, 1, 0, 1, 0, 1], 1,
                                 output_type="velo", rotate=False, green_info=metadata(8))
                    np.testing.assert_allclose(vel, np.tile([[2], [-3], [-1]], (1, 8)))

    def test_unsupported_qseis06_output_raises_before_reading(self):
        with self.assertRaisesRegex(ValueError, "output_type"):
            seek_qseis06(self.root, 10, 0, 0, 1, ISO, 1, output_type="stress")

    def test_shift_uses_local_model_unless_overridden(self):
        folder = self.root / "10.00/0.00"
        write_binary(folder / "0_0", np.arange(12))
        write_times(folder)
        local = self.root / "noQ.nd"
        local.write_text("0 6 3 2.5\n")
        for reader in READERS:
            for model, expected in ((None, str(local)), ("prem", "prem")):
                with self.subTest(reader=reader.__name__, model=model), \
                        patch("pygrnwang.utils.cal_first_p_s", return_value=(1, 2)) as query:
                    reader(self.root, 10, 0, 0, 1, ISO, 1, shift=True,
                           green_info=metadata(12), model_name=model)
                    self.assertEqual(str(query.call_args.kwargs["model_name"]), expected)

    def test_binary_derivatives_at_surface_and_depth(self):
        model = self.root / "noQ.nd"
        model.write_text("0 6 3 2.5\n10 6 3 2.5\n")
        for depth, order in ((0, 2), (5, 4)):
            folder = self.root / ("10.00/%.2f" % depth)
            for i in range((2 if depth else 1) * order + 1):
                write_binary(folder / f"0_{i}", np.ones(16), n_dist=3)
            write_times(folder)
            info = dict(metadata(16, receiver=depth), dist_range=[1, 3], delta_dist=1,
                        diff_accu_order=order, k_dr=0.01, dz=0.1, path_nd_without_Q=str(model))
            for mechanism in (ISO, [-0.5, 0, 0, -0.5, 0, 1]):
                with self.subTest(depth=depth, order=order, mechanism=mechanism):
                    args = self.root, 10, depth, 0, 3, mechanism, 1
                    strain, table, *_ = seek_qseis06_strain_rate_diff(
                        *args, before_p=3, only_seismograms=False, green_info=info
                    )
                    self.assertEqual(table, {"p_onset": 3, "s_onset": 6})
                    np.testing.assert_allclose(strain[0], 1 / 3000)
                    np.testing.assert_allclose(strain[1:5], 0, atol=1e-15)
                    stress = seek_qseis06_stress_rate_diff(*args, green_info=info)
                    np.testing.assert_allclose(stress[0] - stress[3], 2 * 2500 * 3000**2 / 3000)
                    np.testing.assert_allclose(stress[1], 0, atol=1e-7)


if __name__ == "__main__":
    unittest.main()
