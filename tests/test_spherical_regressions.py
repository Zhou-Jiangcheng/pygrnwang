"""Spherical reader regressions with small, native-format records."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from pygrnwang.create_qssp2020 import mt_com_list, qssp_sampling_num
from pygrnwang.create_qssp2020_bulk import _check_job
from pygrnwang.read_by_qssp import call_qssp2020_read, create_inp_qssp2020_read, read_by_qssp
from pygrnwang.read_qssp2020 import seek_qssp2020
from pygrnwang.read_spgrn2012 import seek_spgrn2012
from pygrnwang.read_spgrn2020 import (
    GridGFCache,
    read_spgrn_data_by_index,
    read_spgrn_data_two_indices,
    seek_spgrn2020,
    synthesize_from_cache,
)


ISO = [1, 0, 0, 1, 0, 1]
READERS = (seek_spgrn2012, seek_spgrn2020)


def record(values):
    """Pack one sequential unformatted Fortran record."""
    values = np.asarray(values, dtype=np.float32)
    marker = np.int32(values.nbytes).tobytes()
    return marker + values.tobytes() + marker


class SphericalReaders(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.folder = self.root / "GreenFunc" / "10.00" / "0.00"
        self.folder.mkdir(parents=True)
        self.info = dict(
            time_window=64.25, sampling_interval=0.5, samples_num=130,
            dist_list=[30, 35], event_depth_list=[10], receiver_depth_list=[0],
            green_before_p=10, t0=-10, v0=6,
        )
        self.path = self.folder / "grn_d10.00"
        self.data = np.arange(2 * 10 * 130, dtype=np.float32).reshape(2, 10, 130)
        self.write_records([-5, -4])
        for phase, times in (("p", [5.4485, 6.4]), ("s", [9, 11])):
            np.array(times, np.float32).tofile(self.folder / f"t{phase}_table.bin")
            native = [[t, 0, 0] for t in times]
            (self.folder / f"t{phase}table.dat").write_bytes(record(native))

    def write_records(self, starts):
        with self.path.open("wb") as fp:
            for start, block in zip(starts, self.data):
                fp.write(record([start]))
                for component in block:
                    fp.write(record(component))

    def test_half_sample_boundary_and_second_record(self):
        block = read_spgrn_data_by_index(self.path, 1, self.info)
        np.testing.assert_array_equal(block, self.data[1])
        pair = read_spgrn_data_two_indices(self.path, 0, 1, self.info)
        np.testing.assert_array_equal(pair, self.data)

    def test_start_header_in_both_readers_and_cache(self):
        for dist, i, skip in ((30, 0, 10), (35, 1, 8)):
            for reader in READERS:
                for interpolation in (0, 1):
                    with self.subTest(reader=reader.__name__, dist=dist, mode=interpolation):
                        result = reader(
                            self.root, 10, 0, 0, dist, ISO, 2, output_type="velo",
                            green_info=self.info, interpolate_type=interpolation, pad_zeros=True,
                        )
                        np.testing.assert_array_equal(result[2, :-skip], self.data[i, 0, skip:])
                        np.testing.assert_array_equal(result[:, -skip:], 0)
            cache = GridGFCache(self.root, self.info)
            stack, _ = synthesize_from_cache(
                cache, 10, 0, 0, dist, [ISO], 2, output_type="velo", pad_zeros=True
            )
            np.testing.assert_array_equal(stack[0], result)

    def test_off_grid_2012_uses_nearest_header(self):
        # Recomputing t0 + 32 / v0 would shift by 9 samples instead of 10.
        result = seek_spgrn2012(
            self.root, 10, 0, 0, 32, ISO, 2, output_type="velo",
            green_info=self.info, pad_zeros=True,
        )
        np.testing.assert_array_equal(result[2, :-10], self.data[0, 0, 10:])

    def test_before_p_and_shift_use_stored_start_and_local_model(self):
        local = self.root / "noQ.nd"
        local.touch()
        for reader in READERS:
            with patch("pygrnwang.utils.cal_first_p_s", return_value=(5.4485, 9)) as query:
                result = reader(
                    self.root, 10, 0, 0, 30, ISO, 2, output_type="velo",
                    green_info=self.info, before_p=10, shift=True,
                )
                self.assertEqual(Path(query.call_args.kwargs["model_name"]), local)
                self.assertEqual(result[2, 0], self.data[0, 0, 1])

    def test_cache_large_shifts_in_either_direction(self):
        for start in (-75, -65, 65, 75):
            self.write_records([start, start])
            cache = GridGFCache(self.root, self.info)
            stack, _ = synthesize_from_cache(
                cache, 10, 0, 0, 30, [ISO], 2, output_type="velo", pad_zeros=True
            )
            np.testing.assert_array_equal(stack, 0)

    def test_unsupported_observable(self):
        for reader in READERS:
            with self.assertRaisesRegex(ValueError, "output_type"):
                reader(self.root, 10, 0, 0, 30, ISO, 2, "stress", green_info=self.info)
        with self.assertRaisesRegex(ValueError, "output_type"):
            synthesize_from_cache(GridGFCache(self.root, self.info), 10, 0, 0, 30, [ISO], 2, "stress")

    def test_qssp_legacy_half_sample_metadata(self):
        self.assertEqual(qssp_sampling_num(64.25, 0.5), 130)
        self.assertEqual(qssp_sampling_num(64.5, 0.5), 130)
        self.assertEqual(qssp_sampling_num(64.24, 0.5), 129)
        info = dict(
            self.info, sampling_num=129, grn_dist_range=[30, 35], grn_delta_dist=5,
            time_reduction=0, output_observables=[0] * 10 + [1],
        )
        for name in mt_com_list:
            folder = self.folder / name
            folder.mkdir()
            self.data[:, 0].tofile(folder / "_gravimeter.bin")
            self.assertEqual(_check_job(self.root, info, 10, 0, name), [])
        result = seek_qssp2020(
            self.root, 10, 0, 0, 35, [0, 0, 0, 0, 0, 1], 2, "gravimeter",
            green_info=info,
        )
        np.testing.assert_array_equal(result[0], self.data[1, 0])

    def test_direct_qssp_can_keep_native_time(self):
        info = dict(self.info, source_duration=1.0, output_observables=[0, 1] + [0] * 9)
        samples = np.zeros((3, 130))
        samples[:, 10] = [1, 2, 3]
        for component, trace in zip("enz", samples):
            np.savetxt(self.folder / f"_velo_{component}.dat",
                       np.column_stack((np.arange(130) * 0.5, trace)),
                       header="TIME read", comments="")
        args = (self.root, 10, -70, 10, 10.3, -70, 0, ISO, 2)
        with patch("pygrnwang.read_by_qssp.create_inp_qssp2020_read",
                   return_value=str(self.folder / "read.inp")), \
             patch("pygrnwang.read_by_qssp.call_qssp2020_read"):
            native = read_by_qssp(*args, output_type="velo", green_info=info,
                                  center_source=False)
            centered = read_by_qssp(*args, output_type="velo", green_info=info)
        np.testing.assert_array_equal(native, samples)
        np.testing.assert_array_equal(centered[:, :-1], samples[:, 1:])
        np.testing.assert_array_equal(centered[:, -1], 0)

    def test_direct_source_location_and_cache_identity(self):
        info = dict(
            self.info, spec_time_window=128, max_frequency=0.1, max_slowness=0.3,
            anti_alias=0.01, turning_point_filter=0, turning_point_d1=0,
            turning_point_d2=6371, free_surface_filter=1, gravity_fc=0,
            gravity_harmonic=0, cal_sph=1, cal_tor=1, min_harmonic=50,
            max_harmonic=300, source_radius=0, source_duration=10,
            output_observables=[1] + [0] * 10, time_reduction=0, path_nd=None,
            earth_model_layer_num=None, physical_dispersion=0,
        )
        args = ("hash", self.root, 10.2, -70.1, 10, 10.3, -70.2, 0)
        first = Path(create_inp_qssp2020_read(*args, ISO, info))
        values = first.read_text().splitlines()[112].split()
        self.assertEqual(list(map(float, values[7:9])), [10.2, -70.1])
        self.assertNotEqual(first, Path(create_inp_qssp2020_read(*args, [0, 90, 0], info)))
        info["output_observables"][1] = 1
        self.assertNotEqual(first, Path(create_inp_qssp2020_read(*args, ISO, info)))

    @patch("pygrnwang.utils.subprocess.Popen")
    def test_direct_runner_failure_and_reuse(self, popen):
        inp = self.folder / "read.inp"
        marker = self.folder / ".finished"
        inp.write_text("source A")
        process = popen.return_value
        process.communicate.return_value = (b"done", b"")
        process.returncode = 0
        call_qssp2020_read(self.root, inp)
        call_qssp2020_read(self.root, inp, check_finished=True)
        self.assertEqual(popen.call_count, 1)
        inp.write_text("source B")
        process.returncode = 1
        with self.assertRaisesRegex(RuntimeError, "exit code"):
            call_qssp2020_read(self.root, inp, check_finished=True)
        self.assertFalse(marker.exists())
        self.assertTrue((self.folder / ".failed").exists())
        process.returncode = 0
        with self.assertRaisesRegex(RuntimeError, "missing"):
            call_qssp2020_read(
                self.root, inp, check_finished=True,
                green_info=dict(self.info, output_observables=[1] + [0] * 10),
            )
        self.assertFalse(marker.exists())
        process.communicate.return_value = (b"", b"STOP error")
        with self.assertRaisesRegex(RuntimeError, "STOP"):
            call_qssp2020_read(self.root, inp, check_finished=True)
        self.assertFalse(marker.exists())
