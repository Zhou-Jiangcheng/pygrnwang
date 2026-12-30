"""Check spherical readers against pulses on a known source-origin time axis."""

from pathlib import Path
import tempfile
import unittest

import numpy as np
from scipy.io import FortranFile

from pygrnwang.create_qssp2020 import mt_com_list
from pygrnwang.read_qssp2020 import seek_qssp2020
from pygrnwang.read_spgrn2012 import seek_spgrn2012
from pygrnwang.read_spgrn2020 import GridGFCache, seek_spgrn2020, synthesize_from_cache


ISO = [1, 0, 0, 1, 0, 1]
N = 32


class SphericalAlignmentTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.folder = self.root / "GreenFunc" / "10.00" / "0.00"
        self.folder.mkdir(parents=True)
        for phase, times in (("p", [5, 6]), ("s", [9, 11])):
            # The 2012 and QSSP readers use flat tables. SPGRN2020 uses
            # Fortran records of (time, takeoff, slowness) per distance.
            np.asarray(times, np.float32).tofile(self.folder / f"t{phase}_table.bin")
            with FortranFile(self.folder / f"t{phase}table.dat", "w") as f:
                f.write_record(np.array([[t, 0, 0] for t in times], np.float32))

    def write_spgrn(self, starts, vertical, dt):
        self.info = dict(
            event_depth_list=[10], receiver_depth_list=[0], dist_list=[30, 35],
            sampling_interval=dt, time_window=(N - 1) * dt, samples_num=N,
            green_before_p=10, t0=-11, v0=5,
        )
        with FortranFile(self.folder / "grn_d10.00", "w") as f:
            for start, z in zip(starts, vertical):
                f.write_record(np.array([start], np.float32))
                f.write_record(np.asarray(z, np.float32))  # vertical explosion basis
                for _ in range(9):
                    f.write_record(np.zeros(N, np.float32))
        self.cache = GridGFCache(self.root, self.info)

    def check_spgrn(self, distance, expected, interpolate):
        params = dict(srate=1 / self.info["sampling_interval"], output_type="velo",
                      pad_zeros=True)
        for reader in (seek_spgrn2012, seek_spgrn2020, synthesize_from_cache):
            with self.subTest(reader=reader.__name__, distance=distance):
                if reader is synthesize_from_cache:
                    stack, _ = reader(self.cache, 10, 0, 0, distance, [ISO], **params)
                    result = stack[0]
                else:
                    result = reader(
                        self.root, 10, 0, 0, distance, ISO, **params,
                        interpolate_type=interpolate, green_info=self.info,
                    )
                np.testing.assert_allclose(result, expected, atol=1e-6)

    def test_interpolation_preserves_absolute_pulse_across_midpoint(self):
        # Both records have a pulse at origin + 10 s. At 1 Hz the different
        # start times put the pulse at local indices 15 and 14.
        raw = np.zeros((2, N))
        raw[0, 15] = raw[1, 14] = 1
        raw[:, 0] = 8  # pre-origin energy must never wrap to the tail
        self.write_spgrn([-5, -4], raw, dt=1)
        expected = np.zeros((3, N))
        expected[2, 10] = 1
        for distance in (32.49999, 32.5, 32.50001):
            self.check_spgrn(distance, expected, interpolate=1)

    def test_fractional_origin_and_zero_padding(self):
        # At dt=4 s and starts of -2/+2 s, native sample 3 lies at
        # 10/14 s. On the origin grid its value splits equally across
        # the two bracketing samples. Edge energy must stay on its side.
        raw = np.zeros((2, N), np.float32)
        raw[:, 3] = 1
        raw[0, 0] = raw[1, -1] = 8
        self.write_spgrn([-2, 2], raw, dt=4)
        for i, name in enumerate(mt_com_list):
            folder = self.folder / name
            folder.mkdir()
            for component in ("e", "n", "z"):
                trace = raw if i == 0 and component == "z" else np.zeros_like(raw)
                trace.tofile(folder / f"_velo_{component}.bin")

        for i, start in enumerate((-2, 2)):
            distance = self.info["dist_list"][i]
            expected = np.zeros((3, N))
            expected[2, 2 + i:4 + i] = 0.5
            expected[2, 0 if i == 0 else -1] = 4
            self.check_spgrn(distance, expected, interpolate=0)
            with self.subTest(reader="seek_qssp2020", start=start):
                info = dict(self.info, grn_dist_range=[30, 35], grn_delta_dist=5,
                            time_reduction=start, sampling_num=N)
                result = seek_qssp2020(
                    self.root, 10, 0, 0, distance, ISO, srate=0.25, output_type="velo",
                    green_info=info, pad_zeros=True,
                )
                np.testing.assert_allclose(result, expected, atol=1e-6)


if __name__ == "__main__":
    unittest.main()
