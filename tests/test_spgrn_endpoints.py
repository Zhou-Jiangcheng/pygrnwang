"""Check SPGRN time precision and coarse output intervals against native FFT grids."""

from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import numpy as np

from pygrnwang.create_spgrn2012 import create_inp_spgrn2012
from pygrnwang.create_spgrn2020 import create_dir_spgrn, create_inp_spgrn2020
from pygrnwang.read_green_info_spgrn import read_green_info_spgrn
from pygrnwang.read_spgrn2020 import read_spgrn_data_by_index


ROOT = Path(__file__).resolve().parents[1]
MODEL = ROOT / "docs/_static/comparisons/2026-09-15/model-ak135fc.nd"
VERSIONS = (
    ("spgrn2012", create_inp_spgrn2012, 91),
    ("spgrn2020", create_inp_spgrn2020, 94),
)


def generate_input(folder, writer, window, dt, start=-10, velocity=6):
    create_dir_spgrn(10, 0, folder)
    if writer is create_inp_spgrn2012:
        timing = dict(t0=start, v0=velocity)
    else:
        timing = dict(green_before_p=-start)
    path = writer(
        path_green=folder, event_depth=10, receiver_depth=0,
        path_nd=str(MODEL), spec_time_window=window, sampling_interval=dt,
        max_frequency=0.05, max_slowness=0.3, anti_alias=0.01,
        gravity_fc=0, gravity_harmonic=0, cal_sph=1, cal_tor=1,
        source_radius=0, cal_gf=1, time_window=window, source_duration=10,
        dist_range=[30, 45], delta_dist_range=[5, 5], **timing,
    )
    return Path(path)


class SpgrnEndpoints(unittest.TestCase):
    def test_input_precision(self):
        window, dt = 254 / 3, 1 / 3
        start, velocity = -10.0000001, 6.0000001
        for name, writer, line in VERSIONS:
            with self.subTest(backend=name), tempfile.TemporaryDirectory() as tmp:
                path = generate_input(tmp, writer, window, dt, start, velocity)
                lines = path.read_text().splitlines()
                for row in (41, line):
                    self.assertEqual(list(map(float, lines[row].split())), [window, dt])
                expected = [start, velocity] if name == "spgrn2012" else [start]
                self.assertEqual(list(map(float, lines[line + 1].split())), expected)

    @unittest.skipUnless(shutil.which("gfortran"), "requires a Fortran compiler")
    def test_native_coarse_grid_never_extends_past_fft(self):
        for name, writer, line in VERSIONS:
            with self.subTest(backend=name), tempfile.TemporaryDirectory() as tmp:
                src = ROOT / "fortran_src_codes" / (name + "_src")
                files = sorted(f for f in src.iterdir() if f.suffix == ".f")
                files.remove(src / "qpalloc.f")
                exe = Path(tmp) / "probe.exe"
                build = subprocess.run(
                    ["gfortran", str(src / "qpalloc.f"), *map(str, files), "-o", str(exe)],
                    cwd=tmp, capture_output=True, timeout=180,
                )
                self.assertEqual(build.returncode, 0, build.stderr)

                # The 256-point FFT ends at 127.5 s. Step 1.5 s hits it exactly.
                # Rounding 127.5/2 would request an additional point at 128 s.
                for dtout, expected in ((0.5, 256), (1.5, 86), (2.0, 64)):
                    path = generate_input(Path(tmp) / str(dtout), writer, 127.5, 0.5)
                    lines = path.read_text().splitlines()
                    self.assertEqual(list(map(float, lines[line].split())), [127.5, 0.5])
                    lines[line] = f"127.5  {dtout}"
                    path.write_text("\n".join(lines) + "\n")
                    run = subprocess.run(
                        [str(exe)], input=f"{path}\n", cwd=path.parent,
                        capture_output=True, text=True, timeout=120,
                    )
                    self.assertEqual(run.returncode, 0, run.stderr)
                    self.assertNotIn("STOP", run.stderr)
                    info = read_green_info_spgrn(path.parent, 10)
                    self.assertEqual(info["samples_num"], expected)
                    self.assertEqual(info["time_window"], (expected - 1) * dtout)
                    block = read_spgrn_data_by_index(path.parent / "grn_d10.00", 1, info)
                    if dtout == 0.5:
                        reference = block
                        self.assertGreater(np.max(np.abs(reference)), 0)
                    else:
                        np.testing.assert_array_equal(block, reference[:, ::int(dtout / 0.5)])
