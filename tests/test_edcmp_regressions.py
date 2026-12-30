"""Regressions for layered EDCMP geometry, input parameters and bulk scaling."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from pygrnwang import create_edcmp_bulk as cmp_jobs, create_edgrn_bulk as grn_jobs
from pygrnwang.create_edcmp import check_output_edcmp2
from pygrnwang.create_edgrn import check_output_edgrn2
from pygrnwang.read_edcmp import seek_edcmp2_bulk


ROOT = Path(__file__).resolve().parents[1]
MODEL = ROOT / "docs/_static/comparisons/2026-09-15/model-ak135fc.nd"
GRID = dict(
    grn_source_depth_range=[10.0, 11.0], grn_source_delta_depth=1.0,
    grn_dist_range=[0.0, 120.0], grn_delta_dist=30.0, obs_depth_list=[0.0],
)


class EdcmpTests(unittest.TestCase):
    def test_depth_margin_and_fractional_sampling(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp, "edgrn2", "0.00")
            for rate in (0.5, 2.9):
                grn_jobs.pre_process_edgrn2(
                    8, tmp, **GRID, path_nd=str(MODEL), wavenumber_sampling_rate=rate
                )
                lines = (folder / "grn.inp").read_text().splitlines()
                self.assertEqual(list(map(float, lines[41].split())), [3, 10000, 12000])
                self.assertEqual(float(lines[51]), rate)
            # A complete two-layer table is stale after this preprocessing.
            (folder / "edgrn.ss").write_text(
                "5 0 120000 2 10000 11000 0 1 1\n" + ("0 " * 10 + "\n") * 10
            )
            problems = check_output_edgrn2(folder)
            self.assertTrue(any("2 source depths, expected 3" in p for p in problems))

    def test_separate_worker_limits(self):
        with tempfile.TemporaryDirectory() as tmp:
            grn_jobs.pre_process_edgrn2(8, tmp, **GRID, path_nd=str(MODEL))
            groups = cmp_jobs.pre_process_edcmp2(1, tmp, **GRID, layered=False)
            self.assertEqual(len(groups), 10)
            info = json.loads(Path(tmp, "green_lib_info.json").read_text())
            self.assertEqual(info["grn_source_depth_range"], [10, 11])
            for module, run, limit in (
                (grn_jobs, grn_jobs.create_grnlib_edgrn2_parallel, 8),
                (cmp_jobs, cmp_jobs.create_grnlib_edcmp2_parallel, 1),
            ):
                with patch.object(module, "run_jobs_parallel", return_value={}) as pool, \
                        patch.object(module, "_finish"):
                    run(tmp)
                self.assertEqual(pool.call_args.args[2], limit)

    def test_reject_logged_source_loss_but_not_zero_components(self):
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, "disp.bin").write_bytes(bytes(12))
            args = (tmp, (1, 0, 0, 0), 1, True)
            self.assertEqual(check_output_edcmp2(*args), [])
            Path(tmp, ".finished").write_text(" Warning: too deep sources ignored!\n")
            self.assertIn("too deep sources ignored", check_output_edcmp2(*args)[0])

    def test_bulk_scaling_with_lists(self):
        args = ("unused", [10, 11], [0, 0], [0, 0], [30, 60], [[0, 1, 0, 0, 0, 0]] * 2)
        opts = dict(times_mu=True, green_info=GRID, check_convert_pure_dp=False)
        with patch("numpy.fromfile", return_value=np.ones((2, 1, 5, 5, 3))):
            raw = seek_edcmp2_bulk(*args, **opts)
            result = seek_edcmp2_bulk(*args, **opts, area_km_sq_arr=[2, 3], slip_m_arr=[4, 5])
            np.testing.assert_allclose(result, raw * np.array([[8e6], [15e6]]))
            with self.assertRaises(ValueError):
                seek_edcmp2_bulk(*args, **opts, slip_m_arr=[1])

    @unittest.skipUnless(shutil.which("gfortran"), "requires a Fortran compiler")
    def test_deepest_layer_in_path_with_spaces(self):
        # Use the current sources, since older installed backends truncate
        # output paths at the first space and can write outside the library.
        with tempfile.TemporaryDirectory() as tmp:
            bindir = Path(tmp, "Scripts" if sys.platform == "win32" else "bin")
            bindir.mkdir()
            for name in ("edgrn2", "edcmp2"):
                src = ROOT / "fortran_src_codes" / (name + ".0_src")
                exe = bindir / (name + (".exe" if sys.platform == "win32" else ".bin"))
                sources = sorted(str(f) for f in src.iterdir() if f.suffix == ".f")
                build = subprocess.run(
                    ["gfortran", *sources, "-o", str(exe)], cwd=tmp, capture_output=True
                )
                self.assertEqual(build.returncode, 0, build.stderr)
            library = str(Path(tmp, "layered model"))
            cwd = os.getcwd()
            try:
                with patch.object(sys, "exec_prefix", tmp):
                    grn_jobs.pre_process_edgrn2(
                        1, library, **GRID, path_nd=str(MODEL), earth_model_layer_num=24
                    )
                    grn_jobs.create_grnlib_edgrn2_sequential(library, max_retries=0)
                    cmp_jobs.pre_process_edcmp2(1, library, **GRID)
                    cmp_jobs.create_grnlib_edcmp2_sequential(library, max_retries=0)
                    cmp_jobs.convert_pd2bin_edcmp2_all(library)
            finally:
                os.chdir(cwd)
            self.assertEqual(cmp_jobs.check_grnlib_edcmp2(library, check_values=True), [])
            data = np.fromfile(Path(library, "edcmp2_disp.bin"), dtype=np.float32)
            deepest = data.reshape(2, 5, 5, 3)[-1]
            for basis in (0, 1, 3):
                self.assertTrue(np.any(deepest[basis, 1:4] != 0), basis)
            # Reference obtained with an independent 10, 11, 12 km EDGRN table.
            np.testing.assert_allclose(deepest[1, 1, 1], 4.951934e-11, rtol=1e-4)


if __name__ == "__main__":
    unittest.main()
