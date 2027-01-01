"""Numerical invariants for layered EDGRN and EDCMP with the current sources."""
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from pygrnwang import utils, wrappers


ROOT = Path(__file__).resolve().parents[1]
TABLES = "'./' 'ss' 'ds' 'cl'"


@unittest.skipUnless(shutil.which("gfortran"), "requires gfortran")
class LayeredTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.root = Path(tmp.name)
        cls.binaries = {}
        for name in ("edgrn2", "edcmp2"):
            src = ROOT / "fortran_src_codes" / (name + ".0_src")
            exe = cls.root / (name + (".exe" if sys.platform == "win32" else ".bin"))
            sources = sorted(str(f) for f in src.iterdir() if f.suffix == ".f")
            proc = subprocess.run(
                ["gfortran", *sources, "-O2", "-ffpe-trap=invalid,zero,overflow",
                 "-o", str(exe)], cwd=cls.root, capture_output=True
            )
            if proc.returncode:
                raise RuntimeError(proc.stderr.decode(errors="replace"))
            cls.binaries[name] = str(exe)

    def setUp(self):
        self.work = self.root / self._testMethodName
        self.work.mkdir()

    def solve(self, name, records):
        (self.work / "run.inp").write_text(records, encoding="ascii")
        marker = self.work / ".finished"
        # Exercise the wheel layout without using any previously installed solver.
        with patch.object(sys, "exec_prefix", str(self.work)), patch.object(
            wrappers, "_get_binary_path", side_effect=self.binaries.__getitem__
        ):
            ok = utils.call_exe("run.inp\n", str(marker), name, cwd=str(self.work))
        if not ok:
            self.fail((self.work / ".failed").read_text())
        return marker.read_text()

    def tables(self, receiver, layers, first=0):
        # SI units. Use the same radial/depth grid and smoothing in both runs.
        model = "".join(f"{i} {z} 6000 3464 2700\n" for i, z in enumerate(layers, 1))
        self.solve("edgrn2", f"{receiver}\n101 {first} 10000\n3 6000 6200\n"
                   f"16\n{TABLES}\n{len(layers)}\n{model}")
        result = []
        for name in ("ss", "ds", "cl"):
            with (self.work / name).open() as stream:
                next(line for line in stream if not line.startswith("#"))
                values = np.loadtxt(stream)
            self.assertTrue(np.isfinite(values).all())
            result.append(values.reshape(3, 101, -1))
        return result

    def point_tilt(self, z, rake, receivers="(0,0)"):
        # A point lies exactly on the axis. A rectangle's centre may not.
        n = len(receivers.split())
        log = self.solve("edcmp2", f"0\n{n}\n{receivers}\n'./'\n0 0 0 1\n"
                         f"'disp' 'strain' 'stress' 'tilt'\n1\n"
                         f"1 1 0 0 {z} 0 0 0 0 {rake}\n1\n{TABLES}\n")
        tilt = np.loadtxt(self.work / "tilt", ndmin=2)[:, 2:]
        self.assertTrue(np.isfinite(tilt).all())
        return tilt, log

    def test_homogeneous_layer_subdivision(self):
        ref = self.tables(1000, [0, 12000])
        # Put identical 1 m sublayers on both propagation paths.
        split = self.tables(1000, [0, 3500, 3501, 7500, 7501, 12000])
        for a, b in zip(split, ref):
            for col in range(a.shape[-1]):
                x, y = a[:, :, col], b[:, :, col]
                self.assertLessEqual(np.linalg.norm(x - y), 1e-5 * np.linalg.norm(y))

    def test_surface_axis_in_both_directions(self):
        self.tables(0, [0, 12000])
        # Free-surface point-source solution. Allow EDGRN smoothing and truncation.
        exact = 3 / (2 * math.pi * 6000**3)
        for rake, direction in [(0, [1, 0]), (90, [0, -1])]:
            tilt, log = self.point_tilt(6000, rake)
            self.assertNotIn("approximate axis", log)
            np.testing.assert_allclose(tilt[0] / exact, direction, rtol=4e-3, atol=1e-7)

    def test_buried_axis_uses_interpolated_shear_and_derivative(self):
        _, ds, _ = self.tables(1000, [0, 12000])
        for z, row in [(6050, ds[:2, 0].mean(axis=0)), (6200, ds[-1, 0])]:
            tilt, _ = self.point_tilt(z, 45)
            expected = (2 * row[6] - row[9]) * np.array([-1, 1]) / math.sqrt(2)
            np.testing.assert_allclose(tilt[0], expected, rtol=1e-7, atol=0)

    def test_missing_or_regularized_axis_warns_once(self):
        for receiver, first in [(1000, 100), (6000, 0)]:
            self.tables(receiver, [0, 12000], first=first)
            _, log = self.point_tilt(6000, 0, "(0,0) (0,0)")
            self.assertEqual(log.count("approximate axis"), 1)


if __name__ == "__main__":
    unittest.main()
