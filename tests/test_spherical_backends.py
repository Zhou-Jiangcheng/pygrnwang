"""Native time-grid regression tests using the current Fortran sources."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from pygrnwang import create_spgrn2012_bulk as s12, create_spgrn2020_bulk as s20
from pygrnwang.read_green_info_spgrn import read_green_info_spgrn


ROOT = Path(__file__).resolve().parents[1]
MODEL = ROOT / "docs/_static/comparisons/2026-09-15/model-ak135fc.nd"
SOURCE = ROOT / "fortran_src_codes"
WINDOWS = sys.platform == "win32"

# A single nonzero frequency and its conjugate give one period of a cosine.
PROBE = """program probe
  use qpalloc, only: nf, ntout, dt, dtout, df, fi, tred, &
      sgrn, tgrn, cswap, dswap
  implicit none
  complex(8) :: spectrum(8,1), cy(8,1)
  real(8) :: shift(1), previous(1), y(1)
  integer :: ierr
  character(10) :: station(1)
  character(160) :: outfile
  station(1) = 'probe'
  nf = 8
  allocate(sgrn(nf), tgrn(2*nf), cswap(2*nf), dswap(4*nf))
  read(*,*) dt, dtout, ntout, tred
  df = 1d0 / (2*nf*dt)
  fi = 0d0
  shift = tred
  spectrum = 0d0
  spectrum(2,1) = 0.5d0 / df
  sgrn = spectrum(:,1)
  ierr = 0
  call qpfftinv(ierr)
  open(11,file='spgrn.dat',status='replace')
  write(11,'(es24.14)') tgrn(1:ntout)
  close(11)
  outfile = 'rate.dat'
  call transfs2t(nf,1,df,0d0,dt,dtout,fi,shift,spectrum,cy, &
      cswap,dswap,1,ntout,station,previous,y,outfile)
  outfile = 'acceleration.dat'
  call transfs2t(nf,1,df,0d0,dt,dtout,fi,shift,spectrum,cy, &
      cswap,dswap,2,ntout,station,previous,y,outfile)
  outfile = 'integral.dat'
  call transfs2t(nf,1,df,0d0,dt,dtout,fi,shift,spectrum,cy, &
      cswap,dswap,0,ntout,station,previous,y,outfile)
end program
"""


@unittest.skipUnless(shutil.which("gfortran"), "requires a Fortran compiler")
class SphericalBackends(unittest.TestCase):
    def compile_backend(self, tmp, name, files):
        bindir = Path(tmp, "Scripts" if WINDOWS else "bin")
        bindir.mkdir()
        exe = bindir / (name + (".exe" if WINDOWS else ".bin"))
        build = subprocess.run(
            ["gfortran", *map(str, files), "-o", str(exe)], cwd=tmp, capture_output=True
        )
        self.assertEqual(build.returncode, 0, build.stderr)
        return exe

    def test_qssp_and_spgrn_time_grid(self):
        qs, sp = SOURCE / "qssp2020_src", SOURCE / "spgrn2020_src"
        with tempfile.TemporaryDirectory() as tmp:
            probe = Path(tmp, "probe.f90")
            probe.write_text(PROBE, encoding="ascii")
            # Both solvers ship the same four1w transform. The routines
            # under test are their separate time sampling implementations.
            exe = self.compile_backend(
                tmp, "probe", [sp / "qpalloc.f", sp / "qpfftinv.f",
                               qs / "transfs2t.f", qs / "four1w.f", probe]
            )
            cases = [(1, 1, 16, 0), (0.1, 0.1, 16, 0),
                     (0.1, 0.125, 13, -1), (0.5, 0.5, 15, 1)]
            for dt, dtout, count, start in cases:
                with self.subTest(dt=dt, dtout=dtout, count=count, start=start):
                    subprocess.run(
                        [str(exe)], cwd=tmp, check=True, timeout=30, text=True,
                        input=f"{dt} {dtout} {count} {start}\n",
                    )
                    times = np.arange(count) * dtout
                    grid = np.arange(16) * dt
                    wave = np.cos(2 * np.pi * (grid + start) / (16 * dt))
                    ref = np.interp(times, grid, wave)
                    native = np.loadtxt(Path(tmp, "spgrn.dat"))
                    np.testing.assert_allclose(native, ref, atol=1e-7)
                    expected = {
                        "rate": ref,
                        "integral": dtout * np.cumsum(np.r_[0., ref[1:]]),
                        "acceleration": np.diff(ref, prepend=ref[0]) / dtout,
                    }
                    for name, values in expected.items():
                        table = np.loadtxt(Path(tmp, name + ".dat"), skiprows=1)
                        np.testing.assert_allclose(table[:, 0], times, atol=1e-12)
                        np.testing.assert_allclose(table[:, 1], values, atol=1e-7)
                        if name == "rate":
                            np.testing.assert_allclose(table[:, 1], native, atol=1e-7)

    def test_spgrn_equidistant_grid_and_count(self):
        for name, module, timing in [
            ("spgrn2012", s12, dict(t0=-10, v0=6)),
            ("spgrn2020", s20, dict(green_before_p=10)),
        ]:
            with self.subTest(backend=name), tempfile.TemporaryDirectory() as tmp:
                src = SOURCE / (name + "_src")
                files = sorted(f for f in src.iterdir() if f.suffix == ".f")
                files.remove(src / "qpalloc.f")
                self.compile_backend(tmp, name, [src / "qpalloc.f", *files])
                library = str(Path(tmp, "library"))
                cwd = os.getcwd()
                try:
                    getattr(module, "pre_process_" + name)(
                        processes_num=1, path_green=library, path_nd=str(MODEL),
                        event_depth_list=[10.0], receiver_depth_list=[0.0],
                        spec_time_window=127.5, sampling_interval=0.5,
                        max_frequency=0.05, max_slowness=0.3, anti_alias=0.01,
                        gravity_fc=0, gravity_harmonic=0, cal_sph=1, cal_tor=1,
                        source_radius=0, cal_gf=1, time_window=64.25,
                        source_duration=10, dist_range=[30, 47],
                        delta_dist_range=[5, 5], **timing,
                    )
                    with patch.object(sys, "exec_prefix", tmp):
                        self.assertTrue(getattr(module, "call_" + name)(10, 0, library))
                finally:
                    os.chdir(cwd)
                folder = Path(library, "GreenFunc", "10.00", "0.00")
                info = read_green_info_spgrn(folder, 10)
                self.assertEqual(info["samples_num"], 130)
                np.testing.assert_allclose(
                    info["dist_list"], np.linspace(30, 47, 4), atol=0.00051
                )
