"""QSSP2027 batch inputs, spectrum reuse and the existing library layout."""

from pathlib import Path
import tempfile
import unittest
import warnings
from unittest.mock import patch

import numpy as np

from pygrnwz import create_qssp2027 as backend
from pygrnwz import create_qssp2027_bulk as bulk
from pygrnwz.ak135fc import s as AK135
from pygrnwz.read_qssp2027 import GridGFCache, seek_raw_qssp2027
from pygrnwz.read_syn import read_syn
from pygrnwz.wrappers import _get_binary_path


class Qssp2027Tests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.model = self.root / "ak135.nd"
        self.model.write_text("".join(
            line + (" 600 300" if len(line.split()) > 1 else "") + "\n"
            for line in AK135.splitlines()
        ))
        self.inputs = []
        self.binary_modes = []

    def prepare(self, **changes):
        args = dict(
            processes_num=2, path_green=str(self.root), event_depth_list=[10], basis_mode="full",
            receiver_depth_list=[0, 3], spec_time_window=252, sampling_interval=4,
            max_frequency=0.0625, max_slowness=0.3, anti_alias=0.01,
            turning_point_filter=0, turning_point_d1=0, turning_point_d2=6371,
            free_surface_filter=1, gravity_fc=0, gravity_harmonic=0, cal_sph=1, cal_tor=1,
            min_harmonic=60, max_harmonic=800, source_radius=0, source_duration=16,
            output_observables=[1] + [0] * 10, time_window=124, time_reduction=-8,
            dist_range=[300, 600], delta_dist=300, path_nd=str(self.model),
        )
        args.update(changes)
        with patch.object(bulk, "taup_create_npz_file"), patch.object(bulk, "create_tpts_table"):
            bulk.pre_process_qssp2027(**args)
        nloc = len(backend.create_points(args["dist_range"], args["delta_dist"]))
        for depth in args["receiver_depth_list"]:
            folder = self.root / "GreenFunc" / "10.00" / f"{depth:.2f}"
            for phase in ("tp", "ts"):
                np.zeros(nloc, np.float32).tofile(folder / f"{phase}_table.bin")

    def fake_solver(self, path_inp, name, cwd, path_finished, binary=False):
        self.binary_modes.append(binary)
        self.assertEqual(name, "qssp2027")
        # macOS symlinks and Windows short paths can alias the temporary directory.
        self.assertTrue(Path(cwd).samefile(self.root), (cwd, self.root))
        self.assertFalse(Path(path_inp).is_absolute())
        lines = (self.root / path_inp).read_text().splitlines()
        self.inputs.append(lines)
        n = int(lines[1].split()[1])
        src = next(i for i, row in enumerate(lines) if "'Green_10.00km'" in row)
        for depth in lines[2:2+n]:
            z, spec, out = depth.replace("'", "").split()
            if lines[src].endswith(" 1"):
                for stem in backend.spec_prefix_list:
                    (self.root / spec / f"{stem}_Green_10.00km").write_bytes(b"frequency")
            if lines[src+10] != "0":
                for mt in backend.mt_com_list:
                    for axis in ("e", "n", "z"):
                        stem = self.root / out / f"{mt}_disp_{axis}"
                        if binary:
                            np.array([[float(z)] * 32, [1] * 32], dtype="f4").tofile(stem.with_suffix(".bin"))
                        else:
                            data = "time a b\n" + "".join(f"{t} {z} 1\n" for t in range(32))
                            stem.with_suffix(".dat").write_text(data)
        marker = "QSSP2027 harmonic controls\n" if len(lines[0].split()) == 5 else ""
        Path(path_finished).write_text("QSSP2027 spectral revision 3\n" + marker + "success\n")
        return True

    def run_library(self, **options):
        with patch.object(backend, "call_exe", side_effect=self.fake_solver):
            bulk.create_grnlib_qssp2027_sequential(self.root, max_retries=0, **options)

    def test_harmonic_controls_and_legacy_header(self):
        # The three bounds can be estimated independently. Explicit zero
        # tolerance still needs a fifth field to override the automatic default.
        for changes, expected in (
            ({}, 0.0), (dict(max_slowness=0), 1e-4), (dict(min_harmonic=0), 1e-4),
            (dict(max_harmonic=0), 1e-4), (dict(harmonic_tolerance=1e-6), 1e-6),
            (dict(max_harmonic=0, harmonic_tolerance=0), 0.0),
            (dict(max_slowness=0, min_harmonic=0, max_harmonic=0), 1e-4),
        ):
            with self.subTest(**changes):
                self.prepare(**changes)
                info = bulk._load_green_info(self.root)
                self.assertEqual(info["harmonic_tolerance"], expected)
                deck, key, trace_key = backend._input_text(self.root, 10, [0, 3], info)
                rows = deck.splitlines()
                self.assertEqual(float(rows[6]), info["max_slowness"])
                self.assertEqual(rows[11], f"1 1 {info['min_harmonic']} {info['max_harmonic']}")
                if info["max_slowness"] == 0:
                    self.assertIn("0 0\n2\n", deck)
                if changes:
                    self.assertEqual(float(rows[0].split()[4]), expected)
                else:
                    self.assertEqual(rows[0], "QSSP2027 1 24 1")
                    del info["harmonic_tolerance"]
                    self.assertEqual(backend._input_text(self.root, 10, [0, 3], info),
                                     (deck, key, trace_key))

    def test_adaptive_spectrum_keys_and_resume(self):
        auto = dict(max_slowness=0, min_harmonic=0, max_harmonic=0)
        self.prepare(**auto)
        self.run_library()
        self.prepare(**auto, harmonic_tolerance=1e-4)
        self.run_library(check_finished=True)
        self.assertEqual(len(self.inputs), 1)
        info = bulk._load_green_info(self.root)
        key = backend._input_text(self.root, 10, [0, 3], info)[1]
        changed = dict(info, basis_mode="spgrn", output_observables=[1] * 11)
        deck, spec_key, _ = backend._input_text(self.root, 10, [0, 3], changed, spec_only=True)
        self.assertEqual(spec_key, key)
        self.assertEqual(deck.splitlines()[0], "QSSP2027 2 24 1 0.0001")
        for tolerance in (1e-5, 0):
            self.prepare(**auto, harmonic_tolerance=tolerance)
            self.assertTrue(bulk.check_grnlib_qssp2027(self.root))
            with self.assertRaisesRegex(RuntimeError, "cal_spec=True"):
                self.run_library(cal_spec=False)
            self.run_library(check_finished=True)
            self.assertEqual(bulk.check_grnlib_qssp2027(self.root), [])
        self.assertEqual(len(self.inputs), 3)

    def test_unmet_tolerance_warns_once_and_retains_spectra(self):
        self.prepare(harmonic_tolerance=1e-5)

        def capped(**kwargs):
            self.fake_solver(**kwargs)
            with Path(kwargs["path_finished"]).open("a") as log:
                for i in (1, 2, 3):
                    log.write(f"WARNING: harmonic tolerance unmet, bin={i} at degree 800\n")
            return True

        with patch.object(backend, "call_exe", side_effect=capped):
            with self.assertWarnsRegex(RuntimeWarning, "tolerance unmet in 3") as report:
                backend.call_qssp2027(10, [0, 3], self.root, spec_only=True)
        self.assertEqual(len(report.warnings), 1)
        self.run_library(cal_spec=False)
        job = self.root / "GreenSpec/10.00/0.00"
        self.assertEqual((job / "qssp2027.log").read_text().count("tolerance unmet"), 3)
        self.assertTrue((job / "qssp2027-reuse.log").is_file())
        self.assertEqual(bulk.check_grnlib_qssp2027(self.root), [])

    def test_spectral_revision_only_invalidates_affected_batches(self):
        self.prepare()
        info = bulk._load_green_info(self.root)
        self.assertEqual(info["spectral_revision"], backend.SPECTRAL_REVISION)

        def keys(z, **changes):
            data = dict(info, **changes)
            return backend._input_text(self.root, 10, [0, z], data)[1:]

        for z, changes, changed in (
            (3, {}, (False, False)),
            (10, dict(source_radius=2, source_shape="disk"), (False, False)),
            (10.004, {}, (False, True)),  # Both depth fields round to 10.00.
            (10.006, {}, (False, False)),
            (3, dict(harmonic_tolerance=1e-4), (True, True)),
            (10, dict(max_slowness=0), (True, True)),
        ):
            with self.subTest(depth=z, **changes):
                with patch.object(backend, "SPECTRAL_REVISION", 2):
                    old = keys(z, **changes)
                new = keys(z, **changes)
                self.assertEqual(tuple(a != b for a, b in zip(old, new)), changed)

    def test_equal_depth_point_rejects_previous_executable(self):
        self.prepare(receiver_depth_list=[10])

        def previous(**kwargs):
            self.fake_solver(**kwargs)
            Path(kwargs["path_finished"]).write_text("QSSP2027 spectral revision 2\n")
            return True

        with patch.object(backend, "call_exe", side_effect=previous):
            with self.assertRaisesRegex(RuntimeError, "Rebuild QSSP2027"):
                backend.call_qssp2027(10, 10, self.root)
        self.assertFalse((self.root / "GreenSpec/10.00/10.00/.finished").exists())

    def test_coincident_point_warning_keeps_grid_and_interpolation_weights(self):
        self.prepare(receiver_depth_list=[3, 10], dist_range=[0, 300])
        with self.assertWarnsRegex(RuntimeWarning, "Coincident QSSP2027"):
            self.run_library()
        cache = GridGFCache(self.root)
        with self.assertWarnsRegex(RuntimeWarning, "truncated series"):
            raw = seek_raw_qssp2027(self.root, 10, 10, 0)
        np.testing.assert_array_equal(raw, 10)
        with self.assertWarnsRegex(RuntimeWarning, "truncated series"):
            data = cache.time_series(10, 10, 150)
        np.testing.assert_array_equal(data, 5.5)
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            np.testing.assert_array_equal(cache.get_block(10, 10, 1), 1)
            np.testing.assert_array_equal(cache.get_block(10, 3, 0), 3)
            self.prepare(receiver_depth_list=[10], dist_range=[0, 300], source_radius=1)
            self.run_library()
            np.testing.assert_array_equal(seek_raw_qssp2027(self.root, 10, 10, 0), 10)

    def test_adaptive_spectra_reject_old_executable(self):
        self.prepare(harmonic_tolerance=1e-4)

        def legacy(**kwargs):
            self.fake_solver(**kwargs)
            Path(kwargs["path_finished"]).write_text("QSSP2027 harmonic controls\n")
            return True

        with patch.object(backend, "call_exe", side_effect=legacy):
            with self.assertRaisesRegex(RuntimeError, "Rebuild QSSP2027"):
                backend.call_qssp2027(10, [0, 3], self.root, spec_only=True)
        for spec, _ in backend._folders(self.root, 10, [0, 3]):
            self.assertFalse((spec / ".finished").exists())

    def test_native_binary_and_explicit_text_modes(self):
        self.prepare()
        path = self.root / "GreenFunc/10.00/3.00/mrr/_disp_z.bin"
        text = path.with_suffix(".dat")
        with patch.object(bulk, "convert_pd2bin_qssp2027_all", side_effect=AssertionError("converter")):
            self.run_library()
        self.assertFalse(text.exists())
        expected = np.array([[3] * 32, [1] * 32], dtype="f4").tobytes()
        self.assertEqual(path.read_bytes(), expected)
        self.run_library(cal_spec=False, check_finished=True, convert_pd2bin=False)
        self.assertTrue(text.exists())
        self.assertFalse(path.exists())
        self.run_library(cal_spec=False, check_finished=True)
        self.assertFalse(text.exists())
        self.assertEqual(path.read_bytes(), expected)
        self.run_library(cal_spec=False, remove_pd=False)
        self.assertTrue(text.exists())
        self.assertEqual(path.read_bytes(), expected)
        path.write_bytes(b"short")
        self.run_library(cal_spec=False, check_finished=True, remove_pd=False)
        self.assertEqual(path.read_bytes(), expected)
        self.run_library(check_finished=True)
        self.assertFalse(text.exists())
        self.assertEqual(self.binary_modes, [True, False, True, False, False])

    def test_invalid_binary_batch_does_not_replace_existing_traces(self):
        self.prepare()
        self.run_library()
        node = self.root / "GreenFunc/10.00"
        existing = node / "0.00/mrr/_disp_e.bin"
        existing.write_bytes(b"previous")

        def truncated(**kwargs):
            self.fake_solver(**kwargs)
            (node / "3.00/mtp_disp_z.bin").write_bytes(b"short")
            return True

        with patch.object(backend, "call_exe", side_effect=truncated):
            with self.assertRaisesRegex(RuntimeError, "5 bytes"):
                backend.call_qssp2027(10, [0, 3], self.root, cal_spec=False, binary=True)
        self.assertEqual(existing.read_bytes(), b"previous")
        self.assertFalse((existing.parent / ".finished").exists())

        # A prior failed batch may have left raw .bin files. A text-only
        # executable must never publish these as the output of this run.
        def old_solver(**kwargs):
            kwargs["binary"] = False
            return self.fake_solver(**kwargs)

        with patch.object(backend, "call_exe", side_effect=old_solver):
            with self.assertRaisesRegex(RuntimeError, "--binary"):
                backend.call_qssp2027(10, [0, 3], self.root, cal_spec=False, binary=True)
        self.assertEqual(existing.read_bytes(), b"previous")

    def test_parallel_and_split_mpi_request_binary(self):
        self.prepare()

        def local(worker, tasks, *args):
            return bulk.run_jobs_sequential(worker, tasks)

        def mpi(_, groups, worker, *args, **kwargs):
            return 0, [issue for jobs in groups for job in jobs for issue in worker(job)]

        with patch.object(backend, "call_exe", side_effect=self.fake_solver), \
                patch.object(bulk, "run_jobs_parallel", side_effect=local), \
                patch.object(bulk, "_get_mpi"), patch.object(bulk, "run_jobs_mpi", side_effect=mpi):
            bulk.create_grnlib_qssp2027_parallel(self.root)
            bulk.create_grnlib_qssp2027_parallel_multi_nodes(self.root)
            bulk.create_grnlib_qssp2027_spec_parallel_multi_nodes(self.root)
            bulk.create_grnlib_qssp2027_func_parallel_multi_nodes(self.root)
            bulk.create_grnlib_qssp2027_func_parallel_multi_nodes(self.root, convert_pd2bin=False)
        self.assertEqual(self.binary_modes, [True, True, False, True, False])
        self.assertIn("10.00 0 'Green_10.00km' 0", self.inputs[-2])

    def test_groups_resume_and_reject_incompatible_spectra(self):
        self.prepare(receiver_depth_list=[0, 3, 7], receiver_depth_batch_size=2)
        self.run_library()
        self.assertEqual([data[1] for data in self.inputs], ["MULTI 2", "MULTI 1"])
        self.assertEqual(self.inputs[0][0], "QSSP2027 1 24 1")
        self.assertIn("0.00 'GreenSpec/10.00/0.00/' 'GreenFunc/10.00/0.00/'", self.inputs[0])
        self.assertTrue(any("'Loc0' -8" in row for row in self.inputs[0]))
        self.run_library(check_finished=True)
        self.assertEqual(len(self.inputs), 2)
        path = self.root / "GreenFunc/10.00/3.00/mpp/_disp_n.bin"
        path.write_bytes(b"short")
        self.run_library(check_finished=True)
        self.assertEqual(self.inputs[2:], [self.inputs[0]])
        self.assertEqual(path.stat().st_size, 2 * 32 * 4)
        self.prepare(receiver_depth_list=[0, 3, 7], receiver_depth_batch_size=2, expos=30)
        with self.assertRaisesRegex(RuntimeError, "cal_spec=True"):
            self.run_library(cal_spec=False, check_finished=True)
        self.assertEqual(len(self.inputs), 3)
        self.run_library(check_finished=True)
        self.assertEqual(len(self.inputs), 5)
        self.prepare(receiver_depth_list=[0, 3, 7], receiver_depth_batch_size=3, expos=30)
        with self.assertRaisesRegex(RuntimeError, "cal_spec=True"):
            self.run_library(cal_spec=False)

    def test_gravity_revision_invalidates_spectra_and_traces(self):
        self.prepare()
        with patch.object(backend, "GRAVITY_INTEGRAL", "old-shell-integral"):
            self.run_library()
        self.assertTrue(bulk.check_grnlib_qssp2027(self.root))
        with self.assertRaisesRegex(RuntimeError, "cal_spec=True"):
            self.run_library(cal_spec=False, check_finished=True)
        self.run_library(cal_spec=True, check_finished=True)
        self.assertEqual(len(self.inputs), 2)
        self.assertEqual(bulk.check_grnlib_qssp2027(self.root), [])

    def test_axial_station_precision_and_waveform_restart(self):
        offset = 1e-5  # 1 cm in km
        self.prepare(dist_range=[0, offset], delta_dist=offset)
        with patch.object(backend, "ANGULAR_SYNTHESIS", "continuous-v3"):
            self.run_library()
        rows = [row.split() for row in self.inputs[0] if "'Loc" in row]
        self.assertEqual(float(rows[0][0]), 0)
        self.assertAlmostEqual(float(rows[1][0]), np.rad2deg(offset / 6371), delta=1e-21)
        self.assertTrue(bulk.check_grnlib_qssp2027(self.root))
        self.run_library(cal_spec=False, check_finished=True)
        self.assertEqual(len(self.inputs), 2)
        self.assertIn("10.00 0 'Green_10.00km' 0", self.inputs[-1])
        self.assertEqual(bulk.check_grnlib_qssp2027(self.root), [])

    def test_spectra_can_be_reused_for_new_time_reduction(self):
        self.prepare()
        self.run_library()
        stale = self.root / "GreenFunc/10.00/3.00/mrr/_stress_ee.bin"
        stale.write_bytes(b"old stress")
        self.prepare(time_reduction=-4)
        self.run_library(cal_spec=False, check_finished=True)
        self.assertFalse(stale.exists())
        self.assertEqual(len(self.inputs), 2)
        self.assertIn("10.00 0 'Green_10.00km' 0", self.inputs[-1])
        self.assertTrue(any("'Loc0' -4" in row for row in self.inputs[-1]))
        (self.root / "GreenSpec/10.00/3.00/U_Green_10.00km").write_bytes(b"short")
        with self.assertRaisesRegex(RuntimeError, "cal_spec=True"):
            self.run_library(cal_spec=False, check_finished=True)

    @unittest.skipUnless(Path(_get_binary_path("qssp2027")).is_file(), "requires QSSP2027")
    def test_native_equal_depth_nonzero_distance(self):
        # Exercise both fixed-degree and reused radial spectra at equal radius.
        args = dict(receiver_depth_list=[10], basis_mode="spgrn", max_frequency=2 / 256,
                    output_observables=[0] * 5 + [1] + [0] * 5)
        self.prepare(**args)
        run = bulk.create_grnlib_qssp2027_sequential
        run(self.root, max_retries=0)
        first = seek_raw_qssp2027(self.root, 10, 10, 300, output_type="stress")
        self.assertTrue(np.isfinite(first).all() and np.any(first))
        # The singular node is on a separate summation pass. Adding it must
        # leave the stress at a positive distance unchanged.
        self.prepare(**args, dist_range=[0, 600])
        with self.assertWarnsRegex(RuntimeWarning, "Coincident QSSP2027"):
            run(self.root, cal_spec=False, max_retries=0)
        reused = seek_raw_qssp2027(self.root, 10, 10, 300, output_type="stress")
        np.testing.assert_array_equal(first, reused)
        with self.assertWarnsRegex(RuntimeWarning, "truncated series"):
            axis = seek_raw_qssp2027(self.root, 10, 10, 0, output_type="stress")
        self.assertTrue(np.isfinite(axis).all() and np.any(axis))

    @unittest.skipUnless(Path(_get_binary_path("qssp2027")).is_file(), "requires QSSP2027")
    def test_native_adaptive_spectra_and_reuse(self):
        # Three frequency bins and separated depths keep this a small
        # end-to-end check of the adaptive spectrum and synthesis passes.
        self.prepare(basis_mode="spgrn", receiver_depth_list=[250, 400],
                     max_frequency=2 / 256, max_slowness=0, min_harmonic=0,
                     max_harmonic=0, output_observables=[1, 0, 0, 0, 0, 1] + [0] * 5)
        backend.call_qssp2027(10, [250, 400], self.root, spec_only=True)
        log = (self.root / "GreenSpec/10.00/250.00/qssp2027.log").read_text()
        self.assertIn("QSSP2027 harmonic controls", log)
        self.assertEqual(log.count("cut-off degree"), 3)
        bulk.create_grnlib_qssp2027_sequential(self.root, cal_spec=False, max_retries=0)
        self.assertEqual(bulk.check_grnlib_qssp2027(self.root, check_values=True), [])
        for depth in (250, 400):
            for kind in ("disp", "stress"):
                wave = read_syn("qssp2027", self.root, 10, depth, 37, 300, [1, 2, 3, 4, 5, 6],
                                0.25, output_type=kind)
                self.assertEqual(wave.dtype, np.float32)
                self.assertTrue(np.any(wave))

    @unittest.skipUnless(Path(_get_binary_path("qssp2027")).is_file(), "requires QSSP2027")
    def test_native_adaptive_degree_cap(self):
        # Force all three frequency bins to stop before convergence.
        self.prepare(max_frequency=2 / 256, min_harmonic=0, max_harmonic=48,
                     harmonic_tolerance=1e-10)
        with self.assertWarnsRegex(RuntimeWarning, "tolerance unmet in 3") as report:
            backend.call_qssp2027(10, [0, 3], self.root, spec_only=True)
        self.assertEqual(len(report.warnings), 1)
        log = (self.root / "GreenSpec/10.00/0.00/qssp2027.log").read_text()
        self.assertEqual(log.count("at degree 48"), 3)

    @unittest.skipUnless(Path(_get_binary_path("qssp2027")).is_file(), "requires QSSP2027")
    def test_compact_all_physics_and_restart(self):
        import json
        from pygrnwz.read_qssp2027 import seek_basis_qssp2027

        common = dict(output_observables=[1]*11, gravity_fc=0.012, gravity_harmonic=8)
        self.prepare(**common)
        run = bulk.create_grnlib_qssp2027_sequential
        run(self.root, max_retries=0)
        params = self.root / "green_lib_info.json"
        info = json.loads(params.read_text())
        self.assertEqual(info["gravity_integral"], backend.GRAVITY_INTEGRAL)
        self.assertEqual(info["waveform_dtype"], "float32")
        self.assertEqual(info["waveform_digits"], 9)
        info.pop("basis_mode")  # A library created before the compact option.
        params.write_text(json.dumps(info))
        node = self.root / "GreenFunc" / "10.00" / "3.00"
        def count_files():
            return sum(p.suffix == ".bin" for mt in backend.mt_com_list for p in (node / mt).iterdir())

        self.assertEqual(count_files(), 258)
        args = (self.root, 10, 3, 41, 425, [1, 2, 3, 4, 5, 6], 0.25)

        def wave(kind):
            return read_syn("qssp2027", *args, output_type=kind, interpolate_type=1)

        reference = {kind: wave(kind) for kind in backend.output_type_list}
        self.prepare(basis_mode="spgrn", **common)
        run(self.root, cal_spec=False, check_finished=True, max_retries=0)
        self.assertEqual(bulk.check_grnlib_qssp2027(self.root, check_values=True), [])
        self.assertEqual(count_files(), 140)
        self.assertFalse((node / "mrr/_disp_e.bin").exists())
        self.assertEqual(json.loads(params.read_text())["time_reduction"], -8)
        for kind, count in zip(backend.output_type_list, (10, 10, 10, 20, 20, 20, 20, 8, 8, 10, 4)):
            basis = seek_basis_qssp2027(self.root, 10, 3, 300, kind)
            self.assertEqual(basis.shape, (count, 32))
            self.assertEqual(basis.dtype, np.float32)
            self.assertEqual(reference[kind].dtype, np.float32)
            compact = wave(kind)
            self.assertEqual(compact.dtype, np.float32)
            # Squaring very small unit-moment strains in float32 can underflow.
            ref = reference[kind].astype(np.float64)
            error = np.linalg.norm(compact.astype(np.float64) - ref) / max(1e-300, np.linalg.norm(ref))
            self.assertLess(error, 2e-5, (kind, error))
        with patch.object(backend, "call_exe", side_effect=AssertionError("unexpected solver")):
            run(self.root, check_finished=True, max_retries=0)
        broken = node / "mrp/_stress_en.bin"
        broken.write_bytes(b"short")
        self.assertTrue(bulk.check_grnlib_qssp2027(self.root))
        run(self.root, cal_spec=False, check_finished=True, max_retries=0)
        self.assertEqual(broken.stat().st_size, 32*2*4)
        self.prepare(**common)
        run(self.root, cal_spec=False, check_finished=True, max_retries=0)
        self.assertEqual(count_files(), 258)
        np.testing.assert_array_equal(wave("disp"), reference["disp"])

    @unittest.skipUnless(Path(_get_binary_path("qssp2027")).is_file(), "requires QSSP2027")
    def test_native_axial_symmetry_and_continuity(self):
        offset = 1e-5  # 1 cm in km
        for mode in ("full", "spgrn"):
            self.prepare(basis_mode=mode, dist_range=[0, offset], delta_dist=offset,
                         output_observables=[1] * 11, gravity_fc=0.012, gravity_harmonic=8)
            bulk.create_grnlib_qssp2027_sequential(
                self.root, cal_spec=(mode == "full"), max_retries=0
            )
            for depth in (0, 3):
                for kind in backend.output_type_list:
                    with self.subTest(mode=mode, depth=depth, kind=kind):
                        # The geographic ENU frame cannot depend on the arbitrary axial azimuth.
                        axis, rotated, near = [
                            read_syn("qssp2027", self.root, 10, depth, az, r,
                                     [1, 2, 3, 4, 5, 6], 0.25, output_type=kind).astype(np.float64)
                            for az, r in ((0, 0), (37, 0), (0, offset))
                        ]
                        scale = np.linalg.norm(axis)
                        self.assertGreater(scale, 0)
                        self.assertLess(np.linalg.norm(axis - rotated) / scale, 1e-5)
                        self.assertLess(np.linalg.norm(axis - near) / scale, 1e-4)

                with self.subTest(mode=mode, depth=depth, kind="Mrt vertical displacement"):
                    # Detect a tiny positive offset accidentally rounded to zero.
                    disp = seek_raw_qssp2027(self.root, 10, depth, offset, "disp")
                    self.assertTrue(np.any(disp.reshape(-1, 6, 3)[:, 3, 2]))
                with self.subTest(mode=mode, depth=depth, kind="Mtp horizontal shear"):
                    # Mtp corresponds to negative EN shear in the RTP convention.
                    raw = seek_raw_qssp2027(self.root, 10, depth, 0, "stress")
                    _, tt, pp, _, _, tp = raw.astype(np.float64).T.reshape(6, 6, -1)
                    scale = np.linalg.norm(tt[0] - pp[0])
                    self.assertGreater(scale, 0)
                    self.assertLess(np.linalg.norm(tp[1] - (tt[0] - pp[0])) / scale, 1e-5)

    @unittest.skipUnless(Path(_get_binary_path("qssp2027")).is_file(), "requires QSSP2027")
    def test_native_summation_switch_continuity(self):
        # The source lies on its spectrum depth. With ndmax=2 the original
        # switches were at alpha and sqrt(pi * alpha), in radians.
        # Keep the slowness cutoff above the requested degree limit.
        max_degree = 800
        alpha = 2 * np.pi / (max_degree + 1 + 2)
        for index, angle in enumerate((alpha, np.sqrt(np.pi * alpha))):
            radius = 6371 * angle
            # Compare the crossing with its two neighbours, 2 mm apart.
            points = radius + np.array([-3, -1, 1, 3]) * 1e-6
            for mode in ("full", "spgrn"):
                self.prepare(
                    basis_mode=mode, max_harmonic=max_degree, max_slowness=0.4,
                    dist_range=[points[0], points[-1]], delta_dist=(points[-1] - points[0]) / 3,
                    output_observables=[1] * 11, gravity_fc=0.012, gravity_harmonic=8,
                )
                bulk.create_grnlib_qssp2027_sequential(
                    self.root, cal_spec=(index == 0 and mode == "full"), max_retries=0
                )
                for depth in (0, 3):
                    for kind in backend.output_type_list:
                        with self.subTest(radius=radius, mode=mode, depth=depth, kind=kind):
                            waves = [
                                read_syn("qssp2027", self.root, 10, depth, 37, r,
                                         [1, 2, 3, 4, 5, 6], 0.25, output_type=kind).astype(np.float64)
                                for r in points
                            ]
                            for left, right in zip(waves, waves[1:]):
                                scale = max(np.linalg.norm(left), np.linalg.norm(right))
                                self.assertGreater(scale, 0)
                                self.assertLess(np.linalg.norm(right - left) / scale, 1e-4)

    @unittest.skipUnless(Path(_get_binary_path("qssp2027")).is_file(), "requires QSSP2027")
    def test_native_unused_degree_limit_does_not_change_synthesis(self):
        import hashlib

        def calculate(limit):
            # The slowness cutoff keeps the spectrum below either ceiling.
            # At 40 and 800 km a ceiling-based rule changed the summation order.
            self.prepare(basis_mode="spgrn", max_harmonic=limit, dist_range=[40, 800],
                         delta_dist=760, output_observables=[1] * 11,
                         gravity_fc=0.012, gravity_harmonic=8)
            bulk.create_grnlib_qssp2027_sequential(self.root, max_retries=0)
            spectra = [
                hashlib.sha256(path.read_bytes()).digest()
                for depth in ("0.00", "3.00")
                for path in backend._spectra(self.root / "GreenSpec" / "10.00" / depth, 10)
            ]
            stress = [
                read_syn("qssp2027", self.root, 10, 3, 37, r, [1, 2, 3, 4, 5, 6], 0.25,
                         output_type="stress")
                for r in (40, 800)
            ]
            return spectra, stress

        spectra, stress = calculate(800)
        other_spectra, other_stress = calculate(1600)
        self.assertEqual(spectra, other_spectra)
        np.testing.assert_array_equal(stress, other_stress)

    def test_source_window_keys_and_reject_legacy_binary(self):
        for radius, shape in ((0, "point"), (5, "disk")):
            self.prepare(source_radius=radius)
            info = bulk._load_green_info(self.root)
            self.assertEqual(info.pop("source_shape"), shape)
            old = backend._input_text(self.root, 10, [0, 3], info)
            self.assertEqual(old, backend._input_text(self.root, 10, [0, 3], dict(info, source_shape=shape)))
            self.assertIn(f"10.00 {radius} 'Green_10.00km' 1\n", old[0])
        self.run_library()
        self.prepare(source_radius=5, source_shape="GAUSSIAN")
        info = bulk._load_green_info(self.root)
        self.assertEqual(info["source_shape"], "gaussian")
        gaussian = backend._input_text(self.root, 10, [0, 3], info)
        self.assertIn("10.00 5 'Green_10.00km' 1 GAUSSIAN\n", gaussian[0])
        for i in (1, 2):
            self.assertNotEqual(old[i], gaussian[i])
        with self.assertRaisesRegex(RuntimeError, "cal_spec=True"):
            backend.call_qssp2027(10, [0, 3], self.root, cal_spec=False)
        with patch.object(backend, "call_exe", side_effect=self.fake_solver):
            with self.assertRaisesRegex(RuntimeError, "GAUSSIAN"):
                backend.call_qssp2027(10, [0, 3], self.root, spec_only=True)

    @unittest.skipUnless(Path(_get_binary_path("qssp2027")).is_file(), "requires QSSP2027")
    def test_native_gaussian_window_and_reuse(self):
        for mode in ("full", "spgrn"):
            common = dict(basis_mode=mode, source_radius=20, max_frequency=2 / 256)
            self.prepare(**common)
            backend.call_qssp2027(10, [0, 3], self.root, binary=True)
            cap = seek_raw_qssp2027(self.root, 10, 3, 300, "disp")
            self.prepare(**common, source_shape="gaussian")
            backend.call_qssp2027(10, [0, 3], self.root, check_finished=True, binary=True)
            gaussian = seek_raw_qssp2027(self.root, 10, 3, 300, "disp")
            self.assertTrue(np.isfinite(gaussian).all() and np.any(gaussian))
            self.assertFalse(np.array_equal(cap, gaussian))
            backend.call_qssp2027(10, [0, 3], self.root, cal_spec=False, binary=True)
            np.testing.assert_array_equal(gaussian, seek_raw_qssp2027(self.root, 10, 3, 300, "disp"))
            self.assertEqual(bulk.check_grnlib_qssp2027(self.root, check_values=True), [])

    def test_invalid_decks(self):
        for bad in (dict(time_window=260), dict(max_frequency=1e-6), dict(max_frequency=0.2),
                    dict(receiver_depth_batch_size=0), dict(basis_mode="invalid"), dict(turning_point_filter=1),
                    dict(max_slowness=-0.1), dict(max_slowness=np.inf),
                    dict(min_harmonic=-1), dict(min_harmonic=50.5), dict(max_harmonic=59),
                    dict(min_harmonic=0, max_harmonic=11), dict(max_harmonic=2**26),
                    dict(harmonic_tolerance=-0.1), dict(harmonic_tolerance=1),
                    dict(harmonic_tolerance=np.nan), dict(harmonic_tolerance=np.inf),
                    dict(source_shape="unknown"), dict(source_shape="gaussian"),
                    dict(source_shape="disk"), dict(source_shape="point", source_radius=1),
                    dict(source_radius=np.nan), dict(source_radius=-1), dict(source_radius=np.inf),
                    dict(receiver_depth_list=[3, 3.001]), dict(output_observables=[0]*11)):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.prepare(**bad)

    @unittest.skipUnless(Path(_get_binary_path("qssp2027")).is_file(), "requires QSSP2027")
    def test_native_spectra_then_all_observables(self):
        self.prepare(output_observables=[1]*11)
        backend.call_qssp2027(10, [0, 3], self.root, spec_only=True)
        bulk.create_grnlib_qssp2027_sequential(
            self.root, cal_spec=False, convert_pd2bin=False, max_retries=0
        )
        self.assertEqual(bulk.check_grnlib_qssp2027(self.root), [])
        raw = {k: seek_raw_qssp2027(self.root, 10, 3, 300, k) for k in backend.output_type_list}
        self.assertTrue(np.any(raw["stress"]))
        for block in raw.values():
            self.assertEqual(block.dtype, np.float32)
        bulk.convert_pd2bin_qssp2027_all(self.root)
        bulk.remove_dat_files(self.root)
        # Compare every station, source, depth and observable byte-for-byte
        # against the previous nine-digit text -> float32 conversion path.
        converted = {
            p: p.read_bytes()
            for z in ("0.00", "3.00")
            for mt in backend.mt_com_list
            for p in (self.root / "GreenFunc" / "10.00" / z / mt).iterdir()
            if p.suffix == ".bin"
        }
        self.assertEqual(len(converted), 2 * 258)
        with patch.object(bulk, "convert_pd2bin_qssp2027_all", side_effect=AssertionError("converter")):
            bulk.create_grnlib_qssp2027_sequential(self.root, cal_spec=False, max_retries=0)
        for path, reference in converted.items():
            self.assertFalse(path.with_suffix(".dat").exists())
            self.assertEqual(path.read_bytes(), reference, str(path))
        self.assertEqual(bulk.check_grnlib_qssp2027(self.root, check_values=True), [])
        for kind, traces in raw.items():
            with self.subTest(kind=kind):
                np.testing.assert_array_equal(
                    traces.astype(np.float32), seek_raw_qssp2027(self.root, 10, 3, 300, kind)
                )
                y = read_syn("qssp2027", self.root, 10, 3, 37, 300, [1, 2, 3, 4, 5, 6],
                             0.25, output_type=kind, pad_zeros=True)
                self.assertEqual(y.dtype, np.float32)
                self.assertTrue(np.all(np.isfinite(y)))


if __name__ == "__main__":
    unittest.main()
