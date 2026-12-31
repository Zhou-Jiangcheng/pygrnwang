"""Exercise QSEIS2025 depth batching without running Fortran or TauP."""

import json
import os
from pathlib import Path
import pickle
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from pygrnwang import create_qseis2025 as backend
from pygrnwang import create_qseis2025_bulk as bulk
from pygrnwang.read_qseis2025 import (
    read_time_series_qseis2025_ascii,
    read_time_series_qseis2025_bin,
)


class MultiDepthTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir, os.getcwd())
        self.root = Path(tmp.name)
        self.green = str(self.root)
        self.inputs = []
        self.omit = None
        runner = patch.object(backend, "call_exe", side_effect=self.fake_backend)
        runner.start()
        self.addCleanup(runner.stop)

    def prepare(self, depths, **options):
        model = self.root / "model.nd"
        model.write_text("0 6 3 2.5 500 250\n20 6 3 2.5 500 250\n")
        settings = dict(
            processes_num=3, path_green=self.green, event_depth_list=[10],
            receiver_depth_list=depths, dist_range=[10, 30], delta_dist=10,
            N_each_group=3, time_window=7, sampling_interval=1,
            output_observables=[1, 0, 0, 0, 0], path_nd=str(model),
        )
        settings.update(options)
        with patch.object(bulk, "create_tpts_table"):
            bulk.pre_process_qseis2025(**settings)

    def folder(self, depth):
        return self.root / "10.00" / f"{depth:.2f}" / "0_0"

    def fake_backend(self, path_inp, path_finished, name, cwd, **kwargs):
        """Emit distinct trace values for each receiver, as numbered Fortran files."""
        self.assertEqual(name, "qseis2025")
        cwd = Path(cwd)
        lines = (cwd / path_inp).read_text().splitlines()
        data = [line.strip() for line in lines if line.strip() and not line.lstrip().startswith("#")]
        self.inputs.append(data)
        depths = list(map(float, data[2].split()))
        self.assertEqual(int(data[1].split()[1]), len(depths))
        for index, depth in enumerate(depths, 1):
            rows = "t a b c\n" + "".join(
                f"{t} {depth} {depth + 1} {depth + 2}\n" for t in range(8)
            )
            for component in ("tz", "tr", "tt"):
                sources = ("ss", "ds") if component == "tt" else ("ex", "ss", "ds", "cl")
                for source in sources:
                    filename = f"{source}_z{index:04d}.{component}"
                    if filename != self.omit:
                        (cwd / filename).write_text(rows)
        (cwd / "layered_model.dat").write_text("model\n")
        (cwd / path_finished).write_text("success\n")
        return True

    def test_batch_size_keeps_scalar_job_index_and_worker_groups(self):
        self.prepare([0, 2, 4], event_depth_list=[10, 12], dist_range=[10, 50],
                     receiver_depth_batch_size=2)
        with (self.root / "group_list.pkl").open("rb") as stream:
            jobs = sum(pickle.load(stream), [])
        self.assertCountEqual(jobs, [[s, d, g] for s in [10, 12] for d in [0, 2, 4]
                                     for g in [0, 1]])
        # Two sources x two distance groups x two depth batches, three workers.
        groups = bulk._tasks(self.green, False)
        self.assertEqual([len(group) for group in groups], [3, 3, 2])
        self.assertCountEqual(
            [task[:3] for task in sum(groups, [])],
            [(s, batch, g) for s in [10, 12] for batch in [(0, 2), 4] for g in [0, 1]],
        )

    def test_single_mode_and_legacy_metadata_dispatch_each_depth_separately(self):
        self.prepare([0, 2, 4], receiver_depth_mode="single")
        groups = bulk._tasks(self.green, False)
        self.assertEqual([task[1] for task in sum(groups, [])], [0, 2, 4])
        path = self.root / "green_lib_info.json"
        info = json.loads(path.read_text(encoding="utf-8"))
        info.pop("receiver_depth_mode")
        info.pop("receiver_depth_batch_size", None)
        path.write_text(json.dumps(info), encoding="utf-8")
        self.assertEqual(bulk._tasks(self.green, False), groups)

    def test_multi_preserves_flat_distances_wavelet_and_existing_readers(self):
        depths = [0, 4]
        self.prepare(depths, wavelet_duration=4, wavelet_type=0)
        originals = []
        for depth in depths:
            path = self.folder(depth) / "grn.inp"
            text = path.read_text().replace("\n4 0\n", "\n4 0\n4\n0.0 0.3 0.7 0.0\n")
            path.write_text(text)
            originals.append(text)
        task, = sum(bulk._tasks(self.green, False), [])
        self.assertEqual(bulk._run_job(task), [])
        data, = self.inputs
        self.assertEqual(data[1].split(), ["MULTI", "2"])
        self.assertEqual(list(map(float, data[2].split())), depths)
        self.assertEqual(data[3:5], ["2 1", "3"])
        self.assertIn("0.0 0.3 0.7 0.0", data)
        for i, depth in enumerate(depths):
            folder = self.folder(depth)
            self.assertEqual((folder / "grn.inp").read_text(), originals[i])
            self.assertTrue((folder / ".finished").is_file())
            np.testing.assert_allclose(
                list(map(float, data[5 + i].split())),
                np.array([10, 30]) * (6371 - depth) / 6371, atol=5e-7, rtol=0,
            )
            _, _, traces = read_time_series_qseis2025_ascii(folder, 1)
            np.testing.assert_array_equal(traces[0], np.full((4, 8), depth + 1))
            backend.convert_pd2bin_qseis2025(folder, remove=True)
            _, _, converted = read_time_series_qseis2025_bin(folder, 1, "disp", 8)
            for before, after in zip(traces, converted):
                np.testing.assert_array_equal(before, after)

    def test_grouped_with_shared_distances(self):
        self.prepare([0, 3], flat_earth_transform=False)
        self.assertTrue(backend.call_qseis2025(10, [0, 3], 0, self.green,
                                               receiver_depth_mode="grouped"))
        data, = self.inputs
        self.assertEqual(data[1].split(), ["GROUPED", "2"])
        self.assertEqual(data[3:5], ["1 1", "3"])
        self.assertEqual(list(map(float, data[5].split())), [10, 30])
        self.assertEqual(list(map(float, data[6].split())), [0, 7, 8])

    def test_refuses_ambiguous_depths_and_incompatible_wavelets(self):
        self.prepare([0, 2], wavelet_duration=4)
        with self.assertRaisesRegex(ValueError, "distinct"):
            backend.call_qseis2025(10, [2, 2.001], 0, self.green)
        path = self.folder(2) / "grn.inp"
        path.write_text(path.read_text().replace("\n4 1\n", "\n4 2\n"))
        with self.assertRaisesRegex(ValueError, "wavelets"):
            backend.call_qseis2025(10, [0, 2], 0, self.green)
        self.assertEqual(self.inputs, [])

    def test_resume_preserves_grid_and_only_updates_incomplete_depths(self):
        self.prepare([0, 2, 4])
        task, = sum(bulk._tasks(self.green, True), [])
        self.assertEqual(bulk._run_job(task), [])
        backend.convert_pd2bin_qseis2025(self.folder(2), remove=True)
        marker = self.folder(2) / ".finished"
        marker.write_text("keep\n")
        (self.folder(0) / "ex.tz").unlink()
        (self.folder(4) / "ss.tt").write_text("truncated\n")
        self.assertEqual(bulk._run_job(task), [])
        # Keep the full integration grid on retry while publishing only failed depths.
        self.assertEqual(self.inputs[1], self.inputs[0])
        self.assertTrue((self.folder(2) / "grn_tz.bin").is_file())
        self.assertFalse((self.folder(2) / "ex.tz").exists())
        self.assertEqual(marker.read_text(), "keep\n")
        self.assertEqual(bulk._run_job(task), [])
        self.assertEqual(len(self.inputs), 2)

    def test_missing_output_cannot_be_hidden_by_previous_success(self):
        self.prepare([0, 2])
        task, = sum(bulk._tasks(self.green, False), [])
        self.assertEqual(bulk._run_job(task), [])
        self.omit = "ex_z0002.tz"
        self.assertTrue(bulk._run_job(task))
        self.assertFalse((self.folder(2) / ".finished").exists())
        self.assertIn("ex_z0002.tz", (self.folder(2) / ".failed").read_text())


if __name__ == "__main__":
    unittest.main()
