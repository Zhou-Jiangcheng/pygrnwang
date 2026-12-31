"""Symmetry, compact record order, signs, cache and old-library compatibility."""

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from pygrnwang import read_qssp2027 as q27
from pygrnwang._qssp2027 import component_groups, pack_basis, trace_names
from pygrnwang.create_qssp2020 import mt_com_list, output_type_list
from pygrnwang.read_qssp2020 import _synthesize_qssp
from pygrnwang.read_spgrn2020 import synthesize_spgrn
from pygrnwang.read_syn import read_syn


class QsspBasisTests(unittest.TestCase):
    def test_independent_records_against_full_tensor_sum(self):
        rng = np.random.default_rng(123)
        for kind, count in zip(output_type_list, (10, 10, 10, 20, 20, 20, 20, 8, 8, 10, 4)):
            groups = component_groups(kind)
            raw = np.zeros((24, 6, sum(map(len, groups))))
            raw[:, :4, list(groups[0])] = rng.normal(size=(24, 4, len(groups[0])))
            raw[:, 4:, list(groups[1])] = rng.normal(size=(24, 2, len(groups[1])))
            raw = raw.reshape(24, -1)
            block = pack_basis(raw, kind)
            self.assertEqual(block.shape, (count, 24))
            for az in (0, 37, 90, 173, 277):
                for fm in [*np.eye(6), [1, 0, 0, 1, 0, 1], [37, 55, 118], rng.normal(size=6)]:
                    for rotate in (False, True):
                        ref = _synthesize_qssp(
                            raw, "", 10, 3, az, 600, fm, 1, kind, rotate, None,
                            False, False, None, None, 4, False, 1, -8, None,
                        )[0]
                        y = q27.synthesize_qssp2027(az, block, fm, kind, rotate)
                        # Retain a separate double-precision test of the contraction.
                        internal = q27._contract_basis(az, block, fm, kind, rotate)
                        np.testing.assert_allclose(internal, ref, atol=2e-14, rtol=2e-14, err_msg=kind)
                        self.assertEqual(y.dtype, np.float32)
                        np.testing.assert_array_equal(y, internal.astype(np.float32))
                        if count == 10 and not rotate:
                            np.testing.assert_array_equal(y, synthesize_spgrn(az, block, fm).astype(np.float32))

    def test_fixed_time_grid_and_cache(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            info = dict(
                event_depth_list=[10, 20], receiver_depth_list=[0, 4],
                grn_dist_range=[300, 600], grn_delta_dist=300, sampling_interval=1,
                time_window=31, time_reduction=-2.5, basis_mode="spgrn",
            )
            (root / "green_lib_info.json").write_text(json.dumps(info))
            flags = [1, 0, 0, 0, 0, 1] + [0] * 5
            rng = np.random.default_rng(27)
            for src in (10, 20):
                for rec in (0, 4):
                    node = root / f"GreenFunc/{src:.2f}/{rec:.2f}"
                    for mt in mt_com_list:
                        folder = node / mt
                        folder.mkdir(parents=True)
                        for name in trace_names(flags, mt, "spgrn"):
                            rng.standard_normal((2, 32)).astype("f4").tofile(folder / (name + ".bin"))
                    for phase in ("tp", "ts"):
                        np.array([5, 8], "f4").tofile(node / (phase + "_table.bin"))
            cache = q27.GridGFCache(root, max_blocks=2)
            self.assertEqual(cache.get_block(10, 0, 0).shape, (10, 32))
            self.assertEqual(cache.get_block(10, 0, 0, "stress").shape, (20, 32))
            fm = [[37, 55, 118], [1, 2, 3, 4, 5, 6]]
            for kind in ("disp", "stress"):
                expected = np.mean([
                    q27.seek_basis_qssp2027(root, src, rec, dist, kind)
                    for src in (10, 20) for rec in (0, 4) for dist in (300, 600)
                ], axis=0, dtype=np.float64).astype(np.float32)
                interpolated = cache.time_series(15, 2, 450, output_type=kind)
                self.assertEqual(interpolated.dtype, np.float32)
                self.assertEqual(cache.get_block(10, 0, 0, kind).dtype, np.float32)
                np.testing.assert_array_equal(interpolated, expected)
                for timing in ({}, dict(before_p=2), dict(pad_zeros=True)):
                    batch, table = q27.synthesize_from_cache(
                        cache, 15, 2, 30, 450, fm, 2, output_type=kind, n_keep=19, **timing
                    )
                    self.assertEqual(batch.dtype, np.float32)
                    self.assertEqual(table["p_onset"], 5)
                    for i, mechanism in enumerate(fm):
                        y = read_syn("qssp2027", root, 15, 2, 30, 450, mechanism, 2,
                                     output_type=kind, interpolate_type=1, **timing)
                        np.testing.assert_array_equal(batch[i], y[:, :19])
            self.assertEqual(len(cache._blocks), 2)
            with self.assertRaises(ValueError):
                q27.seek_qssp2027(root, 10, 0, 30, 300, fm[0], 1, before_p=2, pad_zeros=True)
            with self.assertRaises(FileNotFoundError):
                q27.seek_basis_qssp2027(root, 10, 0, 300, "velo")


if __name__ == "__main__":
    unittest.main()
