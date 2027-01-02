"""Check that all backend dispatch stays within the installed package."""
from pathlib import Path
import unittest
from unittest.mock import patch

from pygrnwz import wrappers
from pygrnwz.read_syn import read_syn


class BackendTests(unittest.TestCase):
    def test_solver_commands_use_bundled_programs(self):
        self.assertEqual(wrappers.SOLVERS, ("edstat2027", "qseis2027", "qssp2027"))
        for name in wrappers.SOLVERS:
            with self.subTest(name=name):
                path = Path(wrappers._get_binary_path(name))
                self.assertEqual(path.parent, Path(wrappers.__file__).resolve().parent / "exec")
                self.assertEqual(path.stem, name)
                with patch.object(wrappers.sys, "argv", [name, "--binary"]), \
                     patch.object(wrappers.os.path, "isfile", return_value=True), \
                     patch.object(wrappers.subprocess, "call", return_value=7) as call:
                    self.assertEqual(getattr(wrappers, "run_" + name)(), 7)
                    call.assert_called_once_with([str(path), "--binary"])

    def test_unknown_names_do_not_fall_back_to_path(self):
        with self.assertRaisesRegex(ValueError, "Unknown backend"):
            wrappers._get_binary_path("other")
        for name in ("other", "edstat2027"):
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "Unknown method"):
                read_syn(name, ".", 10, 0, 30, 20, [1e15, 30, 45, 90], 2)
