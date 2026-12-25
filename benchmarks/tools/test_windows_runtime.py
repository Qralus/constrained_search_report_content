"""Test the Windows dependency gate without launching native test fixtures."""
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from windows_runtime import RUNTIME_DLLS, RuntimeBundleError, prepare_bundled_exe


@unittest.skipUnless(os.name == "nt", "Windows dependency checks")
class TestWindowsRuntime(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.toolchain = root / "tools"
        self.toolchain.mkdir()
        self.exe = root / "bundle" / "fixture.exe"
        self.exe.parent.mkdir()
        self.exe.write_bytes(b"Inert dependency-test data")
        for name in RUNTIME_DLLS:
            (self.toolchain / name).write_text(name, encoding="ascii")

    def install(self):
        for file in self.toolchain.iterdir():
            (self.exe.parent / file.name).write_bytes(file.read_bytes())

    def test_missing(self):
        with patch("subprocess.Popen") as launch:
            with self.assertRaises(RuntimeBundleError) as e:
                prepare_bundled_exe(self.exe, self.toolchain)
            for name in RUNTIME_DLLS:
                self.assertIn(name, str(e.exception))
            launch.assert_not_called()

    def test_match_and_mismatch(self):
        self.install()
        self.assertEqual(prepare_bundled_exe(self.exe, self.toolchain), self.exe.resolve())
        (self.exe.parent / RUNTIME_DLLS[0]).write_bytes(b"wrong")
        with self.assertRaises(RuntimeBundleError) as e:
            prepare_bundled_exe(self.exe, self.toolchain)
        self.assertIn(RUNTIME_DLLS[0], str(e.exception))


if __name__ == "__main__":
    unittest.main()
