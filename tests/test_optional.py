import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from booldog.utils.optional import import_optional, require_optional


class TestImportOptional(unittest.TestCase):

    def test_available(self):
        self.assertIs(import_optional("json"), json)
        self.assertEqual(import_optional("json.decoder").__name__,
                         "json.decoder")

    def test_not_installed(self):
        with self.assertNoLogs("booldog", "WARNING"):
            self.assertIsNone(import_optional("booldog_not_installed"))
            self.assertIsNone(import_optional("booldog_not_installed.sub"))

    def test_broken_install_warns_with_cause(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            Path(tmpdir, "booldog_broken.py").write_text(
                "raise ImportError('missing shared library')")
            with patch.object(sys, "path", [tmpdir] + sys.path):
                with self.assertLogs("booldog", "WARNING") as logs:
                    self.assertIsNone(import_optional("booldog_broken"))
        self.assertIn("missing shared library", logs.output[0])


class TestRequireOptional(unittest.TestCase):

    def test_available(self):
        self.assertIs(require_optional("json"), json)

    def test_not_installed_names_extra(self):
        with self.assertRaisesRegex(
                ImportError, r"not installed.*pip install booldog\[networks\]"):
            require_optional("booldog_not_installed", extra="networks")

    def test_not_installed_without_extra_names_package(self):
        with self.assertRaisesRegex(ImportError, "pip install some-package`"):
            require_optional("booldog_not_installed.sub",
                             package="some-package")

    def test_broken_install_gives_cause(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            Path(tmpdir, "booldog_broken2.py").write_text(
                "raise ImportError('missing shared library')")
            with patch.object(sys, "path", [tmpdir] + sys.path):
                with self.assertRaisesRegex(
                        ImportError, "installed, but.*missing shared library"):
                    require_optional("booldog_broken2", extra="networks")


if __name__ == "__main__":
    unittest.main()
