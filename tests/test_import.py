"""Exercise the importer using an invented supplement in a temporary directory."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from zipfile import ZipFile

import prepare_data


class DataImportTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.dest = self.base / "checkout"
        self.source = self.base / "sample.zip"
        with ZipFile(self.source, "w") as z:
            z.writestr("Reproduction/input/example.csv", b"synthetic")
            z.writestr("Reproduction/tables/counts.csv", b"counts")
            z.writestr("Reproduction/extra.py", b"unused")
        self.files = {
            "inputs": {"input/example.csv": sha256(b"synthetic").hexdigest()},
            "results": {"tables/counts.csv": sha256(b"counts").hexdigest()},
        }
        settings = patch.multiple(prepare_data, ROOT=self.dest, MANIFEST=self.files)
        settings.start()
        self.addCleanup(settings.stop)

    def test_selective_import_and_local_edits(self):
        prepare_data.stage(self.source)
        self.assertFalse((self.dest / "extra.py").exists())
        target = self.dest / "input/example.csv"
        self.assertEqual(target.read_bytes(), b"synthetic")
        self.assertFalse((self.dest / "tables").exists())
        target.write_bytes(b"local")
        with self.assertRaises(ValueError):
            prepare_data.stage(self.source, with_results=True)
        self.assertEqual(target.read_bytes(), b"local")

    def test_mismatch_before_write(self):
        self.files["results"]["tables/counts.csv"] = sha256(b"changed").hexdigest()
        with self.assertRaises(ValueError):
            prepare_data.stage(self.source, with_results=True)
        self.assertFalse(self.dest.exists())
