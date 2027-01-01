"""Check filename discovery across the observations and MAF pipeline."""

import os
import sys
import tempfile
import unittest
from importlib.util import find_spec
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPTS / "post_processing"))
sys.path.insert(0, str(SCRIPTS / "utilities"))

from build_breast_cancer_complete_maf_files import newest_enhanced_observations_csv
from build_breast_cancer_enhanced_observations import DEFAULT_OUTPUT_NAME


class EnhancedObservationsTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.folder = self.root / "output_runs" / "sample" / "csv"
        self.folder.mkdir(parents=True)
        for name in ("observations.csv", "observations_pruned_by_clone_vaf.csv",
                     "observations_pruned_by_clone.csv", "backup_enhanced_observations.csv"):
            (self.folder / name).touch()

    def test_maf_discovery_uses_newest_generator_output(self):
        self.assertEqual(DEFAULT_OUTPUT_NAME, "enhanced_observations.csv")
        with self.assertRaises(FileNotFoundError):
            newest_enhanced_observations_csv(self.root)

        older = self.root / "output_runs" / "earlier" / "csv" / DEFAULT_OUTPUT_NAME
        older.parent.mkdir(parents=True)
        older.touch()
        os.utime(older, (1, 1))
        newest = self.folder / DEFAULT_OUTPUT_NAME
        newest.touch()
        self.assertEqual(newest_enhanced_observations_csv(self.root), newest)

    @unittest.skipUnless(find_spec("pandas"), "The optional validator requires pandas")
    def test_validator_distinguishes_raw_and_enhanced_observations(self):
        from validate_synthetic_output import discover_files

        self.assertIsNone(discover_files(self.root)["enhanced_observations"])
        enhanced = self.folder / DEFAULT_OUTPUT_NAME
        enhanced.touch()
        files = discover_files(self.root)
        self.assertEqual(files["observations"], self.folder / "observations.csv")
        self.assertEqual(files["enhanced_observations"], enhanced)
