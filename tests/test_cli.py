import tempfile
import unittest
from pathlib import Path

import pandas as pd
from stroketime.cli import read_metadata, summarize


class MetadataTests(unittest.TestCase):
    def test_summary_counts_study_scoped_samples(self):
        frame = pd.DataFrame({"Repository.Study.ID": ["A", "A", "B"],
            "Repository.Sample.ID": ["S", "S", "S"], "cellclass": ["Mg", "Mg", "AC"],
            "model": ["tMCAO"] * 3, "time.point": ["D1"] * 3, "time.group": ["acute"] * 3})
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            frame.to_csv(p / "input.csv", index=False)
            result = summarize(read_metadata(p / "input.csv"), p / "out")
            self.assertEqual(result["cells"], 3)
            self.assertEqual(result["study_sample_labels"], 2)
            self.assertTrue((p / "out/sample_cell_counts.csv").exists())

    def test_required_columns(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "input.csv"
            p.write_text("a\n1\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                read_metadata(p)
