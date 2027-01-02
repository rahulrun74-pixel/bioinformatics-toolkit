import json
import tempfile
import unittest
from pathlib import Path
from varianttrace import audit, Thresholds
from report import render

class ReportTests(unittest.TestCase):
    def test_report_uses_real_metrics_and_escapes_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/"results"
            fixture=Path(__file__).resolve().parents[1]/"examples/demo.vcf"
            audit(fixture,out,Thresholds())
            run=json.loads((out/"run.json").read_text())
            run["input_name"]="<script>alert(1)</script>"
            (out/"run.json").write_text(json.dumps(run))
            text=render(out).read_text()
            self.assertIn("82%",text)
            self.assertIn("25%",text)
            self.assertIn("DEMO_LOW",text)
            self.assertIn("&lt;script&gt;alert(1)&lt;/script&gt;",text)
            self.assertNotIn("<script>",text)
            with self.assertRaises(FileExistsError):
                render(out)
