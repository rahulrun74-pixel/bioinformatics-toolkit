import csv
import json
import sqlite3
import tempfile
import unittest
from pathlib import Path

from varianttrace import Thresholds, audit

SOURCE = Path(__file__).resolve().parents[1] / "examples" / "demo.vcf"

def read_csv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))

class AuditTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def run_demo(self, t=Thresholds()):
        return audit(SOURCE, self.root/"result", t)

    def test_demo_expected_counts(self):
        s = self.run_demo()
        self.assertEqual((s["eligible_calls"],s["raw_called"],s["passed"]), (100,96,82))
        self.assertEqual(s["site_status_counts"], {"ELIGIBLE":20,"SITE_FILTER_FAILED":1,
                     "SITE_FILTER_UNASSESSED":1,"UNSUPPORTED_ALLELES":2})
        self.assertEqual((s["samples_to_review"],s["sites_to_review"]),(1,1))
        rows = {r["sample_id"]:r for r in read_csv(self.root/"result/samples.csv")}
        self.assertEqual(rows["DEMO_LOW"]["qc"],"REVIEW")
        self.assertEqual(float(rows["DEMO_LOW"]["passing_call_rate"]),.25)
        self.assertEqual(float(rows["DEMO_LOW"]["raw_call_rate"]),.8)
        self.assertEqual(rows["DEMO_D"]["qc"],"OK")

    def test_allele_counts_recomputed_from_passing(self):
        self.run_demo()
        rows=read_csv(self.root/"result/sites.csv")
        first=rows[0]
        # Good GTs at site 1: 0/1, 1/1, 0/0, 0/1; low-depth sample is excluded.
        self.assertEqual((first["ac"],first["an"],float(first["af"])),("4","8",.5))
        self.assertEqual(rows[3]["qc"],"REVIEW")
        self.assertEqual(rows[3]["passing_calls"],"2")
        for row in rows[20:]:
            self.assertEqual(row["qc"],"EXCLUDED")
            self.assertEqual(row["af"],"")

    def test_failures_traceable_and_reconciled(self):
        self.run_demo()
        with sqlite3.connect(self.root/"result/audit.sqlite") as db:
            self.assertEqual(db.execute("SELECT count(*) FROM calls WHERE passed=0").fetchone()[0],18)
            self.assertEqual(db.execute("SELECT count(*) FROM (SELECT DISTINCT site_id,sample_id FROM failures)").fetchone()[0],18)
            reasons=dict(db.execute("SELECT reason,count(*) FROM failures GROUP BY reason"))
            self.assertEqual(reasons["HET_ALLELE_IMBALANCE"],3)
            self.assertEqual(reasons["MISSING_OR_INVALID_AD"],1)
            self.assertEqual(reasons["GENOTYPE_FILTER_NOT_PASS"],5)
            self.assertEqual(db.execute("PRAGMA integrity_check").fetchone()[0],"ok")

    def test_zero_passing_has_undefined_af(self):
        s=self.run_demo(Thresholds(min_dp=100))
        self.assertEqual(s["passed"],0)
        rows=read_csv(self.root/"result/sites.csv")
        self.assertEqual(rows[0]["an"],"0")
        self.assertEqual(rows[0]["af"],"")

    def test_thresholds_are_configurable_and_recorded(self):
        s = self.run_demo(Thresholds(min_dp=5,min_gq=10,min_het_ab=0,max_het_ab=1))
        self.assertGreater(s["passed"],82)
        self.assertEqual(json.loads((self.root/"result/run.json").read_text())["thresholds"]["min_dp"],5)
        self.assertEqual(len(s["input_sha256"]),64)

    def test_existing_output_is_not_overwritten(self):
        self.run_demo()
        before=(self.root/"result/run.json").read_bytes()
        with self.assertRaises(FileExistsError):
            self.run_demo()
        self.assertEqual((self.root/"result/run.json").read_bytes(),before)

    def test_no_eligible_sites_is_error_and_no_output(self):
        invalid=self.root/"empty.vcf"
        invalid.write_text("\n".join(line for line in SOURCE.read_text().splitlines() if line.startswith("#"))+"\n")
        with self.assertRaisesRegex(ValueError,"No PASS"):
            audit(invalid,self.root/"result",Thresholds())
        self.assertFalse((self.root/"result").exists())

    def test_invalid_thresholds(self):
        for kwargs in ({"min_dp":-1},{"min_het_ab":.9,"max_het_ab":.2},{"min_site_rate":1.5}):
            with self.subTest(kwargs=kwargs),self.assertRaises(ValueError):
                Thresholds(**kwargs)

    def test_partial_haploid_and_missing_fields(self):
        p=self.root/"edge.vcf"
        header="\n".join(line for line in SOURCE.read_text().splitlines() if line.startswith("#"))
        row="toy_chr1\t1\t.\tA\tG\t60\tPASS\t.\tGT:DP:GQ\t0/.:30:50\t1:30:50\t0/1:30:50\t1/1:30:50\t0/0:10:20"
        p.write_text(header+"\n"+row+"\n")
        s=audit(p,self.root/"result",Thresholds())
        self.assertEqual((s["raw_called"],s["passed"]),(3,2))
        rows=read_csv(self.root/"result/failed_calls.csv")
        self.assertEqual({(r["sample_id"],r["reason"]) for r in rows},
                         {("DEMO_A","MISSING_GT"),("DEMO_B","UNSUPPORTED_GT"),("DEMO_C","MISSING_OR_INVALID_AD")})

if __name__=="__main__":
    unittest.main()
