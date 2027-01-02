"""Audit biallelic diploid SNV genotype QC in a research/teaching VCF."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sqlite3
import tempfile
from contextlib import closing
from dataclasses import asdict, dataclass
from pathlib import Path

import pysam

VERSION = "0.1.0"

@dataclass(frozen=True)
class Thresholds:
    min_dp: int = 10
    min_gq: int = 20
    min_het_ab: float = 0.25
    max_het_ab: float = 0.75
    min_sample_rate: float = 0.80
    min_site_rate: float = 0.80

    def __post_init__(self):
        if self.min_dp < 0 or self.min_gq < 0:
            raise ValueError("DP and GQ minima must be nonnegative.")
        if not (0 <= self.min_het_ab <= self.max_het_ab <= 1):
            raise ValueError("Allele-balance interval must lie in [0,1].")
        if not (0 <= self.min_sample_rate <= 1 and 0 <= self.min_site_rate <= 1):
            raise ValueError("Call-rate thresholds must lie in [0,1].")

SCHEMA = """
PRAGMA foreign_keys=ON;
CREATE TABLE samples(sample_id TEXT PRIMARY KEY);
CREATE TABLE sites(
    site_id INTEGER PRIMARY KEY, contig TEXT NOT NULL, pos INTEGER NOT NULL,
    ref TEXT NOT NULL, alt TEXT NOT NULL, qual REAL, filter TEXT NOT NULL,
    status TEXT NOT NULL);
CREATE TABLE calls(
    site_id INTEGER REFERENCES sites(site_id), sample_id TEXT REFERENCES samples(sample_id),
    gt TEXT NOT NULL, dp INTEGER, gq INTEGER, alt_balance REAL,
    raw_called INTEGER NOT NULL, alt_count INTEGER, passed INTEGER NOT NULL,
    PRIMARY KEY(site_id,sample_id));
CREATE TABLE failures(
    site_id INTEGER, sample_id TEXT, reason TEXT,
    PRIMARY KEY(site_id,sample_id,reason),
    FOREIGN KEY(site_id,sample_id) REFERENCES calls(site_id,sample_id));
CREATE INDEX calls_by_sample ON calls(sample_id);
CREATE VIEW sample_qc AS
 SELECT sample_id, count(*) AS eligible_sites, sum(raw_called) AS raw_calls,
        sum(passed) AS passing_calls, avg(raw_called) AS raw_call_rate,
        avg(passed) AS passing_call_rate, avg(dp) AS mean_reported_depth
 FROM calls GROUP BY sample_id;
CREATE VIEW site_qc AS
 SELECT site_id, count(*) AS samples, sum(raw_called) AS raw_calls,
        sum(passed) AS passing_calls, avg(passed) AS passing_call_rate,
        sum(CASE WHEN passed=1 THEN alt_count ELSE 0 END) AS ac,
        2*sum(passed) AS an,
        sum(CASE WHEN passed=1 THEN alt_count ELSE 0 END)*1.0/NULLIF(2*sum(passed),0) AS af
 FROM calls GROUP BY site_id;
"""

def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def site_status(record):
    alleles = record.alleles or ()
    if len(alleles) != 2 or any(len(a) != 1 or a.upper() not in "ACGT" for a in alleles):
        return "UNSUPPORTED_ALLELES"
    if alleles[0].upper() == alleles[1].upper():
        return "UNSUPPORTED_ALLELES"
    filters = list(record.filter.keys())
    if not filters:
        return "SITE_FILTER_UNASSESSED"
    if filters != ["PASS"]:
        return "SITE_FILTER_FAILED"
    return "ELIGIBLE"

def valid_int(value):
    return isinstance(value, int) and value >= 0

def assess(sample, t):
    gt = sample.get("GT")
    display_gt = ("|" if sample.phased else "/").join(
        "." if allele is None else str(allele) for allele in (gt or (None,))
    )
    reasons = []
    raw = bool(gt and len(gt) == 2 and all(allele in (0, 1) for allele in gt))
    if not raw:
        reasons.append("MISSING_GT" if not gt or any(a is None for a in gt) else "UNSUPPORTED_GT")
    dp, gq, ad = sample.get("DP"), sample.get("GQ"), sample.get("AD")
    if not valid_int(dp):
        reasons.append("MISSING_OR_INVALID_DP")
        dp = None
    elif dp < t.min_dp:
        reasons.append("LOW_DP")
    if not valid_int(gq):
        reasons.append("MISSING_OR_INVALID_GQ")
        gq = None
    elif gq < t.min_gq:
        reasons.append("LOW_GQ")
    if "FT" in sample.keys() and sample.get("FT") != "PASS":
        reasons.append("GENOTYPE_FILTER_NOT_PASS")
    alt_balance = None
    if isinstance(ad, (tuple, list)) and len(ad) == 2 and all(valid_int(d) for d in ad) and sum(ad) > 0:
        alt_balance = ad[1] / sum(ad)
    if raw and sum(gt) == 1:
        if alt_balance is None:
            reasons.append("MISSING_OR_INVALID_AD")
        elif not t.min_het_ab <= alt_balance <= t.max_het_ab:
            reasons.append("HET_ALLELE_IMBALANCE")
    return (display_gt, dp, gq, alt_balance, int(raw), sum(gt) if raw else None, int(not reasons)), reasons

def export_csv(db, query, target, params=()):
    cursor = db.execute(query, params)
    with target.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow([x[0] for x in cursor.description])
        writer.writerows(cursor)

def audit(input_path: Path, output: Path, t: Thresholds):
    input_path, output = Path(input_path), Path(output)
    if output.exists():
        raise FileExistsError(f"Output exists: {output}; use a new directory.")
    if not input_path.is_file():
        raise FileNotFoundError(input_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    digest = sha256(input_path)
    with tempfile.TemporaryDirectory(prefix=".varianttrace-", dir=output.parent) as tmp:
        work = Path(tmp) / "results"
        work.mkdir()
        with closing(sqlite3.connect(work / "audit.sqlite")) as db:
            db.executescript(SCHEMA)
            with pysam.VariantFile(str(input_path)) as reader:
                names = list(reader.header.samples)
                if not names:
                    raise ValueError("VCF contains no samples.")
                db.executemany("INSERT INTO samples VALUES (?)", [(s,) for s in names])
                for idx, record in enumerate(reader, 1):
                    status = site_status(record)
                    filt = ";".join(record.filter.keys()) or "."
                    qual = record.qual
                    if qual is not None and not math.isfinite(qual):
                        qual = None
                    db.execute("INSERT INTO sites VALUES (?,?,?,?,?,?,?,?)",
                               (idx, record.contig, record.pos, record.ref,
                                ",".join(record.alts or ()), qual, filt, status))
                    if status != "ELIGIBLE":
                        continue
                    for name in names:
                        values, reasons = assess(record.samples[name], t)
                        db.execute("INSERT INTO calls VALUES (?,?,?,?,?,?,?,?,?)", (idx, name, *values))
                        db.executemany("INSERT INTO failures VALUES (?,?,?)",
                                       [(idx, name, reason) for reason in reasons])
            statuses = dict(db.execute("SELECT status,count(*) FROM sites GROUP BY status"))
            if not statuses.get("ELIGIBLE"):
                raise ValueError("No PASS biallelic SNV records to audit.")
            export_csv(db, """SELECT *, CASE WHEN passing_call_rate < ? THEN 'REVIEW' ELSE 'OK' END AS qc
                 FROM sample_qc ORDER BY sample_id""", work / "samples.csv", (t.min_sample_rate,))
            export_csv(db, """SELECT s.*, q.samples,q.raw_calls,q.passing_calls,q.passing_call_rate,
                 q.ac,q.an,q.af,CASE WHEN q.site_id IS NULL THEN 'EXCLUDED'
                 WHEN q.passing_call_rate < ? THEN 'REVIEW' ELSE 'OK' END AS qc
                 FROM sites s LEFT JOIN site_qc q USING(site_id) ORDER BY s.site_id""",
                 work / "sites.csv", (t.min_site_rate,))
            export_csv(db, """SELECT reason,count(*) AS affected_calls FROM failures
                 GROUP BY reason ORDER BY affected_calls DESC,reason""", work / "reasons.csv")
            export_csv(db, """SELECT c.site_id,s.contig,s.pos,s.ref,s.alt,c.sample_id,c.gt,c.dp,c.gq,
                 c.alt_balance,c.raw_called,c.passed, f.reason FROM calls c JOIN sites s USING(site_id)
                 LEFT JOIN failures f USING(site_id,sample_id) WHERE c.passed=0
                 ORDER BY c.site_id,c.sample_id,f.reason""", work / "failed_calls.csv")
            n, raw, passed = db.execute("SELECT count(*),sum(raw_called),sum(passed) FROM calls").fetchone()
            summary = {
                "tool_version": VERSION, "pysam_version": pysam.__version__,
                "input_name": input_path.name, "input_sha256": digest, "thresholds": asdict(t),
                "sample_count": len(names), "site_status_counts": statuses,
                "eligible_calls": n, "raw_called": raw, "passed": passed,
                "raw_call_rate": raw/n, "passing_call_rate": passed/n,
                "samples_to_review": db.execute("SELECT count(*) FROM sample_qc WHERE passing_call_rate < ?", (t.min_sample_rate,)).fetchone()[0],
                "sites_to_review": db.execute("SELECT count(*) FROM site_qc WHERE passing_call_rate < ?", (t.min_site_rate,)).fetchone()[0],
            }
            db.commit()
        # Fail rather than publish if input changed during the run.
        if digest != sha256(input_path):
            raise ValueError("Input changed during audit; rerun with a stable file.")
        (work / "run.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf-8")
        if output.exists():
            raise FileExistsError(output)
        work.rename(output)
    return summary

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vcf", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--min-dp", type=int, default=10)
    parser.add_argument("--min-gq", type=int, default=20)
    parser.add_argument("--min-het-ab", type=float, default=.25)
    parser.add_argument("--max-het-ab", type=float, default=.75)
    parser.add_argument("--min-sample-rate", type=float, default=.80)
    parser.add_argument("--min-site-rate", type=float, default=.80)
    a = parser.parse_args()
    try:
        thresholds = Thresholds(a.min_dp,a.min_gq,a.min_het_ab,a.max_het_ab,a.min_sample_rate,a.min_site_rate)
        print(json.dumps(audit(a.vcf, a.output, thresholds), indent=2))
    except (ValueError, OSError, sqlite3.Error) as exc:
        parser.exit(2, f"VariantTrace: {exc}\n")

if __name__ == "__main__":
    main()
