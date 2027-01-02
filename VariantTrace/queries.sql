-- Run against audit.sqlite. All queries are read-only.
-- 1. Identify samples needing review (using the demo threshold of 80%).
SELECT sample_id, raw_call_rate, passing_call_rate
FROM sample_qc WHERE passing_call_rate < 0.8
ORDER BY passing_call_rate;

-- 2. Drill down to individual evidence and reasons for the demo's low sample.
SELECT s.contig, s.pos, c.sample_id, c.gt, c.dp, c.gq,
       round(c.alt_balance, 3) AS alt_balance, f.reason
FROM failures f
JOIN calls c USING (site_id, sample_id)
JOIN sites s USING (site_id)
WHERE c.sample_id = 'DEMO_LOW'
ORDER BY s.pos, f.reason;

-- 3. Compare affected call count to overlapping reasons.
SELECT count(*) AS failure_rows,
       (SELECT count(*) FROM calls WHERE passed = 0) AS unique_failed_calls
FROM failures;

-- 4. Find sites with failed calls and recomputed allele counts.
SELECT s.contig, s.pos, s.ref, s.alt, q.passing_calls, q.ac, q.an, q.af
FROM site_qc q JOIN sites s USING (site_id)
WHERE q.passing_call_rate < 0.8
ORDER BY q.passing_call_rate, s.pos;
