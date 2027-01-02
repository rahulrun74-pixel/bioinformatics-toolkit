"""Render a stand-alone HTML audit report from VariantTrace results."""
import argparse
import csv
from html import escape
import json
from pathlib import Path

CSS = """
*{box-sizing:border-box}body{margin:0;background:#f1f5f9;font:16px/1.55 system-ui,sans-serif;color:#162438}
main{max-width:1100px;margin:auto;padding:40px 20px 64px}header{background:#102940;color:#f2f9ff;padding:28px 32px;border-radius:18px}
h1{font-size:clamp(27px,4vw,44px);margin:0}h2{font-size:23px;margin:0 0 12px}.eyebrow{color:#91e4d6;text-transform:uppercase;font-size:12px;font-weight:700;letter-spacing:2px}
header p{color:#d3e6f7;max-width:760px}section{background:white;border:1px solid #dce5ee;border-radius:16px;padding:24px;margin-top:20px}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:12px;margin-top:18px}.metric{background:#e5f0f6;padding:16px;border-radius:12px}.metric b{font-size:30px;display:block}
.bar{height:14px;background:#edf1f7;border-radius:6px;overflow:hidden;min-width:120px}.bar span{height:100%;display:block;background:#178773}.bar.warn span{background:#ae5b14}
table{border-collapse:collapse;width:100%;font-size:14px}th,td{text-align:left;border-bottom:1px solid #e0e8ef;padding:10px;white-space:nowrap}th{background:#f1f5f9}.scroll{overflow:auto}
small,.muted{color:#54677a}.review{color:#9b4312;font-weight:700}.ok{color:#116656;font-weight:700}code{overflow-wrap:anywhere}footer{margin:20px;font-size:13px;color:#54677a}
"""
def rows(p):
    with p.open(newline="",encoding="utf-8") as f:
        return list(csv.DictReader(f))
def e(value):
    return escape(str(value),quote=True)
def percent(value):
    return f"{100*float(value):.0f}%"
def table(headers, records):
    return ('<div class="scroll"><table><thead><tr>'+
        ''.join('<th scope="col">'+e(h)+'</th>' for h in headers)+
        '</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(v)+'</td>' for v in r)+'</tr>' for r in records)+
        '</tbody></table></div>')
def render(directory):
    d=Path(directory)
    s=json.loads((d/"run.json").read_text())
    sample_rows=rows(d/"samples.csv")
    site_rows=rows(d/"sites.csv")
    reason_rows=rows(d/"reasons.csv")
    failed=rows(d/"failed_calls.csv")
    t=s["thresholds"]
    eligible_sites=s["site_status_counts"].get("ELIGIBLE",0)
    cards=[("Eligible SNVs",eligible_sites),("Samples",s["sample_count"]),
           ("Raw called",percent(s["raw_call_rate"])),("After QC",percent(s["passing_call_rate"])),
           ("Samples to review",s["samples_to_review"])]
    samples=[]
    for r in sample_rows:
        rate=float(r["passing_call_rate"])
        cls="warn" if r["qc"]=="REVIEW" else ""
        width=max(0,min(100,rate*100))
        bar=f'<div class="bar {cls}" aria-label="{percent(rate)} passing"><span style="width:{width:.3f}%"></span></div>'
        samples.append([e(r["sample_id"]),percent(r["raw_call_rate"]),percent(rate),bar,
                        e(r["passing_calls"])+"/"+e(r["eligible_sites"]),
                        f'<span class="{"review" if cls else "ok"}">{e(r["qc"])}</span>'])
    sites=[[e(r["contig"]),e(r["pos"]),e(r["ref"]),e(r["alt"]),e(r["status"]),e(r["qc"]),
            e(r["passing_calls"] or "—"),e(r["ac"] or "—"),e(r["an"] or "—"),
            e(f'{float(r["af"]):.3f}' if r["af"] else "—")] for r in site_rows if r["qc"]!="OK"]
    status_table=[[e(k),e(v)] for k,v in s["site_status_counts"].items()]
    rs=[[e(r["reason"]),e(r["affected_calls"])] for r in reason_rows]
    preview=[[e(r[k]) for k in ["contig","pos","sample_id","gt","dp","gq","reason"]] for r in failed[:15]]
    html='<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>VariantTrace | Genotype audit</title><style>'+CSS+'</style></head><body><main>'
    html+='<header><div class="eyebrow">VariantTrace · Research / Education</div><h1>Genotype quality audit</h1><p>Separate a called genotype from a genotype that passes the chosen evidence thresholds. Review sample and site quality, with every failure traceable to the input.</p><small style="color:#b8dce9">Input: '+e(s["input_name"])+' · Not a clinical interpretation or variant caller</small></header>'
    html+='<div class="grid">'+''.join(f'<div class="metric"><small>{e(k)}</small><b>{e(v)}</b></div>' for k,v in cards)+'</div>'
    html+='<section><h2>01 · Sample call rates</h2><p class="muted">Denominator: eligible PASS biallelic SNV records for every sample. Review when passing call rate is below '+percent(t["min_sample_rate"])+'.</p>'+table(["Sample","Raw","After QC","Passing rate","Call count","Status"],samples)+'</section>'
    html+='<section><h2>02 · Why calls failed</h2><p class="muted">Reasons can overlap. '+str(s["eligible_calls"]-s["passed"])+' unique calls failed; reason counts should not be summed as a call count.</p>'+table(["Reason","Affected calls"],rs)+'</section>'
    html+='<section><h2>03 · Site screening</h2>'+table(["Record category","Count"],status_table)+'<p class="muted">Sites below '+percent(t["min_site_rate"])+' passing calls are marked REVIEW. AF = AC / AN among passing genotypes only; undefined when AN=0.</p>'+table(["Contig","POS","REF","ALT","Site status","QC","Pass","AC","AN","AF"],sites)+'</section>'
    html+='<section><h2>04 · Trace the evidence</h2><p class="muted">First 15 failure rows shown. Full audit in failed_calls.csv and audit.sqlite.</p>'+table(["Contig","POS","Sample","GT","DP","GQ","Reason"],preview)+'</section>'
    html+='<section><h2>05 · Reproduce and interpret</h2>'+table(["Parameter","Value"],[[e(k),e(v)] for k,v in t.items()])+'<p>Input SHA-256: <code>'+e(s["input_sha256"])+'</code></p><p class="muted">Thresholds are illustrative, not universal. This workflow does not call variants, validate a reference build, establish pathogenicity, infer population frequencies, or handle all variant types. Examine raw files and validated assay-specific QC criteria before real analysis.</p></section>'
    html+='<footer>VariantTrace '+e(s["tool_version"])+' · pysam '+e(s["pysam_version"])+' · Files remain local during the audit.</footer></main></body></html>'
    out=d/"report.html"
    # Never overwrite an existing report.
    with out.open("x",encoding="utf-8") as f:
        f.write(html)
    return out
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    a=p.parse_args()
    print(render(a.results))
