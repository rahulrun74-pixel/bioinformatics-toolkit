"""Generate a deterministic fictitious VCF (no human or patient data)."""
from pathlib import Path

def generate(path: Path):
    header = """##fileformat=VCFv4.3
##source=VariantTrace-synthetic-v1
##contig=<ID=toy_chr1,length=10000>
##FILTER=<ID=LowQual,Description="Synthetic failed site">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=FT,Number=1,Type=String,Description="Genotype filter">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	DEMO_A	DEMO_B	DEMO_C	DEMO_D	DEMO_LOW
"""
    # Default valid genotypes, varied with row index.
    good = ["0/0:32:60:32,0:PASS", "0|1:32:60:16,16:PASS", "1/1:32:60:0,32:PASS"]
    rows = []
    for i in range(1, 25):
        ref, alt = ("A","G") if i % 2 else ("C","T")
        filt = "PASS"
        calls = [good[(i+j)%3] for j in range(5)]
        if i <= 8:
            calls[4] = "0/1:5:10:3,2:PASS"
        elif i <= 12:
            calls[4] = "./.:.:.:.,.:."
        elif i <= 15:
            calls[4] = "0/1:30:60:29,1:PASS"
        if i == 4:
            calls[1] = "0/1:30:60:.,.:PASS"
            calls[2] = "0/1:30:10:15,15:PASS"
        if i == 16:
            calls[0] = "0/1:35:60:18,17:LowQual"
        if i == 21:
            alt = "CT"
        if i == 22:
            alt = "G,T" if ref == "C" else "C,T"
            calls = ["0/2:32:60:16,0,16:PASS"] * 5
        if i == 23:
            filt = "LowQual"
        if i == 24:
            filt = "."
        rows.append("\t".join(["toy_chr1",str(i*100),f"toy{i}",ref,alt,"60",filt,".","GT:DP:GQ:AD:FT",*calls]))
    path.write_text(header+"\n".join(rows)+"\n", encoding="utf-8")

if __name__ == "__main__":
    generate(Path(__file__).with_name("demo.vcf"))
