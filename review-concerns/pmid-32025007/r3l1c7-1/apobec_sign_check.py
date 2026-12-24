"""Independent check of PCAWG p. 90 APOBEC3B GWAS (rs12628403) sign reversal in East Asians.

Checks:
1. Exact verbatim text of rs12628403 effect sizes in PMC7025898 (open-access XML).
2. 1000 Genomes Phase 3 and gnomAD allele frequencies via Ensembl REST API.
3. Exact binomial upper-tail probability that the minor deletion-tagging C allele exceeds 50%
   in n = 318 diploid East Asian donors (636 alleles), which PLINK v1.9 default A1 assignment
   would require to flip the tested allele from C to A.
4. Optional local check of Asian-project histology composition in Supplementary Table 1
   (pass path to 41586_2020_1969_MOESM3_ESM.zip as argv[1]).
"""
from collections import Counter
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import re
import sys
import urllib.request
from zipfile import ZipFile

from scipy.stats import binom


def fetch_text(url: str, accept: str = "*/*") -> str:
    req = urllib.request.Request(
        url, headers={"Accept": accept, "User-Agent": "AuditAcademia-review-concern"}
    )
    with urllib.request.urlopen(req, timeout=25) as resp:
        return resp.read().decode("utf-8", errors="replace")


def main():
    print("=== 1. PMC7025898 FULL-TEXT PASSAGES FOR rs12628403 ===")
    xml_txt = fetch_text(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC7025898&retmode=xml"
    )
    plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml_txt))
    for i, m in enumerate(re.finditer(r".{0,110}rs12628403.{0,170}", plain), 1):
        print(f"  [{i}] {m.group(0).strip()}")

    print("\n=== 2. ENSEMBL REST ALLELE FREQUENCIES (1000G PHASE 3 & gnomAD) ===")
    target_pops = {
        "1000GENOMES:phase_3:EUR",
        "1000GENOMES:phase_3:EAS",
        "1000GENOMES:phase_3:JPT",
        "1000GENOMES:phase_3:CHB",
        "1000GENOMES:phase_3:CHS",
        "1000GENOMES:phase_3:CDX",
        "1000GENOMES:phase_3:KHV",
        "gnomADg:nfe",
        "gnomADg:eas",
    }
    c_freqs = {}
    for rsid in ("rs12628403", "rs2142833"):
        data = json.loads(
            fetch_text(
                f"https://rest.ensembl.org/variation/human/{rsid}?pops=1;content-type=application/json",
                accept="application/json",
            )
        )
        print(f"{rsid}:")
        rows = [
            p for p in data.get("populations", []) if p.get("population") in target_pops
        ]
        for p in sorted(rows, key=lambda x: (x["population"], x["allele"])):
            print(
                f"  {p['population']:26s} allele={p['allele']} freq={p['frequency']:.5f} count={p.get('allele_count')}"
            )
            if rsid == "rs12628403" and p["allele"] == "C":
                c_freqs[p["population"]] = float(p["frequency"])

    print("\n=== 3. EXACT BINOMIAL PROBABILITY OF PLINK DEFAULT MINOR-ALLELE FLIP (K >= 319 / 636) ===")
    n_alleles = 2 * 318  # n = 318 East Asian donors in Extended Data Fig. 10d
    for pop in (
        "1000GENOMES:phase_3:JPT",
        "1000GENOMES:phase_3:EAS",
        "gnomADg:eas",
        "1000GENOMES:phase_3:KHV",
    ):
        p0 = c_freqs[pop]
        sd = math.sqrt(p0 * (1.0 - p0) / n_alleles)
        z = (0.50 - p0) / sd
        p_tail = float(binom.sf(n_alleles // 2, n_alleles, p0))
        print(f"  {pop:26s} (p_C={p0:.5f}): z={z:5.2f}, P(K>=319)={p_tail:.3e}")

    if len(sys.argv) > 1:
        import openpyxl

        zip_path = Path(sys.argv[1])
        print(f"\n=== 4. TABLE S1 ASIAN-PROJECT WHITE-LIST COMPOSITION ===")
        print(f"MOESM3 SHA-256: {sha256(zip_path.read_bytes()).hexdigest()}")
        zf = ZipFile(zip_path)
        wb = openpyxl.load_workbook(
            io.BytesIO(zf.read("supplementary Tables/Supplementary Table 1.xlsx")),
            read_only=True,
            data_only=True,
        )
        s1 = list(wb.active.values)[3:]
        wb.close()
        asian = [r for r in s1 if str(r[6]).endswith(("-JP", "-CN", "-KR", "-SG", "-IN"))]
        print(f"Asian-project white-list donors: {len(asian)}")
        print(f"  By project:   {dict(Counter(r[6] for r in asian))}")
        print(f"  By histology: {dict(Counter(r[10] for r in asian))}")


if __name__ == "__main__":
    main()
