"""Recounts the third-party reuse figures and finds hits that are not about GEO data.

Usage: python reuse.py <folder with the deposited data> [--lookup]
Standard library only. --lookup queries the Europe PMC search service once and writes false_hits.csv;
without it the saved false_hits.csv is used.
"""
import collections, csv, json, re, sys, time, urllib.parse, urllib.request
from pathlib import Path

D, HERE = Path(sys.argv[1]), Path(__file__).parent
csv.field_size_limit(10**9)
table = list(csv.reader(open(D / "GEO_dataset_attributes.csv", encoding="latin-1")))
ix = {h: i for i, h in reversed(list(enumerate(table[0])))}
year = lambda r: int(r[ix["year"]])
deposit = lambda r: int(re.search(r"\d{4}", r[ix["data_gathering_subset"]]).group())
paper = lambda r: r[ix["reuse_pmcid"]]
rows = [r for r in table[1:] if r[ix["year"]].isdigit() and 2000 <= year(r) < 2011]
third = [r for r in rows if r[ix["intersect"]] == "[]"]
ratio = {int(r["year"]): int(r["num_pmc"]) / int(r["num_pubmed"]) for r in csv.DictReader(open(D / "pubmed_pmc_ratios.csv"))}
deposited = {int(r["year"]): int(r["num_gse_ids"]) for r in csv.DictReader(open(D / "pubmed_gse_count.csv"))}
papers = sorted({paper(r) for r in third})

SCALE = '"geriatric depression scale" OR "global deterioration scale"'
GENE = '"gene expression omnibus" OR microarray OR microarrays OR "expression omnibus" OR "ncbi.nlm.nih.gov/geo" OR "expression profiling" OR "gene expression"'


def found(term):
    out = set()
    for i in range(0, len(papers), 60):
        q = f"({term}) AND (" + " OR ".join("PMCID:PMC" + p for p in papers[i:i + 60]) + ")"
        body = urllib.parse.urlencode({"query": q, "format": "json", "pageSize": "1000", "resultType": "lite"}).encode()
        with urllib.request.urlopen("https://www.ebi.ac.uk/europepmc/webservices/rest/searchPOST", body, timeout=90) as h:
            out |= {r["pmcid"][3:] for r in json.load(h)["resultList"]["result"] if "pmcid" in r}
        time.sleep(.1)
    return out


store = HERE / "false_hits.csv"
if "--lookup" in sys.argv:
    known, scale, gene = found("SRC:MED OR SRC:PMC"), found(SCALE), found(GENE)
    print(f"Europe PMC holds {len(known)} of {len(papers)} papers; {len(scale)} name one of the two scales, {len(scale & gene)} of those also mention gene expression")
    store.write_text("pmcid\n" + "".join(f"PMC{p}\n" for p in sorted(scale - gene, key=int)))
false = {l[3:] for l in store.read_text().split()[1:]}

clean = [r for r in third if paper(r) not in false]
bad = [r for r in third if paper(r) in false]
print("mention rows", len(rows), "| third-party rows", len(third), "| unique third-party papers", len(papers), "| dataset-paper pairs", len({(r[1], paper(r)) for r in third}))
print("extrapolated to PubMed: rows", int(sum(1 / ratio[year(r)] for r in third)), "| unique papers", int(sum(1 / ratio[y] for y in {paper(r): year(r) for r in third}.values())))
print("false hits: papers", len(false), "rows", len(bad), dict(collections.Counter(r[0] for r in bad).most_common()))
print("false rows by deposit year", dict(sorted(collections.Counter(map(deposit, bad)).items())))
print("\ndeposit year: datasets deposited, distinct datasets mentioned by third parties, share, rows, rows without false hits")
for y in range(2001, 2010):
    s = {r[1] for r in third if deposit(r) == y}
    print(y, deposited[y], len(s), f"{len(s) / deposited[y]:.3f}", sum(deposit(r) == y for r in third), sum(deposit(r) == y for r in clean))
n = sum(len({r[1] for r in third if deposit(r) == y}) for y in range(2003, 2008)); d = sum(deposited[y] for y in range(2003, 2008))
print(f"2003 to 2007 pooled {n}/{d} = {n / d:.4f}")


def curve(y, unique):
    """Cumulative extrapolated reuse per 100 datasets deposited in year y, by years elapsed."""
    seen, by = set(), collections.Counter()
    for r in (r for r in third if deposit(r) == y):
        if unique and paper(r) in seen: continue
        seen.add(paper(r)); by[year(r) - y] += 1 / ratio[year(r)]
    return {e: round(100 * sum(v for k, v in by.items() if k <= e) / deposited[y]) for e in range(0, 2011 - y)}


print("\nper 100 datasets, deposit years 2004 to 2009")
for e in (2, 4, 5):
    ys = [y for y in range(2004, 2010) if y + e <= 2010]
    print(f"by year {e}: mentions (what the code counts) {[curve(y, False)[e] for y in ys]} | unique papers {[curve(y, True)[e] for y in ys]} | deposit years {ys}")
