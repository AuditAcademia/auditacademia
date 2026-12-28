"""Refresh the Papers directory from NCBI. Run after node build.mjs.
The build reads a committed snapshot and never makes network requests.
Keep only citation links with both ends on the site. Do not infer reliance.
"""
import datetime as dt
import json
from pathlib import Path
import re
import time
from urllib.parse import urlencode
from urllib.request import urlopen
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "src/data/paper-links.json"
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
rows = json.loads((ROOT / "dist/research.json").read_text("utf-8"))["papers"]
papers = {x.get("pmid") or x["json"].rsplit("pmid-", 1)[-1].split(".")[0]: x
          for x in rows if x.get("pmid") or "/pmid-" in x["json"]}
assert all(re.fullmatch(r"[1-9][0-9]+", p) for p in papers)
ids = sorted(papers, key=int)
entries = {p: {"cited_by": []} for p in ids}


def fetch(endpoint, **params):
    url = BASE + endpoint + ".fcgi?" + urlencode(dict(tool="AuditAcademia", **params), doseq=True)
    for attempt in range(4):
        time.sleep(0.55 + 2 * attempt)
        try:
            with urlopen(url, timeout=55) as response:
                return response.read()
        except OSError:
            if attempt == 3:
                raise


def text(node):
    return " ".join("".join(node.itertext()).split()) if node is not None else ""


for start in range(0, len(ids), 16):
    batch = ids[start:start + 16]
    xml = fetch("efetch", db="pubmed", retmode="xml", id=",".join(batch))
    seen = set()
    for article in ET.fromstring(xml).findall("PubmedArticle"):
        med = article.find("MedlineCitation")
        pmid = med.findtext("PMID")
        assert pmid in batch
        seen.add(pmid)
        a = med.find("Article")
        types = {text(n) for n in a.findall("PublicationTypeList/PublicationType")}
        abstract = text(a.find("Abstract"))
        excluded = {"Retracted Publication", "Retraction of Publication", "Published Erratum",
                    "Comment", "Editorial", "Expression of Concern", "Preprint", "Biography", "Interview"}
        entries[pmid]["explore"] = bool(abstract and not types.intersection(excluded))
        if papers[pmid]["notices"] is None:
            authors = [" ".join(filter(None, [n.findtext("LastName"), n.findtext("Initials")]))
                       or n.findtext("CollectiveName", "") for n in a.findall("AuthorList/Author")]
            authors = [x for x in authors if x]
            date = a.find("Journal/JournalIssue/PubDate")
            codes = {n.get("IdType"): text(n) for n in article.findall("PubmedData/ArticleIdList/ArticleId")}
            entries[pmid]["citation"] = dict(
                title=text(a.find("ArticleTitle")), journal=med.findtext("MedlineJournalInfo/MedlineTA")
                or a.findtext("Journal/Title", ""), year=(date.findtext("Year") or date.findtext("MedlineDate", ""))[:4],
                authors=", ".join(authors[:3]) + (", et al." if len(authors) > 3 else ""),
                pmid=pmid, doi=codes.get("doi", ""), pmcid=codes.get("pmc", ""))
    assert seen == set(batch), ("Missing citations", set(batch)-seen)
    res = json.loads(fetch("elink", db="pubmed", dbfrom="pubmed", linkname="pubmed_pubmed_citedin",
                           retmode="json", id=batch))
    done = set()
    for group in res["linksets"]:
        assert not group.get("error") and len(group["ids"]) == 1
        p = str(group["ids"][0])
        assert p in batch
        done.add(p)
        for link in group.get("linksetdbs", []):
            assert link["linkname"] == "pubmed_pubmed_citedin"
            targets = set(map(str, link["links"])).intersection(papers) - {p}
            entries[p]["cited_by"] = sorted(targets, key=int)
    assert done == seen, ("Missing links", seen - done)
    print(start + len(batch), "of", len(ids), flush=True)

result = dict(checked=dt.datetime.now(dt.timezone.utc).date().isoformat(),
              source="NCBI PubMed EFetch and ELink pubmed_pubmed_citedin", papers=entries)
OUT.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print(sum(len(x["cited_by"]) for x in entries.values()), "citation links")
