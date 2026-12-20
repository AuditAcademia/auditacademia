"""Collect context from article bodies locally. Do not redistribute article text."""

import json
import re
import unicodedata
from pathlib import Path

import fitz
from bs4 import BeautifulSoup


def clean(t):
    return re.sub(r"\s+", " ", unicodedata.normalize("NFKC", t)).strip()


def readfile(p):
    if p.suffix == ".pdf":
        with fitz.open(p) as d:
            t = " ".join(q.get_text() for q in d)
            links = [l["uri"] for q in d for l in q.get_links() if "uri" in l]
            t = re.sub(r"(?<=\w)-\n(?=[a-z])", "", t)
            t = re.split(r"\n(?:REFERENCES|References|Literature cited)\s*\n", t)[0]
            return clean(t), links
    soup = BeautifulSoup(p.read_bytes(), "xml" if p.suffix == ".xml" else "lxml")
    links = [
        k.get("xlink:href") or k.get("href") or ""
        for k in soup.find_all(["ext-link", "a"])
    ]
    h = (soup.find("body") if p.suffix == ".xml" else soup.find("article")) or soup
    for m in h.select(
        "ref-list, #references, .ref-list, script, nav, style, .references, .ref, footer, .bibliography"
    ):
        m.decompose()
    return clean(h.get_text(" ", strip=True)), links


def scan(t):
    kv = {}
    for name, rx in [
        (
            "term",
            r"\bpure[\s-]?cn\b|runAbsoluteCN|filterVcf|plotAbs\b|calculatePowerDetectSomatic|powerDetectSomatic|PureCN\W*R\b",
        ),
        (
            "direct",
            r"calculatePowerDetectSomatic|calcMinSupportingReadsForPower|powerDetectSomatic|Minimum powered|powerdetectcont",
        ),
        (
            "power",
            r"\bpower(?:ed)?\b|detection (?:sensitiv|probability)|sensitivity (?:for|to) detect|detection threshold|detectable (?:mutat|fraction|cancer cell|allele)|minimum (?:variant|cell fraction|VAF|CCF|cancer cell|detectable)|powercalc",
        ),
        (
            "filter",
            r"runAbsoluteCN|filterVcf\b|plotAbs\b|min\.supporting\.reads|cross[\s-]*contamination|contamination\.range|contaminated|minimum supporting reads|VcfR\b",
        ),
    ]:
        kv[name] = [m.start() for m in re.finditer(rx, t, re.I)]
    return kv


D = json.loads(Path("records.json").read_text("utf8"))
out = {}
for r in D:
    n = r["id"]
    paths = [
        p for p in Path("texts").glob(n + ".*") if p.suffix in [".pdf", ".xml", ".html"]
    ]
    if not paths:
        continue
    try:
        t, links = readfile(paths[0])
        kv = scan(t)
        urls = sorted(
            set(
                l.rstrip(".,;/")
                for l in links + re.findall(r"https?://[^\s<>()]+", t)
                if re.search(
                    "github.com|zenodo.org|figshare|gitlab.com|codeocean", l, re.I
                )
            )
        )
        out[n] = dict(text=t, urls=urls, **kv)
    except Exception as e:
        print(n, str(e)[:60])
Path("context.json").write_text(json.dumps(out, ensure_ascii=False), "utf8")
print(
    len(out),
    {
        k: sum(bool(x[k]) for x in out.values())
        for k in ["term", "direct", "power", "filter", "urls"]
    },
)
