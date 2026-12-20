"""Union by stable identifiers. Keep separate preprints and journal publications."""

import hashlib
import json
import re
from pathlib import Path

R = Path("raw")


def get(name):
    return json.loads((R / (name + ".json")).read_bytes())


D = []


def add(source, doi="", pmid="", pmc="", oa="", title="", year="", url="", id2=""):
    doi = (doi or "").lower().removeprefix("https://doi.org/").strip()
    pmid = (pmid or "").strip("/").split("/")[-1]
    pmc = (pmc or "").strip("/").split("/")[-1].removeprefix("PMC")
    pmc = "PMC" + pmc if pmc else ""
    oa = (oa or "").split("/")[-1]
    ids = {v for v in (doi, pmid, pmc, oa, id2) if v}
    assert ids, (source, title)
    matches = [r for r in D if ids.intersection(r["ids"])]
    if not matches:
        r = dict(
            doi="",
            pmid="",
            pmc="",
            oa="",
            title="",
            year="",
            ids=[],
            sources=[],
            urls=[],
        )
        D.append(r)
    else:
        r = matches[0]
        for x in matches[1:]:
            for name in ("ids", "sources", "urls"):
                r[name] += x[name]
            for k in ("doi", "pmid", "pmc", "oa", "year", "title"):
                r[k] = r[k] or x[k]
            D.remove(x)
    for k, v in dict(
        doi=doi, pmid=pmid, pmc=pmc, oa=oa, title=title, year=str(year or "")
    ).items():
        if k in ("doi", "pmid", "pmc", "oa") and v and r[k] and r[k] != v:
            print("check", k, r[k], v, source)
        if not r[k]:
            r[k] = v
    r["ids"] = sorted(ids.union(r["ids"]))
    if url and url not in r["urls"]:
        r["urls"].append(url)
    if source not in r["sources"]:
        r["sources"].append(source)


def build():
    for key, q in [
        ("ep", "E-text"),
        ("ep2", "E-text"),
        ("epi", "E-ref"),
        ("cit", "E-cite"),
        ("ref", "E-union"),
    ]:
        for r in get(key)["resultList"]["result"]:
            add(
                q,
                r.get("doi"),
                r.get("pmid"),
                r.get("pmcid"),
                title=r.get("title"),
                year=r.get("pubYear"),
                id2=r["source"] + ":" + r["id"],
            )
    for r in get("cited")["citationList"]["citation"]:
        add(
            "E-cite",
            r.get("doi"),
            r.get("pmid"),
            r.get("pmcid"),
            title=r.get("title"),
            year=r.get("pubYear"),
            id2=r["source"] + ":" + r["id"],
        )
    for k, src in [
        ("op", "O-cite"),
        ("opbc", "O-cite"),
        ("opa", "O-text"),
        ("opb", "O-text"),
    ]:
        for r in get(k)["results"]:
            x = r["ids"]
            l = r.get("best_oa_location") or {}
            add(
                src,
                r.get("doi"),
                x.get("pmid"),
                x.get("pmcid"),
                r["id"],
                r.get("title"),
                r.get("publication_year"),
                l.get("pdf_url"),
            )
    for v in get("oc"):
        x = dict(i.split(":", 1) for i in v["citing"].split() if ":" in i)
        keys = re.findall(r"(?:^| )doi:([^ ]+)", v["citing"])
        for key in keys:
            add("OC", key, year=v.get("creation", "")[:4])
        if not keys:
            add(
                "OC",
                pmid=x.get("pmid"),
                pmc=x.get("pmcid"),
                oa=x.get("openalex"),
                year=v.get("creation", "")[:4],
                id2="omid:" + x["omid"],
            )
    for r in get("seq")["citations"]:
        x = r.get("externalIds") or {}
        add(
            "S2",
            x.get("DOI"),
            x.get("PubMed"),
            x.get("PubMedCentral"),
            title=r.get("title"),
            year=r.get("year"),
            id2="s2:" + r["paperId"],
        )
    for pid in get("fpub")["linksets"][0]["linksetdbs"][0]["links"]:
        add("PubMed", pmid=pid)
    for p in get("pmcd")["esearchresult"]["idlist"]:
        add("PMC", pmc=p)
    if (R / "enrich.json").exists():
        for row in get("enrich"):
            add("metadata", **row)
    for r in D:
        r["id"] = (
            r["pmc"]
            or r["oa"]
            or "r" + hashlib.sha256((r["doi"] or r["ids"][0]).encode()).hexdigest()[:11]
        )
        r["sources"] = sorted(set(r["sources"]) - {"metadata", "E-union"})
    D.sort(key=lambda x: x["id"])
    assert len(set(r["id"] for r in D)) == len(D)
    print(
        len(D),
        *(sum(bool(r[k]) for r in D) for k in ["title", "pmc", "pmid", "doi", "urls"]),
    )
    Path("index.json").write_text(json.dumps(D, indent=1, ensure_ascii=False), "utf8")


if __name__ == "__main__":
    build()
