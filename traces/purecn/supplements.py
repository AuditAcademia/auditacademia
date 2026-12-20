"""Search public supplements for software use. Data and snippets stay local."""

import collections
import concurrent.futures
import hashlib
import json
import re
import zipfile
from io import BytesIO
from pathlib import Path
from urllib.parse import quote

import fitz
import requests

cache = Path("extra")
cache.mkdir(exist_ok=True)
rx = re.compile(
    r"pure[\s-]?cn|runAbsoluteCN|filterVcf\b|plotAbs\b|calculatePowerDetect|PowerDetectSomatic|MinSupportingReadsForPower|power (?:calculations?|to detect)|detection power|powered to detect|cross[- ]contamina|minimum (?:VAF|CCF|powered fraction)",
    re.I,
)


def textparts(data, ext):
    if ext == ".pdf":
        with fitz.open(stream=data, filetype="pdf") as d:
            for i, p in enumerate(d):
                yield str(i + 1), p.get_text()
    elif ext in [".zip", ".xlsx", ".docx", ".pptx"]:
        with zipfile.ZipFile(BytesIO(data)) as z:
            total = 0
            for m in z.infolist():
                if m.file_size > 15000000 or total > 55000000:
                    continue
                ext2 = Path(m.filename).suffix.lower()
                if ext2 in (
                    ".r",
                    ".rmd",
                    ".md",
                    ".txt",
                    ".py",
                    ".sh",
                    ".html",
                    ".ipynb",
                    ".wdl",
                    ".nf",
                    ".csv",
                    ".tsv",
                    ".pdf",
                    ".docx",
                    ".xlsx",
                ) or re.search(
                    r"word/document|/sharedStrings|slide\d+.xml|xl/workbook.xml|worksheets/sheet\d+.xml",
                    m.filename,
                ):
                    total += m.file_size
                    raw = z.read(m)
                    if ext2 == ".xml":
                        v = re.sub("<[^>]+>", " ", raw.decode("utf8", errors="replace"))
                        if rx.search(v):
                            yield m.filename, v
                    else:
                        for idx, text in textparts(raw, ext2):
                            yield m.filename + " " + idx, text
    else:
        yield "text", data.decode("utf8", errors="replace")


def parse(p):
    hits = []
    for idx, t in textparts(p.read_bytes(), p.suffix.lower()):
        t = " ".join(t.replace("ﬁ", "fi").replace("ﬀ", "ff").split())
        for m in rx.finditer(t):
            hits.append([idx, m.group(), t[max(m.start() - 125, 0) : m.end() + 165]])
    return hits


def fetch(pair):
    k, href = pair
    ext = Path(href).suffix.lower()
    key = k + "-" + hashlib.sha256(href.encode()).hexdigest()[:10]
    dest = cache / (key + ext)
    result = cache / (key + ".json")
    if result.exists():
        return "cached"
    url = "https://pmc-oa-opendata.s3.amazonaws.com/" + k + ".1/" + quote(href)
    log = dict(id=k, file=href, url=url)
    try:
        if not dest.exists():
            with requests.get(url, stream=True, timeout=14) as r:
                r.raise_for_status()
                if int(r.headers.get("Content-Length", "0")) > 18000000:
                    raise ValueError("large")
                data = bytearray()
                for piece in r.iter_content(100000):
                    data += piece
                    if len(data) > 18000000:
                        raise ValueError("large")
                dest.write_bytes(data)
        log["sha256"] = hashlib.sha256(dest.read_bytes()).hexdigest()
        log["hits"] = parse(dest)
        log["status"] = "match" if log["hits"] else "no_match"
    except Exception as e:
        log["status"] = "large" if str(e) == "large" else type(e).__name__
    result.write_text(json.dumps(log, ensure_ascii=False), "utf8")
    return log["status"]


if __name__ == "__main__":
    import csv

    with open("supplements.csv", encoding="utf8") as stream:
        jobs = [(r["record"], r["file"]) for r in csv.DictReader(stream)]
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        print(collections.Counter(pool.map(fetch, jobs)))
