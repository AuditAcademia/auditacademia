"""Read small public project archives named in the literature. Inspect files as text only."""

import collections
import concurrent.futures
import csv
import hashlib
import json
import re
import tarfile
from io import BytesIO
from pathlib import Path

import requests

with open("projects.csv", encoding="utf8") as stream:
    projects = list(csv.DictReader(stream))
paths = {row["project"]: row["records"].split() for row in projects}
refs = {row["project"]: row["revision"] or "HEAD" for row in projects}
rx = re.compile(
    r"pure[\s-]?cn|runAbsoluteCN|filterVcf\b|plotAbs\b|calculatePowerDetect|PowerDetectSomatic|MinSupportingReadsForPower|minimum powered|contamination\.range|min\.supporting\.reads",
    re.I,
)
cache = Path("github")
cache.mkdir(exist_ok=True)


def scan(data):
    with tarfile.open(mode="r:gz", fileobj=BytesIO(data)) as tar:
        hits = []
        total = files = 0
        for m in tar:
            if total > 65000000 or len(hits) > 500:
                break
            if (
                not m.isfile()
                or m.size > 2600000
                or Path(m.name).suffix.lower()
                not in [
                    ".r",
                    ".rnw",
                    ".rmd",
                    ".jl",
                    ".py",
                    ".sh",
                    ".wdl",
                    ".cwl",
                    ".md",
                    ".txt",
                    ".nf",
                    ".ipynb",
                    ".yaml",
                    ".yml",
                    ".smk",
                    ".bash",
                    ".pl",
                    ".config",
                    ".json",
                    ".qmd",
                ]
            ):
                continue
            files += 1
            total += m.size
            text = tar.extractfile(m).read().decode("utf8", errors="replace")
            for n, l in enumerate(text.splitlines(), 1):
                p = rx.search(l)
                if p:
                    hits.append(
                        [
                            m.name.split("/", 1)[-1],
                            n,
                            l[max(0, p.start() - 50) : p.end() + 80],
                        ]
                    )
        return tar.pax_headers.get("comment", ""), files, hits


def work(pr):
    f = cache / (pr.replace("/", "_") + ".json")
    if f.exists():
        return "cached"
    url = "https://codeload.github.com/" + pr + "/tar.gz/" + refs[pr]
    r = dict(repo=pr, ids=sorted(paths[pr]), url=url)
    try:
        with requests.get(url, stream=True, timeout=15) as resp:
            resp.raise_for_status()
            data = bytearray()
            for block in resp.iter_content(200000):
                data += block
                if len(data) > 15000000:
                    raise ValueError("limit")
        r["digest"] = hashlib.sha256(data).hexdigest()
        r["commit"], r["files"], r["hits"] = scan(data)
        r["status"] = "matches" if r["hits"] else "no_hits"
    except Exception as e:
        r["status"] = "large" if str(e) == "limit" else type(e).__name__
    f.write_text(json.dumps(r), "utf8")
    return r["status"]


if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        print(collections.Counter(pool.map(work, paths)))
