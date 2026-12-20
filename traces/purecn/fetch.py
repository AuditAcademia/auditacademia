"""Public inputs. Select a calculation or an optional text search. Never run the downloads."""

import hashlib
import json
import shutil
import sys
from pathlib import Path
from urllib.request import Request, urlopen

base = Path(__file__).resolve().parent
root = Path("raw")
root.mkdir(exist_ok=True)


def load(name):
    return json.loads((base / name).read_bytes())


def retrieve(url, dest, digest=None, limit=60000000):
    if not url.startswith("https://"):
        raise ValueError("https required")
    temp = dest.with_suffix(dest.suffix + ".partial")
    h = hashlib.sha256()
    with (
        urlopen(
            Request(
                url,
                headers={"User-Agent": "AuditAcademia/1 (https://auditacademia.org)"},
            ),
            timeout=100,
        ) as r,
        temp.open("wb") as out,
    ):
        while data := r.read(1048576):
            if out.tell() + len(data) > limit:
                raise ValueError("input exceeds size limit")
            out.write(data)
            h.update(data)
    if digest and h.hexdigest() != digest:
        raise ValueError("different bytes")
    temp.replace(dest)
    print(dest)


if __name__ == "__main__":
    jobs = sys.argv[1:]
    groups = {
        "pitt": ["pitt4.xlsx", "pitt5.xlsx"],
        "plasma": ["ra.pdf", "ra3.xlsx"],
        "tcga": ["mc3.gz", "pcas.json"],
    }
    if not jobs or not set(jobs) <= set(groups) | {"search", "articles"}:
        sys.exit(
            "Select pitt, plasma, tcga, search or articles. The TCGA download is 754 MB."
        )
    inputs = load("inputs.json")
    for group in jobs:
        for filename in groups.get(group, []):
            item = inputs[filename]
            retrieve(item["url"], root / filename, item["sha256"], item["bytes"])
    if "search" in jobs:
        for key, url in load("queries.json").items():
            retrieve(url, root / key)
        shutil.copyfile(base / "metadata.json", root / "enrich.json")
    if "articles" in jobs:
        dest = Path("texts")
        dest.mkdir(exist_ok=True)
        for row in load("records.json"):
            if "text_url" not in row:
                continue
            name = row["id"] + "." + row["format"]
            try:
                retrieve(row["text_url"], dest / name, row["sha256"])
            except Exception as ex:
                print(name, "unavailable or changed", str(ex)[:85])
