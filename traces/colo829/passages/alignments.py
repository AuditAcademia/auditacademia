"""Fetch only the open alignment blocks covering these 13 published human sites."""

import csv
import gzip
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
BROAD = "https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"


def parts(url, regions):
    def chunk(interval):
        a, b = interval
        with requests.get(
            url, headers={"Range": f"bytes={a}-{b - 1}"}, timeout=90, stream=True
        ) as r:
            if r.status_code != 206 or not r.headers["Content-Range"].startswith(
                f"bytes {a}-{b - 1}/"
            ):
                raise ValueError(f"Unexpected response for byte range {a} to {b - 1}")
            buf = r.content
            assert len(buf) == b - a
            return buf

    with ThreadPoolExecutor(4) as pool:
        return b"".join(pool.map(chunk, regions))


def alignment(acc, v, positions):
    r = requests.get(v["url"] + ".crai", timeout=60)
    r.raise_for_status()
    assert hashlib.md5(r.content).hexdigest() == v["index_md5"]
    entries = [list(map(int, row.split())) for row in gzip.decompress(r.content).splitlines()]
    # CRAI start and input positions are one-based. Span counts reference bases.
    offsets = sorted({e[3] for e in entries})
    take = {a for c, s, n, a, _, _ in entries if c == 0 and any(s <= p < s + n for p in positions)}
    assert take and offsets[-1] not in take
    # Preserve the header, every overlapping container in file order, and CRAM 3 EOF.
    blocks = [(0, offsets[0])] + [(a, b) for a, b in zip(offsets, offsets[1:]) if a in take]
    blocks.append((v["size"] - 38, v["size"]))
    raw = parts(v["url"], blocks)
    assert hashlib.sha256(raw).hexdigest() == v["subset_sha256"], acc
    Path(acc + ".cram").write_bytes(raw)


def run():
    with open("sites.csv", encoding="utf8") as src:
        positions = [int(v["hg38"]) for v in csv.DictReader(src)]
    assert len(set(positions)) == len(positions) == 13
    for acc, v in json.loads((HERE / "selected.json").read_text()).items():
        alignment(acc, v, positions)
    # Use the chromosome digest in the CRAM headers rather than a different FASTA release.
    r = requests.get(BROAD + ".fai", timeout=45)
    r.raise_for_status()
    end = int(r.text.splitlines()[1].split()[2])
    raw = parts(BROAD, [(a, min(end, a + 16000000)) for a in range(0, end, 16000000)])
    seq = raw.split(b">")[1]
    bases = b"".join(seq.splitlines()[1:]).upper()
    assert hashlib.md5(bases).hexdigest() == "6aef897c3d6ff0c78aff06ac189178dd"
    Path("chr1.fa").write_bytes(b">" + seq)


if __name__ == "__main__":
    run()
