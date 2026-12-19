"""Verify the separate archived-routine experiment on independent fits."""

import csv
import sys
from pathlib import Path

import numpy as np

inputs = Path(sys.argv[1])
logs = Path(sys.argv[2])
out = Path(sys.argv[3])
out.mkdir(exist_ok=True, parents=True)


def parse(name):
    raw = (logs / (name + ".out")).read_bytes()
    text = raw.decode("utf-16" if raw.startswith(b"\xff\xfe") else "utf8")
    records = {}
    for line in text.splitlines():
        if " seed " not in line:
            continue
        left, right = line.split(" selected ")
        words = right.split()
        tag, _, seed, *scores = left.split()
        records[tag, int(seed)] = [list(map(float, scores)), words]
    assert len(records) == 20
    return records


orig, fixed, log = map(parse, ["original", "fixed", "log"])
rows = []
for key in orig:
    tag, seed = key
    data = np.loadtxt(inputs / (tag + ".csv"), delimiter=",")
    assert data.shape == (40, 110)
    trial, witness = log[key]
    a, b = orig[key][1], fixed[key][1]
    assert len(trial) == 5 and witness == a
    assert float(a[0]) == trial[-1]
    assert float(b[0]) == min(trial)

    def check(words):
        ix = np.array(list(map(int, words[-1])))
        assert np.all(np.sort(ix.reshape(10, 4), axis=1) == np.arange(1, 5))
        dist = []
        h = []
        for k in range(1, 5):
            x = data[ix == k, :89]
            y = x.mean(0)
            dist.extend(1 - (x @ y) / np.sqrt((x * x).sum(1) * (y @ y)))
            h.append(data[ix == k, 89:].mean(0))
        assert abs(np.mean(dist) - float(words[0])) < 1e-10
        return np.sort(h / np.sum(h, axis=0), axis=0)

    tv = abs(check(a) - check(b)).sum(0) / 2
    rows.append(
        (
            tag,
            seed,
            *trial,
            a[0],
            b[0],
            a[2],
            b[2],
            round(np.median(tv), 8),
            round(tv.max(), 8),
            a[-1],
            b[-1],
        )
    )
with (out / "refit_starts.csv").open("w", encoding="utf8", newline="") as fp:
    writer = csv.writer(fp, lineterminator="\n")
    writer.writerow(
        "method seed try1 try2 try3 try4 try5 orig_dist fixed_dist orig_sil fixed_sil min_tv_median min_tv_max orig_labels fixed_labels".split()
    )
    writer.writerows(rows)
for tag in ("euclid", "kl"):
    here = [r for r in rows if r[0] == tag]
    print(
        tag,
        "changed objective",
        [r[1] for r in here if r[7] != r[8]],
        "moved shares",
        [r[1] for r in here if r[12] > 1e-7],
    )
    print(
        "median range",
        min(r[11] for r in here),
        max(r[11] for r in here),
        "maximum",
        max(here, key=lambda r: r[12])[:13],
    )
