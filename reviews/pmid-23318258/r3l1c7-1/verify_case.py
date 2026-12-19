"""Check the archived stability test against all 16 possible assignments.
Usage: python -I verify_case.py logs destination
Expect original.out, fixed.out and log.out beneath logs.
"""

import csv
import itertools
import sys
from pathlib import Path

import numpy as np

folder = Path(sys.argv[1])
out = Path(sys.argv[2])
out.mkdir(exist_ok=True, parents=True)
d = np.loadtxt(Path(__file__).with_name("case.csv"), skiprows=1, delimiter=",")
assert (d[:, :3].sum(1) == 100).all()
assert (d[:, 3].reshape(-1, 2).sum(1) == 1000).all()


def summary(labels):
    parts = []
    means = []
    for k in [1, 2]:
        x = d[labels == k, :3]
        y = x.mean(0)
        parts.extend(1 - (x @ y) / np.sqrt((x * x).sum(1) * (y @ y)))
        means.append(d[labels == k, 3].mean())
    return np.mean(parts), *sorted(means)


def save(name, head, rows):
    with (out / name).open("w", encoding="utf8", newline="") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow(head.split())
        w.writerows(rows)


all_options = []
for extra in itertools.product((1, 2), repeat=4):
    lab = np.array([v for first in [1, *extra] for v in [first, 3 - first]])
    loss, lo, hi = summary(lab)
    all_options.append([round(loss, 12), "".join(map(str, lab)), lo, hi])
all_options.sort()
save("pairings.csv", "mean_distance assignment smaller larger", all_options)


def parse(name):
    p = folder / (name + ".out")
    raw = p.read_bytes()
    text = raw.decode("utf-16" if raw.startswith(b"\xff\xfe") else "utf8")
    records = {}
    for line in text.splitlines():
        if not line.startswith("seed "):
            continue
        left, right = line.split(" selected ")
        words = right.split()
        seed = int(left.split()[1])
        labels = np.array(list(map(int, words[-1])))
        assert np.all(labels.reshape(-1, 2).sum(1) == 3)
        expected = summary(labels)
        assert abs(float(words[0]) - expected[0]) < 1e-11
        assert (float(words[4]), float(words[5])) == expected[1:]
        records[seed] = [list(map(float, left.split()[2:])), words]
    assert sorted(records) == list(range(1, 11))
    return records


orig, test, log = map(parse, ["original", "fixed", "log"])
rows = []
for seed in orig:
    trial, witness = log[seed]
    a, b = orig[seed][1], test[seed][1]
    assert len(trial) == 5 and witness == a
    assert float(a[0]) == trial[-1]
    assert float(b[0]) == min(trial) == all_options[0][0]
    rows.append(
        (seed, *trial, a[0], b[0], a[2], b[2], a[4], a[5], b[4], b[5], a[-1], b[-1])
    )
save(
    "starts.csv",
    "seed try1 try2 try3 try4 try5 orig_loss fixed_loss orig_sil fixed_sil orig_small orig_large fixed_small fixed_large orig_labels fixed_labels",
    rows,
)
print("Changed seeds", [r[0] for r in rows if r[6] != r[7]])
print("Best pairing", all_options[0])
