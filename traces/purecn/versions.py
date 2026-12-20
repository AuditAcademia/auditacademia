"""Static release census. No package code is run by this script."""

import csv
import re
import subprocess
import sys


def git(*args):
    return subprocess.check_output(["git", "-C", sys.argv[1], *args]).decode("utf-8")


header = [
    "snapshot",
    "purecn",
    "commit",
    "date",
    "k_added_twice",
    "point_mass_null",
    "call_sites",
]
with open("versions.csv", "w", newline="", encoding="utf8") as file:
    w = csv.writer(file)
    w.writerow(header)
    refs = (
        ["29aaf4e", "87eda07"]
        + ["origin/RELEASE_3_" + str(i) for i in range(5, 25)]
        + ["origin/devel"]
    )
    if len(sys.argv) > 2:
        with open(sys.argv[2]) as src:
            pairs = [(r["snapshot"], r["commit"]) for r in csv.DictReader(src)]
    else:
        pairs = list(zip(refs, refs))
    for alias, ref in pairs:
        commit, date = git("log", "-1", "--format=%H %cs", ref).strip().split()
        version = re.search(
            r"^Version:\s*(\S+)", git("show", commit + ":DESCRIPTION"), re.M
        )[1]
        code = git("show", commit + ":R/powerDetectSomatic.R")
        compact = re.sub(r"\s+", "", re.sub(r"#.*", "", code))
        doubled = "1-sum(dbinom(0:(k-1)" in compact and ".d(k)*dbinom(k," in compact
        point = "dbinom(m,size=coverage,prob=error/3)" in compact
        calls = []
        for fname in ("filterVcf", "plotAbs", "runAbsoluteCN"):
            path = "R/" + fname + ".R"
            if not git("ls-tree", commit, path):
                continue
            for i, l in enumerate(git("show", commit + ":" + path).splitlines(), 1):
                if re.search(
                    r"calculatePowerDetectSomatic\(|\.calcMinSupportingReadsForPower\(",
                    l.split("#")[0],
                ):
                    calls.append(fname + ":" + str(i))
        w.writerow([alias, version, commit, date, doubled, point, " ".join(calls)])
