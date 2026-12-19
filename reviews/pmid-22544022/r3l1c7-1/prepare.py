"""Prepare bounded local test inputs. This script reads text and never runs R."""

import difflib
import hashlib
import shutil
import sys
import tarfile
from pathlib import Path

archive, control, probe = map(Path, sys.argv[1:])
base = Path(__file__).resolve().parent


def check(data, digest):
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("source does not match review")


check(
    archive.read_bytes(),
    "21d60ca8f3757bc596970d62c04fdd4c4b3d295efc63d461b88bc00eb1e0f4af",
)
check(
    control.read_bytes(),
    "ee3ec4b7a72d5aacace5bba56ce9c66aba1ee8246d8bfdd2fabc354ae0045606",
)
with tarfile.open(archive) as z:
    data = z.extractfile("PureCN/R/powerDetectSomatic.R").read()
check(data, "c8a3adca94d0d497fda32d05360b372a2256d497848e3e0c7819deec9c3c26f9")
probe.mkdir(parents=True, exist_ok=False)
orig = data.decode("utf8")
raw = control.read_text("utf8")
reference = raw[raw.index("# Carter et al 2012") : raw.index("# new version")]
assert reference.count("function(") == 1 and reference.count("orig_PowerCalc") == 1
(probe / "reference.R").write_text(reference, encoding="utf8", newline="\n")
x = "dbinom(m, size = coverage, prob = error / 3)"
y = "pbinom(m - 1, size = coverage, prob = error / 3, lower.tail = FALSE)"
a = ".d(k) * dbinom(k, size"
b = ".d(k) * dbinom(k - 1, size"
assert orig.count(x) == 2 and orig.count(a) == 1
for version in ["original", "tail", "boundary", "fixed"]:
    text = orig
    if version in ["tail", "fixed"]:
        text = text.replace(x, y)
    if version in ["boundary", "fixed"]:
        text = text.replace(a, b)
    (probe / (version + ".R")).write_bytes(text.encode("utf8"))
assert (probe / "original.R").read_bytes() == data
changes = difflib.unified_diff(
    orig.splitlines(keepends=True),
    text.splitlines(keepends=True),
    fromfile="a/R/powerDetectSomatic.R",
    tofile="b/R/powerDetectSomatic.R",
    n=0,
)
(probe.parent / (probe.name + ".diff")).write_text(
    "".join(changes), encoding="utf8", newline="\n"
)
for name in ["compare.R", "case.csv"]:
    shutil.copyfile(base / name, probe / name)
