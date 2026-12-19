"""Read published PDFs, assign the 11 context strata, and link the later breast screen."""

import sys, subprocess, csv, json, re, hashlib
from pathlib import Path
from collections import Counter
import numpy as np
import pymupdf as fitz

paper, source, out = map(Path, sys.argv[1:4])
out.mkdir(parents=True, exist_ok=True)


def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def text(f):
    return (
        subprocess.check_output(["pdftotext", "-enc", "UTF-8", "-layout", str(f), "-"])
        .decode("utf8")
        .replace("\r", "")
    )


def save(file, rows):
    with (out / file).open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


types = [
    "C>G",
    "C>G TpC",
    "C>A",
    "C>A TpC",
    "C>T",
    "C>T TpC",
    "C>T CpG",
    "C>T TpC CpG",
    "A>T",
    "A>C",
    "A>G",
]
effects = ["silent", "missense", "stop", "splice"]
subject = "PD0119a"
names = ["05s1", "05s3", "05s4", "05s5", "07s1"]
paths = {n: source / (n + ".pdf") for n in names}
report = {"inputs": {n: digest(f) for n, f in paths.items()} | {"2006": digest(paper)}}
t = {n: text(f) for n, f in paths.items()}
table = [
    l
    for l in text(paper).split("\f")[1].splitlines()
    if l.strip().startswith(("C:G", "A:T"))
]
assert len(table) == 22
for line, label in zip(table, types * 2):
    row = line.split()
    assert row[0][0] + ">" + row[2][0] == label[:3]
    assert all((s in line) == (s in label) for s in ["TpC", "CpG"])
arr = np.array(
    [[int(x.replace(",", "")) for x in line.split()[-12:]] for line in table]
).reshape(2, 11, 4, 3)
base, cnt = arr.sum(3)
save(
    "table1.csv",
    [
        dict(
            stratum=k,
            context=types[k],
            consequence=effects[j],
            pre_sites=arr[0, k, j, 0],
            kinase_sites=arr[0, k, j, 1],
            post_sites=arr[0, k, j, 2],
            opportunities=base[k, j],
            pre_n=arr[1, k, j, 0],
            kinase_n=arr[1, k, j, 1],
            post_n=arr[1, k, j, 2],
            observed=cnt[k, j],
        )
        for k in range(11)
        for j in range(4)
    ],
)
sample = {
    l.split()[0]: ("tissue" if "Fresh/frozen" in l else "line")
    for l in t["05s3"].split("Secondary Screen")[0].splitlines()
    if "Fresh/frozen" in l or "Cell line" in l
}
assert Counter(sample.values()) == {"tissue": 16, "line": 9}
original = [
    l.split() for l in t["05s1"].split("2. Mutations")[0].splitlines() if "stCE" in l
]
aliases = {"HSA250839": "STK32B", "KIAA1811": "BRSK1"}


def normalize(g):
    return aliases.get(g, g)


keys = [(normalize(l[0]), l[3]) for l in original]
c4 = [tuple(l.split()) for l in t["05s4"].splitlines() if len(l.split()) == 2]
c5 = [l.split() for l in t["05s5"].splitlines() if len(l.split()) == 3]
assert len(set(keys)) == len(keys) == 91 and sorted(c4) == sorted(keys) == sorted(
    tuple(x[:2]) for x in c5
)
# Locate the colored base from the PDF spans. Check each context against a second text reader.
contexts = {}
reds = []
with fitz.open(paths["05s5"]) as doc:
    for page in doc:
        spans = [
            q
            for b in page.get_text("dict")["blocks"]
            if "lines" in b
            for line in b["lines"]
            for q in line["spans"]
            if q["text"].strip()
        ]
        for i, q in enumerate(spans):
            if (q["color"] & 0xFFFFFF) != 15083014:
                continue
            row = c5[len(reds)]
            left, mark, right = [
                "".join(s["text"].strip().lower().split()) for s in spans[i - 1 : i + 2]
            ]
            assert left + mark + right == row[2], row[0]
            reds.append(mark)
            contexts[tuple(row[:2])] = (left[-1] + mark + right[0]).upper()
assert len(reds) == 91
comp = str.maketrans("ACGT", "TGCA")


def parse_stratum(nt, context):
    ref, alt = re.findall("[ACGT]", nt)
    if ref in "AG":
        ref = ref.translate(comp)
        alt = alt.translate(comp)
    assert ref == context[1], (nt, context)
    if ref == "T":
        return types.index("A>" + alt.translate(comp))
    label = "C>" + alt
    if context[0] == "T":
        label += " TpC"
    if alt == "T" and context[-1] == "G":
        label += " CpG"
    return types.index(label)


events = []
for i, ((g, sts, s, nt, aa, e, z), key) in enumerate(zip(original, keys), 1):
    assert s in sample
    if "del" in nt:
        continue
    effect = (
        "splice"
        if aa == "splice"
        else "stop"
        if aa.endswith("*")
        else "silent"
        if e == "syn"
        else "missense"
    )
    context = contexts[key]
    k = parse_stratum(nt, context)
    events.append(
        dict(
            record=i,
            sample=s,
            source=sample[s],
            gene=key[0],
            change=nt,
            aa=aa,
            effect=effect,
            context=context,
            stratum=k,
            type=types[k],
        )
    )
save("substitutions.csv", events)
specimens = []
for s, group in sample.items():
    v = [e for e in events if e["sample"] == s]
    specimens.append(
        dict(
            sample=s,
            source=group,
            **{e: sum(x["effect"] == e for x in v) for e in effects},
            total=len(v),
        )
    )
save("specimens.csv", specimens)
rebuild = np.zeros_like(cnt)
for e in events:
    rebuild[e["stratum"], effects.index(e["effect"])] += 1
diff = [
    dict(
        stratum=k,
        type=types[k],
        effect=effects[j],
        greenman=cnt[k, j],
        traced=rebuild[k, j],
    )
    for k, j in zip(*np.where(rebuild != cnt))
]
save("discrepancies.csv", diff)
report.update(
    records=len(keys),
    deletions=len(keys) - len(events),
    substitutions=len(events),
    genes=len(set(r["gene"] for r in events)),
    tissue_zero=sum(not s["total"] and s["source"] == "tissue" for s in specimens),
    total_by_consequence=cnt.sum(0).tolist(),
    reconstructed=rebuild.sum(0).tolist(),
)

# S2 resolves both alternate symbols. Keep the secondary screen out of the 25.
import xlrd

book = source / "05s2.xls"
report["inputs"]["05s2"] = digest(book)
s = xlrd.open_workbook(book).sheet_by_index(0)
primary = [s.cell_value(i, 0).strip() for i in range(4, 525)]
for first, other in aliases.items():
    assert any(
        {first, other} == {s.cell_value(i, 0).strip(), s.cell_value(i, 2).strip()}
        for i in range(4, 525)
    )
targets = {normalize(s.cell_value(i, 0).strip()) for i in range(531, 595)}
assert targets == {normalize(z[0]) for z in original if z[5] != "syn"}
secondary = [
    l.split() for l in t["05s1"].split("2. Mutations")[1].splitlines() if "stCE" in l
]
secondary_ids = [
    l.split()[0]
    for l in t["05s3"].split("Secondary Screen")[1].splitlines()
    if "Breast" in l
]
report.update(
    primary_rows=len(primary),
    primary_symbols=len(set(primary)),
    duplicated_symbols=[k for k, v in Counter(primary).items() if v > 1],
    all_genes=len(set(g for g, x in keys)),
    followup_genes=len(targets),
    secondary_specimens=len(set(secondary_ids)),
    followup_calls=len(secondary),
    followup_changes=[z[0] + " " + z[3] for z in secondary],
)
assert set(secondary_ids).isdisjoint(sample) and all(
    z[2] in secondary_ids and z[0] in targets for z in secondary
)
# Reuse means matching labels. No inference about passage or independent sequencing.
later = []
pages = t["07s1"].split("\f")
for p, page in enumerate(pages, 1):
    for line in page.splitlines():
        z = line.split()
        if not z or z[0] != "Breast" or "Main" not in z:
            continue
        j = z.index("Main")
        e = "splice" if "Splice" in z else z[j + 7].lower().replace("nonsense", "stop")
        if e not in effects:
            continue
        later.append(
            dict(
                page=p,
                gene=z[j + 1],
                sample=z[j - 1],
                effect=e,
                cdna=z[j + 5] if e != "splice" else z[j + 5] + z[j + 6],
                protein=z[j + 6] if e != "splice" else "splice",
            )
        )
cancer = {}
for m in re.finditer(r"(\S+)\s+Main\s+Breast\b", " ".join(pages[40:60])):
    cancer[m[1]] = 1
assert set(cancer) == set(sample) - {"HCC2157"}, set(cancer) ^ set(sample)
key = lambda r: (r["sample"], r["gene"], r["effect"])
old = Counter(map(key, events))
new = Counter(map(key, later))


def check_cdna(a, b):
    c = a["change"]
    if a["effect"] == "splice":
        return c[-5:] == b["cdna"][-5:]
    return "c." + c[1:-1] + c[0] + ">" + c[-1] == b["cdna"]


combined = []
for a in events:
    v = [b for b in later if key(b) == key(a)]
    if not v:
        b = {k: "" for k in ["page", "protein", "cdna"]}
    else:
        b = max(v, key=lambda x: (check_cdna(a, x), x["protein"] == "p." + a["aa"]))
    combined.append(
        dict(
            sample=a["sample"],
            gene=a["gene"],
            effect=a["effect"],
            source_2005=a["record"],
            change_2005=a["change"],
            protein_2005=a["aa"],
            page_2007=b["page"],
            change_2007=b["cdna"],
            protein_2007=b["protein"],
            matched=int(bool(v)),
            same_allele_label=int(check_cdna(a, b)),
        )
    )
save("links.csv", combined)
extras = [b for b in later if key(b) not in old]
save("later_only.csv", extras)
assert sum(x["matched"] for x in combined) == sum((old & new).values())
report.update(
    main_breast_2007=len(cancer),
    new_by_effect=Counter(r["effect"] for r in later),
    union_notation_matched=sum((old & new).values()),
    stop_splice_matched=sum(
        x["matched"] for x in combined if x["effect"] in ["stop", "splice"]
    ),
    stop_splice_label_checks=sum(
        x["same_allele_label"] for x in combined if x["effect"] in ["stop", "splice"]
    ),
    pd_matched=sum(x["matched"] for x in combined if x["sample"] == subject),
)
# Count TpC and the more specific TCW motif on the pyrimidine strand.
contexts_summary = []
for g in ["PD0119a", "other_tissue", "lines", "pooled"]:
    sub = [
        e
        for e in events
        if g == "pooled"
        or g
        == (
            "PD0119a"
            if e["sample"] == subject
            else "other_tissue"
            if e["source"] == "tissue"
            else "lines"
        )
    ]
    contexts_summary.append(
        dict(
            group=g,
            total=len(sub),
            cg=sum(e["stratum"] in (0, 1) for e in sub),
            cg_TpC=sum(e["stratum"] == 1 for e in sub),
            c_to_g_or_t_at_TpC=sum(e["stratum"] in (1, 5, 7) for e in sub),
            c_to_g_or_t_at_TCW=sum(
                e["stratum"] in (1, 5) and e["context"][-1] in "AT" for e in sub
            ),
            stops_or_splice_TpC=sum(
                e["effect"] in ["stop", "splice"] and e["context"][:2] == "TC"
                for e in sub
            ),
        )
    )
save("contexts.csv", contexts_summary)
(out / "extraction.json").write_text(
    json.dumps(report, indent=2, sort_keys=True) + "\n", "utf8", newline="\n"
)
print(
    report["stop_splice_matched"],
    "stop or splice records linked by specimen, gene and class.",
)
