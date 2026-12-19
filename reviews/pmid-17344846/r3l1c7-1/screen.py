"""Reconcile 2007 Supplementary Tables 2, 3 and 5 without reading data from other reviews."""

from pathlib import Path
import csv, sys, re, json, subprocess, math, hashlib
from collections import Counter
from xml.etree import ElementTree as ET

src, out = map(Path, sys.argv[1:3])
out.mkdir(parents=True, exist_ok=True)


def save(n, records):
    with (out / (n + ".csv")).open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, list(records[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


pages = (
    subprocess.check_output(
        ["pdftotext", "-layout", "-enc", "UTF-8", str(src / "07s1.pdf"), "-"]
    )
    .decode("utf8")
    .replace("\r", "")
    .split("\f")
)
paper = ET.parse(src / "07.xml")


def plain(q):
    return " ".join(" ".join(q.itertext()).split())


para = [plain(q) for q in paper.iter("p")]
assert any("921" in p and "620" in p and "219" in p for p in para)
assert any("119" in p and "158" in p and "66" in p for p in para)
result = {"inputs": {n: digest(src / n) for n in ["07.xml", "07s1.pdf"]}}
cases = {}
fu = []
for line in " ".join(pages[40:60]).replace("PD0119a\n", "PD0119a ").splitlines():
    z = line.split()
    if "Followup" in z:
        fu.append(z[0])
    if "Main" not in z:
        continue
    assert z[1] == "Main"
    name = z[0]
    tissue = z[2]
    if tissue == "Melanoma":
        group = "Melanoma"
    elif not name.startswith("PD"):
        group = "Other cell lines"
    elif z[-1] in ("3/5", "4/5", "5/5"):
        group = "MMR-deficient"
    elif tissue == "Lung":
        group = "Lung carcinoid" if "carcinoid" in line.lower() else "Lung carcinoma"
    else:
        group = tissue
    assert name not in cases
    cases[name] = group
assert len(cases) == 210
rows = []
for page_number, page in enumerate(pages[18:40], 19):
    for line in page.splitlines():
        z = line.split()
        if "Main" not in z and "Followup" not in z:
            continue
        screen = "Main" if "Main" in z else "Followup"
        j = z.index(screen)
        sample = z[j - 1]
        gene = z[j + 1]
        effect = "splice" if "Splice" in z else z[j + 7].lower()
        if effect == "deletion":
            effect = "in-frame"
        assert effect in [
            "missense",
            "silent",
            "nonsense",
            "splice",
            "in-frame",
            "complex",
            "frameshift",
        ], z
        nt = z[j + 5] if effect != "splice" else z[j + 5] + z[j + 6]
        single = bool(
            re.fullmatch(r"(?:c\.\d+|IVS[\d+-]+)[ACGT]>[ACGT]", nt)
        ) and effect in ["missense", "silent", "nonsense", "splice"]
        category = (
            "single"
            if single
            else "indel"
            if effect in ["frameshift", "in-frame"] or nt.startswith("del(")
            else "complex"
        )
        group = cases[sample] if screen == "Main" else "Follow-up"
        rows.append(
            dict(
                page=page_number,
                screen=screen,
                sample=sample,
                gene=gene,
                group=group,
                nt=nt,
                effect=effect,
                category=category,
            )
        )
main = [r for r in rows if r["screen"] == "Main"]
secondary = [r for r in rows if r["screen"] == "Followup"]
snv = [r for r in main if r["category"] == "single"]
ns = [r for r in snv if r["effect"] != "silent"]


def summarize(rr):
    return dict(
        n=len(rr),
        category=Counter(z["category"] for z in rr),
        single_effects=Counter(z["effect"] for z in rr if z["category"] == "single"),
        samples_with_calls=len({z["sample"] for z in rr}),
    )


result.update(
    main=summarize(main),
    followup=summarize(secondary),
    followup_list_entries=len(fu),
    followup_distinct=len(set(fu)),
    followup_overlap=sorted(set(fu) & cases.keys()),
    common_followup_unknown=sorted({r["sample"] for r in secondary} - set(fu)),
)

save("complex", [z for z in main if z["category"] == "complex"])
gene_counts = Counter(r["gene"] for r in ns)
sample_counts = Counter(r["sample"] for r in ns)
sn = Counter(r["sample"] for r in snv)
total = Counter(r["sample"] for r in main)
save(
    "sample_counts",
    [
        dict(
            sample=s,
            group=g,
            all_events=total[s],
            single=sn[s],
            silent=sn[s] - sample_counts[s],
            nonsilent=sample_counts[s],
        )
        for s, g in sorted(cases.items())
    ],
)


def chance(phi, n):
    return 1 - phi ** (-n) if phi > 1 else 0.0


rx = r"^(\S+)\s+.*?\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+|Last)\s+\((\d+|Last)\s*-\s*(\d+|Last)\)"
ranks = []
for page_number, page in enumerate(pages[142:151], 143):
    for l in page.splitlines():
        for g, x, n, p, r, lo, hi in re.findall(rx, l.strip()):
            phi = float(x)
            k = int(float(n))
            q = float(p)
            low = chance(phi - 0.0005, k)
            high = chance(phi + 0.0005, k)
            ranks.append(
                dict(
                    page=page_number,
                    gene=g,
                    printed_phi=phi,
                    nonsilent=k,
                    from_single=gene_counts[g],
                    difference=k - gene_counts[g],
                    reported=q,
                    from_rounded_phi=chance(phi, k),
                    compatible=int(q - 0.000500001 <= high and q + 0.000500001 >= low),
                    rank=r,
                    confidence_from=lo,
                    confidence_to=hi,
                )
            )
assert len(ranks) == len(set(r["gene"] for r in ranks)) == 518
assert set(gene_counts) <= {r["gene"] for r in ranks}
save("rank_checks", ranks)
result["s5"] = dict(
    n=len(ranks),
    sum_n=sum(z["nonsilent"] for z in ranks),
    differences=[z["gene"] for z in ranks if z["difference"]],
    compatible=sum(z["compatible"] for z in ranks),
    top_print_one=sum(r["reported"] == 1 for r in ranks),
    sum_printed=math.fsum(r["reported"] for r in ranks),
    sum_fixed=math.fsum(chance(r["printed_phi"], r["from_single"]) for r in ranks),
    over_half=sum(z["reported"] > 0.5 for z in ranks),
    last=sum(z["rank"] == "Last" for z in ranks),
    top10_to_last=sum(z["confidence_to"] == "Last" for z in ranks[:10]),
)

# 2007 Table 1 rows. The MMR and cell line groups take precedence over tissue of origin.
tab = next(paper.iter("table-wrap"))
data = [[plain(q) for q in tr if q.tag == "td"] for tr in tab.iter("tr")]


# Audit the printed rates and infer the denominators they require.
rates = []
for name, rate, nsamp, number in data[1:]:
    name = name.removesuffix(" *")
    rate = float(rate.split()[0])
    n = int(number.replace(",", ""))
    sel = [s for s, g in cases.items() if name == g or name == "All tissues"]
    all_events = sum(total[s] for s in sel)
    rates.append(
        dict(
            group=name,
            listed_samples=int(nsamp),
            recount_samples=len(sel),
            listed_events=n,
            recount_events=all_events,
            single=sum(sn[s] for s in sel),
            non_silent=sum(sample_counts[s] for s in sel),
            rate=rate,
            implied_mb=n / rate if rate else "",
            implied_mb_per_sample=n / (rate * len(sel)) if rate else "",
        )
    )

result["table1_matches"] = sum(
    r["listed_samples"] == r["recount_samples"]
    and r["listed_events"] == r["recount_events"]
    for r in rates
)
removed = []
for name, exclude, reported in [
    ("Breast", ["PD0119a"], 0.19),
    ("Glioma", ["PD1487a", "PD1489a"], 0.32),
]:
    z = next(r for r in rates if r["group"] == name)
    n = z["recount_samples"]
    k = z["recount_events"]
    r = z["rate"]
    fraction = (k - sum(total[i] for i in exclude)) / k
    fixed = r * fraction
    shrink = fixed * n / (n - len(exclude))
    # Lower bound on denominator fraction left if both rates are rounded to nearest hundredth.
    min_kept = (r - 0.005) * fraction / (reported + 0.005)
    removed.append(
        dict(
            group=name,
            original_n=n,
            events=k,
            events_removed=sum(total[i] for i in exclude),
            reported_after=reported,
            old_denominator=fixed,
            equal_coverage_with_removal=shrink,
            minimum_fraction_remaining=min_kept,
            max_removed_mb=k / (r - 0.005) - k * fraction / (reported + 0.005),
        )
    )
save("outliers", removed)
result["rate_checks"] = dict(
    per274=len(main) / 274,
    implied_total=len(main) / 3.93,
    implied_lower=len(main) / 3.935,
    implied_upper=len(main) / 3.925,
)


def pooled(rr, phi):
    genes = Counter(r["gene"] for r in rr)
    persons = Counter(r["sample"] for r in rr)
    return dict(
        multiplier=phi,
        nonsilent=len(rr),
        estimated_drivers=len(rr) * (1 - 1 / phi),
        genes=sum(chance(phi, v) for v in genes.values()),
        specimens=sum(chance(phi, v) for v in persons.values()),
    )


scenarios = []
for label, excluded in [
    ("All", set()),
    ("Without PD0119a", {"PD0119a"}),
    ("Without two gliomas", {"PD1487a", "PD1489a"}),
    (
        "Without five MMR-deficient cases",
        {i for i, g in cases.items() if g == "MMR-deficient"},
    ),
    (
        "Without all 39 line samples",
        {i for i, g in cases.items() if g in ["Melanoma", "Other cell lines"]},
    ),
]:
    v = [z for z in ns if z["sample"] not in excluded]
    for phi in [1.10, 1.285, 1.29, 1.295, 1.51]:
        scenarios.append(dict(scenario=label, **pooled(v, phi)))
save("fixed_rate", scenarios)
phi = 1.29
result["pooled"] = pooled(ns, phi)
result["all_gene_rounded"] = sum(chance(phi, r["nonsilent"]) for r in ranks)
result["alternative_count_drivers"] = sum(r["nonsilent"] for r in ranks) * (1 - 1 / phi)
# Same fitted phi case by case, for the separate gene-specific ranking rule.
probs = {z["gene"]: chance(z["printed_phi"], 1) for z in ranks}
result["plug_in"] = dict(
    expected_events=sum(probs[r["gene"]] for r in ns),
    specimens=sum(
        1 - math.prod(1 - probs[r["gene"]] for r in ns if r["sample"] == i)
        for i in cases
    ),
    genes=sum(chance(z["printed_phi"], z["from_single"]) for z in ranks),
)
result["breast_context_check"] = {
    group: sum(
        z["group"] == group and ("C>G" in z["nt"] or "G>C" in z["nt"]) for z in snv
    )
    for group in ["Breast", "Other cell lines"]
}
result["breast_cg"] = sum(
    (r["sample"].startswith("HCC") or r["group"] == "Breast")
    and ("C>G" in r["nt"] or "G>C" in r["nt"])
    for r in snv
)
result["source_burden"] = dict(
    PD0119a=sn["PD0119a"],
    PD_nonsilent=sample_counts["PD0119a"],
    nonsilent_two_gliomas=sum(sample_counts[s] for s in ["PD1487a", "PD1489a"]),
    nonsilent_lines=sum(
        sample_counts[k]
        for k, g in cases.items()
        if g in ["Melanoma", "Other cell lines"]
    ),
)

# Test the implied lengths against an independent source, the opportunity rows of Greenman 2006.
prior = Path(sys.argv[3])
text = subprocess.check_output(
    ["pdftotext", "-layout", "-enc", "UTF-8", str(prior), "-"]
).decode("utf8")
lines = [
    l for l in text.split("\f")[1].splitlines() if l.strip().startswith(("C:G", "A:T"))
]
assert len(lines) == 22
size = [[int(f.replace(",", "")) for f in l.split()[-12:]] for l in lines[:11]]


def length(ix):
    totals = [
        sum(size[i][j] for i in ids for j in ix)
        for ids in [[0, 1], [2, 3], [4, 5, 6, 7], [8], [9], [10]]
    ]
    assert len(set(totals[:3])) == len(set(totals[3:])) == 1
    return (totals[0] + totals[-1]) / 1e6


full = length(range(12))
kd = length([1, 4, 7, 10])
result["inputs"]["2006"] = digest(prior)
result["lengths"] = dict(
    standard=full, domain=kd, methods_mb=192 * full + 18 * kd, all_210_mb=210 * full
)
for z in rates:
    name = z["group"]
    n = z["listed_samples"]
    k = z["listed_events"]
    nd = {"Glioma": 9, "ALL": 8, "Other cell lines": 1, "All tissues": 18}.get(name, 0)
    z["assumed_domain"] = nd
    z["predicted_mb"] = nd * kd + (n - nd) * full
    z["predicted_rate"] = k / z["predicted_mb"]
    z["reproduces"] = int(round(z["predicted_rate"], 2) == z["rate"])
save("rates", rates)
result["nominal_matches"] = sum(z["reproduces"] for z in rates)
result["check_scenarios"] = dict(
    breast16=56 / (16 * full),
    breast_with_original_denominator=4 / (16 * full),
    breast15=4 / (15 * full),
    glioma9=69 / (9 * kd),
    glioma_using_7=69 / (7 * kd),
    glioma_after=1 / (7 * kd),
    lines_all_full=241 / (33 * full),
    lines_mixed=241 / (32 * full + kd),
)
# Verify which printed rates a *single* unrounded shared multiplier can support.
phi_grid = []
for i in range(1285000, 1295000):
    p = i / 1000000
    d = len(ns) * (1 - 1 / p)
    if round(d) != 158:
        continue
    g = sum(n * chance(p, k) for k, n in Counter(gene_counts.values()).items())
    s = sum(n * chance(p, k) for k, n in Counter(sample_counts.values()).items())
    if round(g) == 119 and round(s) == 66:
        phi_grid.append(p)
result["shared_rounding"] = dict(
    count=len(phi_grid),
    low=min(phi_grid, default=None),
    high=max(phi_grid, default=None),
)
assert result["table1_matches"] == 14 and result["s5"]["compatible"] == 518
assert result["s5"]["differences"] == ["MAP3K14"] and len(ns) == 702 and len(snv) == 921

(out / "summary.json").write_text(
    json.dumps(result, indent=2, sort_keys=True) + "\n", "utf8", newline="\n"
)
print(
    "Full sample",
    result["pooled"],
    "alternative",
    result["plug_in"],
    "T1",
    result["table1_matches"],
)
