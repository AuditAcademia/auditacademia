"""Headline regression rebuilt from the raw deposit, sharing no code with the authors' scripts.

Usage: python independent.py <folder with PLoSONE2011_rawdata.txt and scopus_all.csv>
Needs numpy only. Reads no output of the authors' code.
"""
import csv, math, sys
import numpy as np

csv.field_size_limit(10**9)
D = sys.argv[1]


def f(s):
    try: return float(s)
    except (TypeError, ValueError): return math.nan


cites = {}
with open(f"{D}/scopus_all.csv", encoding="utf-8", errors="replace", newline="") as h:
    for r in csv.DictReader(h):
        cites.setdefault(r["PubMed ID"], []).append(f(r["Cited by"]))
text = open(f"{D}/PLoSONE2011_rawdata.txt", encoding="latin-1", newline="").read().replace("\r\n", "\n").replace("\r", "\n")
rows = []
for r in csv.DictReader(text.splitlines(), delimiter="\t"):
    if 2001 <= f(r["pubmed_year_published"]) <= 2009:
        for c in cites.get(r["pmid"], []):           # the authors' merge also keeps repeated Scopus rows
            rows.append((r, 0.0 if math.isnan(c) else c))
R = [r for r, _ in rows]
y = np.log1p(np.array([c for _, c in rows]))
col = lambda k: np.array([f(r[k]) for r in R])
sq = lambda a: np.sqrt(1 + a)
x = col("in_ae_or_geo")
print("rows", len(R), "with data", int(x.sum()))


def author(pre, strict):
    pubs = sq(col(pre + "_num_prev_pubs")); cited = sq(col(pre + "_num_prev_pmc_cites"))
    ago = 2010 - col(pre + "_year_first_pub"); ago = np.where(np.isnan(ago), 0, ago); ago = sq(ago)
    t = np.nanquantile(pubs, .98)
    with np.errstate(invalid="ignore"): drop = pubs >= t if strict else pubs > t
    for a in (pubs, cited, ago): a[drop] = math.nan
    return [pubs, cited, ago]


indexed = np.array([r["pubmed_medline_status"] == "indexed for MEDLINE" for r in R])
mesh = lambda k: np.where(indexed, col(k), math.nan)
country = lambda c: np.array([float(r["country_clean"] == c) for r in R])
smooth = [sq(col("journal_impact_factor")), col("pubmed_date_in_pubmed"), sq(col("journal_num_articles_2008")), col("journal_cited_halflife"),
          sq(col("pubmed_number_authors")), *author("first_author", False), *author("last_author", True), col("institution_norm_citation_score")]
flags = [col("pubmed_is_open_access"), country("USA"), country("China"), country("Korea"), col("pubmed_is_cancer"), mesh("pubmed_is_animals"),
         mesh("pubmed_is_plants"), col("pubmed_is_core_clinical_journal")]
journal = np.array([r["pubmed_journal"] for r in R])


def spline(v):
    """Natural cubic spline, 3 knots at the 10th, 50th and 90th percentiles of all non-missing values."""
    a, b, c = np.nanquantile(v, [.1, .5, .9]); p = lambda u: np.clip(u, 0, None) ** 3
    return [v, (p(v - a) - p(v - b) * (c - a) / (c - b) + p(v - c) * (b - a) / (c - b)) / (c - a) ** 2]


def fit(name, smooth, flags, coding):
    X = np.column_stack([s for v in smooth for s in spline(v)] + flags)
    ok = ~np.isnan(X).any(1)
    X, yy, xx, jj = X[ok], y[ok], coding(x[ok]), journal[ok]
    X = (X - X.mean(0)) / np.where(X.std(0) > 0, X.std(0), 1)
    _, g = np.unique(jj, return_inverse=True); n = np.bincount(g)
    within = lambda a: a - (np.stack([np.bincount(g, a[:, k]) for k in range(a.shape[1])], 1) / n[:, None])[g]
    M = within(np.column_stack([X, xx, yy])); Z, t, w = M[:, :-2], M[:, -2], M[:, -1]
    U, s, _ = np.linalg.svd(Z, full_matrices=False); U = U[:, s > 1e-8 * s[0]]
    t2 = t - U @ (U.T @ t); w2 = w - U @ (U.T @ w)
    b = t2 @ w2 / (t2 @ t2); e = w2 - b * t2; df = len(yy) - len(n) - U.shape[1] - 1
    se = math.sqrt(e @ e / df / (t2 @ t2))
    print(f"{name:58s} n={len(yy):5d} with data={int((xx > 0).sum()):4d} coef={b:.6f} se={se:.6f} exp={math.exp(b):.4f} [{math.exp(b-1.96*se):.4f}, {math.exp(b+1.96*se):.4f}]")


h = math.sqrt(.5)
fit("main model, exposure coded -0.707/+0.707 (as the code did)", smooth, flags, lambda v: np.where(v == 1, h, -h))
fit("main model, exposure coded 0/1 (as the Methods say)", smooth, flags, lambda v: v)
fit("0/1, institution score left out", smooth[:-1], flags, lambda v: v)
