"""Conditional score tests and likelihood fits for Greenman et al. (2006)."""

from pathlib import Path
from functools import lru_cache
import csv, sys, json, math, itertools
import numpy as np
from scipy.optimize import root
from scipy.stats import chi2, hypergeom, binomtest

out = Path(sys.argv[1])


def rows(n):
    with (out / (n + ".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def save(n, records):
    with (out / (n + ".csv")).open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, list(records[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def cols(names):
    return np.array([[int(r[c]) for c in names] for r in rows("table1")]).reshape(
        11, 4, -1
    )


sites = cols(["pre_sites", "kinase_sites", "post_sites"])
observed = cols(["pre_n", "kinase_n", "post_n"])
O = sites.sum(2)
P = observed.sum(2)
effects = ["silent", "missense", "stop", "splice"]
ids = {r["sample"]: r["source"] for r in rows("specimens")}
by = {i: np.zeros_like(P) for i in ids}
for r in rows("substitutions"):
    by[r["sample"]][int(r["stratum"]), effects.index(r["effect"])] += 1
A = sum(by.values())
index = "PD0119a"
D = by[index]
T = sum(v for i, v in by.items() if ids[i] == "tissue")
assert (T.sum(0) == [10, 32, 10, 4]).all()


def exact(count, sites=O):
    # State axes count all categories except the first. The first is given by the total.
    k = sites.shape[1]
    d = k - 1
    n = count.sum(1)
    if sum(n) == 0:
        return dict(stat=None, p=None)
    prob = sites / sites.sum(1)[:, None]
    expected = n @ prob
    v = np.diag(expected) - prob.T @ (prob * n[:, None])
    inv = np.linalg.inv(v[1:, 1:])
    delta = count.sum(0)[1:] - expected[1:]
    statistic = delta @ inv @ delta
    # Increment the state by one draw at a time. Structural zeros stay zero.
    mass = np.ones((1,) * d)
    for m, q in zip(n, prob):
        for _ in range(m):
            plus = np.zeros((len(mass) + 1,) * d)
            slices = [slice(None, -1)] * d
            plus[tuple(slices)] = q[0] * mass
            for a in range(d):
                z = slices.copy()
                z[a] = slice(1, None)
                plus[tuple(z)] += q[a + 1] * mass
            mass = plus
    ix = np.array(np.nonzero(mass)).T
    x = ix - expected[1:]
    values = np.einsum("ij,jk,ik->i", x, inv, x)
    assert abs(mass.sum() - 1) < 1e-12
    weights = mass[tuple(ix.T)]
    tail = weights[values >= statistic - 1e-10].sum()
    equal = weights[np.abs(values - statistic) < 1e-10].sum()
    return dict(stat=statistic, p=min(tail, 1.0), tie=equal, expected=expected.tolist())


@lru_cache(None)
def cached(flat):
    return exact(np.array(flat).reshape(11, 4))


def overall(x):
    return cached(tuple(x.flatten()))["p"]


def examine(name, x):
    return dict(
        data=name,
        n=int(x.sum()),
        **dict(zip(effects, x.sum(0).tolist())),
        overall=overall(x),
        **{
            effects[j] + "_vs_silent": exact(x[:, [0, j]], O[:, [0, j]])["p"]
            for j in [1, 2, 3]
        },
    )


sets = {
    "Table 1": P,
    "2005 S1": A,
    "PD0119a": D,
    "Other 24": A - D,
    "Tissue only": T,
    "Other tissue": T - D,
    "Lines": A - T,
    "Table 1 minus PD0119a": P - D,
}
scenario = [examine(n, x) for n, x in sets.items()]
save("tests", scenario)
drop = [
    dict(omit=i, source=ids[i], removed=int(v.sum()), **examine("2005 S1", A - v))
    for i, v in by.items()
]
save("omissions", drop)
# The only net missing event is A>C missense. Keep it unassigned.
extra = np.zeros_like(P)
extra[9, 1] = 1
probes = [
    dict(assumption=k, overall=overall(x))
    for k, x in [
        ("Printed table minus traced PD0119a", P - D),
        ("Printed count difference also assigned to PD0119a", P - D - extra),
        ("Add unmatched missense elsewhere to traced counts", A - D + extra),
        ("Traced counts after omission", A - D),
    ]
]
save("unresolved", probes)


def collapse(x):
    return np.column_stack((x[:, 0], x[:, 1:].sum(1)))


tests = {
    "H0_H1": exact(collapse(P), collapse(O)),
    "H0_H2": exact(P),
    "H1_H2": exact(P[:, 1:], O[:, 1:]),
}
for j in [1, 2, 3]:
    tests[effects[j]] = exact(P[:, [0, j]], O[:, [0, j]])
    tests[effects[j] + "_domain"] = exact(observed[:, j], sites[:, j])
for name, reported in [("H0_H2", 0.00029), ("H0_H1", 0.0943), ("H1_H2", 0.00096)]:
    p = tests[name]["p"]
    N = 100000
    tests[name].update(
        reported=reported,
        draws=N,
        mc_sd=math.sqrt(p * (1 - p) / N),
        mc_binomial_p=binomtest(round(reported * N), N, p).pvalue,
    )


# Conditional likelihood up to constants. Use natural log multipliers for numerical stability.
def fit(x, sites=O, free=(1, 2, 3)):
    n = x.sum(1)
    m = x.sum(0)

    def model(z):
        coef = np.zeros(4)
        coef[list(free)] = z
        q = sites * np.exp(coef)
        p = q / q.sum(1)[:, None]
        ll = m @ coef - n @ np.log(q.sum(1) / sites.sum(1))
        score = (m - n @ p)[list(free)]
        information = (np.diag(n @ p) - p.T @ (p * n[:, None]))[np.ix_(free, free)]
        return ll, score, information

    res = root(
        lambda z: model(z)[1],
        np.zeros(len(free)),
        jac=lambda z: -model(z)[2],
        tol=1e-11,
    )
    ll, score, info = model(res.x)
    assert np.max(np.abs(score)) < 1e-8
    logs = np.zeros(4)
    logs[list(free)] = res.x
    se = np.zeros(4)
    se[list(free)] = np.sqrt(np.diag(np.linalg.inv(info)))
    r = np.exp(logs)
    c = m * (1 - 1 / r)
    return dict(
        rate=r[1:].tolist(),
        lo=np.exp(logs - 1.96 * se)[1:].tolist(),
        hi=np.exp(logs + 1.96 * se)[1:].tolist(),
        estimated=c[1:].tolist(),
        total=float(c.sum()),
        loglike_difference_from_null=ll,
    )


def refit(x):
    a = fit(x)
    b = fit(x, free=(2, 3))
    loss = a["loglike_difference_from_null"] - b["loglike_difference_from_null"]
    return dict(
        unrestricted=a,
        missense_neutral=b,
        LR=2 * loss,
        asymptotic_p=chi2.sf(2 * loss, 1),
        relative_likelihood=math.exp(-loss),
    )


fits = {"paper": refit(P), "reconstructed": refit(A)}
mu = P.sum(1) / O.sum(1)
tests["eq6"] = dict(
    intensity_weighted=(mu / mu.sum()) @ (O[:, 0] / O.sum(1)),
    event_weighted=mu @ O[:, 0] / P.sum(),
    empirical=P[:, 0].sum() / P.sum(),
)
# Enumerate all one-step changes from sense codons under NCBI table 1.
stops = {"TAA", "TAG", "TGA"}
changes = []
for triple in itertools.product("ACGT", repeat=3):
    word = "".join(triple)
    if word in stops:
        continue
    for pos, ref in enumerate(word):
        for alt in "ACGT":
            if ref == alt:
                continue
            new = word[:pos] + alt + word[pos + 1 :]
            changes.append((ref, alt, new in stops))
assert len(changes) == 549
tests["code"] = {
    a + ">" + b: sum(z for r, q, z in changes if r == a and q == b)
    for a, b in itertools.permutations("ACGT", 2)
}
alt = O.copy()
alt[10, 2] = 0
fits["without_867"] = fit(P, alt)


# Is the burden of stop and splice events exceptional after conditioning on counts by context?
def allocation(focus, background):
    pmf = np.ones(1)
    expected = 0
    for a, b in zip(focus, background):
        n = int(b.sum())
        k = int(b[2:].sum())
        d = int(a.sum())
        if not n:
            continue
        pmf = np.convolve(pmf, hypergeom.pmf(np.arange(min(k, d) + 1), n, k, d))
        expected += k * d / n
    u = int(focus[:, 2:].sum())
    return dict(
        observed=u,
        expected=expected,
        upper=pmf[u:].sum(),
        two_sided=pmf[
            abs(np.arange(len(pmf)) - expected) >= abs(u - expected) - 1e-10
        ].sum(),
    )


tests["PD_vs_all"] = allocation(D, A)
tests["PD_vs_tissue"] = allocation(D, T)
# TpC uses the preceding base after pyrimidine orientation. Preserve the full 11-row grid.
mask = np.isin(np.arange(len(A)), [1, 3, 5, 7])[:, None]
motifs = []
for label, x in [("Table 1", P), ("2005 S1", A), ("PD0119a", D), ("Other 24", A - D)]:
    for focus in (True, False):
        subset = x * (mask if focus else ~mask)
        motifs.append(examine(label + (" TpC" if focus else " outside TpC"), subset))
save("motifs", motifs)


# A common, six-class grouping replaces four context splits. This is exploratory.
def merge6(x):
    return np.stack(
        [x[g].sum(0) for g in [[0, 1], [2, 3], [4, 5, 6, 7], [8], [9], [10]]]
    )


tests["six_classes"] = exact(merge6(P), merge6(O))
assert [r["omit"] for r in drop if r["overall"] >= 0.05] == [index]
tests["other_max_p"] = max(r["overall"] for r in drop if r["omit"] != index)
tests["standard_stop_alternative"] = {"TAA_to_TAG_or_TGA": 2, "T_to_C_stops": 0}


def dump(name, x):
    (out / name).write_text(
        json.dumps(
            x, indent=2, sort_keys=True, allow_nan=False, default=lambda v: v.item()
        )
        + "\n",
        "utf8",
        newline="\n",
    )


dump("models.json", fits)
dump("statistics.json", tests)
print([(z["data"], z["overall"]) for z in scenario])
print(
    fits["paper"]["unrestricted"]["total"], fits["paper"]["missense_neutral"]["total"]
)
