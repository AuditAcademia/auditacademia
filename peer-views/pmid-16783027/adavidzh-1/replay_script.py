"""Check the headline tails using integer probability weights and an independent likelihood optimizer."""

import csv, json, math, sys, itertools
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

out = Path(sys.argv[1])


def read(n):
    return list(csv.DictReader((out / (n + ".csv")).open(encoding="utf8")))


def obj(n):
    return json.loads((out / (n + ".json")).read_text("utf8"))


table = read("table1")
O = np.array([int(z["opportunities"]) for z in table]).reshape(11, 4)
P = np.array([int(z["observed"]) for z in table]).reshape(11, 4)


# A full polynomial in the first three categories. Integrate out splice, unlike model.py.
def tail(N, X):
    f = {(0, 0, 0): 1}
    den = 1
    for m, vals in zip(N.sum(1), X.tolist()):
        a, b, c, d = vals
        den *= sum(vals) ** int(m)
        for _ in range(m):
            h = {}
            for (i, j, k), weight in f.items():
                for key, q in [
                    ((i + 1, j, k), a),
                    ((i, j + 1, k), b),
                    ((i, j, k + 1), c),
                    ((i, j, k), d),
                ]:
                    if q:
                        h[key] = h.get(key, 0) + weight * q
            f = h
    assert sum(f.values()) == den
    v = np.zeros((3, 3))
    e = np.zeros(3)
    for m, base in zip(N.sum(1), X):
        x = base[:3] / sum(base)
        e += m * x
        v += m * (np.diag(x) - np.outer(x, x))
    L = np.linalg.cholesky(v)

    def score(counts):
        z = np.linalg.solve(L, (np.asarray(counts) - e).T)
        return (z**2).sum(0)

    boundary = score(N.sum(0)[:3])
    mask = score(list(f)) >= boundary - 1e-9
    return sum(itertools.compress(f.values(), mask)) / den


reports = read("tests")
A = np.zeros_like(P)
D = np.zeros_like(P)
for z in read("substitutions"):
    ix = (
        int(z["stratum"]),
        ["silent", "missense", "stop", "splice"].index(z["effect"]),
    )
    A[ix] += 1
    if z["sample"] == "PD0119a":
        D[ix] += 1
for i, x in [(0, P), (1, A), (3, A - D)]:
    a = tail(x, O)
    assert math.isclose(a, float(reports[i]["overall"]), rel_tol=2e-11)
    print(reports[i]["data"], a)
models = obj("models")
for key, x in [("paper", P), ("reconstructed", A)]:
    for mode, start in [
        ("unrestricted", [1.0, 4.0, 4.0]),
        ("missense_neutral", [3.0, 3.0]),
    ]:

        def ll(r):
            if min(r) <= 0:
                return float("inf")
            w = O * np.r_[np.ones(4 - len(r)), r]
            return -np.sum(x * np.log(w / w.sum(1)[:, None]))

        result = minimize(
            ll, start, method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-12}
        )
        assert result.success and np.allclose(
            result.x, models[key][mode]["rate"][-len(start) :], rtol=2e-6
        )
assert len(read("omissions")) == 25 and [
    z["omit"] for z in read("omissions") if float(z["overall"]) >= 0.05
] == ["PD0119a"]
assert (
    len(
        [
            r
            for r in read("links")
            if r["effect"] in ("stop", "splice") and r["matched"] == "1"
        ]
    )
    == 18
)
assert (
    len([r for r in read("specimens") if r["total"] == "0" and r["source"] == "tissue"])
    == 12
)
assert (
    round(models["paper"]["unrestricted"]["total"], 3) == 29.777
    and round(models["paper"]["missense_neutral"]["total"], 3) == 12.902
)
print("Integer tails, fitted rates, omissions and reused records agree.")
