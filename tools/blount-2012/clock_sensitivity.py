"""Refit the Figure 1 clock after dropping tips. Summary data only.

Run from the same directory as clock.py with its two source files.
Uses the displayed tree and the original published event counts. This is
conditional on the retained topology and is not a search for new trees.
"""
import contextlib
import io
from pathlib import Path
import runpy

import numpy as np
from scipy.optimize import minimize

with contextlib.redirect_stdout(io.StringIO()):
    original = runpy.run_path(str(Path(__file__).with_name("clock.py")))
data, times, labels = [original[s] for s in ("data", "times", "labels")]
clades = [frozenset(range(a, b + 1)) for a, b in original["branches"]]
late = frozenset(range(26, 29))
assert [labels[i] for i in sorted(late)] == ["ZDB96", "ZDB107", "REL10979"]
assert data[:, 26:].sum(axis=0).tolist() == [222, 287, 401]


def check(removed):
    kept = frozenset(i for i, name in enumerate(labels) if name not in removed)
    assert len(kept) == 29 - len(removed)
    # Collapse unary nodes by keeping only distinct, nonempty descendant sets.
    branches = list(dict.fromkeys(g & kept for g in clades if g & kept))
    free = [g for g in branches if len(g) > 1]
    parent = {g: min((b for b in free if g < b), key=len, default=None) for g in branches}
    state = {g: data[:, sorted(g)].all(axis=1).astype(int) for g in branches}
    state[None] = np.zeros(len(data), int)
    events = np.array([state[g] - state[parent[g]] for g in branches])
    assert np.all(events >= 0)
    assert np.array_equal(events.any(axis=0), data[:, sorted(kept)].any(axis=1))
    counts = events.sum(axis=1)
    fast = np.array([g <= late for g in branches])
    groups = np.array([~fast, fast], float)
    basis = np.array([[int(g == node) - int(parent[g] == node) for node in free]
                      for g in branches], float)
    fixed = np.array([0 if len(g) > 1 else times[next(iter(g))] for g in branches])

    def loss(x):
        duration = np.maximum(fixed + basis @ x, 1e-10)
        rates = (groups @ counts) / (groups @ duration)
        mu = duration * (groups.T @ rates)
        return (mu - counts * np.log(mu)).sum(), basis.T @ (groups.T @ rates - counts / duration)

    def fit(weight):
        dates = {None: 0.0}
        for g in sorted(free, key=len, reverse=True):
            dates[g] = (1 - weight) * dates[parent[g]] + weight * min(times[sorted(g)])
        result = minimize(loss, [dates[g] for g in free], jac=True, method="SLSQP",
                          constraints={"type": "ineq", "jac": lambda x: basis,
                                       "fun": lambda x: fixed + basis @ x - (counts > 0) * 1e-8},
                          options={"ftol": 1e-10, "maxiter": 1200})
        assert result.success, result.message
        durations = fixed + basis @ result.x
        assert min(durations) >= -1e-8
        rates = (groups @ counts) / (groups @ durations)
        fit_dates = dict(zip(free, result.x))
        splits = [round(1000 * fit_dates[frozenset(range(i, 29)) & kept]) for i in (4, 8)]
        return result.fun, rates, splits

    value, rates, splits = fit(.35)
    second, other_rates, other_splits = fit(.70)
    assert abs(value - second) < 1e-6 and np.allclose(rates, other_rates) and splits == other_splits
    print("Removed", sorted(removed), "remaining", len(kept), "split dates", splits,
          "clock rates", rates.round(4))
    for who in [kept - late, kept & late]:
        idx = sorted(who)
        y = data[:, idx].sum(axis=0)
        print(len(idx), "tips, OLS slope", round(float(np.polyfit(times[idx], y, 1)[0]), 5))
    return splits


three = {"ZDB83", "ZDB87", "ZDB111"}
for omit in [set(), {"ZDB107"}, three, three | {"ZDB107"}, three | {"ZDB107", "ZDB564"}]:
    check(omit)
