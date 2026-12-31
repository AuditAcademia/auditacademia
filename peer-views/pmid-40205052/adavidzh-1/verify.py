#!/usr/bin/env python3
"""Independent arithmetic checks for the peer view of review pmid-40205052/r3l1c7-1.

Usage: python3 verify.py <path to reviews/pmid-40205052/r3l1c7-1/bug-1/input.json>

Pure Python, no dependencies. It does not execute the submitted check.py or the
pinned TRAILS source; it reimplements the forward/backward equations in both
matrix orientations and compares them with exhaustive enumeration over all
hidden paths. The submitted check.py was run separately inside the site's
sandbox against the pinned file (see README.md).
"""
import itertools
import json
import math
import sys


def exact_posterior(a, e, pi, obs):
    """Enumerate every hidden path (len(pi) ** len(obs)) and normalise per position."""
    n = len(pi)
    total_weight = 0.0
    joint = [[0.0] * n for _ in obs]
    for path in itertools.product(range(n), repeat=len(obs)):
        w = pi[path[0]] * e[path[0]][obs[0]]
        for t in range(1, len(obs)):
            w *= a[path[t - 1]][path[t]] * e[path[t]][obs[t]]
        total_weight += w
        for t, state in enumerate(path):
            joint[t][state] += w
    post = [[joint[t][s] / total_weight for s in range(n)] for t in range(len(obs))]
    return post, total_weight


def logsumexp(values):
    m = max(values)
    return m + math.log(sum(math.exp(v - m) for v in values))


def posterior(a, e, pi, obs, transpose_backward):
    """The pinned forward/backward algebra in plain Python (no numpy, no decorators)."""
    n = len(pi)
    T = len(obs)
    alpha = [[0.0] * n for _ in range(T)]
    alpha[0] = [math.log(pi[j] * e[j][obs[0]]) for j in range(n)]
    for t in range(1, T):
        for j in range(n):
            alpha[t][j] = logsumexp([alpha[t - 1][i] + math.log(a[i][j]) for i in range(n)]) + math.log(e[j][obs[t]])
    beta = [[0.0] * n for _ in range(T)]
    for t in range(T - 2, -1, -1):
        v = [math.exp(beta[t + 1][i]) * e[i][obs[t + 1]] for i in range(n)]
        for j in range(n):
            # Pinned line 217 multiplies v @ a: sum_i v_i * a[i][j].  The transpose gives
            # the standard backward update sum_i v_i * a[j][i].
            terms = [v[i] * (a[j][i] if transpose_backward else a[i][j]) for i in range(n)]
            beta[t][j] = math.log(sum(terms))
    post = []
    for t in range(T):
        row = [alpha[t][j] + beta[t][j] for j in range(n)]
        m = max(row)
        z = sum(math.exp(x - m) for x in row)
        post.append([math.exp(x - m) / z for x in row])
    return post


def main():
    inp = json.load(open(sys.argv[1]))
    obs = inp["observations"]
    e = inp["emission"]

    for name, prior in [("transition", "initial"), ("symmetric_control", "control_initial")]:
        a, pi = inp[name], inp[prior]
        truth, evidence = exact_posterior(a, e, pi, obs)
        orig = posterior(a, e, pi, obs, transpose_backward=False)
        fixed = posterior(a, e, pi, obs, transpose_backward=True)
        print(f"{name}: exact={truth[1][0]:.12f} original={orig[1][0]:.12f} "
              f"transposed={fixed[1][0]:.12f}")
        if name == "transition":
            assert abs(truth[1][0] - 0.29264559783046473) < 1e-12
            assert abs(orig[1][0] - 0.5485098287888396) < 1e-12
            assert abs(evidence - 0.0349153125) < 1e-12
            assert abs(fixed[1][0] - truth[1][0]) < 1e-12
        else:
            assert abs(truth[1][0] - 0.08213516502706793) < 1e-12
            assert abs(orig[1][0] - truth[1][0]) < 1e-12
            assert abs(fixed[1][0] - truth[1][0]) < 1e-12

    # Table 1, No. of T2T contigs (haplotype 1, haplotype 2) per species.
    species = {"chimpanzee": [19, 17], "bonobo": [20, 19], "gorilla": [19, 22],
               "Bornean orangutan": [15, 13], "Sumatran orangutan": [14, 13],
               "siamang": [24, 20]}
    sums = {k: sum(v) for k, v in species.items()}
    total = sum(sums.values())
    print("T2T per species:", sums, "total:", total)
    assert list(sums.values()) == [36, 39, 41, 28, 27, 44]
    assert total == 215

    # Workbook sheet 26, B2:B4 (autosomal) and C2:C3 (X); C4 is NA.
    auto = [0.39169114549699, 0.39189801498611, 0.40157065760874]
    x = [0.239, 0.240]
    print(f"ILS autosomal mean {100 * sum(auto) / len(auto):.4f}% (printed 39.5%), "
          f"X mean {100 * sum(x) / len(x):.4f}% (printed 24%)")
    assert f"{100 * sum(auto) / len(auto):.1f}" == "39.5"
    assert round(100 * sum(x) / len(x)) == 24

    # Reconstruction table in the review README (reviewer_reconstruction.results).
    pct = {(r, g, d): v for r, g, d, v in [
        ("human", "X", "linked", 12.1982466234), ("human", "X", "standard", 21.2189376789),
        ("human", "autosomes", "linked", 33.9787341291), ("human", "autosomes", "standard", 36.9612918714),
        ("orang", "X", "linked", 11.9342709983), ("orang", "X", "standard", 20.9642549511),
        ("orang", "autosomes", "linked", 33.8710112234), ("orang", "autosomes", "standard", 36.8616891906)]}
    deltas = {}
    for ref in ("human", "orang"):
        for region in ("X", "autosomes"):
            d = pct[(ref, region, "standard")] - pct[(ref, region, "linked")]
            deltas[(ref, region)] = d
            print(f"decoder delta {ref} {region}: {d:.6f} -> {d:+.3f} points")
    assert [round(deltas[k], 3) for k in [("human", "autosomes"), ("human", "X"),
                                          ("orang", "autosomes"), ("orang", "X")]] == [2.983, 9.021, 2.991, 9.030]
    exp_auto = pct[("orang", "autosomes", "standard")] - pct[("human", "autosomes", "standard")]
    exp_x = pct[("orang", "X", "standard")] - pct[("human", "X", "standard")]
    print(f"export switch, standard decoder: autosomes {exp_auto:+.3f}, X {exp_x:+.3f} points")
    assert round(exp_auto, 3) == -0.100 and round(exp_x, 3) == -0.255
    print("ALL CHECKS PASS")


if __name__ == "__main__":
    main()
