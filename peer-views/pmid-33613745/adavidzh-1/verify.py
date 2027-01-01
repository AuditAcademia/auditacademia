#!/usr/bin/env python3
"""Independent check of the Mima location row and pooled location sensitivity.

Stdlib only. Reads the Mima article XML and the main meta-analysis article XML.
The 11 site rows below are the S1A cell values transcribed by the report; the
script checks Mima's row against the primary source XML and recomputes the
Mantel-Haenszel/random-effects summaries from those cells.
"""
import math
import re
import sys
import xml.etree.ElementTree as ET


def norm_cdf(z):
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def z975():
    return 1.959963984540054


def parse_mima(xml_path):
    root = ET.parse(xml_path).getroot()
    table = list(root.iter("table-wrap"))[0]
    rows = []
    for tr in table.iter("tr"):
        cells = [" ".join("".join(c.itertext()).split()) for c in tr]
        rows.append(cells)
    loc = {}
    for cells in rows:
        if cells and cells[0] in (
            "Caecum",
            "Ascending to transverse colon",
            "Splenic flexure to sigmoid",
            "Rectosigmoid and rectum",
        ):
            vals = []
            for cell in cells[1:5]:
                m = re.match(r"(\d+)", cell.replace(",", ""))
                assert m, (cells[0], cell)
                vals.append(int(m.group(1)))
            loc[cells[0]] = vals
    assert len(loc) == 4, loc
    return loc


def mh_or_and_se(rows):
    # rows: (ref, a, n, c, m), event in a/n versus c/m
    R = S = 0.0
    pr, qt, rr, ss = [], [], [], []
    for _, a, n, c, m in rows:
        b, d = n - a, m - c
        N = n + m
        r = a * d / N
        s = b * c / N
        R += r
        S += s
        pr.append((a + d) / N)
        qt.append((b + c) / N)
        rr.append(r)
        ss.append(s)
    se = math.sqrt(
        0.5
        * (
            sum(pr[i] * rr[i] for i in range(len(rows))) / R**2
            + sum(pr[i] * ss[i] + qt[i] * rr[i] for i in range(len(rows))) / (R * S)
            + sum(qt[i] * ss[i] for i in range(len(rows))) / S**2
        )
    )
    return R / S, se


def pooled(rows, rand=None):
    ys = [r for r in rows if not (r[1] == r[2] and r[3] == r[4]) and (r[1] or r[3])]
    x, var = [], []
    for _, a, n, c, m in ys:
        b, d = n - a, m - c
        assert min(a, b, c, d) > 0
        x.append(math.log(a * d / (b * c)))
        var.append(1 / a + 1 / b + 1 / c + 1 / d)
    mh, se_mh = mh_or_and_se(ys)
    w = [1 / v for v in var]
    theta = math.log(mh)
    Q = sum(w[i] * (x[i] - theta) ** 2 for i in range(len(x)))
    df = len(x) - 1
    i2 = max(0.0, (1 - df / Q) * 100) if df and Q > 0 else 0.0
    tau = max(0.0, (Q - df) / (sum(w) - sum(v * v for v in w) / sum(w))) if df else 0.0
    if rand is None:
        rand = i2 > 50
    if rand:
        w2 = [1 / (v + tau) for v in var]
        mu = sum(x[i] * w2[i] for i in range(len(x))) / sum(w2)
        se = math.sqrt(1 / sum(w2))
    else:
        mu, se = theta, se_mh
    z = z975()
    return {
        "or": math.exp(mu),
        "lo": math.exp(mu - z * se),
        "hi": math.exp(mu + z * se),
        "Q": Q,
        "i2": i2,
        "rand": rand,
    }


def main():
    mima_xml, main_xml = sys.argv[1:3]
    loc = parse_mima(mima_xml)
    high = {k: v[3] for k, v in loc.items()}
    lowneg = {k: v[1] + v[2] for k, v in loc.items()}
    colon_keys = ("Caecum", "Ascending to transverse colon", "Splenic flexure to sigmoid")
    hc = sum(high[k] for k in colon_keys)
    lc = sum(lowneg[k] for k in colon_keys)
    hr = high["Rectosigmoid and rectum"]
    lr = lowneg["Rectosigmoid and rectum"]
    assert (hc, lc, hr, lr) == (59, 776, 7, 224)
    assert (hc + lc, hr + lr) == (835, 231)
    assert hc + lc + hr + lr == 1066
    printed_or = (lc * hr) / (hc * lr)
    restored_or = (hc * lr) / (lc * hr)
    assert abs(printed_or - 0.41101694915254237) < 1e-15
    assert abs(restored_or - 2.4329896907216494) < 1e-15

    # Main article confirms the 1.26 (0.91-1.75) printed pooled result and the
    # patient-total discrepancy (abstract/Results vs Table 1 rows).
    main = " ".join("".join(ET.parse(main_xml).getroot().itertext()).split())
    assert "OR = 1.26, 95% CI: 0.91-1.75" in main
    assert "3,690 CRC patients" in main

    # S1A transcribed cells, (ref, event, total, event, total).
    site = [
        (21, 10, 18, 28, 134),
        (12, 22, 61, 39, 129),
        (14, 69, 204, 115, 389),
        (13, 19, 44, 152, 467),
        (7, 776, 835, 224, 231),
        (18, 98, 187, 52, 93),
        (11, 5, 25, 25, 66),
        (19, 39, 61, 16, 37),
        (15, 42, 118, 7, 34),
        (17, 21, 50, 14, 50),
        (16, 35, 90, 34, 90),
    ]
    printed = pooled(site)
    assert abs(printed["or"] - 1.2623133596473803) < 1e-9
    assert abs(printed["lo"] - 0.9080482395823379) < 1e-9
    assert abs(printed["hi"] - 1.754791153691533) < 1e-9
    assert abs(printed["i2"] - 60.38476357643492) < 1e-9

    corrected_row = (7, hc, hc + lc, hr, hr + lr)
    corrected = [r for r in site if r[0] != 7] + [corrected_row]
    fixed = pooled(corrected, rand=False)
    random = pooled(corrected, rand=True)
    assert abs(fixed["or"] - 1.354212) < 1e-6
    assert abs(fixed["lo"] - 1.120353) < 1e-6
    assert abs(fixed["hi"] - 1.636885) < 1e-6
    assert abs(random["or"] - 1.445554) < 1e-6
    assert abs(random["lo"] - 1.079365) < 1e-6
    assert abs(random["hi"] - 1.935977) < 1e-6

    print("Mima location counts (negative, low, high) by site:")
    for k in loc:
        print(" ", k, loc[k])
    print("Mima colon low/neg=%d high=%d; rectum low/neg=%d high=%d" % (lc, hc, lr, hr))
    print("Printed low/neg odds ratio=%.8f; restored high-vs-rest=%.8f" % (printed_or, restored_or))
    print("Printed 11-row random OR=%.6f (%.6f-%.6f), I2=%.2f%%" % (
        printed["or"], printed["lo"], printed["hi"], printed["i2"]))
    print("Corrected fixed MH OR=%.6f (%.6f-%.6f)" % (fixed["or"], fixed["lo"], fixed["hi"]))
    print("Corrected random OR=%.6f (%.6f-%.6f), I2=%.2f%%" % (
        random["or"], random["lo"], random["hi"], random["i2"]))
    print("ALL INDEPENDENT CHECKS PASS")


if __name__ == "__main__":
    main()
