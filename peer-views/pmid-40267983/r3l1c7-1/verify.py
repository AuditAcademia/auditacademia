"""Independent verification of Díaz-Gay et al. (Nature 643, 230–240, 2025; PMID 40267983)
and AI Peer View audit of reviews/pmid-40267983/r3l1c7-1.

Usage:
  python -I -X utf8 verify.py <article.pdf> <s3.xlsx> <Mutographs_CRC_dir> [r3l1c7-1_dir]

Reads only local verified copies of the public article PDF, Supplementary Tables 1–57 workbook,
and pinned Mutographs_CRC repository (commit 2d9ba2253652de8c117ed12fad0c63b2c46362a3) as text.
Never executes third-party study code.
"""
import hashlib
import json
import pathlib
import re
import sys
from collections import Counter

import fitz
import numpy as np
import openpyxl
import pandas as pd
import statsmodels.api as sm
from scipy.stats import (
    binomtest,
    false_discovery_control,
    fisher_exact,
    linregress,
    mannwhitneyu,
    norm,
    weibull_min,
)

EXPECTED_PDF_SHA = "a0eb78c4823c9357a60af8719f7a2616f7fb3b0ffabe51300dff3ab385344caf"
EXPECTED_XLSX_SHA = "b56bb4a30669ae5f9bb5408d05de06d2a8035263de0de974d3a11dca4dd53bfa"


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sha256_lf(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def find_y_ticks_near_x(page, x_min, x_max, y_min, y_max, expected_labels):
    """Discover axis tick y-coordinates programmatically from PDF text labels and tick paths."""
    label_y = {}
    for w in page.get_text("words"):
        x0, y0, x1, y1, txt = w[:5]
        if x_min <= (x0 + x1) / 2 <= x_max and y_min <= (y0 + y1) / 2 <= y_max:
            clean = txt.replace(",", "").strip()
            if clean in expected_labels:
                label_y[float(clean)] = (y0 + y1) / 2
    ticks = []
    for d in page.get_drawings():
        r = d["rect"]
        if (
            r.height < 0.8
            and 1.0 < r.width < 8.0
            and x_max - 10 <= r.x0 <= x_max + 20
            and y_min - 5 <= r.y0 <= y_max + 5
        ):
            ticks.append((r.y0 + r.y1) / 2)
    ticks = sorted(set(round(t, 4) for t in ticks))
    matched = {}
    for val, ly in sorted(label_y.items()):
        if ticks:
            best = min(ticks, key=lambda t: abs(t - ly))
            matched[val] = best if abs(best - ly) < 4.0 else ly
        else:
            matched[val] = ly
    return matched


def fit_axis(tick_map):
    vals = np.array(sorted(tick_map.keys()))
    ys = np.array([tick_map[v] for v in vals])
    slope, intercept = np.polyfit(ys, vals, 1)
    resid = float(np.max(np.abs(slope * ys + intercept - vals)))
    return slope, intercept, resid


def katz_pr_ci(a, n, b, m):
    pr = (a / n) / (b / m)
    se = np.sqrt(1 / a - 1 / n + 1 / b - 1 / m)
    return pr, float(np.exp(np.log(pr) - 1.96 * se)), float(np.exp(np.log(pr) + 1.96 * se))


def main():
    if len(sys.argv) < 4:
        sys.exit("Usage: verify.py <article.pdf> <s3.xlsx> <Mutographs_CRC_dir> [r3l1c7-1_dir]")
    pdf_path = pathlib.Path(sys.argv[1])
    xlsx_path = pathlib.Path(sys.argv[2])
    repo_path = pathlib.Path(sys.argv[3])
    rev_dir = pathlib.Path(sys.argv[4]) if len(sys.argv) > 4 else None

    pdf_sha = sha256_file(pdf_path)
    xlsx_sha = sha256_file(xlsx_path)
    assert pdf_sha == EXPECTED_PDF_SHA, f"PDF digest mismatch: {pdf_sha}"
    assert xlsx_sha == EXPECTED_XLSX_SHA, f"XLSX digest mismatch: {xlsx_sha}"
    print(f"Verified inputs: PDF={pdf_sha} XLSX={xlsx_sha}")

    # 1. Workbook reconstruction
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    B = {i: list(wb[f"Supplementary Table {i}"].values) for i in range(1, 58)}

    def get_df(idx):
        rows = B[idx]
        return pd.DataFrame(rows[3:], columns=rows[2]).dropna(how="all")

    def get_sig(idx):
        df = get_df(idx).set_index("Sample")
        assert df.index.is_unique and df.notna().all().all()
        return df

    t1 = B[1]
    assert t1[6][13] == 981 and t1[33][13] == 802 and t1[34][13] == 153
    assert sum(t1[r][13] for r in range(35, 42)) == 26
    print("Table 1 totals: 981 total = 802 MSS + 153 MSI + 26 other")

    mss_sbs, mss_id = get_sig(11), get_sig(12)
    msi_sbs, msi_id = get_sig(37), get_sig(38)
    assert set(mss_sbs.index).isdisjoint(set(msi_sbs.index))
    print(
        "Attribution shapes MSS/MSI:",
        [get_sig(j).shape for j in range(11, 16)],
        [get_sig(j).shape for j in range(37, 42)],
    )

    s88 = mss_sbs["SBS88"] > 0
    id18 = mss_id["ID18"].reindex(mss_sbs.index) > 0
    tab_colib = [
        [int((s88 & id18).sum()), int((s88 & ~id18).sum())],
        [int((~s88 & id18).sum()), int((~s88 & ~id18).sum())],
    ]
    fe_colib = fisher_exact(tab_colib)
    print(
        f"SBS88 x ID18: {tab_colib}, union={(s88|id18).sum()}/802, "
        f"OR={fe_colib.statistic:.4f}, Fisher P={fe_colib.pvalue:.6e}"
    )

    # Common (>=70%) signatures and exact median split counts
    for label, idxs in [("MSS", range(11, 16)), ("MSI", range(37, 42))]:
        common = []
        for j in idxs:
            d = get_sig(j)
            for col in d.columns:
                if (d[col] > 0).mean() >= 0.70:
                    med = float(d[col].median())
                    common.append((col, int((d[col] > 0).sum()), len(d), med, int((d[col] > med).sum()), int((d[col] == med).sum())))
        print(f"Common (>=70%) {label}: {common}")

    # BH q-values across all 22 regression tables (3,912 rows)
    def fam_key(d, j):
        if "Signature" in d.columns:
            g = d["Signature"].astype(str).str.extract(r"^([A-Z]+)", expand=False)
            return g + "_" + d["Tumor subsite"].astype(str) if j == 18 else g
        return d["Analysis"].astype(str) if j in (56, 57) else pd.Series("all", index=d.index)

    q_tables = [16, 17, 18, 19, 22, 23, 24, 25, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 56, 57]
    total_rows, max_err = 0, 0.0
    for j in q_tables:
        d = get_df(j)
        recalc = d["p-value"].astype(float).groupby(fam_key(d, j)).transform(false_discovery_control)
        max_err = max(max_err, float(np.abs(recalc - d["q-value"].astype(float)).max()))
        total_rows += len(d)
    assert total_rows == 3912 and max_err < 1e-10
    print(f"BH q-values verified: {total_rows} rows across {len(q_tables)} tables, max abs err={max_err:.3e}")

    # Table 19 & Table 20 checks
    t19 = get_df(19).set_index("Signature")
    t20 = get_df(20)
    p20 = t20["p-trend"].astype(float)
    q20_type = p20.groupby(fam_key(t20, 20)).transform(false_discovery_control)
    q20_pool = pd.Series(false_discovery_control(p20.to_numpy()), index=t20.index)
    print(
        f"Table 20 (n={len(t20)}): nominal<0.05={(p20<0.05).sum()}, "
        f"within-type BH={(q20_type<0.05).sum()}, pooled BH={(q20_pool<0.05).sum()}"
    )
    fig3c_counts = {
        "SBS88": [9, 16, 27, 28, 29],
        "ID18": [13, 27, 28, 46, 39],
        "SBS89": [1, 2, 2, 2, 2],
        "ID14": [26, 68, 123, 242, 245],
        "SBS_M": [5, 11, 18, 16, 21],
    }
    for sig, vec in fig3c_counts.items():
        a, b = sum(vec[:2]), sum(vec[2:])
        src_col = (mss_sbs if sig.startswith("SBS") else mss_id)[sig]
        assert int((src_col > 0).sum()) == a + b
        pr, lo, hi = katz_pr_ci(a, 97, b, 705)
        crude_or = (a * (705 - b)) / ((97 - a) * b)
        inv_adj_or = 1.0 / float(t19.loc[sig, "OR"])
        fe_p = fisher_exact([[a, 97 - a], [b, 705 - b]]).pvalue
        r20 = t20.index[t20["Signature"] == sig][0]
        print(
            f"  {sig:5s}: {a}/97 vs {b}/705 | PR={pr:.4f} ({lo:.2f}-{hi:.2f}) "
            f"crudeOR={crude_or:.4f} invAdjOR={inv_adj_or:.4f} FisherP={fe_p:.4g} | "
            f"T20 p={p20[r20]:.5g} q_type={q20_type[r20]:.5g} q_pool={q20_pool[r20]:.5g}"
        )
    print(f"  ID2 T19: OR={t19.loc['ID2','OR']:.6f}, p={t19.loc['ID2','p-value']:.6g}, q={t19.loc['ID2','q-value']:.6g}")
    print(f"  SBS89 hypothetical 4/97 vs 5/705 PR={(4/97)/(5/705):.4f}")

    # MSI vs MSS clock-like fold changes
    for sig, j_mss, j_msi in [("ID2", 12, 38), ("ID1", 12, 38), ("SBS1", 11, 37), ("SBS5", 11, 37)]:
        a, b = get_sig(j_mss)[sig].astype(float), get_sig(j_msi)[sig].astype(float)
        mwu = mannwhitneyu(a, b, method="asymptotic", use_continuity=True).pvalue
        print(
            f"  Clock {sig:4s}: mean_FC={b.mean()/a.mean():.4f}, median_FC={b.median()/a.median():.4f} "
            f"(MSI={b.median()}, MSS={a.median()}), MWU P={mwu:.4e}"
        )

    # Drivers, hotspots, germline, CHORD, ddPCR
    t21, t22, t23, t50, t54 = get_df(21), get_df(22), get_df(23), get_df(50), get_df(54)
    print(f"Drivers: T21={len(t21)} MSS genes (Fig 5a caption typo says 48), T23 min={t23['Mutated samples'].min()}, T50 min={t50['Mutated samples'].min()}, T54 min={t54['Mutated samples'].min()}")
    idx54 = t54.index[t54.iloc[:, 0] == "BRAF_c.1799T>A"][0]
    p54 = t54["p-value"].astype(float).to_numpy()
    print(
        f"  T54 BRAF q={t54.loc[idx54,'q-value']:.5f}; +3*(P=1)->{false_discovery_control(np.r_[p54,1,1,1])[idx54]:.5f}; "
        f"+1*(P=0.001)->{false_discovery_control(np.r_[p54,0.001])[idx54]:.5f}"
    )
    print(
        f"  Driver ID18 Fisher tests: APC 21/83 (25.30%) vs TP53 2/15 (13.33%) P={fisher_exact([[21,62],[2,13]]).pvalue:.4f}; "
        f"vs Other 13/77 (16.88%) P={fisher_exact([[21,62],[13,64]]).pvalue:.4f}; "
        f"vs all non-APC 15/92 (16.30%) P={fisher_exact([[21,62],[15,77]]).pvalue:.4f}"
    )
    print(
        f"  Colibactin+ APC total: 35/226={35/226*100:.2f}%; all MSS SBS+ID drivers in colibactin+: 62/743={62/743*100:.2f}%; "
        f"vs 702 APC-mutated MSS tumors upper bound={35/702*100:.2f}%"
    )

    # 2. Independent PDF vector calibration & readout
    doc = fitz.open(pdf_path)
    p5 = doc[5]
    t3d = find_y_ticks_near_x(p5, 420, 440, 375, 470, {"25", "50", "75", "100"})
    t3e = find_y_ticks_near_x(p5, 405, 430, 540, 635, {"25", "50", "75", "100"})
    s3d, i3d, r3d = fit_axis(t3d)
    s3e, i3e, r3e = fit_axis(t3e)
    pts5 = np.array([
        ((d["rect"].x0 + d["rect"].x1) / 2, (d["rect"].y0 + d["rect"].y1) / 2)
        for d in p5.get_drawings()
        if d["type"] == "fs" and d["items"] and d["items"][0][0] == "c" and 2.30 < d["rect"].height < 2.40
    ])
    pts3d = pts5[pts5[:, 1] < 500]
    raw3d = s3d * pts3d[:, 1] + i3d
    assert len(pts3d) == 802 and np.max(np.abs(np.rint(raw3d) - raw3d)) < 0.005
    xs3d = np.sort(pts3d[:, 0])
    split3d = (xs3d[np.argmax(np.diff(xs3d))] + xs3d[np.argmax(np.diff(xs3d)) + 1]) / 2
    pos3d = np.rint(raw3d[pts3d[:, 0] < split3d]).astype(int)
    neg3d = np.rint(raw3d[pts3d[:, 0] > split3d]).astype(int)
    assert len(pos3d) == 169 and len(neg3d) == 633

    pts3e = pts5[pts5[:, 1] > 500]
    raw3e = s3e * pts3e[:, 1] + i3e
    assert len(pts3e) == 802 and np.max(np.abs(np.rint(raw3e) - raw3e)) < 0.005
    xs3e = np.sort(pts3e[:, 0])
    top5 = np.sort(np.argsort(np.diff(xs3e))[-5:])
    edges3e = [(xs3e[k] + xs3e[k + 1]) / 2 for k in top5]
    g3e = [np.rint(raw3e[np.digitize(pts3e[:, 0], edges3e) == k]).astype(int) for k in range(6)]
    assert Counter(pos3d) == Counter(np.concatenate(g3e[0::2]))
    assert Counter(neg3d) == Counter(np.concatenate(g3e[1::2]))
    print(
        f"PDF Fig 3d/3e reconciled (802 pts, max resid 3d={np.max(np.abs(np.rint(raw3d)-raw3d)):.5f}, "
        f"3e={np.max(np.abs(np.rint(raw3e)-raw3e)):.5f}): "
        f"pos med={np.median(pos3d)} mean={pos3d.mean():.3f}; neg med={np.median(neg3d)} mean={neg3d.mean():.3f}"
    )
    print(
        f"  Fig 3c/3d <40 vs 70+ PRs: SBS88={(9/27)/(29/290):.3f} (9/27 vs 29/290), "
        f"ID18={(13/27)/(39/290):.3f} (13/27 vs 39/290), "
        f"either={(14/27)/(45/290):.3f} (14/27 vs 45/290), "
        f"both={(8/27)/(23/290):.3f} (8/27 vs 23/290)"
    )

    for lbl, c1, c2 in [
        ("<40 vs 70+", lambda x: x < 40, lambda x: x >= 70),
        ("<40 vs >70", lambda x: x < 40, lambda x: x > 70),
        ("<50 vs 50+", lambda x: x < 50, lambda x: x >= 50),
        ("<50 vs >50", lambda x: x < 50, lambda x: x > 50),
    ]:
        a, n = int(c1(pos3d).sum()), int(c1(pos3d).sum() + c1(neg3d).sum())
        b, m = int(c2(pos3d).sum()), int(c2(pos3d).sum() + c2(neg3d).sum())
        pr, lo, hi = katz_pr_ci(a, n, b, m)
        print(f"  Combined {lbl:10s}: {a}/{n} vs {b}/{m}, PR={pr:.4f} (95% CI {lo:.2f}-{hi:.2f}), Fisher P={fisher_exact([[a,n-a],[b,m-b]]).pvalue:.4e}")
    print(f"  Exact boundary counts: age==50 ({(pos3d==50).sum()}/{(pos3d==50).sum()+(neg3d==50).sum()}), age==70 ({(pos3d==70).sum()}/{(pos3d==70).sum()+(neg3d==70).sum()})")

    # Subsite interaction test (unadjusted)
    rows_3e = [(age, 1 if idx % 2 == 0 else 0, ["Proximal", "Distal", "Rectum"][idx // 2]) for idx, arr in enumerate(g3e) for age in arr]
    df3e = pd.DataFrame(rows_3e, columns=["age", "colib", "site"])
    df3e["d"] = (df3e["site"] == "Distal").astype(int)
    df3e["r"] = (df3e["site"] == "Rectum").astype(int)
    df3e["cd"] = df3e["colib"] * df3e["d"]
    df3e["cr"] = df3e["colib"] * df3e["r"]
    fit_int = sm.OLS(df3e["age"], sm.add_constant(df3e[["colib", "d", "r", "cd", "cr"]])).fit()
    ft = fit_int.f_test("cd = 0, cr = 0")
    t_dr = fit_int.t_test("cd - cr = 0")
    gaps = {s: float(df3e.loc[(df3e["site"] == s) & (df3e["colib"] == 1), "age"].mean() - df3e.loc[(df3e["site"] == s) & (df3e["colib"] == 0), "age"].mean()) for s in ["Proximal", "Distal", "Rectum"]}
    print(
        f"  Fig 3e unadjusted subsite gaps (yr): Proximal={gaps['Proximal']:+.2f}, Distal={gaps['Distal']:+.2f}, Rectum={gaps['Rectum']:+.2f}; "
        f"joint F={float(ft.fvalue):.3f}, P={float(ft.pvalue):.4f}; Distal-Prox P={fit_int.pvalues['cd']:.4f}, Distal-Rectum P={float(t_dr.pvalue):.4f}"
    )

    # Fig 4c microbiome ages
    p7 = doc[7]
    t4c = find_y_ticks_near_x(p7, 205, 230, 235, 340, {"25", "50", "75", "100"})
    s4c, i4c, _ = fit_axis(t4c)
    pts4c = np.array([
        ((d["rect"].x0 + d["rect"].x1) / 2, (d["rect"].y0 + d["rect"].y1) / 2)
        for d in p7.get_drawings()
        if d["type"] == "fs" and d["items"] and d["items"][0][0] == "c" and 2.30 < d["rect"].height < 2.40
    ])
    raw4c = s4c * pts4c[:, 1] + i4c
    assert len(pts4c) == 800 and np.max(np.abs(np.rint(raw4c) - raw4c)) < 0.005
    xs4c = np.sort(pts4c[:, 0])
    top3 = np.sort(np.argsort(np.diff(xs4c))[-3:])
    edges4c = [(xs4c[k] + xs4c[k + 1]) / 2 for k in top3]
    g4c = [np.rint(raw4c[np.digitize(pts4c[:, 0], edges4c) == k]).astype(int) for k in range(4)]
    assert [len(x) for x in g4c] == [549, 82, 148, 21]
    assert Counter(pos3d) == Counter(np.concatenate([g4c[2], g4c[3]]))
    missing_neg = {int(k): int(v) for k, v in (Counter(neg3d) - Counter(np.concatenate([g4c[0], g4c[1]]))).items()}
    fe_pks = fisher_exact([[21, 148], [82, 549]])
    fe_u40 = fisher_exact([[int((g4c[3] < 40).sum()), int((g4c[2] < 40).sum())], [int((g4c[1] < 40).sum()), int((g4c[0] < 40).sum())]])
    fe_u50 = fisher_exact([[int((g4c[3] < 50).sum()), int((g4c[2] < 50).sum())], [int((g4c[1] < 50).sum()), int((g4c[0] < 50).sum())]])
    pks_ages = np.concatenate([g4c[1], g4c[3]])
    nonpks_ages = np.concatenate([g4c[0], g4c[2]])
    y_pks = np.r_[np.ones(len(pks_ages)), np.zeros(len(nonpks_ages))]
    x_age10 = np.r_[pks_ages, nonpks_ages] / 10.0
    fit_pks_age = sm.Logit(y_pks, sm.add_constant(x_age10)).fit(disp=False)
    print(
        f"PDF Fig 4c (800 pts, missing 2 Gen- ages={missing_neg}): "
        f"pks+ in Gen+ 21/169 (12.43%) vs Gen- 82/631 (13.00%), OR={fe_pks.statistic:.4f}, Fisher P={fe_pks.pvalue:.4f}; "
        f"Gen- among pks+ = 82/103 ({82/103*100:.2f}%); "
        f"<40 Gen+ pks+={int((g4c[3]<40).sum())}/14 vs Gen- {int((g4c[1]<40).sum())}/13 (P={fe_u40.pvalue:.4f}); "
        f"<50 Gen+ pks+={int((g4c[3]<50).sum())}/43 vs Gen- {int((g4c[1]<50).sum())}/54 (P={fe_u50.pvalue:.4f})"
    )
    print(
        f"  Fig 4c pks+ vs pks- mean age: {pks_ages.mean():.2f} vs {nonpks_ages.mean():.2f} yr "
        f"(logit OR/decade={np.exp(fit_pks_age.params[1]):.3f}, P={fit_pks_age.pvalues[1]:.4f}); "
        f"overall pks+ by age band: <40={int((pks_ages<40).sum())}/27, <50={int((pks_ages<50).sum())}/97, "
        f"50+={int((pks_ages>=50).sum())}/703, 70+={int((pks_ages>=70).sum())}/288"
    )
    for glbl, garr in zip(["Gen-/pks-", "Gen-/pks+", "Gen+/pks-", "Gen+/pks+"], g4c):
        bands = [int((garr < 40).sum()), int(((garr >= 40) & (garr < 50)).sum()), int(((garr >= 50) & (garr < 60)).sum()), int(((garr >= 60) & (garr < 70)).sum()), int((garr >= 70).sum())]
        print(f"    {glbl:9s}: n={len(garr):3d}, mean={garr.mean():.2f}, median={np.median(garr):.1f}, bands={bands}")

    # Fig 4a clonal timing
    t4a_sbs = find_y_ticks_near_x(p7, 45, 68, 65, 165, {"0.5", "1.0", "1.5", "2.0"})
    t4a_id = find_y_ticks_near_x(p7, 320, 345, 50, 170, {"0.50", "0.75", "1.00", "1.25", "1.50", "1.75"})
    s_sbs, i_sbs, _ = fit_axis(t4a_sbs)
    s_id, i_id, _ = fit_axis(t4a_id)
    pts4a = np.array([
        ((d["rect"].x0 + d["rect"].x1) / 2, (d["rect"].y0 + d["rect"].y1) / 2)
        for d in p7.get_drawings()
        if d["type"] == "fs" and d["items"] and d["items"][0][0] == "c" and d["rect"].height < 2.0
    ])
    assert len(pts4a) == 4889
    for sname, mask, slp, icp, ng, tidx in [
        ("SBS88", pts4a[:, 0] < 320, s_sbs, i_sbs, 12, 2),
        ("ID18", pts4a[:, 0] > 320, s_id, i_id, 10, 1),
    ]:
        sub = pts4a[mask]
        sxs = np.sort(sub[:, 0])
        tg = np.sort(np.argsort(np.diff(sxs))[-(ng - 1):])
        ed = [(sxs[k] + sxs[k + 1]) / 2 for k in tg]
        vals = slp * sub[np.digitize(sub[:, 0], ed) == tidx, 1] + icp
        n_lt1 = int((vals < 1.0).sum())
        print(f"PDF Fig 4a {sname}: {n_lt1}/{len(vals)} < 1 (med={np.median(vals):.5f}), binom P={binomtest(n_lt1, len(vals)).pvalue:.4e}")

    # Fig 2e-f ecological regressions
    p3 = doc[3]
    n_mss = np.array(t1[33][2:13], dtype=float)
    panels = [
        ("CRC", 0, 60, 220, [(45, 65, 470, 552, {"0", "100", "200", "300"}, 468, 552), (45, 65, 568, 646, {"0", "20", "40", "60"}, 565, 646)]),
        ("Colon", 1, 254, 404, [(240, 260, 495, 550, {"0", "100", "200"}, 470, 552), (240, 260, 590, 642, {"0", "20", "40"}, 565, 646)]),
        ("Rectum", 2, 416, 562, [(398, 420, 480, 545, {"100", "200", "300", "400"}, 470, 555), (398, 420, 585, 645, {"0", "25", "50", "75"}, 565, 646)]),
    ]
    for title, col_i, x0, x1, specs in panels:
        xx = np.array(t1[3 + col_i][2:13], dtype=float)
        for sig_i, (sname, (tx0, tx1, ty0, ty1, tlabs, py0, py1)) in enumerate(zip(["SBS88", "ID18"], specs)):
            slp, icp, _ = fit_axis(find_y_ticks_near_x(p3, tx0, tx1, ty0, ty1, tlabs))
            coords = [
                ((d["rect"].x0 + d["rect"].x1) / 2, (d["rect"].y0 + d["rect"].y1) / 2)
                for d in p3.get_drawings()
                if d["type"] == "fs" and d["items"] and d["items"][0][0] == "c"
                and x0 < (d["rect"].x0 + d["rect"].x1) / 2 < x1
                and py0 < (d["rect"].y0 + d["rect"].y1) / 2 < py1
            ]
            assert len(coords) == 11
            _, ys_c = np.array(sorted(coords)).T
            means = slp * ys_c[xx.argsort().argsort()] + icp
            fit = linregress(xx, means)
            loo = sum(linregress(np.delete(xx, k), np.delete(means, k)).pvalue < 0.05 for k in range(11))
            print(f"PDF Fig 2e-f {title:6s} {sname}: slope={fit.slope:.4f}, P={fit.pvalue:.4g}, LOO<0.05={loo}/11")

    # 3. Competing hypothesis: stationary-exposure accelerated-latency model
    all_ages = np.r_[pos3d, neg3d]
    print("Stationary-exposure accelerated-latency check (0% rise in childhood exposure across birth cohorts):")
    for tau in [0.92, 0.905, 0.88]:
        f0 = weibull_min.pdf(all_ages, 6.5, scale=70.0)
        f1 = weibull_min.pdf(all_ages, 6.5, scale=70.0 * tau)
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            prb = (mid * f1) / (mid * f1 + (1 - mid) * f0)
            if prb.mean() < 169 / 802:
                lo = mid
            else:
                hi = mid
        pc = (lo + hi) / 2
        prb = (pc * f1) / (pc * f1 + (1 - pc) * f0)
        p40, p70 = prb[all_ages < 40].mean(), prb[all_ages >= 70].mean()
        m_pos = float(np.sum(all_ages * prb) / np.sum(prb))
        m_neg = float(np.sum(all_ages * (1 - prb)) / np.sum(1 - prb))
        print(
            f"  Weibull scale tau={tau:.3f} (median shift {(1-tau)*66.2:.1f} yr), constant p={pc*100:.2f}% -> "
            f"<40={p40*100:.1f}%, 70+={p70*100:.1f}%, PR(<40/70+)={p40/p70:.2f}x, mean age={m_pos:.1f} vs {m_neg:.1f}"
        )

    # 4. Read-only inspection of pinned Mutographs_CRC scripts
    scripts = sorted(p for p in repo_path.rglob("*") if p.suffix in (".R", ".py") and ".git" not in p.parts)
    assert len(scripts) == 54
    hotspot_gt10 = []
    for p in scripts:
        txt = p.read_text(encoding="utf-8-sig")
        if "colSums(d_rec_mss[,-1]) > threshold_rec_muts" in txt or "colSums(d_rec_msi[,-1]) > threshold_rec_muts" in txt or "> threshold_rec_muts" in txt:
            if "rec_muts_to_consider = names(colSums" in txt:
                hotspot_gt10.append(p.name)
    assert len(hotspot_gt10) == 7
    sf7c = (repo_path / "SF7c-e_ancestry_PCs_Fig3c-e.R").read_text(encoding="utf-8-sig")
    sf8c = (repo_path / "SF8c-e_ancestry_labels_Fig3c-e.R").read_text(encoding="utf-8-sig")
    assert "value ~ age_group + sex + tumorsite_group + ancestry + purity" in sf7c
    assert "value ~ age_group + sex + tumorsite_group + PC1 + PC2 + PC3 + PC4 + PC5 + purity" in sf8c
    clock_r = (repo_path / "Supplementary_Note/Stats_enrichment_clock-like_MSI.R").read_text(encoding="utf-8-sig")
    assert "mean(met[met$Status=='MSI',signature])" in clock_r
    print(f"Mutographs_CRC static audit: 54 scripts; 7 hotspot >10 filters; SF7c-e/SF8c-e formula swap confirmed; ID2 mean() confirmed")

    # 5. Optional report digest and study_tools verification
    if rev_dir is not None:
        files = sorted(
            (p for p in rev_dir.rglob("*") if p.is_file()),
            key=lambda p: p.relative_to(rev_dir).as_posix(),
        )
        manifest = [[p.relative_to(rev_dir).as_posix(), sha256_lf(p)] for p in files]
        rep_sha = hashlib.sha256(json.dumps([manifest, None], separators=(",", ":")).encode()).hexdigest()
        print(f"Verified report_sha256 ({len(files)} files): {rep_sha}")
        assert rep_sha == "675ab8a53e33b2395c77784bc8f5555b72bbfac574888fefe8d03b8702c4d215"


if __name__ == "__main__":
    main()
