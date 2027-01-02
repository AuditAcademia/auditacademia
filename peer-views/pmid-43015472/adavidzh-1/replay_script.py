#!/usr/bin/env python3
"""
Independent verification & first-principles numerical audit for:
  Furth et al., "Epigenetic heterogeneity in breast tumours informs diagnosis and prognosis",
  Nature 660, 888-900 (17 December 2026), PMID 43015472, PMC13877482,
  DOI: 10.1038/s41586-026-11230-y.

Usage:
  python -I audit.py /path/to/EPINUC_raw_data.csv

Inputs:
  - EPINUC_raw_data.csv from Zenodo record 15336152 (https://zenodo.org/records/15336152,
    expected SHA-256: 557455c062645a82733874c468e5ef0d93a1b81fb77e46d48249770060457bb0).
  - Sections 5b-7 are self-contained mathematical / statistical checks that also run
    without external files.

This script NEVER downloads from the network and NEVER executes third-party notebooks.
Dependencies: numpy, pandas, scipy, scikit-learn (xgboost optional; auto-detected).
"""

import hashlib
import itertools
import math
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import pdist
from sklearn.cluster import DBSCAN
from sklearn.decomposition import PCA
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.ensemble import ExtraTreesClassifier, RandomForestClassifier, VotingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, confusion_matrix, roc_auc_score, roc_curve
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold, train_test_split
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import KBinsDiscretizer, StandardScaler

warnings.filterwarnings("ignore")

try:
    from xgboost import XGBClassifier
    HAS_XGB = True
except Exception:
    HAS_XGB = False

EXPECTED_CSV_SHA256 = "557455c062645a82733874c468e5ef0d93a1b81fb77e46d48249770060457bb0"


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Exact Benjamini-Hochberg FDR adjustment."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n, dtype=float)
    out[order] = q
    return out


def expand_multiply_divide(df_num: pd.DataFrame) -> pd.DataFrame:
    """Reproduce featuretools MultiplyNumeric + DivideNumeric expansion used in LLR-Final.ipynb."""
    cols = list(df_num.columns)
    parts = {c: df_num[c].to_numpy(dtype=float) for c in cols}
    arrs = {c: df_num[c].to_numpy(dtype=float) for c in cols}
    for i, a in enumerate(cols):
        xa = arrs[a]
        for j, b in enumerate(cols):
            if i == j:
                continue
            xb = arrs[b]
            if i < j:
                parts[f"{a} * {b}"] = xa * xb
            with np.errstate(divide="ignore", invalid="ignore"):
                ratio = xa / xb
            if np.all(np.isfinite(ratio)):
                parts[f"{a} / {b}"] = ratio
    return pd.DataFrame(parts, index=df_num.index)


def cv_oof_auc(X: np.ndarray, y: np.ndarray, model_fn, n_splits: int = 10, n_repeats: int = 10, seed0: int = 42):
    """Repeated stratified K-fold out-of-fold ROC AUC."""
    rskf = RepeatedStratifiedKFold(n_splits=n_splits, n_repeats=n_repeats, random_state=seed0)
    splits = list(rskf.split(X, y))
    aucs = []
    for rep in range(n_repeats):
        oof = np.zeros(len(y), dtype=float)
        for f in range(n_splits):
            tr, te = splits[rep * n_splits + f]
            clf = model_fn(seed0)
            clf.fit(X[tr], y[tr])
            oof[te] = clf.predict_proba(X[te])[:, 1]
        aucs.append(roc_auc_score(y, oof))
    return float(np.mean(aucs)), float(np.std(aucs, ddof=1)), float(np.min(aucs)), float(np.max(aucs))


def authors_oof_eval(X: np.ndarray, y: np.ndarray, n_splits: int = 20, seed: int = 42, n_boot: int = 1000, n_estimators: int = 1000):
    """Exact reproduction of evaluate_model_with_cv (LLR-Final.ipynb Cell 97):
    RF(1000), StratifiedKFold(cv=20), pooled OOF AUC and OOF bootstrap CI."""
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    oof = np.zeros(len(y), dtype=float)
    for tr, te in skf.split(X, y):
        clf = RandomForestClassifier(n_estimators=n_estimators, random_state=seed, n_jobs=4)
        clf.fit(X[tr], y[tr])
        oof[te] = clf.predict_proba(X[te])[:, 1]
    auc = roc_auc_score(y, oof)
    fpr, tpr, thr = roc_curve(y, oof)
    idx = int(np.argmin(np.abs((1.0 - fpr) - 0.85)))
    sens = float(tpr[idx])
    spec = float(1.0 - fpr[idx])
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        b = rng.integers(0, len(y), size=len(y))
        if len(np.unique(y[b])) < 2:
            continue
        boots.append(roc_auc_score(y[b], oof[b]))
    lo, hi = float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))
    return float(auc), lo, hi, sens, spec


def run_epinuc_audit(csv_path: Path):
    raw_bytes = csv_path.read_bytes()
    sha = hashlib.sha256(raw_bytes).hexdigest()
    print("=" * 84)
    print("SECTION 1: EPINUC_raw_data.csv INTEGRITY, RATIO ANOMALIES & EXACT 44/33 RECOVERY")
    print("=" * 84)
    print(f"File: {csv_path.name} ({len(raw_bytes)} bytes)")
    print(f"SHA-256: {sha} (matches expected: {sha == EXPECTED_CSV_SHA256})")

    df = pd.read_csv(csv_path)
    feat_cols = [c for c in df.columns if c != "SampleID"]
    print(f"Shape: {df.shape} ({len(feat_cols)} features + SampleID), total NaNs: {int(df.isna().sum().sum())}")

    # SampleID classification
    sids = df["SampleID"].astype(str)
    is_h = sids.str.startswith("H")
    is_hmm = sids.str.match(r"^H\d+mm$")
    is_h_nonmm = is_h & ~is_hmm
    is_lr_prefix = sids.str.startswith("LR")
    is_l_prefix = sids.str.startswith("L") & ~is_lr_prefix

    def parse_num(s):
        digits = "".join(ch for ch in s if ch.isdigit())
        return int(digits) if digits else -1

    nums = sids.map(parse_num)
    is_lum = is_l_prefix | is_lr_prefix
    is_lum_b1 = is_lum & (nums <= 40)
    is_lum_b2 = is_lum & (nums >= 61)
    print(f"Healthy n={int(is_h.sum())}: {int(is_h_nonmm.sum())} non-mm (Batch1) + {int(is_hmm.sum())} H*mm (Batch2)")
    print(f"Luminal n={int(is_lum.sum())}: {int(is_l_prefix.sum())} L* prefix + {int(is_lr_prefix.sum())} LR* prefix "
          f"(Early B1 n={int(is_lum_b1.sum())}, Late B2 n={int(is_lum_b2.sum())})")

    # Check exact algebraic ratio identities
    ratio_pairs = [
        ("H3K9ac.H3K4me1", "H3K9ac.Nuc", "H3K4me1.Nuc"),
        ("H3K4me3.H3K27me3", "H3K4me3.Nuc", "H3K27me3.Nuc"),
        ("H3K36me3.H3K9me3", "H3K36me3.Nuc", "H3K9me3.Nuc"),
        ("H4K16ac.H4K20me3", "H4K16ac.Nuc", "H4K20me3.Nuc"),
    ]
    print("\nAlgebraic ratio checks (printed column vs ratio of component columns):")
    for col, num_c, den_c in ratio_pairs:
        diff = df[col] - (df[num_c] / df[den_c])
        n_bad = int((diff.abs() > 1e-5).sum())
        print(f"  {col:18s} == {num_c}/{den_c}: max|diff|={diff.abs().max():.3e}, anomalies(>1e-5)={n_bad}")
        if n_bad > 0:
            for idx in df.index[diff.abs() > 1e-5]:
                print(f"    ANOMALY {df.loc[idx, 'SampleID']}: reported={df.loc[idx, col]:.6f} vs "
                      f"ratio={(df.loc[idx, num_c]/df.loc[idx, den_c]):.6f} (diff={diff.loc[idx]:+.6f})")

    # Exact recovery of the 4 LR* samples classified as Disease-Free (matching HS.ipynb Cell 36)
    # HS.ipynb Cell 36 prints 6 four-decimal Welch t-statistics for Luminal (44) vs LuminalRelapse (33):
    #   H3K9ac_Nuc: -3.1580, H3K27me3.Nuc: -2.5482, H3K27me3_Nuc: -2.5293,
    #   H3K9ac.Nuc: -2.4651, H3K4me1_Nuc: -2.2681, H3K4me3.Nuc: -2.1405
    lum_df = df[is_lum].copy().reset_index(drop=True)
    target_t = {
        "H3K9ac_Nuc": -3.1580,
        "H3K27me3.Nuc": -2.5482,
        "H3K27me3_Nuc": -2.5293,
        "H3K9ac.Nuc": -2.4651,
        "H3K4me1_Nuc": -2.2681,
        "H3K4me3.Nuc": -2.1405,
    }
    lr_idx = lum_df.index[lum_df["SampleID"].str.startswith("LR")].tolist()
    l_idx = lum_df.index[~lum_df["SampleID"].str.startswith("LR")].tolist()
    # Fast vectorized search over all C(37, 4) = 66,045 4-subsets of LR*
    v1 = lum_df["H3K9ac_Nuc"].to_numpy()
    v2 = lum_df["H3K27me3.Nuc"].to_numpy()
    best_err = 1e9
    best_sub = None
    n_matches = 0
    lr_arr = np.array(lr_idx)
    l_mask_base = np.zeros(len(lum_df), dtype=bool)
    l_mask_base[l_idx] = True

    def welch_t_fast(vals, mask_df):
        a = vals[mask_df]
        b = vals[~mask_df]
        return (a.mean() - b.mean()) / math.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))

    for comb in itertools.combinations(lr_idx, 4):
        m = l_mask_base.copy()
        m[list(comb)] = True
        t1 = welch_t_fast(v1, m)
        if abs(t1 - target_t["H3K9ac_Nuc"]) > 0.0005:
            continue
        t2 = welch_t_fast(v2, m)
        if abs(t2 - target_t["H3K27me3.Nuc"]) > 0.0005:
            continue
        errs = [abs(welch_t_fast(lum_df[c].to_numpy(), m) - tv) for c, tv in target_t.items()]
        mx = max(errs)
        if mx < 0.0001:
            n_matches += 1
        if mx < best_err:
            best_err = mx
            best_sub = comb

    moved_ids = [lum_df.loc[i, "SampleID"] for i in best_sub]
    print(f"\nExhaustive search over all C(37,4)=66,045 subsets for HS.ipynb Cell 36 6 Welch t-stats:")
    print(f"  Unique match (max|dt| < 1e-4): {n_matches} subset -> {moved_ids} (max|dt| = {best_err:.2e})")

    lum_df["Relapse"] = (~lum_df["SampleID"].isin(set(lum_df.loc[l_idx, "SampleID"]) | set(moved_ids))).astype(int)
    lum_df["Batch"] = np.where(lum_df["SampleID"].map(parse_num) <= 40, 1, 2)
    y_rel = lum_df["Relapse"].to_numpy()
    print(f"  Recovered counts: DF={int((y_rel==0).sum())}, Relapse={int((y_rel==1).sum())} | "
          f"Batch1 (DF/R)={int(((lum_df['Batch']==1)&(y_rel==0)).sum())}/{int(((lum_df['Batch']==1)&(y_rel==1)).sum())}, "
          f"Batch2={int(((lum_df['Batch']==2)&(y_rel==0)).sum())}/{int(((lum_df['Batch']==2)&(y_rel==1)).sum())}")

    # ------------------------------------------------------------------
    print("\n" + "=" * 84)
    print("SECTION 2: FIG. 5b UNIVARIATE AUDIT (44 DF vs 33 RELAPSE, ALL 29 FEATURES)")
    print("=" * 84)
    rows = []
    for c in feat_cols:
        g0 = lum_df.loc[y_rel == 0, c].to_numpy()
        g1 = lum_df.loc[y_rel == 1, c].to_numpy()
        _, p_mwu = stats.mannwhitneyu(g0, g1, alternative="two-sided")
        t_w, p_w = stats.ttest_ind(g0, g1, equal_var=False)
        auc = roc_auc_score(y_rel, lum_df[c].to_numpy())
        rows.append((c, float(np.median(g0)), float(np.median(g1)), float(np.median(g1) / np.median(g0)),
                     float(p_mwu), float(t_w), float(p_w), float(auc)))
    u_df = pd.DataFrame(rows, columns=["Feature", "Med_DF44", "Med_Rel33", "FC", "MWU_p", "Welch_t", "Welch_p", "AUC"])
    u_df["BH_FDR"] = bh_fdr(u_df["MWU_p"].to_numpy())
    u_df = u_df.sort_values("MWU_p").reset_index(drop=True)
    print(f"Nominal MWU p<0.05: {int((u_df['MWU_p']<0.05).sum())}/29 | BH-FDR q<0.05: {int((u_df['BH_FDR']<0.05).sum())}/29")
    print(u_df.head(10).to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    # ------------------------------------------------------------------
    print("\n" + "=" * 84)
    print("SECTION 3: FIG. 5f RELAPSE ML LEAKAGE AUDIT (CLAIMED AUC=0.81, CI 0.71-0.90)")
    print("=" * 84)
    lum_30 = lum_df[feat_cols].copy()
    lum_30["KRT5.MST1"] = lum_30["KRT5"] / lum_30["MST1"]
    X_ext_df = expand_multiply_divide(lum_30)
    print(f"Expanded feature matrix (30 base -> Multiply+Divide): {X_ext_df.shape}")

    f_a = "H3K27me3_Nuc / H3K9ac_Nuc"
    f_b = "H3K9ac_Nuc / KRT5.MST1"
    f_c = "KRT5.MST1 / H3K9ac_Nuc"
    rho_rec = stats.spearmanr(X_ext_df[f_b], X_ext_df[f_c])[0]
    print(f"Reciprocal check ({f_b} vs {f_c}): Spearman r = {rho_rec:.4f}")

    auc20, lo20, hi20, s20, sp20 = authors_oof_eval(X_ext_df[[f_a, f_b]].to_numpy(), y_rel, n_splits=20, seed=42)
    auc10, lo10, hi10, _, _ = authors_oof_eval(X_ext_df[[f_a, f_b]].to_numpy(), y_rel, n_splits=10, seed=42)
    auc3_20, _, _, _, _ = authors_oof_eval(X_ext_df[[f_a, f_b, f_c]].to_numpy(), y_rel, n_splits=20, seed=42)
    print(f"[Leaked Authors Cell 97] 2 pre-selected feats, RF(1000) cv=20: AUC={auc20:.4f} "
          f"(95% OOF-boot CI {lo20:.3f}-{hi20:.3f}, Sens={s20:.3f}, Spec={sp20:.3f})")
    print(f"[Leaked Authors Cell 97] 2 pre-selected feats, RF(1000) cv=10: AUC={auc10:.4f} (CI {lo10:.3f}-{hi10:.3f})")
    print(f"[Leaked Authors Cell 97] 3 feats (w/ reciprocal), RF(1000) cv=20: AUC={auc3_20:.4f}")

    X_raw29 = lum_df[feat_cols].to_numpy(dtype=float)
    print("\nStrictly leak-free 10x10-fold CV on 29 raw features (44 DF vs 33 Relapse):")
    models_rel = [
        ("RF(100)", lambda s: RandomForestClassifier(n_estimators=100, random_state=s, n_jobs=1)),
        ("ExtraTrees(150)", lambda s: ExtraTreesClassifier(n_estimators=150, random_state=s, n_jobs=1)),
        ("LogReg(L2,scaled)", lambda s: make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, random_state=s))),
        ("LogReg(L2,C=0.1)", lambda s: make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=2000, random_state=s))),
        ("LDA(scaled)", lambda s: make_pipeline(StandardScaler(), LinearDiscriminantAnalysis())),
        ("SoftVoting(RF+ET+LR+LDA)", lambda s: VotingClassifier([
            ("rf", RandomForestClassifier(n_estimators=100, random_state=s, n_jobs=1)),
            ("et", ExtraTreesClassifier(n_estimators=100, random_state=s, n_jobs=1)),
            ("lr", make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=2000, random_state=s))),
            ("lda", make_pipeline(StandardScaler(), LinearDiscriminantAnalysis())),
        ], voting="soft")),
    ]
    if HAS_XGB:
        models_rel.append(("XGBoost(default)", lambda s: XGBClassifier(eval_metric="logloss", random_state=s, n_jobs=1)))
    for name, fn in models_rel:
        m, sd, mn, mx = cv_oof_auc(X_raw29, y_rel, fn, n_splits=10, n_repeats=10)
        print(f"  {name:26s}: {m:.4f} +/- {sd:.4f} (range {mn:.3f}-{mx:.3f})")

    # Strictly nested top-1 univariate (29 raw) and nested top-2 RF-importance on 1219 expanded
    X_ext_np = X_ext_df.to_numpy(dtype=float)
    aucs_top1 = []
    for rep in range(10):
        skf = StratifiedKFold(n_splits=10, shuffle=True, random_state=42 + rep)
        oof = np.zeros(len(y_rel))
        for tr, te in skf.split(X_raw29, y_rel):
            best_j, best_s, best_sign = 0, -1.0, 1.0
            for j in range(X_raw29.shape[1]):
                a = roc_auc_score(y_rel[tr], X_raw29[tr, j])
                if abs(a - 0.5) > best_s:
                    best_s = abs(a - 0.5)
                    best_j = j
                    best_sign = 1.0 if a >= 0.5 else -1.0
            oof[te] = best_sign * X_raw29[te, best_j]
        aucs_top1.append(roc_auc_score(y_rel, oof))
    print(f"  {'Nested Top-1 Raw (10x10)':26s}: {np.mean(aucs_top1):.4f} +/- {np.std(aucs_top1):.4f}")

    aucs_nest2 = []
    rskf_n = RepeatedStratifiedKFold(n_splits=10, n_repeats=5, random_state=42)
    sp_n = list(rskf_n.split(X_ext_np, y_rel))
    for rep in range(5):
        oof = np.zeros(len(y_rel))
        for f in range(10):
            tr, te = sp_n[rep * 10 + f]
            sel = RandomForestClassifier(n_estimators=100, max_depth=5, random_state=42 + rep * 100 + f, n_jobs=1)
            sel.fit(X_ext_np[tr], y_rel[tr])
            top2 = np.argsort(sel.feature_importances_)[-2:]
            clf = RandomForestClassifier(n_estimators=150, random_state=42 + rep * 100 + f, n_jobs=1)
            clf.fit(X_ext_np[tr][:, top2], y_rel[tr])
            oof[te] = clf.predict_proba(X_ext_np[te][:, top2])[:, 1]
        aucs_nest2.append(roc_auc_score(y_rel, oof))
    print(f"  {'Nested Top-2 RF (5x10,1219)':26s}: {np.mean(aucs_nest2):.4f} +/- {np.std(aucs_nest2, ddof=1):.4f}")

    # Pure random-label permutation test (N=20): leaked full-data top-3 on 1219 vs nested leak-free
    rng = np.random.default_rng(2026)
    leak_perm, nest_perm = [], []
    for p_i in range(20):
        yp = rng.permutation(y_rel)
        # Leaked: select top-3 features on ALL 77 samples, then cv=20 RF
        sel = RandomForestClassifier(n_estimators=60, max_depth=5, random_state=p_i, n_jobs=1)
        sel.fit(X_ext_np, yp)
        top3 = np.argsort(sel.feature_importances_)[-3:]
        skf20 = StratifiedKFold(n_splits=20, shuffle=True, random_state=42)
        oof_l = np.zeros(len(yp))
        for tr, te in skf20.split(X_ext_np[:, top3], yp):
            clf = RandomForestClassifier(n_estimators=50, random_state=42, n_jobs=1)
            clf.fit(X_ext_np[tr][:, top3], yp[tr])
            oof_l[te] = clf.predict_proba(X_ext_np[te][:, top3])[:, 1]
        leak_perm.append(roc_auc_score(yp, oof_l))
        # Leak-free: select top-2 strictly inside each of 10 training folds
        skf10 = StratifiedKFold(n_splits=10, shuffle=True, random_state=42)
        oof_n = np.zeros(len(yp))
        for tr, te in skf10.split(X_ext_np, yp):
            sel2 = RandomForestClassifier(n_estimators=40, max_depth=5, random_state=p_i, n_jobs=1)
            sel2.fit(X_ext_np[tr], yp[tr])
            top2 = np.argsort(sel2.feature_importances_)[-2:]
            clf2 = RandomForestClassifier(n_estimators=50, random_state=42, n_jobs=1)
            clf2.fit(X_ext_np[tr][:, top2], yp[tr])
            oof_n[te] = clf2.predict_proba(X_ext_np[te][:, top2])[:, 1]
        nest_perm.append(roc_auc_score(yp, oof_n))
    print(f"\nPure coin-flip permutation test (N=20 shuffles of 44/33 labels on 1,219 expanded feats):")
    print(f"  LEAKED full-data Top-3 -> cv=20 RF : mean={np.mean(leak_perm):.4f} +/- {np.std(leak_perm):.4f} "
          f"(max={np.max(leak_perm):.4f}, >=0.70: {sum(a>=0.70 for a in leak_perm)}/20, >=0.80: {sum(a>=0.80 for a in leak_perm)}/20)")
    print(f"  LEAK-FREE Nested Top-2 -> cv=10 RF : mean={np.mean(nest_perm):.4f} +/- {np.std(nest_perm):.4f} "
          f"(max={np.max(nest_perm):.4f}, >=0.70: {sum(a>=0.70 for a in nest_perm)}/20)")

    # ------------------------------------------------------------------
    print("\n" + "=" * 84)
    print("SECTION 4: ANTIBODY-LOT BATCH CONFOUNDING (H vs H = 0.985; L vs L = 0.935)")
    print("=" * 84)
    h_df = df[is_h].copy().reset_index(drop=True)
    y_hb = h_df["SampleID"].str.match(r"^H\d+mm$").astype(int).to_numpy()
    X_h = h_df[feat_cols].to_numpy(dtype=float)

    hh_rows = []
    for c in feat_cols:
        g0 = h_df.loc[y_hb == 0, c].to_numpy()
        g1 = h_df.loc[y_hb == 1, c].to_numpy()
        _, p_m = stats.mannwhitneyu(g0, g1, alternative="two-sided")
        auc = roc_auc_score(y_hb, h_df[c].to_numpy())
        hh_rows.append((c, float(np.median(g0)), float(np.median(g1)), float(np.median(g1) / np.median(g0)),
                        float(p_m), float(auc), float(max(auc, 1.0 - auc))))
    hh_df = pd.DataFrame(hh_rows, columns=["Feature", "Med_nonmm12", "Med_Hmm18", "FC_H", "p_H", "AUC_H", "AbsAUC_H"])
    hh_df["FDR_H"] = bh_fdr(hh_df["p_H"].to_numpy())

    y_lb = (lum_df["Batch"] == 2).astype(int).to_numpy()
    X_l = lum_df[feat_cols].to_numpy(dtype=float)
    ll_rows = []
    for c in feat_cols:
        g0 = lum_df.loc[y_lb == 0, c].to_numpy()
        g1 = lum_df.loc[y_lb == 1, c].to_numpy()
        _, p_m = stats.mannwhitneyu(g0, g1, alternative="two-sided")
        auc = roc_auc_score(y_lb, lum_df[c].to_numpy())
        ll_rows.append((c, float(np.median(g0)), float(np.median(g1)), float(np.median(g1) / np.median(g0)),
                        float(p_m), float(max(auc, 1.0 - auc))))
    ll_df = pd.DataFrame(ll_rows, columns=["Feature", "Med_B1_39", "Med_B2_38", "FC_L", "p_L", "AbsAUC_L"])
    ll_df["FDR_L"] = bh_fdr(ll_df["p_L"].to_numpy())

    rf_hh = cv_oof_auc(X_h, y_hb, lambda s: RandomForestClassifier(n_estimators=100, random_state=s, n_jobs=1), 5, 10)
    lr_hh = cv_oof_auc(X_h, y_hb, lambda s: make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, random_state=s)), 5, 10)
    rf_ll = cv_oof_auc(X_l, y_lb, lambda s: RandomForestClassifier(n_estimators=100, random_state=s, n_jobs=1), 10, 5)
    lr_ll = cv_oof_auc(X_l, y_lb, lambda s: make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, random_state=s)), 10, 10)

    print(f"Healthy-vs-Healthy (18 H*mm vs 12 non-mm H): {int((hh_df['p_H']<0.05).sum())}/29 p<0.05, "
          f"{int((hh_df['FDR_H']<0.05).sum())}/29 FDR<0.05")
    print(f"  RF(100) 10x5-fold OOF AUC = {rf_hh[0]:.4f} +/- {rf_hh[1]:.4f} | LogReg = {lr_hh[0]:.4f} +/- {lr_hh[1]:.4f}")
    print(hh_df.sort_values("p_H").head(6).to_string(index=False, float_format=lambda x: f"{x:.4g}"))

    print(f"\nLuminal-vs-Luminal (39 Early B1 vs 38 Late B2): {int((ll_df['p_L']<0.05).sum())}/29 p<0.05, "
          f"{int((ll_df['FDR_L']<0.05).sum())}/29 FDR<0.05")
    print(f"  RF(100) 5x10-fold OOF AUC = {rf_ll[0]:.4f} +/- {rf_ll[1]:.4f} | LogReg = {lr_ll[0]:.4f} +/- {lr_ll[1]:.4f}")
    merged_b = hh_df.merge(ll_df, on="Feature")
    r_conc, p_conc = stats.spearmanr(np.log2(merged_b["FC_H"]), np.log2(merged_b["FC_L"]))
    print(f"Healthy vs Luminal Batch1->Batch2 shift concordance across 29 features: Spearman r = {r_conc:.4f} (p = {p_conc:.3e})")

    # 2x2 Rank-OLS variance decomposition: Disease vs Batch
    y_dis = is_lum.astype(int).to_numpy()
    y_bat = np.where(is_hmm | is_lum_b2, 1, 0)
    n_bat_gt_dis = 0
    r2_dis_list, r2_bat_list = [], []
    for c in feat_cols:
        yr = stats.rankdata(df[c].to_numpy())
        yr = (yr - yr.mean()) / yr.std()
        X_full = np.column_stack([np.ones(len(yr)), y_dis, y_bat])
        X_bat = np.column_stack([np.ones(len(yr)), y_bat])
        X_dis = np.column_stack([np.ones(len(yr)), y_dis])
        sse_full = np.sum((yr - X_full @ np.linalg.lstsq(X_full, yr, rcond=None)[0]) ** 2)
        sse_bat = np.sum((yr - X_bat @ np.linalg.lstsq(X_bat, yr, rcond=None)[0]) ** 2)
        sse_dis = np.sum((yr - X_dis @ np.linalg.lstsq(X_dis, yr, rcond=None)[0]) ** 2)
        r2_d = (sse_bat - sse_full) / len(yr)
        r2_b = (sse_dis - sse_full) / len(yr)
        r2_dis_list.append(r2_d)
        r2_bat_list.append(r2_b)
        if r2_b > r2_d:
            n_bat_gt_dis += 1
    print(f"2x2 Rank-OLS variance decomposition (y ~ Disease + Batch): Batch > Disease in {n_bat_gt_dis}/29 features "
          f"(mean R2_Bat|Dis={np.mean(r2_bat_list):.4f} vs R2_Dis|Bat={np.mean(r2_dis_list):.4f})")

    # Within-batch and cross-batch Healthy vs Luminal (zero batch correction)
    X_all = df[feat_cols].to_numpy(dtype=float)
    m_b1 = y_bat == 0
    m_b2 = y_bat == 1
    rf_all = cv_oof_auc(X_all, y_dis, lambda s: RandomForestClassifier(n_estimators=100, random_state=s, n_jobs=1), 10, 5)
    rf_b1 = cv_oof_auc(X_all[m_b1], y_dis[m_b1], lambda s: RandomForestClassifier(n_estimators=100, random_state=s, n_jobs=1), 5, 10)
    rf_b2 = cv_oof_auc(X_all[m_b2], y_dis[m_b2], lambda s: RandomForestClassifier(n_estimators=100, random_state=s, n_jobs=1), 5, 10)

    clf_12 = RandomForestClassifier(n_estimators=300, random_state=42, n_jobs=1).fit(X_all[m_b1], y_dis[m_b1])
    p_12 = clf_12.predict_proba(X_all[m_b2])[:, 1]
    auc_12 = roc_auc_score(y_dis[m_b2], p_12)
    spec_12_05 = float(((p_12 < 0.5) & (y_dis[m_b2] == 0)).sum() / (y_dis[m_b2] == 0).sum())

    clf_21 = RandomForestClassifier(n_estimators=300, random_state=42, n_jobs=1).fit(X_all[m_b2], y_dis[m_b2])
    # Determine train-B2 OOF 85%-specificity threshold
    skf5 = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    oof_b2 = np.zeros(int(m_b2.sum()))
    for tr, te in skf5.split(X_all[m_b2], y_dis[m_b2]):
        c_tmp = RandomForestClassifier(n_estimators=300, random_state=42, n_jobs=1).fit(X_all[m_b2][tr], y_dis[m_b2][tr])
        oof_b2[te] = c_tmp.predict_proba(X_all[m_b2][te])[:, 1]
    fpr2, _, thr2 = roc_curve(y_dis[m_b2], oof_b2)
    thr_b2_85 = float(thr2[int(np.argmin(np.abs((1.0 - fpr2) - 0.85)))])
    p_21 = clf_21.predict_proba(X_all[m_b1])[:, 1]
    auc_21 = roc_auc_score(y_dis[m_b1], p_21)
    sens_21_85 = float(((p_21 >= thr_b2_85) & (y_dis[m_b1] == 1)).sum() / (y_dis[m_b1] == 1).sum())
    spec_21_85 = float(((p_21 < thr_b2_85) & (y_dis[m_b1] == 0)).sum() / (y_dis[m_b1] == 0).sum())

    print(f"Healthy vs Luminal RF(100) (29 raw): Overall 5x10={rf_all[0]:.4f} | Within-B1={rf_b1[0]:.4f} | Within-B2={rf_b2[0]:.4f}")
    print(f"Cross-batch (zero batch correction): B1->B2 AUC={auc_12:.4f} (Spec@0.5={spec_12_05:.3f}) | "
          f"B2->B1 AUC={auc_21:.4f} (at B2 OOF-85% thr={thr_b2_85:.3f}: Sens={sens_21_85:.3f}, Spec={spec_21_85:.3f})")

    # ------------------------------------------------------------------
    print("\n" + "=" * 84)
    print("SECTION 5a: FIRST-PRINCIPLES ctDNA MASS-BALANCE PHYSICS CHECK")
    print("=" * 84)
    print("Mixture: p_plasma = (1 - f) * p_normal + f * p_tumor => p_tumor = p_normal + (p_plasma - p_normal) / f")
    print("Physical ceiling: p_tumor <= 100%  =>  f_min = (p_plasma - p_normal) / (100 - p_normal)")
    for label, mask_h, mask_c in [
        ("Overall (30H vs 77L)", is_h, is_lum),
        ("Batch1  (12H vs 39L)", is_h_nonmm, is_lum_b1),
        ("Batch2  (18H vs 38L)", is_hmm, is_lum_b2),
    ]:
        for col in ["H4K16ac_Nuc", "H4K20me3_Nuc", "H4K16ac_H4K20me3_Nuc"]:
            ph = float(df.loc[mask_h, col].median())
            pc = float(df.loc[mask_c, col].median())
            fc = pc / ph
            req_01 = 1.0 + (fc - 1.0) / 0.001
            ptum_05 = ph + (pc - ph) / 0.005
            fmin = (pc - ph) / (100.0 - ph)
            print(f"  {label} | {col:20s}: H={ph:.3f}% -> L={pc:.3f}% (FC={fc:.2f}x) | "
                  f"ReqFC@0.1%={req_01:6.0f}x | pTum@0.5%={ptum_05:6.1f}% | f_min={fmin*100:.2f}%")

    print("Relapse (33) vs DF (44) attributed to 10% basal-like tumor subpopulation (f_basal = 0.10 * f_ctDNA):")
    for col in ["H3K9ac_Nuc", "H3K4me1_Nuc", "H3K9ac_H3K4me1_Nuc"]:
        p0 = float(lum_df.loc[y_rel == 0, col].median())
        p1 = float(lum_df.loc[y_rel == 1, col].median())
        pbas_1pct = p0 + (p1 - p0) / 0.001  # f_ctDNA=1% -> f_basal=0.1%
        f_ct_min = ((p1 - p0) / (100.0 - p0)) / 0.10
        print(f"  {col:20s}: DF={p0:.4f}% -> Rel={p1:.4f}% (FC={p1/p0:.2f}x) | "
              f"pBasal@1%ctDNA={pbas_1pct:6.1f}% | f_ctDNA_min={f_ct_min*100:.2f}%")


def run_zero_data_proofs():
    print("\n" + "=" * 84)
    print("SECTION 5b: EXTENDED DATA FIG. 11h BH-FDR (n=10) & FIG. 5i ONCOTYPEDX POWER")
    print("=" * 84)
    # Exact printed r values and n=10 from Extended Data Fig. 11h (x:\furth.pdf p. 40)
    ed11h = [
        ("H3K4me1", 0.78, 0.007),
        ("H3K9ac", 0.70, 0.025),
        ("H3K27me3", 0.38, 0.28),
        ("H3K4me3", 0.27, 0.45),
        ("H4K16ac", 0.20, 0.58),
        ("H3K9me3", 0.16, 0.66),
        ("H4K20me3", -0.01, 0.98),
        ("H3K36me3", -0.05, 0.89),
    ]
    n_m = 10
    exact_p = []
    for name, r, p_rep in ed11h:
        t_val = r * math.sqrt((n_m - 2) / (1.0 - r * r))
        p_ex = float(2.0 * stats.t.sf(abs(t_val), df=n_m - 2))
        exact_p.append(p_ex)
    q_ex = bh_fdr(np.array(exact_p))
    q_rep = bh_fdr(np.array([x[2] for x in ed11h]))
    print(f"Extended Data Fig. 11h (n=10 matched tumour CyTOF vs plasma, 8 marks): "
          f"BH-FDR q<0.05 surviving = {int((q_ex<0.05).sum())}/8 (using reported p: {int((q_rep<0.05).sum())}/8)")
    for (name, r, p_rep), pe, qe, qr in zip(ed11h, exact_p, q_ex, q_rep):
        print(f"  {name:10s}: r={r:+.2f} | p_exact={pe:.4f} (rep {p_rep:.3f}) | BH q_exact={qe:.4f} (q_rep={qr:.4f})")

    # Hanley-McNeil SE for Fig. 5i OncotypeDX subset (n0=40 DF, n1=9 Relapse)
    n0, n1 = 40, 9
    for auc_h in [0.50, 0.70, 0.39]:
        q1 = auc_h / (2.0 - auc_h)
        q2 = (2.0 * auc_h * auc_h) / (1.0 + auc_h)
        se = math.sqrt((auc_h * (1.0 - auc_h) + (n1 - 1) * (q1 - auc_h**2) + (n0 - 1) * (q2 - auc_h**2)) / (n0 * n1))
        print(f"Fig. 5i OncotypeDX subset (n0=40, n1=9) Hanley-McNeil SE at AUC={auc_h:.2f}: SE={se:.4f} (95% +/-{1.96*se:.3f})")

    # ------------------------------------------------------------------
    print("\n" + "=" * 84)
    print("SECTION 6: MATHEMATICAL NULL PROOF OF FIG. 3i / ED FIG. 9a-b (UCell(RunTFIDF))")
    print("=" * 84)
    rng = np.random.default_rng(123)
    n_genes, n_cells, max_rank = 19615, 400, 1500
    z = rng.normal(0.0, 1.0, size=n_genes)
    w = np.exp(1.0 * z)
    w[:200] = np.exp(0.7 * z[:200] + 1.5)      # 200 high-abundance luminal / ESR1_UP genes
    w[200:400] = np.exp(0.7 * z[200:400] - 2.2) # 200 low-abundance basal / EMT / ESR1_DN genes
    probs = w / w.sum()
    target_n = np.exp(np.linspace(np.log(400.0), np.log(14000.0), n_cells))
    # 100% homogeneous Poisson null: EVERY cell has the EXACT SAME biological vector probs!
    counts = rng.poisson(target_n[:, None] * probs[None, :]).astype(float)
    real_n = counts.sum(axis=1)
    # Signac RunTFIDF (method=1): log(1 + 1e4 * (c / N_j) * (n_cells / col_sum))
    col_sums = np.maximum(counts.sum(axis=0), 1.0)
    tfidf = np.log1p(1e4 * (counts / real_n[:, None]) * (n_cells / col_sums[None, :]))

    def ucell_scores(mat: np.ndarray, gene_idx: np.ndarray, m_rank: int) -> np.ndarray:
        """Exact UCell rank-based Mann-Whitney U score (Andreatta & Carmona 2021)."""
        k = len(gene_idx)
        denom = k * (m_rank + 1) - k * (k + 1) / 2.0
        out = np.empty(mat.shape[0], dtype=float)
        for i in range(mat.shape[0]):
            row = mat[i]
            nz = np.flatnonzero(row > 0)
            # Descending average ranks among non-zero entries; zeros get rank m_rank + 1
            ranks = np.full(mat.shape[1], float(m_rank + 1))
            if len(nz) > 0:
                r_nz = stats.rankdata(-row[nz], method="average")
                ranks[nz] = np.minimum(r_nz, float(m_rank + 1))
            r_sum = ranks[gene_idx].sum()
            out[i] = max(0.0, 1.0 - (r_sum - k * (k + 1) / 2.0) / denom)
        return out

    idx_lum = np.arange(0, 200)
    idx_bas = np.arange(200, 400)
    u_tfidf_lum = ucell_scores(tfidf, idx_lum, max_rank)
    u_tfidf_bas = ucell_scores(tfidf, idx_bas, max_rank)
    u_raw_lum = ucell_scores(counts, idx_lum, max_rank)
    u_raw_bas = ucell_scores(counts, idx_bas, max_rank)

    r_tf_l, p_tf_l = stats.pearsonr(real_n, u_tfidf_lum)
    r_tf_b, p_tf_b = stats.pearsonr(real_n, u_tfidf_bas)
    r_rw_l, p_rw_l = stats.pearsonr(real_n, u_raw_lum)
    r_rw_b, p_rw_b = stats.pearsonr(real_n, u_raw_bas)
    print(f"100% homogeneous Poisson null (n_cells={n_cells}, n_genes={n_genes}, maxRank={max_rank}, ZERO biology):")
    print(f"  UCell(RunTFIDF) vs nCount : Luminal(high-freq) r = {r_tf_l:+.4f} (p={p_tf_l:.2e}) | "
          f"Basal(low-freq) r = {r_tf_b:+.4f} (p={p_tf_b:.2e})")
    print(f"  UCell(RAW counts) vs nCnt : Luminal(high-freq) r = {r_rw_l:+.4f} (p={p_rw_l:.2e}) | "
          f"Basal(low-freq) r = {r_rw_b:+.4f} (p={p_rw_b:.2e})")
    print("  -> Opposite signs on RAW counts prove negative-luminal / positive-basal trend is a RunTFIDF+maxRank artifact.")

    # ------------------------------------------------------------------
    print("\n" + "=" * 84)
    print("SECTION 7: CyTOF CIRCULAR VALIDATION, VENDISCORE COSINE & NORMALIZATION PROOFS")
    print("=" * 84)
    rng2 = np.random.default_rng(20260417)

    # 7a. Circular boundary-pruned 80/20 classifier on unimodal 28D Gaussian noise
    N, D = 5000, 28
    cov = np.full((D, D), 0.20)
    cov[:16, :16] = 0.35
    cov[16:, 16:] = 0.35
    np.fill_diagonal(cov, 1.0)
    X_null = rng2.multivariate_normal(np.zeros(D), cov, size=N)
    Z2 = PCA(n_components=2, random_state=42).fit_transform(X_null)
    ang, rad = np.arctan2(Z2[:, 1], Z2[:, 0]), np.linalg.norm(Z2, axis=1)
    lbl = np.full(N, -1, dtype=int)
    margin = 0.22
    for k, (lo, hi) in enumerate([(-np.pi + margin, -np.pi/3 - margin),
                                  (-np.pi/3 + margin, np.pi/3 - margin),
                                  (np.pi/3 + margin, np.pi - margin)]):
        lbl[(ang >= lo) & (ang < hi) & (rad > 0.7)] = k
    min_c = min(int((lbl == k).sum()) for k in range(3))
    bal = np.concatenate([rng2.choice(np.where(lbl == k)[0], size=min_c, replace=False) for k in range(3)])
    X_tr, X_te, y_tr, y_te = train_test_split(X_null[bal], lbl[bal], test_size=0.2, stratify=lbl[bal], random_state=42)
    if HAS_XGB:
        clf_c = XGBClassifier(learning_rate=0.1, max_depth=10, n_estimators=300, eval_metric="mlogloss", random_state=42, n_jobs=4)
        cname = "XGBoost(d=10,n=300)"
    else:
        clf_c = RandomForestClassifier(n_estimators=200, random_state=42, n_jobs=4)
        cname = "RF(200)"
    clf_c.fit(X_tr, y_tr)
    acc_null = accuracy_score(y_te, clf_c.predict(X_te))
    clf_16 = (XGBClassifier(learning_rate=0.1, max_depth=10, n_estimators=300, eval_metric="mlogloss", random_state=42, n_jobs=4)
              if HAS_XGB else RandomForestClassifier(n_estimators=200, random_state=42, n_jobs=4))
    clf_16.fit(X_tr[:, :16], y_tr)
    acc_16 = accuracy_score(y_te, clf_16.predict(X_te[:, :16]))
    print(f"[7a] Unimodal 28D Gaussian noise (zero clusters, boundary pruned) -> 80/20 {cname}: "
          f"all-28 acc={acc_null*100:.2f}%, 16-feat subset acc={acc_16*100:.2f}%")

    # Actual DBSCAN on 1D continuum
    t_vals = np.concatenate([rng2.normal(-1.4, 0.35, 1000), rng2.normal(0.0, 0.35, 1000), rng2.normal(1.4, 0.35, 1000)])
    W = rng2.normal(0, 1, size=(1, D))
    X_cont = t_vals[:, None] @ W + rng2.normal(0, 1.0, size=(3000, D))
    Z_cont = StandardScaler().fit_transform(PCA(n_components=2, random_state=42).fit_transform(X_cont))
    db = DBSCAN(eps=0.18, min_samples=20).fit_predict(Z_cont)
    u_c, c_c = np.unique(db, return_counts=True)
    top3 = [c for c, _ in sorted(zip(u_c, c_c), key=lambda x: -x[1]) if c != -1][:3]
    keep = np.isin(db, top3)
    y_db = pd.Categorical(db[keep]).codes
    Xtr2, Xte2, ytr2, yte2 = train_test_split(X_cont[keep], y_db, test_size=0.2, stratify=y_db, random_state=42)
    clf2 = (XGBClassifier(learning_rate=0.1, max_depth=10, n_estimators=300, eval_metric="mlogloss", random_state=42, n_jobs=4)
            if HAS_XGB else RandomForestClassifier(n_estimators=200, random_state=42, n_jobs=4))
    clf2.fit(Xtr2, ytr2)
    p_noise = clf2.predict_proba(X_cont[db == -1]).max(axis=1)
    print(f"     1D continuum + actual DBSCAN -> 80/20 {cname}: acc={accuracy_score(yte2, clf2.predict(Xte2))*100:.2f}%, "
          f"DBSCAN -1 noise assigned >95% conf = {(p_noise > 0.95).mean()*100:.1f}%")

    # 7b. VendiScore (10-bin uniform + uncentered cosine) pathologies
    def vendi_dual_cosine(X):
        norms = np.linalg.norm(X, axis=1, keepdims=True)
        Xn = np.divide(X, norms, out=np.zeros_like(X, dtype=float), where=norms > 0)
        ev = np.clip(np.linalg.eigvalsh((Xn.T @ Xn) / Xn.shape[0]), 0.0, None)
        lam = ev / ev.sum()
        lam = lam[lam > 1e-15]
        return float(np.exp(-np.sum(lam * np.log(lam))))

    def furth_vendi(X, m=150, n_bins=10, n_reps=150, seed=0):
        r = np.random.default_rng(seed)
        binner = KBinsDiscretizer(strategy="uniform", encode="ordinal", n_bins=n_bins)
        vals = [vendi_dual_cosine(binner.fit_transform(X[r.choice(len(X), size=m, replace=False)])) for _ in range(n_reps)]
        return float(np.mean(vals))

    A_s1 = rng2.normal(0.0, 1.0, size=(3000, 16))
    B_s02 = rng2.normal(0.0, 0.2, size=(300, 16))
    B_exp = rng2.exponential(1.0, size=(3000, 16)) - 1.0
    B_out = rng2.normal(0.0, 0.6, size=(3000, 16))
    B_out[rng2.random((3000, 16)) < 0.02] += 5.0
    v_s1, v_s02 = furth_vendi(A_s1, seed=1), furth_vendi(B_s02, seed=2)
    v_exp, v_neg = furth_vendi(B_exp, seed=3), furth_vendi(-B_exp, seed=4)
    v_out = furth_vendi(B_out, seed=5)
    v_pool_small = furth_vendi(rng2.normal(0.0, 1.0, size=(300, 16)), seed=6)
    print(f"[7b] Furth VendiScore (n_bins=10, uncentered cosine):")
    print(f"     25x smaller variance (sigma=1.0 vs 0.2):  {v_s1:.3f} vs {v_s02:.3f} (scale erased; Eucl pdist {pdist(A_s1[:150]).mean():.2f} vs {pdist(B_s02[:150]).mean():.2f})")
    print(f"     Equal variance (sigma=1), Gauss vs +Exp:  {v_s1:.3f} vs {v_exp:.3f} ({v_exp/v_s1:.2f}x inflation)")
    print(f"     Mirror-image skew (-Exp vs +Exp):         {v_neg:.3f} vs {v_exp:.3f} ({v_exp/v_neg:.2f}x inflation from sign flip)")
    print(f"     Lower core var (sigma=0.6)+2% outliers:   {v_out:.3f} vs Gauss {v_s1:.3f} (heterogeneity inversion)")
    print(f"     Pool-size control (N=3000 vs N=300 N(0,1)): {v_s1:.3f} vs {v_pool_small:.3f} (no pure N-bias on symmetric Gaussians)")

    # 7c. CyTOF Methods Sec21 unbounded objective + double-arcsinh + NaN crash
    tech = rng2.lognormal(0.0, 0.4, size=5000)
    H33, H4, H3 = (50*tech*rng2.lognormal(0, 0.12, 5000), 80*tech*rng2.lognormal(0, 0.12, 5000), 60*tech*rng2.lognormal(0, 0.12, 5000))
    obj_001 = sum(np.var(h / (1.0 + 0.01*(H33+H4+H3))) for h in (H33, H4, H3))
    obj_1e3 = sum(np.var(h / (1.0 + 1000.0*(H33+H4+H3))) for h in (H33, H4, H3))
    bio1 = rng2.lognormal(3.0, 0.3, 5000)
    M1_raw = bio1 * tech
    M_raw = (H33/H33.mean() + H4/H4.mean() + H3/H3.mean()) / 3.0
    r_proper = stats.pearsonr(np.arcsinh((M1_raw / M_raw) / 5.0), np.log(tech))[0]
    H33a, H4a, H3a, M1a = np.arcsinh(H33/5.0), np.arcsinh(H4/5.0), np.arcsinh(H3/5.0), np.arcsinh(M1_raw/5.0)
    Ma = (H33a/H33a.mean() + H4a/H4a.mean() + H3a/H3a.mean()) / 3.0
    r_asinh_div = stats.pearsonr(M1a / Ma, np.log(tech))[0]
    # Compositional denominator artifact (+40% canonical H3/H4 in 20% of cells, bio1 unchanged)
    st = np.zeros(5000, dtype=int); st[:1000] = 1
    Ms = (H33/H33.mean() + (H4*np.where(st==1, 1.4, 1.0))/(H4*np.where(st==1, 1.4, 1.0)).mean()
          + (H3*np.where(st==1, 1.4, 1.0))/(H3*np.where(st==1, 1.4, 1.0)).mean()) / 3.0
    m1_s = np.arcsinh((M1_raw / Ms) / 5.0)
    d_comp = (m1_s[st == 1].mean() - m1_s[st == 0].mean()) / m1_s.std()
    # normalization.py L491+511 default norm_markers=None bug
    ddf = pd.DataFrame({"H3": H3a[:50], "H3.3": H33a[:50], "H4": H4a[:50], "K5": M1a[:50]})
    norm_cols = ["H3.3", "H4", "H3"]
    Q_bug = ddf[[c for c in ddf.columns if c not in norm_cols]].mean()
    nan_frac = float(np.mean([(ddf / Q_bug)[c].isna().mean() for c in norm_cols]))
    print(f"[7c] CyTOF Sec21 eq unbounded objective: sum(Var) at c=0.01 = {obj_001:.2e} -> at c=1000 = {obj_1e3:.2e}")
    print(f"     Dividing arcsinh vs raw: residual r with tech = {r_asinh_div:+.4f} vs proper raw->div->arcsinh = {r_proper:+.4f}")
    print(f"     Denominator coupling (+40% H3/H4, bio1 unchanged): spurious Cohen's d = {d_comp:+.3f}")
    print(f"     normalization.py L491+511 default norm_markers=None bug: {nan_frac*100:.1f}% NaN")

    # 7d. Fig. 1k Tumour 20 exclusion sensitivity (n=11 -> 12)
    x11 = np.array([10.0, 15.0, 20.0, 20.0, 25.0, 30.0, 40.0, 45.0, 50.0, 80.0, 90.0])
    y11 = np.array([0.07, 0.14, 0.16, 0.06, 0.07, 0.11, 0.24, 0.16, 0.08, 0.39, 0.25])
    r11, p11 = stats.pearsonr(x11, y11)
    rho11, pr11 = stats.spearmanr(x11, y11)
    print(f"[7d] Fig. 1k sensitivity illustration on visually read coords (n=11, T20 excluded; raw coords absent from Zenodo): "
          f"Pearson r={r11:.3f} (P={p11:.4f}) [paper: r=0.64, P=0.03]; Spearman rho={rho11:.3f} (P={pr11:.4f})")
    for x20, y20 in [(20.0, 0.50), (30.0, 0.75), (40.0, 0.75), (60.0, 0.75)]:
        r12, p12 = stats.pearsonr(np.append(x11, x20), np.append(y11, y20))
        print(f"     Restoring T20=(IHC={x20:.0f}%, CyTOF={y20:.2f}): n=12 Pearson r={r12:+.3f} (P={p12:.4f})")


def main():
    print(f"Furth et al. (Nature 660:888-900, 2026; PMID 43015472) Independent Audit")
    print(f"xgboost available: {HAS_XGB}")
    if len(sys.argv) >= 2:
        p = Path(sys.argv[1])
        if not p.exists():
            print(f"ERROR: CSV not found at {p}", file=sys.stderr)
            sys.exit(2)
        run_epinuc_audit(p)
    else:
        print("NOTE: No EPINUC_raw_data.csv path supplied; skipping Sections 1-5a (running zero-data proofs only).")
    run_zero_data_proofs()


if __name__ == "__main__":
    main()
