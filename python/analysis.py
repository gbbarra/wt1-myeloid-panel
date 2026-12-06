"""Diagnostic-accuracy analyses of the WT1 study (questions 1 to 3 of the article).

Usage:
    python python/analysis.py --samples data/synthetic/samples.csv --variants data/synthetic/variants.csv \
        --expression results/normalized_expression.csv --counts data/synthetic/counts.csv --out results

Inputs (one row per sample; see data/README.md for the column dictionary):
    samples.csv     clinical and panel data
    variants.csv    DNA Tier 1/2 variants (one row per variant)
    expression      output of R/02_deseq2_normalization.R, log2(normalized reads + 1) of the 5 targets
    counts.csv      raw counts (used only for the association check of the reference-gene candidates)

All random draws use fixed seeds, so the output is identical on every run with the same input in the same row order.
"""
import argparse
import json
import os
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import chi2, kruskal, mannwhitneyu, norm, rankdata, spearmanr
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.model_selection import StratifiedKFold
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import proportion_confint

TARGETS = ["WT1", "BAALC", "MECOM", "MYC", "SMC1A"]
CANDIDATES = ["PUM1", "PSMB2", "TRIM27", "FBXW2", "EIF2B1"]
MR_GENES = {"ASXL1", "BCOR", "EZH2", "RUNX1", "SF3B1", "SRSF2", "STAG2", "U2AF1", "ZRSR2"}   # myelodysplasia-related (ICC)
N_BOOT = 2000                  # bootstrap resamples
N_REPEATS = 20                 # repetitions of the 5-fold cross-validation of the cut-off

SYNTHETIC_NOTE = """NOTE: SYNTHETIC DATA. These results come from invented data and do not reproduce the article.
The patient data cannot be shared, because they are protected by the Brazilian General Data Protection Law (LGPD)
and by the terms of the ethics approval. The synthetic data have the same columns as the study data. They are
provided only to show how the analysis works and to let anyone run the code end to end. To obtain real results,
run the code on your own data with the columns described in data/README.md.
"""


# ------------------------------------------------------------------ basic statistics
def auc(y, s):
    """AUC as the Mann-Whitney statistic: probability that an AML sample scores higher than a non-AML one (ties count 1/2)."""
    y = np.asarray(y, int); n1 = y.sum(); n0 = len(y) - n1
    return float((rankdata(s)[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def auc_boot(y, s, seed):
    """AUC with a 95% percentile bootstrap CI (resamples with a single class are skipped)."""
    y, s = np.asarray(y, int), np.asarray(s, float); rng = np.random.default_rng(seed); bs = []
    while len(bs) < N_BOOT:
        i = rng.integers(0, len(y), len(y))
        if 0 < y[i].sum() < len(y):
            bs.append(auc(y[i], s[i]))
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return dict(auc=auc(y, s), lo=float(lo), hi=float(hi))


def youden(y, s):
    """Score value at the maximum of sensitivity + specificity - 1 on the empirical ROC curve."""
    f, t, th = roc_curve(np.asarray(y, int), np.asarray(s, float))
    return float(th[np.argmax(t - f)])


def wilson(k, n):
    lo, hi = proportion_confint(k, n, method="wilson")
    return dict(k=int(k), n=int(n), p=k / n if n else float("nan"), lo=float(lo), hi=float(hi))


def accuracy(y, s, cut):
    """2 x 2 table at the cut-off (positive = score >= cut), with Wilson CIs and log-method CIs for the likelihood ratios."""
    y = np.asarray(y, int); pos = np.asarray(s, float) >= cut
    tp, fn = int((pos & (y == 1)).sum()), int((~pos & (y == 1)).sum())
    fp, tn = int((pos & (y == 0)).sum()), int((~pos & (y == 0)).sum())
    out = dict(n=len(y), aml=int(y.sum()), tp=tp, fn=fn, fp=fp, tn=tn,
               sens=wilson(tp, tp + fn), spec=wilson(tn, tn + fp), ppv=wilson(tp, tp + fp), npv=wilson(tn, tn + fn))
    se, sp = tp / (tp + fn), tn / (tn + fp)
    if tp and fp:
        lr = se / (1 - sp); e = np.sqrt(1 / tp - 1 / (tp + fn) + 1 / fp - 1 / (fp + tn))
        out["lr_pos"] = dict(p=lr, lo=lr * np.exp(-1.96 * e), hi=lr * np.exp(1.96 * e))
    if fn and tn:
        lr = (1 - se) / sp; e = np.sqrt(1 / fn - 1 / (tp + fn) + 1 / tn - 1 / (fp + tn))
        out["lr_neg"] = dict(p=lr, lo=lr * np.exp(-1.96 * e), hi=lr * np.exp(1.96 * e))
    return out


def delong(y, s1, s2):
    """Paired DeLong test for 2 AUCs on the same samples (DeLong, DeLong and Clarke-Pearson 1988)."""
    y = np.asarray(y, int); P, N = y == 1, y == 0; m, n = P.sum(), N.sum(); V10, V01, A = [], [], []
    for s in (np.asarray(s1, float), np.asarray(s2, float)):
        M = (s[P][:, None] > s[N][None, :]) + 0.5 * (s[P][:, None] == s[N][None, :])
        V10.append(M.mean(1)); V01.append(M.mean(0)); A.append(M.mean())
    S = np.cov(np.vstack(V10)) / m + np.cov(np.vstack(V01)) / n
    diff = A[0] - A[1]; se = np.sqrt(S[0, 0] + S[1, 1] - 2 * S[0, 1])
    return dict(auc1=float(A[0]), auc2=float(A[1]), p=float(2 * norm.sf(abs(diff / se))))


def _fit_auc(X, y):
    """Apparent AUC of an unpenalized logistic regression (C = infinity means no penalty).
    When a bootstrap resample is nearly separable, the Newton-Cholesky solver switches to lbfgs by itself and says so;
    that notice does not change the result and is silenced."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ConvergenceWarning)
        m = LogisticRegression(C=np.inf, solver="newton-cholesky", max_iter=200).fit(X, y)
    return roc_auc_score(y, m.predict_proba(X)[:, 1])


def auc_gain(d, ycol, base, add, seed):
    """AUC gain from adding `add` to the `base` predictors, with a 95% bootstrap CI in which both models are refitted."""
    y = d[ycol].values.astype(int); X1 = d[base].values.astype(float); X2 = d[base + add].values.astype(float)
    a1, a2 = _fit_auc(X1, y), _fit_auc(X2, y); rng = np.random.default_rng(seed); D = []
    while len(D) < N_BOOT:
        i = rng.integers(0, len(y), len(y))
        if y[i].min() != y[i].max():
            D.append(_fit_auc(X2[i], y[i]) - _fit_auc(X1[i], y[i]))
    lo, hi = np.percentile(D, [2.5, 97.5])
    return dict(n=len(y), aml=int(y.sum()), base=a1, with_added=a2, gain=a2 - a1, lo=float(lo), hi=float(hi))


def lr_test(d, ycol, base, add):
    """Likelihood-ratio test of the added predictor(s) in unpenalized logistic regression."""
    y = d[ycol].astype(int)
    m0 = sm.Logit(y, sm.add_constant(d[base].astype(float))).fit(disp=0, maxiter=500)
    m1 = sm.Logit(y, sm.add_constant(d[base + add].astype(float))).fit(disp=0, maxiter=500)
    stat = 2 * (m1.llf - m0.llf)
    return dict(chi2=float(stat), df=len(add), p=float(chi2.sf(stat, len(add))))


def heldout_cut(y, s, mask_eval, seeds=range(100, 100 + N_REPEATS)):
    """Optimism of the cut-off: in each repetition of a stratified 5-fold split, the Youden cut-off is relearned on 4 folds
    and applied to the fifth; accuracy is then computed in the evaluated subset (mask_eval) and averaged over repetitions."""
    y, s = np.asarray(y, int), np.asarray(s, float); res = {k: [] for k in ("sens", "spec", "ppv", "npv")}; cuts = []
    for r in seeds:
        pos = np.zeros(len(y), bool)
        for tr, te in StratifiedKFold(5, shuffle=True, random_state=r).split(s, y):
            c = youden(y[tr], s[tr]); cuts.append(c); pos[te] = s[te] >= c
        yy, pp = y[mask_eval], pos[mask_eval]
        res["sens"].append(pp[yy == 1].mean()); res["spec"].append((~pp)[yy == 0].mean())
        res["ppv"].append(yy[pp].mean()); res["npv"].append(1 - yy[~pp].mean())
    out = {k: float(np.mean(v)) for k, v in res.items()}
    out["cut_p05"], out["cut_p95"] = (float(x) for x in np.percentile(cuts, [5, 95]))
    return out


# ------------------------------------------------------------------ data
def load(args):
    # rows are sorted by sample_id, so the bootstrap and cross-validation draws do not depend on the row order of the file
    S = pd.read_csv(args.samples, dtype={"sample_id": str}).set_index("sample_id").sort_index()
    E = pd.read_csv(args.expression, dtype={"sample_id": str}).set_index("sample_id")
    V = pd.read_csv(args.variants, dtype={"sample_id": str})
    d = S.join(E[TARGETS], how="inner"); assert len(d) == len(S), "samples without expression"
    d["req"] = d.aml_requisition.astype(int)                                    # reference 1: AML on the requisition
    d["has_blast"] = d.blast_pct.notna()
    d["bl"] = (d.blast_pct >= 20).astype(int)                                   # reference 2: blast count >= 20%
    d["no_lesion"] = d.aml_defining_lesion == 0
    # optional columns (older input files may lack them)
    d["same_spec"] = (d.blast_same_specimen == 1) if "blast_same_specimen" in d else d.has_blast
    d["flow_aml"] = (d.flow_suggests_aml == 1) if "flow_suggests_aml" in d else False
    g = V.groupby("sample_id")
    d["any_t12"] = (d.n_tier12 > 0).astype(int)
    d["max_vaf"] = g.vaf.max().reindex(d.index).fillna(0)
    d["mr"] = g.gene.apply(lambda x: int(bool(set(x) & MR_GENES))).reindex(d.index).fillna(0).astype(int)
    d["tp53"] = g.gene.apply(lambda x: int("TP53" in set(x))).reindex(d.index).fillna(0).astype(int)
    d["tp53_vaf10"] = V[(V.gene == "TP53") & (V.vaf >= 0.10)].groupby("sample_id").size().reindex(d.index).fillna(0) > 0
    return d, V


FULL_PANEL = ["aml_defining_lesion", "any_t12", "n_tier12", "max_vaf", "mr", "tp53"]


# ------------------------------------------------------------------ analyses
def reference_gene_association(d, counts_file):
    """Check of the reference-gene candidates: each candidate, as log2(counts per million total RNA reads + 1), against
    6 clinical and 3 technical variables; Kruskal-Wallis or Mann-Whitney for categorical, Spearman for continuous;
    all P values corrected together by Benjamini-Hochberg."""
    C = pd.read_csv(counts_file, dtype={"sample_id": str}).set_index("sample_id").reindex(d.index)
    cat_vars = ["requisition_group", "sex", "specimen", "sequencer"]
    cont_vars = ["age", "blast_pct", "karyotype_n_abnormalities", "max_vaf", "run_order"]
    rows = []
    for gname in CANDIDATES:
        x = np.log2(C[gname] / d.rna_total_reads * 1e6 + 1)
        for v in cat_vars + cont_vars:
            if v not in d:
                continue
            ok = x.notna() & d[v].notna()
            if v in cat_vars:
                groups = [x[ok & (d[v] == k)] for k in sorted(d[v][ok].unique())]
                p = (mannwhitneyu(*groups).pvalue if len(groups) == 2 else kruskal(*groups).pvalue)
            else:
                p = spearmanr(x[ok], d[v][ok]).pvalue
            rows.append(dict(gene=gname, variable=v, p=float(p)))
    R = pd.DataFrame(rows); R["q"] = multipletests(R.p, method="fdr_bh")[1]
    return R


def question1(d):
    """Which target best separates AML, in marrow and in blood, under both references?"""
    out = {"by_specimen": {}, "all_samples": {}}
    for spec in sorted(d.specimen.unique()):
        for ref, m in (("req", d.specimen == spec), ("bl", (d.specimen == spec) & d.has_blast)):
            out["by_specimen"][f"{spec}_{ref}"] = {t: auc(d[ref][m], d[t][m]) for t in TARGETS}
    for ref, m in (("req", d.index == d.index), ("bl", d.has_blast)):
        out["all_samples"][ref] = {t: auc_boot(d[ref][m], d[t][m], seed=26) for t in TARGETS}
    best = max(TARGETS, key=lambda t: out["all_samples"]["req"][t]["auc"])
    second = sorted(TARGETS, key=lambda t: -out["all_samples"]["req"][t]["auc"])[1]
    out["best"], out["second"] = best, second
    out["median_log2_req"] = dict(aml=float(d[best][d.req == 1].median()), non_aml=float(d[best][d.req == 0].median()))
    out["spearman_best_second"] = float(spearmanr(d[best], d[second]).statistic)
    out["second_gain_over_best"] = {ref: auc_gain(d[m], ref, [best], [second], seed=s)
                                    for ref, m, s in (("req", d.index == d.index, 31), ("bl", d.has_blast, 32))}
    nl = d.no_lesion
    out["second_no_lesion"] = dict(req=auc(d.req[nl], d[second][nl]), bl=auc(d.bl[nl & d.has_blast], d[second][nl & d.has_blast]))
    return out


def question2(d, target="WT1"):
    """Predictive values of a single cut-off without an AML-defining lesion."""
    w = d[target]; nl, hb = d.no_lesion, d.has_blast
    y_point = youden(d.req, w); cut = np.floor(y_point * 100) / 100           # Youden point, truncated to 2 decimals
    out = dict(youden_point=y_point, cut=cut, cut_reads=float(2 ** cut - 1),
               youden_blast_no_lesion=youden(d.bl[nl & hb], w[nl & hb]))
    for ref, m, seed in (("req", nl, 21), ("bl", nl & hb, 22)):
        o = accuracy(d[ref][m], w[m], cut); o["auc"] = auc_boot(d[ref][m], w[m], seed); out[ref] = o
        for spec in sorted(d.specimen.unique()):
            ms = m & (d.specimen == spec); out[f"{ref}_{spec}"] = accuracy(d[ref][ms], w[ms], cut)
    out["heldout_req"] = heldout_cut(d.req.values, w.values, nl.values)
    if "blast_same_specimen" in d:                                              # blast count on the same specimen type as the panel
        out["bl_same_specimen"] = accuracy(d.bl[nl & hb & d.same_spec], w[nl & hb & d.same_spec], cut)
    above = w >= cut
    out["missed_req_blasts"] = sorted(d.blast_pct[nl & (d.req == 1) & ~above].dropna().round(1).tolist())
    out["missed_bl_blasts"] = sorted(d.blast_pct[nl & hb & (d.bl == 1) & ~above].tolist())
    # AML requisitions without a lesion corroborated on record by a blast count >= 20% or by flow cytometry suggestive of AML
    m = nl & (d.req == 1); corr = (d.bl == 1) | d.flow_aml
    out["corroboration"] = dict(n=int(m.sum()), corroborated=int((m & corr).sum()), by_blasts=int((m & (d.bl == 1)).sum()),
                                by_flow_only=int((m & d.flow_aml & (d.bl == 0)).sum()), missed=int((m & ~above).sum()),
                                missed_corroborated=int((m & ~above & corr).sum()))
    m = nl & (d.req == 1) & (d.blast_pct < 20)
    out["req_aml_under20_above"] = [int(above[m].sum()), int(m.sum())]
    out["non_aml_above_pct"] = float(above[nl & (d.req == 0)].mean())
    out["bands_above"] = {f"{lo}-{hi}": float(above[nl & hb & (d.blast_pct >= lo) & (d.blast_pct < hi)].mean())
                          for lo, hi in ((0, 5), (5, 20), (20, 101))}
    # sensitivity analyses
    nb = nl & ~hb & (d.flow_done == 0)
    bi = d.tp53_biallelic_only == 1
    sens = {"no_blast_no_flow": nl & nb,
            "single_tp53_vaf10_as_defining": nl & ~d.tp53_vaf10,
            "biallelic_tp53_moved_to_no_lesion": nl | bi,
            "treated_mds_mpn_excluded": nl & (d.treated_mds_mpn == 0)}
    out["sensitivity"] = {k: dict(req=accuracy(d.req[m], w[m], cut),
                                  bl=accuracy(d.bl[m & hb], w[m & hb], cut) if (d.bl[m & hb].sum() > 0) else None)
                          for k, m in sens.items()}
    out["auc_by_sequencer"] = {s: auc(d.req[d.sequencer == s], w[d.sequencer == s]) for s in sorted(d.sequencer.unique())}
    return out


def question3(d, target="WT1"):
    """Does the target add to the blast count and to the full panel result?"""
    nl, hb = d.no_lesion, d.has_blast; s = d[nl & hb]
    out = dict(spearman_blast=float(spearmanr(d[target][hb], d.blast_pct[hb]).statistic),
               delong_vs_blast=delong(s.req, s[target], s.blast_pct))
    specs = {"blast_pct_no_lesion_req": (s, "req", ["blast_pct"], 14),
             "full_panel_all_req": (d, "req", FULL_PANEL, 41),
             "full_panel_blast_ref": (d[hb], "bl", FULL_PANEL, 42)}
    for k, (dd, ycol, base, seed) in specs.items():
        out[k] = auc_gain(dd, ycol, base, [target], seed)
        out[k]["lr_test"] = lr_test(dd, ycol, base, [target])
    return out


# ------------------------------------------------------------------ report
def fmt_acc(o):
    s = (f"n={o['n']} ({o['aml']} AML)  sens {o['sens']['k']}/{o['sens']['n']} {100*o['sens']['p']:.0f}%  "
         f"spec {o['spec']['k']}/{o['spec']['n']} {100*o['spec']['p']:.0f}%  "
         f"PPV {o['ppv']['k']}/{o['ppv']['n']} {100*o['ppv']['p']:.0f}%  "
         f"NPV {o['npv']['k']}/{o['npv']['n']} {100*o['npv']['p']:.0f}% ({100*o['npv']['lo']:.0f}-{100*o['npv']['hi']:.0f})")
    if "lr_neg" in o:
        s += f"  LR- {o['lr_neg']['p']:.2f} ({o['lr_neg']['lo']:.2f}-{o['lr_neg']['hi']:.2f})"
    if "lr_pos" in o:
        s += f"  LR+ {o['lr_pos']['p']:.1f} ({o['lr_pos']['lo']:.1f}-{o['lr_pos']['hi']:.1f})"
    if "auc" in o:
        s += f"  AUC {o['auc']['auc']:.3f} ({o['auc']['lo']:.3f}-{o['auc']['hi']:.3f})"
    return s


def report(R):
    q1, q2, q3 = R["q1"], R["q2"], R["q3"]
    L = ["QUESTION 1: discrimination of the 5 targets (AUC)"]
    for k, v in q1["by_specimen"].items():
        L.append(f"  {k:8s} " + "  ".join(f"{t} {a:.2f}" for t, a in v.items()))
    for ref, v in q1["all_samples"].items():
        L.append(f"  all, {ref:3s} " + "  ".join(f"{t} {a['auc']:.3f} ({a['lo']:.3f}-{a['hi']:.3f})" for t, a in v.items()))
    L.append(f"  best {q1['best']}, second {q1['second']}; Spearman {q1['spearman_best_second']:.2f}; "
             f"median log2 AML {q1['median_log2_req']['aml']:.1f} vs non-AML {q1['median_log2_req']['non_aml']:.1f}")
    for ref, g in q1["second_gain_over_best"].items():
        L.append(f"  {q1['second']} added to {q1['best']} ({ref}): {g['base']:.3f} -> {g['with_added']:.3f}, "
                 f"gain {g['gain']:+.3f} ({g['lo']:+.3f} to {g['hi']:+.3f})")
    L.append(f"  {q1['second']} without a lesion: AUC {q1['second_no_lesion']['req']:.3f} (req), {q1['second_no_lesion']['bl']:.3f} (blasts)")
    L += ["", "QUESTION 2: single cut-off without an AML-defining lesion",
          f"  Youden point {q2['youden_point']:.3f} -> cut-off {q2['cut']:.2f} log2 (~{q2['cut_reads']:.0f} normalized reads); "
          f"Youden against blasts without a lesion {q2['youden_blast_no_lesion']:.3f}"]
    for k in [k for k in q2 if k.startswith(("req", "bl")) and isinstance(q2[k], dict) and "sens" in q2[k]]:
        L.append(f"  {k:7s} {fmt_acc(q2[k])}")
    h = q2["heldout_req"]
    L.append(f"  held-out (req): sens {100*h['sens']:.0f}%  NPV {100*h['npv']:.0f}%  PPV {100*h['ppv']:.0f}%  "
             f"cut-offs 5th-95th {h['cut_p05']:.3f}-{h['cut_p95']:.3f}")
    L.append(f"  missed AML: requisition, blasts {q2['missed_req_blasts']}; blast reference {q2['missed_bl_blasts']}")
    L.append(f"  AML requisitions <20% blasts above the cut-off {q2['req_aml_under20_above']}; non-AML above {100*q2['non_aml_above_pct']:.0f}%; "
             "above by blast band " + ", ".join(f"{k}% {100*v:.0f}%" for k, v in q2["bands_above"].items()))
    c = q2["corroboration"]
    L.append(f"  AML requisitions without a lesion corroborated on record {c['corroborated']}/{c['n']} "
             f"(blasts >= 20% {c['by_blasts']}, flow cytometry only {c['by_flow_only']}); "
             f"missed below the cut-off {c['missed']}, of which corroborated {c['missed_corroborated']}")
    for k, v in q2["sensitivity"].items():
        L.append(f"  sensitivity {k}:\n      req {fmt_acc(v['req'])}" + (f"\n      bl  {fmt_acc(v['bl'])}" if v["bl"] else ""))
    L.append("  AUC by sequencer: " + ", ".join(f"{k} {v:.3f}" for k, v in q2["auc_by_sequencer"].items()))
    L += ["", "QUESTION 3: added value",
          f"  Spearman with blast % {q3['spearman_blast']:.2f}; DeLong target vs blast % "
          f"{q3['delong_vs_blast']['auc1']:.3f} vs {q3['delong_vs_blast']['auc2']:.3f}, P = {q3['delong_vs_blast']['p']:.3f}"]
    for k in ("blast_pct_no_lesion_req", "full_panel_all_req", "full_panel_blast_ref"):
        g = q3[k]
        L.append(f"  {k}: n={g['n']} ({g['aml']} AML) {g['base']:.3f} -> {g['with_added']:.3f}, gain {g['gain']:+.3f} "
                 f"({g['lo']:+.3f} to {g['hi']:+.3f}); LR test chi2 {g['lr_test']['chi2']:.1f}, P = {g['lr_test']['p']:.2g}")
    return "\n".join(L)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", default="data/synthetic/samples.csv")
    ap.add_argument("--variants", default="data/synthetic/variants.csv")
    ap.add_argument("--expression", default="results/normalized_expression.csv")
    ap.add_argument("--counts", default="data/synthetic/counts.csv")
    ap.add_argument("--out", default="results")
    a = ap.parse_args()
    d, _ = load(a)
    synthetic = os.path.basename(os.path.dirname(os.path.abspath(a.samples))) == "synthetic"
    R = dict(q1=question1(d), q2=question2(d), q3=question3(d))
    assoc = reference_gene_association(d, a.counts)
    assoc.to_csv(f"{a.out}/reference_gene_association.csv", index=False)
    text = report(R) + "\n\nREFERENCE-GENE CHECK (q < 0.05):\n" + assoc[assoc.q < 0.05].to_string(index=False)
    if synthetic:
        text = SYNTHETIC_NOTE + "\n" + text
        R["note"] = " ".join(SYNTHETIC_NOTE.split())
    print(text)
    open(f"{a.out}/results.txt", "w").write(text + "\n")
    json.dump(R, open(f"{a.out}/results.json", "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
