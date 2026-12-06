"""Writes a synthetic data set with the same columns as the study data, so that the code can be run end to end.
Every value is invented: the samples are not real patients and the numbers do not reproduce the article.
Usage: python data/make_synthetic.py data/synthetic"""
import sys, os
import numpy as np
import pandas as pd

out = sys.argv[1] if len(sys.argv) > 1 else "data/synthetic"
os.makedirs(out, exist_ok=True)
rng = np.random.default_rng(2026)
n = 240
ids = [f"S{i:03d}" for i in range(1, n + 1)]
group = rng.choice(["AML", "MDS", "MPN", "CMML", "Unspecified"], n, p=[0.30, 0.42, 0.19, 0.04, 0.05])
aml = (group == "AML").astype(int)
lesion = np.where(aml == 1, rng.random(n) < 0.45, rng.random(n) < 0.08).astype(int)
blast = np.where(aml == 1, rng.uniform(5, 80, n), rng.gamma(1.2, 3.0, n)).round(1)
blast[rng.random(n) < 0.10] = np.nan                                    # no blast count
S = pd.DataFrame(dict(
    sample_id=ids,
    specimen=rng.choice(["BM", "PB"], n, p=[0.35, 0.65]),
    sequencer=rng.choice(["MiSeq", "G400"], n, p=[0.6, 0.4]),
    sex=rng.choice(["F", "M"], n),
    age=rng.integers(18, 95, n),
    requisition_group=group,
    aml_requisition=aml,
    blast_pct=blast,
    flow_done=(rng.random(n) < 0.65).astype(int),
    karyotype_n_abnormalities=rng.poisson(0.6, n),
    treated_mds_mpn=(rng.random(n) < 0.05).astype(int),
    aml_defining_lesion=lesion,
    tp53_biallelic_only=((lesion == 1) & (rng.random(n) < 0.2)).astype(int),
    n_tier12=rng.poisson(1.5, n),
    rna_total_reads=rng.integers(150_000, 900_000, n),
    run_order=rng.permutation(n) + 1))
S.loc[S.aml_defining_lesion == 1, "n_tier12"] = np.maximum(S.n_tier12, 1)

# raw counts: a sample depth times a gene level, with negative binomial noise
depth = rng.lognormal(0, 0.5, n)
level = dict(PUM1=20000, PSMB2=28000, TRIM27=9000, FBXW2=6000, EIF2B1=7000, BAALC=60, MECOM=40, MYC=1500, SMC1A=3000)
C = {"sample_id": ids}
for g, mu in level.items():
    m = mu * depth * (np.exp(rng.normal(0, 0.25, n)))
    if g == "BAALC":
        m *= np.where(aml == 1, rng.lognormal(2.0, 1.2, n), 1)
    C[g] = rng.negative_binomial(20, 20 / (20 + m))
wt1 = depth * np.where(aml == 1, rng.lognormal(7.5, 2.0, n), rng.lognormal(2.5, 2.0, n)) * (1 + np.nan_to_num(blast) / 20)
wt1 = np.minimum(wt1, 1e6)
C["WT1"] = rng.poisson(wt1)
C = pd.DataFrame(C)[["sample_id", "WT1", "BAALC", "MECOM", "MYC", "SMC1A", "PUM1", "PSMB2", "TRIM27", "FBXW2", "EIF2B1"]]

genes = ["ASXL1", "TET2", "DNMT3A", "RUNX1", "SRSF2", "TP53", "IDH2", "JAK2", "SF3B1", "U2AF1"]
rows = [dict(sample_id=s, gene=rng.choice(genes), vaf=round(float(rng.uniform(0.05, 0.9)), 3))
        for s, k in zip(ids, S.n_tier12) for _ in range(k)]
# blast count on the same specimen type as the panel, and flow cytometry conclusion (drawn last, so the other columns
# keep the values of the first release)
same = np.where(np.isnan(blast), np.nan, (rng.random(n) < 0.75).astype(float))
flow_aml = np.where(S.flow_done == 1, (rng.random(n) < np.where(aml == 1, 0.35, 0.03)).astype(float), np.nan)
S.insert(S.columns.get_loc("blast_pct") + 1, "blast_same_specimen", pd.array(same, dtype="Int64"))
S.insert(S.columns.get_loc("flow_done") + 1, "flow_suggests_aml", pd.array(flow_aml, dtype="Int64"))
S.to_csv(f"{out}/samples.csv", index=False)
C.to_csv(f"{out}/counts.csv", index=False)
pd.DataFrame(rows, columns=["sample_id", "gene", "vaf"]).to_csv(f"{out}/variants.csv", index=False)
print("synthetic data written to", out)
