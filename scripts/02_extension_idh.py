"""Extension: is IDH-mutant glioma spatially more or less organized than glioblastoma?

The authors released spot labels for GBM only. So we (1) label spots ourselves from expression,
using the authors' 14 metaprogram gene lists, (2) check those labels against the authors' labels
on the 13 GBM samples that are on Zenodo, and (3) compute spatial coherence the same way for the
13 GBM and 6 IDH-mutant sections, comparing at n = sections."""
import sys, glob, pathlib, re
import numpy as np, pandas as pd, h5py, scipy.sparse as sp
from scipy.stats import mannwhitneyu
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from coherence import read_positions, sample_coherence, filter_by_abundance

ROOT = pathlib.Path(__file__).resolve().parents[1]
UNP = ROOT / "data" / "unpacked"; OUT = ROOT / "results"; OUT.mkdir(exist_ok=True)
mp_genes = pd.read_csv(ROOT / "data" / "derived" / "metaprogram_genes.csv")
programs = sorted(mp_genes["mp"].unique())
auth = pd.read_csv(ROOT / "data" / "derived" / "mp_assign_124.csv")
auth["mp"] = auth["mp"].replace({"Chromatin.Reg": "chromatin.reg"})

def read_10x_h5(path):
    with h5py.File(path, "r") as f:
        g = f["matrix"]
        X = sp.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=g["shape"][:])
        genes = [x.decode() for x in g["features"]["name"][:]]
        bcs = [x.decode() for x in g["barcodes"][:]]
    return X.T.tocsr(), np.array(genes), np.array(bcs)  # spots x genes

def label_spots(X, genes):
    lib = np.asarray(X.sum(1)).ravel(); keep = lib >= 500
    Xn = sp.diags(1e4 / np.maximum(lib, 1)) @ X
    Xn.data = np.log1p(Xn.data)
    scores = {}
    mu = np.asarray(Xn.mean(0)).ravel()
    sd = np.sqrt(np.maximum(np.asarray(Xn.multiply(Xn).mean(0)).ravel() - mu**2, 1e-12))
    for p in programs:
        gi = np.where(np.isin(genes, mp_genes.loc[mp_genes.mp == p, "gene"]))[0]
        Z = (Xn[:, gi].toarray() - mu[gi]) / sd[gi]
        scores[p] = Z.mean(1)
    S = pd.DataFrame(scores)
    lab = S.idxmax(axis=1).where(keep)
    return lab

rows, all_scores, all_abund = [], {}, {}
for h5 in sorted(glob.glob(str(UNP / "*" / "*" / "*filtered_feature_bc_matrix.h5"))):
    if pathlib.Path(h5).name.startswith("._"): continue
    d = pathlib.Path(h5).parent
    group, name = d.parent.name.split("_", 1)
    name = name.replace("_", "")
    X, genes, bcs = read_10x_h5(h5)
    lab = pd.Series(label_spots(X, genes).to_numpy(), index=bcs)
    pf = glob.glob(str(d / "*tissue_positions_list.csv"))
    if not pf:  # the Zenodo zh1019inf archive has no positions file; use the authors' copy in Inputs.zip
        pf = [str(ROOT / "data" / "Inputs" / "general" / "GBM_data" / name / "outs" / "spatial" / "tissue_positions_list.csv")]
    pos = read_positions(pf[0])
    sc, ab = sample_coherence(pos, lab, programs, n_rand=100, seed=0)
    all_scores[name], all_abund[name] = sc, ab
    agree = np.nan
    a = auth[auth["sample"].str.lower() == name.lower()].set_index("barcode")["mp"]
    if len(a):
        common = a.index.intersection(lab.dropna().index)
        agree = float((a[common] == lab[common]).mean())
    rows.append({"sample": name, "group": "GBM" if group == "GBM" else "IDH-mutant",
                 "spots": int(lab.notna().sum()), "agreement_with_authors": agree})
    print(rows[-1])

info = pd.DataFrame(rows).set_index("sample")
scores = filter_by_abundance(pd.DataFrame(all_scores), pd.DataFrame(all_abund), 0.05)
scores.to_csv(OUT / "ext_coherence_own_labels.csv"); pd.DataFrame(all_abund).to_csv(OUT / "ext_abundance_own_labels.csv")
info["mean_coherence"] = scores.mean()
info.to_csv(OUT / "ext_sample_summary.csv")
g, i = info.loc[info.group == "GBM", "mean_coherence"], info.loc[info.group == "IDH-mutant", "mean_coherence"]
u = mannwhitneyu(g, i, alternative="two-sided")
print(info.round(3)); print(f"GBM median {g.median():.3f} (n={len(g)}), IDH-mutant median {i.median():.3f} (n={len(i)}), Mann-Whitney U={u.statistic:.1f}, p={u.pvalue:.3g}")
with open(OUT / "ext_test.txt", "w") as f:
    f.write(f"GBM median {g.median():.3f} (n={len(g)}); IDH-mutant median {i.median():.3f} (n={len(i)}); Mann-Whitney U={u.statistic:.1f}, two-sided p={u.pvalue:.3g}\n")
    f.write(f"Mean agreement of own labels with authors' labels (GBM): {info['agreement_with_authors'].mean():.3f}\n")

# Robustness: GBM has about twice the hypoxic (MES.Hyp) spots, and MES.Hyp is the most coherent MP.
# Re-test without it, and with only the malignant + immune/vascular MPs (the authors' Fig. 4B set).
with open(OUT / "ext_robustness.txt", "w") as f:
    for drop in [["MES.Hyp"], ["MES.Hyp", "Neuron", "Oligo", "Reactive.Ast", "Prolif.Metab"]]:
        m = scores.drop(index=drop).mean()
        g2, i2 = m[info.group == "GBM"], m[info.group == "IDH-mutant"]
        u2 = mannwhitneyu(g2, i2, alternative="two-sided")
        line = f"without {drop}: GBM median {g2.median():.3f}, IDH-mutant median {i2.median():.3f}, U={u2.statistic:.1f}, p={u2.pvalue:.3g}"
        print(line); f.write(line + "\n")
