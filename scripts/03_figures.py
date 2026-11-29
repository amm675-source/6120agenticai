"""Build the one-page figure panel for the report from results/*.csv."""
import pathlib, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
ROOT = pathlib.Path(__file__).resolve().parents[1]; R = ROOT / "results"; F = ROOT / "figures"; F.mkdir(exist_ok=True)
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})

c4 = pd.read_csv(R / "fig4C_mp_mean_coherence.csv", index_col=0)
b4 = pd.read_csv(R / "fig4B_sample_mean_coherence.csv", index_col=0)["mean_coherence"]
zone = pd.read_csv(R / "zone_fractions.csv", index_col=0).iloc[:, 0]
ext = pd.read_csv(R / "ext_sample_summary.csv", index_col=0)
own = pd.read_csv(R / "ext_coherence_own_labels.csv", index_col=0)
auth = pd.read_csv(R / "coherence_filtered.csv", index_col=0)

fig = plt.figure(figsize=(7.5, 10))
gs = fig.add_gridspec(3, 2, hspace=0.7, wspace=0.35)

ax = fig.add_subplot(gs[0, :])
ax.errorbar(range(len(c4)), c4["mean"], yerr=c4["sd"], fmt="o-", color="0.3", ecolor="0.6", capsize=2)
ax.set_xticks(range(len(c4))); ax.set_xticklabels(c4.index, rotation=45, ha="right")
ax.set_ylabel("Spatial coherence\n(mean ± SD over samples)"); ax.set_ylim(0, 1)
ax.set_title("A  Coherence by metaprogram, 26 GBM sections (reproduces Fig. 4C)", loc="left", fontweight="bold")

ax = fig.add_subplot(gs[1, 0])
ax.barh(range(len(b4)), b4.values, color="#4C72B0"); ax.set_yticks(range(len(b4))); ax.set_yticklabels(b4.index, fontsize=5)
ax.invert_yaxis(); ax.set_xlabel("Mean coherence (malignant + immune/vascular MPs)")
ax.set_title("B  Coherence by sample (Fig. 4B)", loc="left", fontweight="bold")

ax = fig.add_subplot(gs[1, 1])
z = zone.reindex(["struct", "Intermediate", "dis"])
ax.bar(["Structured", "Intermediate", "Disorganized"], z.values * 100, color=["#55A868", "#CCB974", "#C44E52"])
for i, v in enumerate(z.values * 100): ax.text(i, v + 1, f"{v:.1f}%", ha="center")
ax.set_ylabel("% of 60,189 spots"); ax.set_ylim(0, 60)
ax.set_title("C  Spots by zone (paper: ~48% structured)", loc="left", fontweight="bold")

ax = fig.add_subplot(gs[2, 0])
common = [s for s in own.columns if s in auth.columns]
xa = [auth[s].mean() for s in common]; ya = [own[s].mean() for s in common]
rho, p = spearmanr(xa, ya)
ax.scatter(xa, ya, s=14, color="0.3"); lim = [0, max(max(xa), max(ya)) * 1.1]; ax.plot(lim, lim, ":", color="0.6")
ax.set_xlabel("Mean coherence, authors' labels"); ax.set_ylabel("Mean coherence, our labels")
ax.set_title("D  Our labels vs authors' (13 GBM)", loc="left", fontweight="bold")
ax.text(0.03, 0.97, f"Spearman ρ = {rho:.2f} (p = {p:.1g})\nspot-label agreement {ext['agreement_with_authors'].mean():.0%}", transform=ax.transAxes, va="top")

ax = fig.add_subplot(gs[2, 1])
grp = [ext.loc[ext.group == g, "mean_coherence"].values for g in ["GBM", "IDH-mutant"]]
ax.boxplot(grp, widths=0.5, showfliers=False)
for i, v in enumerate(grp): ax.scatter(np.full(len(v), i + 1) + np.random.default_rng(0).uniform(-0.08, 0.08, len(v)), v, s=14, color=["#4C72B0", "#DD8452"][i], zorder=3)
ax.set_xticks([1, 2]); ax.set_xticklabels([f"GBM\n(n={len(grp[0])})", f"IDH-mutant\n(n={len(grp[1])})"])
ax.set_ylabel("Mean coherence per section")
t = open(R / "ext_test.txt").readline().split(";")[-1].strip()
ax.set_title("E  Extension: GBM vs IDH-mutant", loc="left", fontweight="bold")
ax.text(0.97, 0.97, t.replace(", two-sided", "\ntwo-sided"), transform=ax.transAxes, va="top", ha="right")

fig.savefig(F / "figure_page.png", dpi=200, bbox_inches="tight")
with open(R / "labels_vs_authors.txt", "w") as f: f.write(f"Spearman rho={rho:.3f}, p={p:.3g}, n={len(common)}\n")
print(rho, p)
