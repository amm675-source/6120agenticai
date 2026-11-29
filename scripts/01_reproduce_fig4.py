"""Reproduce Greenwald et al. 2024 Fig. 4A-C: spatial coherence of each metaprogram in 26 GBM samples,
from the authors' spot labels (Inputs/MP/mp_assign_124) and Visium spot positions.
Also reports the share of spots the authors call structured (Fig. 4D-E zones, from visium_metadata.csv)."""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from coherence import read_positions, sample_coherence, filter_by_abundance

ROOT = pathlib.Path(__file__).resolve().parents[1]
INP = ROOT / "data" / "Inputs"
OUT = ROOT / "results"; OUT.mkdir(exist_ok=True)

labels = pd.read_csv(ROOT / "data" / "derived" / "mp_assign_124.csv")
samples = [s.strip() for s in open(INP / "general" / "GBM_samples.txt") if s.strip()]
programs = sorted(labels["mp"].dropna().unique())

scores, abund = {}, {}
for i, s in enumerate(samples):
    pos = read_positions(INP / "general" / "GBM_data" / s / "outs" / "spatial" / "tissue_positions_list.csv")
    lab = labels[labels["sample"] == s].set_index("barcode")["mp"]
    sc, ab = sample_coherence(pos, lab, programs, n_rand=100, seed=i)
    scores[s], abund[s] = sc, ab
    print(f"{s}: {len(lab)} spots")

scores = pd.DataFrame(scores); abund = pd.DataFrame(abund)
filt = filter_by_abundance(scores, abund, 0.05)
scores.to_csv(OUT / "coherence_raw.csv"); abund.to_csv(OUT / "mp_abundance.csv"); filt.to_csv(OUT / "coherence_filtered.csv")

# Fig. 4C: mean +- sd across samples per metaprogram
fig4c = pd.DataFrame({"mean": filt.mean(axis=1), "sd": filt.std(axis=1), "n_samples": filt.notna().sum(axis=1)}).sort_values("mean", ascending=False)
fig4c.to_csv(OUT / "fig4C_mp_mean_coherence.csv"); print(fig4c.round(3))

# Fig. 4B: per-sample mean over malignant + immune/vascular MPs (authors exclude hypoxia, metabolism and normal brain)
excl = ["MES.Hyp", "Prolif.Metab", "Neuron", "Oligo", "Reactive.Ast"]
fig4b = filt.drop(index=[p for p in excl if p in filt.index]).mean().sort_values(ascending=False)
fig4b.to_csv(OUT / "fig4B_sample_mean_coherence.csv", header=["mean_coherence"]); print(fig4b.round(3))

# Structured vs disorganized spots (authors' saved zones)
meta = pd.read_csv(INP / "general" / "visium_metadata.csv")
zone = meta["org1"].value_counts(normalize=True)
zone.to_csv(OUT / "zone_fractions.csv"); print(zone.round(3))
