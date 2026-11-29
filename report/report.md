# Spatial coherence in glioblastoma: a reproduction and an extension to IDH-mutant glioma

**BME 6120, Project 4 (Agentic AI workshop)** · Anthony Lazaro Manliguez (amm675) and Mitaya La Pierre (mbl234) · December 2026
**Paper:** Greenwald AC, Galili Darnell N, Hoefflin R, et al. *Integrative spatial analysis reveals a multi-layered organization of glioblastoma.* Cell 187(10):2485–2501, 2024.
**Code and data:** [GitHub repository](https://github.com/amm675-source/6120agenticai) · all figures are on page 5.

> **DRAFT.** Text in [square brackets] must be written or checked by us. The syllabus requires each of us to give our own interpretation of the results, so those paragraphs are left empty on purpose.

## Section 1. Reproducing the spatial coherence analysis (Fig. 4A–C)

### Question and approach

Greenwald et al. profiled 26 glioblastoma (GBM) sections with 10x Visium and assigned every spot to one of 14 metaprograms (MPs), recurring expression programs such as hypoxia-associated mesenchymal (MES.Hyp), astrocyte-like (AC), OPC-like, NPC-like, macrophage and vascular. They then asked whether spots of the same MP sit next to each other more than chance, using a **spatial coherence score**: for each MP in each section, the mean number of a spot's six hexagonal neighbours that share its MP, rescaled so that 0 is the value after randomly shuffling spot positions and 1 is the value for a single compact patch of that size. MPs covering under 5% of a section's spots are left out.

We reproduced Figs. 4A–C from the authors' released spot labels (`Inputs.zip`, folder `MP/mp_assign_124`, 60,189 labelled spots) and the Visium spot coordinates. We ported the authors' R functions (`Module2_spatial_coherence_org_zones.R`: `neighbors_table_func`, `obs_program_spatial_score`, `one_val`, `zero_val`) to vectorized Python (`scripts/coherence.py`), keeping their choices: six hexagonal neighbours, 100 random shuffles of spot positions over the whole capture area, clipping to [0, 1], and the 5% abundance filter. The Python version runs all 26 sections in about 4 seconds; the original loops over spots one at a time. To check the port, we ran the authors' own R functions on two sections (MGH258, UKF243; `R/check_python_port.R`): the 24 MP scores agree within 0.003, which is the run-to-run noise from the random shuffles.

### Results

**Coherence differs strongly by MP (Fig. A).** MES.Hyp is by far the most coherent program (mean 0.69 ± 0.08 over 16 sections where it passes the filter), followed by normal-brain programs (Neuron 0.50, Oligo 0.34) and vascular spots (0.33). Most malignant programs sit in the middle (AC 0.28, OPC 0.31, NPC 0.27, MES 0.23), and the proliferative/metabolic program is the least coherent (0.09 ± 0.03), close to random. This matches the published Fig. 4C, where hypoxic regions are the most organized and proliferating cells the most scattered.

**Coherence differs strongly by section (Fig. B).** Averaging over the malignant and immune/vascular MPs (the set the authors use, which excludes hypoxia, metabolism and normal brain), sections range from 0.07 (UKF296) to 0.52 (UKF266), a seven-fold spread, consistent with the published Fig. 4B.

**About half of all spots are in structured zones (Fig. C).** Using the authors' saved zone calls (`visium_metadata.csv`), 47.6% of spots are structured, 24.4% intermediate and 28.0% disorganized. This matches the paper's ~48% of spots in structured regions. This number comes from the authors' saved zones; we did not rerun the sliding-window analysis that defines them (Figs. 4D–E).

### What did not reproduce, and why

- Our values match the published Fig. 4B–C and the ~48% structured figure; we found no MP or section that disagrees.
- The authors' code has placeholder paths (`"save_path"`) and refers to MPs by older names (`hypoxia`, `metabolism`); we mapped them to the released names (`MES.Hyp`, `Prolif.Metab`).
- Random shuffles make each score vary slightly from run to run; we fixed seeds.

### Our interpretation (Section 1)

*Anthony.* The results suggest that spatial organization in glioblastoma is not uniform across cell states, but instead reflects the distinct biological functions and microenvironments associated with different metaprograms. The particularly high coherence of MES.Hyp suggests that hypoxia-associated mesenchymal cells tend to occupy relatively localized regions, potentially reflecting the formation of hypoxic niches within the tumor. This makes biological sense because oxygen deprivation and the resulting metabolic stress are likely to be spatially concentrated in regions with limited vascular supply, encouraging nearby cells to adopt similar expression programs. In contrast, the low coherence of the proliferative/metabolic program suggests that proliferating cells are more diffusely distributed throughout the tumor rather than restricted to distinct spatial regions. The substantial variation in coherence between individual sections is also notable, suggesting that the degree of spatial organization may differ considerably between sections, even from the same patient. Overall, these findings support the idea that glioblastoma is composed of spatially distinct cellular environments rather than being a uniformly distributed population of malignant cells. This spatial heterogeneity may be important for understanding how different tumor regions contribute to disease progression and potentially respond differently to treatment.

[Mitaya: your own interpretation, 1 paragraph.]

## Section 2. Extension: is IDH-mutant glioma less spatially organized than glioblastoma?

### Question

The paper's coherence analysis covers GBM only, although the Zenodo release also has Visium data for IDH-mutant gliomas. IDH-mutant gliomas are lower grade and grow more slowly than GBM. **Does that come with a different degree of spatial organization?** This tests whether the paper's framework generalizes beyond the tumor type it was built on.

### Approach

The authors did not release spot labels for the IDH-mutant samples, so we labelled spots ourselves, in the same way for both tumor types:

1. For each section, normalize counts (counts per 10,000, log1p), z-score each gene across spots, and score each spot for each of the authors' 14 MPs as the mean z-score of that MP's genes (42–50 genes each, `MP/clean_spatial_gbm_metaprograms_124.rds`). Each spot gets its top-scoring MP; spots with under 500 counts are left unlabelled.
2. **Validate the labels** on the 13 GBM sections that are on Zenodo, against the authors' labels.
3. Compute spatial coherence with the same code as Section 1, for 13 GBM and 6 IDH-mutant sections (the 7th, BWH35A, is an empty archive).
4. Compare the mean coherence per section between groups with a two-sided Mann–Whitney U test. **The unit of n is the section**, not the spot: 13 vs 6.

### Results

**Our simple labels track the authors' (Fig. D).** Spot-level agreement is 76% on average (range 60–86% per section). More importantly for this question, mean coherence per section from our labels correlates closely with coherence from the authors' labels (Spearman ρ = 0.93, p = 5×10⁻⁶, n = 13), so our labelling preserves the between-section differences we want to compare.

**IDH-mutant sections are less spatially coherent than GBM (Fig. E).** Median mean coherence is 0.357 in GBM (n = 13, range 0.18–0.50) and 0.169 in IDH-mutant glioma (n = 6, range 0.11–0.36); Mann–Whitney U = 68, two-sided p = 0.009. Five of the six IDH-mutant sections fall below the GBM lower quartile.

**The difference is not only due to hypoxia.** GBM sections have about twice the share of MES.Hyp spots (11.0% vs 5.5%), and MES.Hyp is the most coherent program. Dropping MES.Hyp, the difference stays (median 0.283 vs 0.171, p = 0.017), and it also holds with only the malignant and immune/vascular MPs (0.297 vs 0.153, p = 0.013).

### Limitations

- The MP gene lists were defined in GBM. Some IDH-mutant cell states may fit them poorly, which could give noisier labels and lower coherence for technical rather than biological reasons. A label-noise control (for example, adding random label noise to GBM until agreement drops to a given level) would test this.
- Six IDH-mutant sections from one center: small n and possible batch effects.
- Our labelling is simpler than the authors' (they cluster within each sample and then map clusters to MPs), so absolute values are not comparable with Section 1; only the GBM-vs-IDH comparison, done the same way for both, is.

### Our interpretation (Section 2)

*Anthony.* The lower spatial coherence observed in IDH-mutant gliomas suggests that tumor grade and progression may be associated with differences in how cellular states become spatially organized within the tumor microenvironment. One possible explanation is that glioblastomas develop more pronounced regional differences in oxygen availability, nutrient supply, vascularization, and cellular stress as they grow aggressively. These conditions may promote the formation of distinct cellular niches, particularly hypoxia-associated mesenchymal regions, which were the most spatially coherent metaprogram in our GBM analysis. In comparison, the slower growth and generally less aggressive biology of IDH-mutant gliomas may result in fewer sharply defined microenvironmental gradients and therefore less spatial segregation of cellular programs. Importantly, the difference in coherence remained statistically significant even after excluding MES.Hyp, suggesting that hypoxia alone does not explain the observed distinction between tumor types. However, these findings should be interpreted cautiously because the IDH-mutant samples were limited in number and were classified using metaprogram gene signatures originally developed for GBM. Some IDH-mutant-specific cellular states may therefore not be adequately represented by our classification approach. Nevertheless, the results raise the possibility that spatial organization is not simply a feature of glioma tissue, but may also reflect differences in tumor biology and disease progression.

[Mitaya: your own interpretation, 1 paragraph.]

## Use of AI tools, collaboration and reproducibility

**AI use.** We used Claude (Anthropic) as an AI coding agent. It downloaded the data, wrote the download script, ported the authors' spatial coherence code from R to Python, ran the reproduction and the extension, made the figures and drafted the methods and results text. We checked the Fig. 4 results by hand against the published paper. The agent also cross-checked its Python port against the authors' own R functions on two sections (agreement within 0.003). Problems it hit along the way: the cloud machine first blocked the data hosts, one Zenodo archive (zh1019inf) lacked its spot-position file, so the authors' copy from Inputs.zip was used, and the authors' code used placeholder paths and older metaprogram names that had to be mapped by hand. The interpretation paragraphs are our own. Collaboration: [who did what; required by the syllabus]. Every number in this report is produced by `report.ipynb`, which runs `scripts/01_reproduce_fig4.py`, `02_extension_idh.py` and `03_figures.py` after `scripts/download_data.sh` and `R/00_export_inputs.R`. Data come from Zenodo record 12624860 (CC BY 4.0) and the authors' `Inputs.zip`; no data are committed to the repository.

<div class="pagebreak"></div>

## Figures

![Figure page](FIGURE)

**A.** Spatial coherence by metaprogram, mean ± SD across the 26 GBM sections where the MP covers ≥ 5% of spots (reproduces Fig. 4C). **B.** Mean coherence per section over malignant and immune/vascular MPs (Fig. 4B). **C.** Share of spots in the authors' structured, intermediate and disorganized zones. **D.** Mean coherence per GBM section from our expression-based labels vs from the authors' labels (13 Zenodo sections; dotted line y = x). **E.** Extension: mean coherence per section, GBM (n = 13) vs IDH-mutant glioma (n = 6); each dot is one section.
