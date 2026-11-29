# BME 6120 Project 4: spatial coherence in glioblastoma

Reproduction and extension of **Greenwald et al. 2024, Cell 187(10):2485–2501**, *Integrative spatial analysis reveals a multi-layered organization of glioblastoma* ([authors' code](https://github.com/tiroshlab/Spatial_Glioma)).

- **Section 1, reproduction:** spatial coherence of 14 metaprograms in 26 GBM Visium sections (paper Fig. 4A–C), and the share of spots in structured zones.
- **Section 2, extension:** is IDH-mutant glioma (6 sections) less spatially coherent than GBM (13 sections)?

The report is in [`report/report.html`](report/report.html) and [`report/report.pdf`](report/report.pdf); its source is [`report/report.md`](report/report.md). All results and figures are compiled by [`report.ipynb`](report.ipynb).

Course materials from the template (assignment, candidate papers) are kept in [`docs/`](docs/) and [`bme6120-candidate-papers.md`](bme6120-candidate-papers.md).

## Rerun everything

```bash
pip install -r requirements.txt h5py gdown markdown        # Python 3.12+
bash scripts/download_data.sh      # ~0.5 GB from Zenodo + 6.07 GB Inputs.zip from Google Drive -> data/ (not committed)
Rscript R/00_export_inputs.R       # authors' .rds labels and gene lists -> data/derived/*.csv (R >= 4.3, base R only)
jupyter nbconvert --to notebook --execute --inplace report.ipynb   # runs scripts/01-03, writes results/ and figures/
python scripts/build_report.py     # report/report.html (+ PDF if Playwright is installed)
```

Optional, slow: `Rscript R/check_python_port.R MGH258` runs the authors' own R functions on one sample and writes `results/check_R_coherence.csv`, to compare with our Python port.

## Layout

| Path | What |
| --- | --- |
| `scripts/download_data.sh` | Lists the Zenodo record, downloads only the Visium archives, checks md5, downloads `Inputs.zip`, unpacks only the files used |
| `R/00_export_inputs.R` | Converts the authors' spot labels and metaprogram gene lists to CSV |
| `scripts/coherence.py` | Python port of the authors' spatial coherence score |
| `scripts/01_reproduce_fig4.py` | Section 1: coherence per MP and per sample from the authors' labels; zone fractions |
| `scripts/02_extension_idh.py` | Section 2: expression-based MP labels, validation against the authors' labels, GBM vs IDH-mutant test, robustness checks |
| `scripts/03_figures.py` | The one-page figure |
| `R/authors_Module2_spatial_coherence_org_zones.R` | Unmodified copy of the authors' Module 2, for reference |
| `R/check_python_port.R` | Runs the authors' R functions to cross-check the Python port |
| `results/` | All numbers in the report, as CSV/TXT |

## Data

Zenodo [record 12624860](https://zenodo.org/records/12624860) (CC BY 4.0): 13 `GBM_*` and 7 `IDHm_*` Visium archives (`IDHm_BWH35A` is empty). The authors' `Inputs.zip` on Google Drive holds their spot labels and zone calls for 26 GBM sections. Google Drive can refuse the file for up to 24 h after heavy use; retry later if so. No data are committed (see `.gitignore`).

## Software

Tested Nov 29, 2026 with Python 3.13 (numpy, pandas, scipy, h5py, matplotlib) and R 4.6.0 (base R for the export script). Random shuffles use fixed seeds.
