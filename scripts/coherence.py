"""Spatial coherence score for Visium spots, after Greenwald et al. 2024 (Cell), Fig. 4A-C.

A Python re-implementation of the authors' R functions in
tiroshlab/Spatial_Glioma, Module2_spatial_coherence_org_zones.R
(neighbors_table_func, obs_program_spatial_score, one_val, zero_val).

For each metaprogram (MP) in a sample:
  obs  = mean number of the 6 hexagonal neighbours of an MP spot that carry the same MP
  one  = the value expected if all spots of that MP formed one compact hexagonal blob
  zero = mean of obs over `n_rand` random shuffles of spot positions over the whole capture area
  score = (clip(obs, zero, one) - zero) / (one - zero)   -> 0 = random, 1 = maximally coherent
"""
from __future__ import annotations

import numpy as np
import pandas as pd

# Visium hexagonal neighbours in (array_row, array_col) units
OFFSETS = [(-1, -1), (-1, 1), (0, -2), (0, 2), (1, -1), (1, 1)]
N_ROWS, N_COLS = 78, 128


def read_positions(path: str) -> pd.DataFrame:
    """Space Ranger tissue_positions_list.csv (no header): barcode, in_tissue, row, col, pxl_row, pxl_col."""
    pos = pd.read_csv(path, header=None)
    if not str(pos.iloc[0, 1]).isdigit():  # file with a header line
        pos = pd.read_csv(path)
    pos = pos.iloc[:, :4]
    pos.columns = ["barcode", "in_tissue", "row", "col"]
    return pos.set_index("barcode")


def _label_grid(rows, cols, codes) -> np.ndarray:
    g = np.full((N_ROWS, N_COLS), -1, dtype=np.int32)
    g[rows, cols] = codes
    return g


def _same_neighbour_mean(grid: np.ndarray, rows, cols, code: int) -> float:
    """Mean over the given spots of the number of neighbours whose label == code."""
    counts = np.zeros(len(rows))
    for dr, dc in OFFSETS:
        r, c = rows + dr, cols + dc
        ok = (r >= 0) & (r < N_ROWS) & (c >= 0) & (c < N_COLS)
        hit = np.zeros(len(rows), dtype=bool)
        hit[ok] = grid[r[ok], c[ok]] == code
        counts += hit
    return float(counts.mean())


def one_val(n: int) -> float:
    a = np.sqrt((4 * n) / (6 * np.sqrt(3)))
    return (6 * n - 12 * a - 6) / n


def sample_coherence(positions: pd.DataFrame, labels: pd.Series, programs: list[str],
                     n_rand: int = 100, seed: int = 0) -> tuple[pd.Series, pd.Series]:
    """Return (coherence score per MP, abundance per MP) for one sample.

    positions: index barcode, columns in_tissue,row,col (all capture spots)
    labels:    index barcode, value MP name (labelled in-tissue spots only)
    """
    rng = np.random.default_rng(seed)
    labels = labels.dropna()
    labels = labels[labels.index.isin(positions.index)]
    progs = sorted(set(programs))
    code_of = {p: i for i, p in enumerate(progs)}

    # one label per capture spot; -1 = unlabelled / off tissue
    all_codes = np.full(len(positions), -1, dtype=np.int32)
    idx = positions.index.get_indexer(labels.index)
    all_codes[idx] = labels.map(code_of).to_numpy()
    all_rows = positions["row"].to_numpy()
    all_cols = positions["col"].to_numpy()

    grid = _label_grid(all_rows, all_cols, all_codes)
    rand_grids = []
    for _ in range(n_rand):
        perm = rng.permutation(len(all_codes))  # labels travel with barcodes to random capture spots
        rand_grids.append((_label_grid(all_rows, all_cols, all_codes[perm]), perm))

    abundance = labels.value_counts(normalize=True).reindex(progs, fill_value=0.0)
    scores = {}
    for p in progs:
        k = code_of[p]
        sel = np.where(all_codes == k)[0]
        if len(sel) == 0:
            scores[p] = np.nan
            continue
        obs = _same_neighbour_mean(grid, all_rows[sel], all_cols[sel], k)
        zeros = []
        for g, perm in rand_grids:
            sel_r = np.where(all_codes[perm] == k)[0]
            zeros.append(_same_neighbour_mean(g, all_rows[sel_r], all_cols[sel_r], k))
        zero = float(np.mean(zeros))
        one = one_val(len(sel))
        obs = min(max(obs, zero), one)
        scores[p] = (obs - zero) / (one - zero) if one > zero else np.nan
    return pd.Series(scores), abundance


def filter_by_abundance(scores: pd.DataFrame, abundance: pd.DataFrame, min_frac: float = 0.05) -> pd.DataFrame:
    """Authors' filter: MPs covering < 5% of a sample's spots are set to NA."""
    return scores.where(abundance >= min_frac)
