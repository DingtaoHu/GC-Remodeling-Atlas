"""Figure 4: cohort-relative similarity between primary and metastatic CNV profiles.

These summaries can link specimens from different patients. Neither a high
score nor a large contribution establishes clonal ancestry or metastatic risk.
"""
from numbers import Integral

import numpy as np
import pandas as pd


def _indexed(frame, required, name):
    if not frame.columns.is_unique or not set(required).issubset(frame.columns):
        raise ValueError(f"{name} needs unique columns including {required}")
    ids = frame["sample"]
    if ids.isna().any() or ids.astype(str).str.strip().eq("").any():
        raise ValueError(f"{name} has missing or blank sample IDs")
    if ids.duplicated().any() or ids.astype(str).duplicated().any():
        raise ValueError(f"{name} must contain one row per sample")
    return frame.set_index("sample")


def _metrics(g, m):
    """Compute the five score components and projection for a pair of specimens."""
    g0, m0 = g - g.mean(), m - m.mean()
    denom = np.linalg.norm(g0) * np.linalg.norm(m0)
    pearson = np.clip(np.dot(g0, m0) / denom, -1, 1) if denom else 0.0
    cosine = np.clip(np.dot(g, m) / (np.linalg.norm(g) * np.linalg.norm(m)), -1, 1)
    projection = np.dot(g, m) / np.dot(m, m)
    alignment = 1.0 - min(np.linalg.norm(g - projection * m) / np.linalg.norm(g), 1.0)

    # A gain opposite a loss counts once in the union and never as a shared event.
    ga, ma = np.abs(g) > 0.03, np.abs(m) > 0.03
    shared = np.count_nonzero(ga & ma & (np.signbit(g) == np.signbit(m)))
    jaccard = shared / max(1, np.count_nonzero(ga | ma))
    coverage = shared / max(1, np.count_nonzero(ma))
    score = (0.30 * (pearson + 1) / 2 + 0.15 * (cosine + 1) / 2
             + 0.25 * jaccard + 0.20 * coverage + 0.10 * alignment)
    if projection < 0:
        score *= 0.5
    elif projection > 1.5:
        score *= 0.8
    return score, pearson, cosine, jaccard, coverage, projection, alignment


def compare_profiles(profiles, metadata, *, min_cells=30, top_k=8, equal_weight=False):
    """Score all eligible primary–metastasis pairs and summarize primary shares.

    profiles: one row per sample, with 'sample' and >=5 homologous, ordered
        genomic bins. Supply zero-centered CNV residuals already averaged over
        all epithelial cells of each specimen. Do not supply raw gene counts.
    metadata: unique 'sample', 'site' ('primary' or 'metastasis') and integer
        'n_epi' (cells averaged). Extra metadata rows are ignored.

    Returns (pairs, contributions). Rank starts at 1, breaking exact score
    ties by primary ID as text. Each metastasis assigns its unit weight to at
    most top_k primaries scoring >= half its maximum. Unselected pairs have
    weight 0. contribution_pct averages those weights across metastases using
    n_epi, or uniformly when equal_weight=True, and multiplies by 100.
    """
    for key, n in (("min_cells", min_cells), ("top_k", top_k)):
        if isinstance(n, bool) or not isinstance(n, Integral) or n < 1:
            raise ValueError(f"{key} must be a positive integer")
    if not isinstance(equal_weight, (bool, np.bool_)):
        raise ValueError("equal_weight must be boolean")
    x = _indexed(profiles, ["sample"], "profiles")
    meta = _indexed(metadata, ["sample", "site", "n_epi"], "metadata")
    if x.shape[1] < 5:
        raise ValueError("At least five CNV bins are required")
    if not x.index.isin(meta.index).all():
        raise ValueError("Every profile must have matching metadata")
    meta = meta.loc[x.index]
    if not meta["site"].isin(["primary", "metastasis"]).all():
        raise ValueError("site must be primary or metastasis")
    n = pd.to_numeric(meta["n_epi"], errors="coerce").to_numpy(dtype=float, na_value=np.nan)
    if not np.isfinite(n).all() or (n < 0).any() or (n != np.floor(n)).any():
        raise ValueError("n_epi must contain nonnegative integers")
    meta = meta.loc[n >= min_cells].copy()
    meta["n_epi"] = n[n >= min_cells]
    prim = sorted(meta.index[meta["site"] == "primary"], key=str)
    mets = sorted(meta.index[meta["site"] == "metastasis"], key=str)
    if not prim or not mets:
        raise ValueError("Need both primary and metastatic profiles after filtering")
    matrix = x.loc[prim + mets].to_numpy(dtype=float, na_value=np.nan)
    if not np.isfinite(matrix).all() or (np.linalg.norm(matrix, axis=1) == 0).any():
        raise ValueError("Eligible profiles must be finite and cannot be all zero")

    # One vector of shares per metastasis. Preserve every eligible primary,
    # including those that are never selected.
    G, M = matrix[:len(prim)], matrix[len(prim):]
    shares = np.zeros((len(mets), len(prim)))
    rows = []
    for i, m in enumerate(M):
        metrics = [_metrics(g, m) for g in G]
        scores = np.array([row[0] for row in metrics])
        if not np.isfinite(scores).all() or scores.max() <= 0:
            raise ValueError("A metastasis has no usable positive similarity score")
        order = np.argsort(-scores, kind="stable")
        ranks = np.empty(len(prim), dtype=int)
        ranks[order] = np.arange(1, len(prim) + 1)
        keep = (ranks <= top_k) & (scores >= 0.5 * scores.max())
        strength = np.maximum(scores, 0) ** 2 / np.log2(ranks + 2)
        shares[i, keep] = strength[keep] / strength[keep].sum()
        for j in order:
            rows.append((prim[j], mets[i], ranks[j], shares[i, j], *metrics[j]))
    pairs = pd.DataFrame(rows, columns=[
        "primary", "metastasis", "rank", "weight", "score", "pearson", "cosine",
        "jaccard", "coverage", "projection", "alignment",
    ])
    weights = None if equal_weight else meta.loc[mets, "n_epi"].to_numpy()
    pct = 100 * np.average(shares, axis=0, weights=weights)
    return pairs, pd.DataFrame({"sample": prim, "contribution_pct": pct})


def quadrants(frame):
    """Assign Q1 high/low, Q2 high/high, Q3 low/low or Q4 low/high.

    Supply one row per eligible primary. The cutoffs are the cohort median
    remodeling percentage and the 67th percentile of positive contributions
    (linear interpolation). Equality counts as high. The returned frame
    retains the cutoffs in attrs; save them separately if exporting to CSV.
    """
    keys = ["remodeling_pct", "contribution_pct"]
    if frame.empty or not frame.columns.is_unique or not set(keys).issubset(frame):
        raise ValueError(f"Expected a nonempty frame with {keys}")
    if "sample" in frame:
        _indexed(frame, ["sample"], "quadrant input")
    x, y = frame[keys].to_numpy(dtype=float, na_value=np.nan).T
    for values in (x, y):
        if not np.isfinite(values).all() or (values < 0).any() or (values > 100).any():
            raise ValueError("Percentages must be finite and between 0 and 100")
    if not (y > 0).any():
        raise ValueError("At least one positive contribution is required")
    a, b = float(np.median(x)), float(np.quantile(y[y > 0], 0.67))
    labels = np.where(x >= a, np.where(y >= b, "Q2", "Q1"), np.where(y >= b, "Q4", "Q3"))
    result = frame.assign(quadrant=labels)
    result.attrs.update(remodeling_cutoff=a, contribution_cutoff=b)
    return result
