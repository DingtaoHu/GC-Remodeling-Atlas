"""Fig. 9 reference analysis for one prespecified pair and one epithelial map.

Inputs are already mapped scores, not raw transcripts. Circular shifts test a
spatial association within one section. The two P values are unadjusted and
cannot establish cellular colocalization or effects in independent patients.
"""

import numbers

import numpy as np
import pandas as pd
from scipy.ndimage import uniform_filter

_SCORES = ("endo", "myeloid", "epithelial")
_MAX_CELLS = 4_000_000
_MAX_SAMPLE = 80_000


def _coordinates(grid, step):
    required = ["x_um", "y_um", *_SCORES]
    if not isinstance(grid, pd.DataFrame) or not grid.columns.is_unique:
        raise ValueError("Supply one DataFrame with unique column names.")
    if not set(required).issubset(grid):
        raise ValueError(f"Required grid columns: {required}")
    if not 100 <= len(grid) <= _MAX_CELLS:
        raise ValueError("Supply between 100 and 4,000,000 tissue points.")
    identifiers = {"section", "slide", "sample", "specimen", "patient"}
    for col in grid.columns:
        if str(col).lower().removesuffix("_id") in identifiers:
            if grid[col].isna().any() or grid[col].nunique() != 1:
                raise ValueError(f"Expected a single section with one value of {col}.")
    data = grid[required].to_numpy(dtype=float, na_value=np.nan)
    if not np.isfinite(data).all() or (data[:, 2:] < 0).any():
        raise ValueError("Use finite coordinates and finite nonnegative scores.")
    origin = data[:, :2].min(axis=0)
    with np.errstate(over="ignore", invalid="ignore"):
        offsets = (data[:, :2] - origin) / step
    if offsets.max() >= _MAX_CELLS or not np.isfinite(offsets).all():
        raise ValueError("Grid too large. Check the coordinate units and step_um.")
    if not np.allclose(offsets, np.rint(offsets), rtol=0, atol=1e-6):
        raise ValueError("Coordinates must lie on a regular lattice with spacing step_um.")
    x, y = np.rint(offsets).astype(np.int64).T
    height, width = int(y.max()) + 1, int(x.max()) + 1
    if min(height, width) < 4 or height * width > min(_MAX_CELLS, 50 * len(data)):
        raise ValueError("Grid is too narrow, large or sparse for dense circular shifts.")
    if np.unique(y * width + x).size != len(data):
        raise ValueError("Duplicate grid positions. Aggregate upstream within one section.")
    return x, y, (height, width), origin, data[:, 2:].T


def _window_maps(grid, radius, step):
    x, y, shape, origin, scores = _coordinates(grid, step)
    side = 2 * radius + 1
    area = side * side
    if 0.15 * area > len(grid):
        raise ValueError("No window could reach 15% coverage at this radius.")
    field = np.zeros(shape, dtype=float)
    field[y, x] = 1
    counts = np.rint(uniform_filter(field, size=side, mode="constant") * area)
    valid = (field > 0) & (counts >= max(10, 0.15 * area))
    yy, xx = np.where(valid)
    if len(yy) < 100:
        raise ValueError("Need at least 100 eligible centers for the joint test.")
    windows = pd.DataFrame({
        "x_um": origin[0] + xx * step,
        "y_um": origin[1] + yy * step,
        "n_tissue": counts[valid].astype(int),
        "tissue_fraction": counts[valid] / area,
    })
    maps = []
    for name, values in zip(_SCORES, scores):
        if np.ptp(values) == 0:
            raise ValueError(f"{name} has no variation.")
        # Positive rescaling preserves ranks. Round numerical noise from the
        # sliding sums so that ties in piecewise-constant maps stay tied.
        field[y, x] = values / values.max()
        means = uniform_filter(field, size=side, mode="constant")[valid]
        means = np.round(means * area / counts[valid], decimals=12)
        if np.ptp(means) == 0:
            raise ValueError(f"{name} has no local variation at this radius.")
        reference = np.quantile(means, np.linspace(0, 1, 501))
        pct = np.minimum(np.searchsorted(reference, means, side="right") / 500, 1)
        image = np.full(shape, np.nan)
        image[valid] = pct
        windows[name + "_pct"] = pct
        maps.append(image)
    return windows, maps, yy, xx


def _hotspots(a, b):
    joint = np.sqrt(a * b)
    weaker = np.minimum(a, b)
    for q in (0.99, 0.985, 0.98, 0.97, 0.95, 0.93, 0.90):
        threshold = np.quantile(joint, q)
        for limit in ((0.80, 0.75, 0.70, 0.65, 0.60) if q > 0.90 else (0.0,)):
            chosen = (joint >= threshold) & (weaker >= limit)
            if chosen.sum() >= 100:
                if chosen.all():
                    raise ValueError("No hotspot contrast. Check score maps and ties.")
                return joint, chosen, q, threshold, limit
    raise ValueError("Fewer than 100 hotspots even at the 90th percentile.")


def _shift_test(name, image, y, x, fixed, minimum, shifts, rng):
    # Joint test samples the displaced myeloid map at endothelium positions.
    # Conditional test rolls only the epithelial map against fixed hotspots.
    pair = fixed is not None
    overlap = 100 if pair else 50
    height, width = image.shape
    observed = image[y, x]
    obs = np.sqrt(observed * fixed).mean() if pair else observed.mean()
    null = []
    used = set()
    direction = 1 if pair else -1
    for _ in range(shifts):
        dy = rng.integers(minimum[0], height - minimum[0])
        dx = rng.integers(minimum[1], width - minimum[1])
        v = image[(y + direction * dy) % height, (x + direction * dx) % width]
        ok = np.isfinite(v)
        if ok.sum() < overlap:
            continue
        used.add((dy, dx))
        null.append(np.sqrt(fixed[ok] * v[ok]).mean() if pair else v[ok].mean())
    null = np.asarray(null)
    mean = null.mean() if len(null) else np.nan
    return dict(test=name, n_points=len(y), observed=obs, null_mean=mean,
                enrichment=obs / mean if mean > 0 else np.nan,
                p_value=(1 + (null >= obs).sum()) / (1 + len(null)) if len(null) else np.nan,
                requested_shifts=shifts, valid_shifts=len(null), unique_shifts=len(used))


def spatial_test(grid, *, radius_um=64, step_um=8, shifts=500, seed=2026):
    """Test local joint enrichment and conditional epithelial enrichment.

    Supply a single section, one row per tissue point, with x_um, y_um and
    nonnegative endo, myeloid, epithelial scores. Omit off-tissue rows.
    Specify a section or sample column if available. Split sections upstream.
    Returns (eligible windows with percentiles on [0,1], two test summaries).

    Windows use square neighborhoods without wraparound. Circular shifts
    wrap within the rectangular bounding box, excluding missing tissue from
    each comparison. The joint statistic uses up to 80,000 sampled windows.
    The conditional statistic uses all fixed hotspots. No valid shifts gives
    NaN for null-dependent outputs. Inspect overlap and distinct shifts.

    This adaptation rejects duplicates and requires >=100 hotspot centers.
    On small demonstrations the original minimum offset max(4*r, 10) can
    allow only one translation. For axes with fewer than two choices, the
    minimum becomes one quarter of that axis (rounded down). The result
    flags this change. This function does not select pairs or adjust for
    multiple testing. Prespecify maps and correct for any wider screening.
    """
    for value in (radius_um, step_um):
        if not isinstance(value, numbers.Real) or isinstance(value, bool) or not np.isfinite(value) or value <= 0:
            raise ValueError("radius_um and step_um must be finite positive numbers.")
    for key, value, lower in (("shifts", shifts, 1), ("seed", seed, 0)):
        if not isinstance(value, numbers.Integral) or isinstance(value, bool) or value < lower:
            raise ValueError(f"{key} must be an integer >= {lower}.")
    r = float(radius_um) / float(step_um)
    if not np.isfinite(r) or r > _MAX_CELLS or r < 1 or abs(r - round(r)) > 1e-8:
        raise ValueError("radius_um must be a positive integer multiple of step_um.")
    radius = int(round(r))
    windows, (endo, myeloid, epithelial), y, x = _window_maps(grid, radius, step_um)
    joint, hot, q, threshold, limit = _hotspots(endo[y, x], myeloid[y, x])
    windows["joint"] = joint
    windows["hotspot"] = hot
    rng = np.random.default_rng(seed)
    take = rng.choice(len(y), _MAX_SAMPLE, replace=False) if len(y) > _MAX_SAMPLE else slice(None)
    base = max(4 * radius, 10)
    offsets = tuple(base if size >= 2 * base + 2 else size // 4 for size in endo.shape)
    results = pd.DataFrame([
        _shift_test("joint", myeloid, y[take], x[take], endo[y[take], x[take]],
                    offsets, shifts, rng),
        _shift_test("epithelial_at_hotspots", epithelial, y[hot], x[hot], None,
                    offsets, shifts, rng),
    ])
    return windows, results.assign(
        radius_um=radius_um, step_um=step_um, seed=seed,
        hotspot_quantile=q, joint_threshold=threshold, member_threshold=limit,
        min_offset_y_steps=offsets[0], min_offset_x_steps=offsets[1],
        small_grid_adjusted=offsets != (base, base),
    )
