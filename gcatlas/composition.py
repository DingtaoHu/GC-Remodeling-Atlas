"""Specimen-level measures in Figs. 3, 6 and 8. Input states are annotations."""
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, false_discovery_control, spearmanr

FOUR = ("Gastric-SPEM/IM trans", "Regen-inflam", "IM-stem", "Inflam-invasive")
SIX = FOUR + ("Inflam-SPEM", "Met-mucous/SPEM")
FIVE = ("Mph_CCL3L1", "Mph_SPP1", "Neu_GPNMB", "Neu_STAB1", "Neu_TNFSF10")
HP16 = ("ATP1B1", "PIGR", "LIPH", "ZC3H11A", "FKBP2", "NR0B2", "REG1A", "GPX1",
        "FOXA1", "AADAC", "LGALS3BP", "GPT", "TSPAN8", "SCP2", "BPIFB1", "BCL2L15")


def _keys(df, fields):
    if df.empty or not df.columns.is_unique or not set(fields).issubset(df):
        raise ValueError(f"Need nonempty data with {fields}")
    for c in fields:
        v = df[c].astype('string')
        if v.isna().any() or (v.str.strip() != v).any() or (v == '').any():
            raise ValueError(f"Blank value or surrounding whitespace in {c}")
    if df.duplicated(fields).any():
        raise ValueError(f"Duplicate rows for {fields}")


def _counts(frame, columns):
    if not set(columns).issubset(frame):
        raise ValueError(f"Required counts: {columns}")
    a = frame[list(columns)].to_numpy(dtype=float)
    if not np.isfinite(a).all() or (a < 0).any() or (a != np.floor(a)).any():
        raise ValueError("Use finite, nonnegative integer counts")
    return a


def summarize(counts, *, epithelial=FOUR, myeloid=FIVE):
    """Long-form state counts to separate lineage denominators, one row per specimen.

    Include ALL states of each supplied lineage. Omitted lineages are missing.
    Custom label sets affect remodeling_pct and myeloid_pct. Other columns
    (e.g. six_pct) always use the named gastric reference labels.
    """
    _keys(counts, ['sample', 'lineage', 'state'])
    if not counts.lineage.isin(['epithelial', 'myeloid']).all():
        raise ValueError("lineage must be epithelial or myeloid")
    c = counts.assign(n=_counts(counts, ['n']).ravel())
    out = pd.DataFrame(index=pd.Index(sorted(c['sample'].unique()), name='sample'))
    for family, states, label, prefix in [('epithelial', epithelial, 'remodeling_pct', 'epi'),
                                           ('myeloid', myeloid, 'myeloid_pct', 'myeloid')]:
        d = c.loc[c.lineage == family]
        if d.empty:
            continue
        if isinstance(states, str) or not len(states) or len(set(states)) != len(states):
            raise ValueError("Pass distinct target states as a sequence")
        mat = d.pivot(index='sample', columns='state', values='n').fillna(0)
        total = mat.sum(axis=1)
        if not mat.columns.isin(states).any():
            raise ValueError(f"No {family} targets matched. Check labels and explicit zeros.")
        def amount(labels):
            return mat.loc[:, mat.columns.isin(labels)].sum(axis=1)
        out['n_' + prefix] = total.astype(int)
        out[label] = 100 * amount(states) / total.replace(0, np.nan)
        if family == 'epithelial':
            out['six_pct'] = 100 * amount(SIX) / total.replace(0, np.nan)
            denom = amount(FOUR + ('EMT/AP',)).replace(0, np.nan)
            out['restricted_pct'] = 100 * amount(FOUR) / denom
        else:
            out['spp1_pct'] = 100 * amount(['Mph_SPP1']) / total.replace(0, np.nan)
    return out.reset_index()


def hp16(cells, summary):
    """Fig. 6: primary tumors only. Count each epithelial cell once.

    'library' is total raw counts over the full transcriptome of that cell.
    All HP16 genes must be present, including true zeros. The four-state
    remodeling index and the composite Epi_HP_index are different quantities.
    """
    _keys(cells, ['sample', 'cell'])
    _keys(summary, ['sample'])
    if not {'six_pct', 'n_epi'} <= set(summary):
        raise ValueError("Run summarize with gastric epithelial states first")
    x = _counts(cells, HP16)
    lib = _counts(cells, ['library']).ravel()
    if (lib <= 0).any() or (lib < x.sum(axis=1)).any():
        raise ValueError("Full library sizes must be positive and cover the HP16 counts")
    lognorm = np.log1p(x * (10000.0 / lib[:, None]))
    raw = pd.DataFrame(dict(sample=cells['sample'].to_numpy(), hp16_median=lognorm.mean(axis=1),
                            lgals3bp_median=lognorm[:, HP16.index('LGALS3BP')]))
    grouped = raw.groupby('sample', observed=True)
    agg = grouped.median().assign(measured=grouped.size()).reset_index()
    m = agg.merge(summary[['sample', 'six_pct', 'n_epi']], how='left', on='sample', validate='1:1')
    if len(m) < 2 or not m.measured.eq(m.n_epi).all() or m['six_pct'].isna().any():
        raise ValueError("Supply all epithelial cells for each of at least two matched primary tumors")
    cols = ['hp16_median', 'six_pct', 'lgals3bp_median']
    values = m[cols].to_numpy(float)
    z = (values - values.mean(axis=0)) / (values.std(axis=0) + 1e-9)
    m['Epi_HP_index'] = z.mean(axis=1)
    return m.drop(columns='measured')


def correlation(df, x, y):
    """Descriptive two-sided specimen-level Spearman test on complete observations."""
    vals = df[[x, y]].dropna().astype(float)
    r, p = np.nan, np.nan
    if len(vals) >= 3 and (vals.nunique() > 1).all():
        r, p = spearmanr(vals[x], vals[y])
    return dict(feature_x=x, feature_y=y, n=len(vals), rho=r, p_nominal=p)


def sensitivity(primary, thresholds=(1, 20, 50, 100)):
    """Q4 vs Q1 five-state fraction, BH across eligible recovery thresholds only."""
    _keys(primary, ['sample'])
    rows = []
    for cutoff in thresholds:
        d = primary.loc[primary.n_myeloid >= cutoff].dropna(subset=['myeloid_pct'])
        a, b = [d.loc[d.quadrant == q, 'myeloid_pct'] for q in ('Q4', 'Q1')]
        p = np.nan
        if min(len(a), len(b)) >= 3:
            p = mannwhitneyu(a, b, alternative='two-sided', method='asymptotic',
                             use_continuity=True).pvalue
        rows.append(dict(min_myeloid=cutoff, n_Q4=len(a), n_Q1=len(b),
                         mean_Q4_pct=a.mean(), mean_Q1_pct=b.mean(),
                         diff_pp=a.mean()-b.mean(), p_value=p))
    result = pd.DataFrame(rows)
    use = result.p_value.notna()
    result['q_within_example'] = np.nan
    if use.any():
        result.loc[use, 'q_within_example'] = false_discovery_control(result.loc[use, 'p_value'])
    return result


def stime_fraction(modules):
    """Preassigned counts, excluding cells without a module. No module discovery."""
    _keys(modules, ['sample'])
    counts = _counts(modules, ['I', 'II', 'III', 'IV', 'V'])
    totals = counts.sum(axis=1)
    if (totals == 0).any():
        raise ValueError("Each included specimen must have assigned cells")
    return pd.DataFrame(dict(sample=modules['sample'], n_assigned=totals,
                             stime_iii_v_pct=100 * counts[:, 2:].sum(axis=1) / totals))
