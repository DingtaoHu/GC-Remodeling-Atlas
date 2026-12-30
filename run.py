"""Run selected gastric atlas methods on CSV files. See README.md for input contracts."""
import argparse
import csv
import json
import platform
from pathlib import Path
from importlib.metadata import version

import pandas as pd
from gcatlas import __version__
from gcatlas.composition import summarize, hp16, stime_fraction, sensitivity, correlation
from gcatlas.cnv import compare_profiles, quadrants
from gcatlas.spatial import spatial_test
from gcatlas.demo import make_inputs


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as fp:
        header = next(csv.reader(fp), [])
    if not header or not all(header) or len(header) != len(set(header)):
        raise ValueError(f"{path.name}: empty or duplicated column header")
    strings = {k: str for k in ('sample', 'cell', 'section', 'site', 'state', 'lineage')}
    return pd.read_csv(path, dtype=strings, keep_default_na=False, encoding="utf-8-sig")


def analyze(source, output, *, shifts=500, radius=64, step=8, seed=2026, plots=True):
    if not source.is_dir():
        raise ValueError("Input directory not found")
    files = {p.stem for p in source.glob('*.csv')}
    known = {'states', 'profiles', 'hp16', 'stime', 'grid'}
    if files - known:
        raise ValueError("Unexpected CSV files. Use a dedicated input folder with only the documented tables.")
    if not files & known:
        raise ValueError("No recognized input CSV. See README.md")
    if 'hp16' in files and 'states' not in files:
        raise ValueError("hp16.csv requires states.csv")
    output.mkdir(parents=True, exist_ok=False)
    demo = (source / 'SYNTHETIC.txt').exists()
    if plots:
        from gcatlas.plots import comparison, spatial
    info = dict(version=__version__, synthetic=demo, inputs=sorted(files & known),
                python=platform.python_version(), versions={k: version(k) for k in
                ('numpy','pandas','scipy','matplotlib')}, seed=seed)
    def load(name):
        return read_csv(source / (name + '.csv'))
    def write(df, name):
        df.to_csv(output / (name + '.csv'), index=False, na_rep='NA')
    associations = []
    summary = profiles = None
    if 'states' in files:
        summary = summarize(load('states'))
        write(summary, 'composition')
    if 'profiles' in files:
        profiles = load('profiles')
        if any(c not in {'sample','site','n_epi'} and not c.startswith('bin') for c in profiles):
            raise ValueError('Prefix each residual column with bin. Remove other annotations.')
        meta = profiles[['sample','site','n_epi']]
        pairs, contrib = compare_profiles(profiles.drop(columns=['site','n_epi']), meta)
        write(pairs, 'cnv_pairs')
        write(contrib, 'contributions')
        if summary is not None and 'n_epi' in summary:
            primary = contrib.merge(summary, on='sample', how='left', validate='1:1')
            expected = meta.set_index('sample').n_epi
            if not primary.n_epi.eq(primary['sample'].map(expected)).all():
                raise ValueError("Eligible primary specimens and epithelial counts must agree across files")
            primary = quadrants(primary)
            info['cutoffs_pct'] = primary.attrs.copy()
            write(primary, 'quadrants')
            associations.append(correlation(primary, 'remodeling_pct', 'contribution_pct'))
            if 'myeloid_pct' in primary:
                write(sensitivity(primary), 'recovery')
                associations.append(correlation(primary, 'myeloid_pct', 'contribution_pct'))
            if plots:
                comparison(primary, output / 'specimens', demo=demo)
    if 'stime' in files:
        stime = stime_fraction(load('stime'))
        write(stime, 'stime_fractions')
    if 'hp16' in files:
        cells = load('hp16')
        if profiles is not None:
            site = cells['sample'].map(profiles.set_index('sample').site)
            if site.eq('metastasis').any():
                raise ValueError('hp16.csv should contain primary tumors only')
        hp = hp16(cells, summary)
        if 'stime' in files:
            hp = hp.merge(stime, on='sample', how='left', validate='1:1')
            if hp.stime_iii_v_pct.isna().any():
                raise ValueError('Missing STIME counts for HP16 sample(s)')
            associations.append(correlation(hp, 'Epi_HP_index', 'stime_iii_v_pct'))
        write(hp, 'epithelial_scores')
    if associations:
        write(pd.DataFrame(associations), 'correlations')
    if 'grid' in files:
        w, tests = spatial_test(load('grid'), radius_um=radius, step_um=step, shifts=shifts, seed=seed)
        write(w, 'windows')
        write(tests, 'spatial_tests')
        if plots:
            spatial(w, output / 'niche', demo=demo, step=step)
    if demo:
        (output / 'SYNTHETIC.txt').write_text('All outputs in this run are synthetic.\n', encoding='utf-8')
    (output/'run.json').write_text(json.dumps(info, indent=2, allow_nan=False)+'\n', encoding='utf-8')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument('--demo', action='store_true', help='create a fully synthetic worked example')
    mode.add_argument('--input', type=Path, help='folder containing one or more input tables')
    ap.add_argument('--out', type=Path, required=True, help='new directory, never overwritten')
    ap.add_argument('--radius', type=float, default=64, help='spatial half-width in micrometers')
    ap.add_argument('--step', type=float, default=8, help='grid spacing in micrometers')
    ap.add_argument('--shifts', type=int, default=500)
    ap.add_argument('--seed', type=int, default=2026)
    ap.add_argument('--no-plots', action='store_true')
    args = ap.parse_args()
    folder = args.out
    try:
        if args.demo:
            args.out.mkdir(parents=True, exist_ok=False)
            make_inputs(args.out/'inputs', seed=args.seed)
            args.input, folder = args.out/'inputs', args.out/'results'
        analyze(args.input, folder, shifts=args.shifts, radius=args.radius,
                step=args.step, seed=args.seed, plots=not args.no_plots)
    except (ValueError, KeyError, OSError) as err:
        ap.exit(2, f"Stopped: {err}. Use a new output directory for each run.\n")
    print(f"Completed. See {folder}/run.json")


if __name__ == '__main__':
    main()
