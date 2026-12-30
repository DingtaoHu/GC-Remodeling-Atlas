"""Generate small artificial inputs. No observed cohort data or identifiers."""
import numpy as np
import pandas as pd
from .composition import FOUR, FIVE, HP16


def make_inputs(folder, seed=2026):
    folder.mkdir(parents=True, exist_ok=False)
    rng = np.random.default_rng(seed)
    ids = [f'SIM{i:02d}' for i in range(38)]
    raw = rng.normal(size=(5, 24))
    bases = np.repeat(raw, 3, axis=1) * .044
    profiles, states, cells, modules = [], [], [], []
    epi_states = FOUR + ('Inflam-SPEM', 'Met-mucous/SPEM', 'EMT/AP', 'NAG-like', 'EEC-like')
    for j, sample in enumerate(ids):
        primary = j < 30
        ne = int(rng.integers(65, 125))
        nm = int(rng.integers(15, 240))
        # Labels and weights are purely artificial. No endpoint is simulated.
        fractions = rng.dirichlet([1, 1, 1, 1, 2, 1, 2, 3, 1])
        for lin, names, nums in [
            ('epithelial', epi_states, rng.multinomial(ne, fractions)),
            ('myeloid', FIVE + ('Other',), rng.multinomial(nm, rng.dirichlet([1]*5 + [8]))),
        ]:
            states.extend((sample, lin, state, n) for state, n in zip(names, nums))
        vec = bases[j % len(bases)] + rng.normal(scale=.025, size=bases.shape[1])
        profiles.append([sample, 'primary' if primary else 'metastasis', ne, *vec])
        if primary:
            exp = rng.gamma(shape=2, scale=.6, size=len(HP16))
            x = rng.poisson(exp, size=(ne, len(HP16)))
            lib = x.sum(axis=1) + rng.integers(900, 3000, size=ne)
            cells.extend([sample, f'C{k}', int(lib[k]), *x[k]] for k in range(ne))
            modules.append([sample, *rng.multinomial(500, rng.dirichlet([3, 2, 2, 2, 3]))])
    def write(name, rows, cols):
        pd.DataFrame(rows, columns=cols).to_csv(folder / name, index=False)
    write('states.csv', states, ['sample', 'lineage', 'state', 'n'])
    write('profiles.csv', profiles, ['sample', 'site', 'n_epi'] + [f'bin{i:02}' for i in range(72)])
    write('hp16.csv', cells, ['sample', 'cell', 'library', *HP16])
    write('stime.csv', modules, ['sample', 'I', 'II', 'III', 'IV', 'V'])
    y, x = np.mgrid[:112, :136]
    tissue = ((x-68)/64)**2 + ((y-56)/54)**2 < 1
    def bumps(centers):
        score = rng.uniform(.01, .28, size=x.shape)
        for a, b in centers:
            score += np.exp(-((x-a)**2 + (y-b)**2) / 140)
        return score[tissue]
    pd.DataFrame(dict(section='SIMULATED', x_um=x[tissue]*8, y_um=y[tissue]*8,
                      endo=bumps([(32, 48), (87, 73), (72, 16)]),
                      myeloid=bumps([(39, 44), (86, 67), (99, 36)]),
                      epithelial=bumps([(46, 50), (95, 55), (60, 88)]))).to_csv(
        folder/'grid.csv', index=False, float_format='%.7g')
    (folder/'SYNTHETIC.txt').write_text(
        'Artificial examples for software testing only. No study results.\n', encoding='utf-8')
