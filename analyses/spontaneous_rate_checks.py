#!/usr/bin/env python3
"""Can Hallem's spontaneous ORN rates stand in for the fitted gains by glomerulus, or for the KC breadth that weights
APL->KC? (Tom's question, 2026-12-31; checks 1 and 3 of notes/dec31_spontaneous_activity_planner.md; no simulation.)

- Check 1, gains: Spearman's correlation of each fitted log-gain profile (E190's and E193's fits to the flies as recorded)
  with the spontaneous rate, over the fitted glomeruli that have a measured rate, against shuffles of the rate's labels.
- Check 3, breadth: how much of log(1 + b) one number per KC explains (R^2 of a linear fit), the number being the sum over
  the KC's claws of its glomerulus's rate, or of its mean response over Hallem's 110 odors. A glomerulus outside Hallem's
  table takes the mean of the measured ones, as the model's rates do. b is the breadth the fits use
  (analyses/kc_breadth_weighting_report.py). Claw number and the APL16 input's own ORN strength are read beside.

The readings (GAIN_QUANTILE, R2_CANDIDATE, WIRINGS_NEEDED) are the planner's, committed before the first run.
Writes results/spontaneous_rate_checks/{gains,breadth}.csv and summary.json in the shared directory.

Usage: ./venv/bin/python -m analyses.spontaneous_rate_checks
"""
from __future__ import annotations

import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
import pandas as pd

from analyses.kc_breadth_weighting_report import family_run, permute_within, strata_groups
from kcq import harness as H

FITS = ('E190_glomerulus_apl_site_fits', 'E193_pooled_glomerulus_gains')
# the fits of gains by glomerulus to the flies as recorded
FIT_NAMES = {FITS[0]: ('aplbouton', 'boutonapl', 'aplkc', 'aplclaw', 'kcapl', 'joint', 'L0-joint', 'G-joint', 'ZQ4-joint'),
    FITS[1]: ('Pb', 'Pk', 'Pbk')}
N_DEALS = 10_000
N_PERM = 200
SEED = 0
# check 1 shows something if the largest |rho| is beyond this quantile of the deals' largest
GAIN_QUANTILE = 0.95
# check 3: a feature is a candidate basis at this R^2 or more, on this many of the 8 wirings
R2_CANDIDATE = 0.40
WIRINGS_NEEDED = 6


def hallem() -> Tuple[pd.Series, pd.Series]:
    """By glomerulus, Hallem's spontaneous rate (Hz) and mean evoked change over the 110 odors (Hz)."""
    from pyolfsysm import mb_model
    d = Path(mb_model.__file__).parent / 'data' / 'preprocessed_hallem'
    rate = pd.read_csv(d / 'hallem_sfr.csv', index_col='glomerulus').iloc[:, 0].astype(float)
    evoked = pd.read_csv(d / 'hallem_orn_deltas.csv', index_col='glomerulus').mean(axis=1)
    return rate, evoked


def gain_profiles() -> pd.DataFrame:
    """The fitted log-gains (glomeruli x '<experiment> <fit> <site>')."""
    out = {}
    for exp in FITS:
        fits = json.loads((H.shared_dir() / 'results' / exp / 'fits.json').read_text())['fits']
        for name in FIT_NAMES[exp]:
            if name not in fits:
                print(f'{exp}: no fit {name}; its fits: {sorted(fits)}')
                continue
            for key, x in zip(fits[name]['names'], fits[name]['x']):
                site, glom = key.rsplit(':', 1)
                out.setdefault(f"{exp.split('_')[0]} {name} {site}", {})[glom] = x
    return pd.DataFrame(out)


def rank_correlations(profiles: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Spearman's correlation of each column of `profiles` with each column of `x` (columns of x x profiles)."""
    def z(a):
        r = pd.DataFrame(a).rank().to_numpy()
        r = r - r.mean(axis=0)
        return r / np.sqrt((r**2).sum(axis=0))
    return z(x).T @ z(profiles)


def r_squared(feature: np.ndarray, y: np.ndarray) -> float:
    """The share of y's variance that a linear fit on one feature explains."""
    return float(np.corrcoef(feature, y)[0, 1]**2)


def claw_counts(wiring: str) -> pd.DataFrame:
    """KCs x glomeruli: the model's claws on a wiring."""
    meta = family_run('apl16', wiring).meta
    return pd.crosstab(np.asarray(meta['kc_of_claw']), np.asarray(meta['claw_glomerulus']).astype(str))


def main():
    out = H.shared_dir() / 'results' / 'spontaneous_rate_checks'
    out.mkdir(parents=True, exist_ok=True)
    rate, evoked = hallem()
    rng = np.random.default_rng(SEED)

    p = gain_profiles()
    p = p.loc[p.index.intersection(rate.index)]
    rows, summary = [], {}
    for name, x in (('spontaneous rate', rate), ('mean response, 110 odors', evoked)):
        v = x.reindex(p.index).to_numpy()
        rho = rank_correlations(p.to_numpy(), v[:, None])[0]
        deals = np.column_stack([rng.permutation(v) for _ in range(N_DEALS)])
        largest = np.abs(rank_correlations(p.to_numpy(), deals)).max(axis=1)
        rows += [dict(basis=name, profile=c, n_glomeruli=len(v), rho=r) for c, r in zip(p.columns, rho)]
        summary[f'gains, {name}'] = dict(n_profiles=len(rho), n_glomeruli=len(v), largest_abs_rho=float(np.abs(rho).max()),
            deals_median=float(np.median(largest)), deals_quantile=float(np.quantile(largest, GAIN_QUANTILE)),
            share_of_deals_as_large=float((largest >= np.abs(rho).max()).mean()),
            beyond=bool(np.abs(rho).max() > np.quantile(largest, GAIN_QUANTILE)))
    pd.DataFrame(rows).to_csv(out / 'gains.csv', index=False)

    kcs = pd.read_parquet(H.shared_dir() / 'results' / 'kc_breadth_weighting' / 'kc_table.parquet')
    panel = H.apl16_orn_deltas().mean(axis=1)
    wirings = list(kcs['wiring'].unique())
    with ProcessPoolExecutor(4) as ex:
        claws: Dict[str, pd.DataFrame] = dict(zip(wirings, ex.map(claw_counts, wirings)))
    rows = []
    for w in wirings:
        t = kcs[kcs['wiring'] == w].set_index('kc_id')
        c = claws[w].reindex(t.index)
        assert (c.sum(axis=1) == t['n_claws']).all()
        y = np.log1p(t['b'].to_numpy())
        groups = strata_groups(t['strata'])
        features = {'claw number': c.sum(axis=1),
            'spontaneous rate': c @ rate.reindex(c.columns).fillna(rate.mean()),
            'mean response, 110 odors': c @ evoked.reindex(c.columns).fillna(evoked.mean()),
            'mean response, 110 odors (0 where unmeasured)': c @ evoked.reindex(c.columns).fillna(0),
            "the APL16 input's own ORN strength": c @ panel.reindex(c.columns).fillna(0)}
        for name, f in features.items():
            f = f.to_numpy(float)
            null = [r_squared(f[permute_within(len(f), groups, rng)], y) for _ in range(N_PERM)]
            k = len(f) // 10
            broad, picked = (set(np.argsort(-a, kind='stable')[:k]) for a in (y, f))
            rows.append(dict(wiring=w, feature=name, r2=r_squared(f, y), sign=np.sign(np.corrcoef(f, y)[0, 1]),
                null_p95=np.quantile(null, 0.95), broadest_tenth_shared=len(broad & picked) / k))
    b = pd.DataFrame(rows)
    b.to_csv(out / 'breadth.csv', index=False)
    for name, g in b.groupby('feature', sort=False):
        summary[f'breadth, {name}'] = dict(r2_mean=g['r2'].mean(), r2_min=g['r2'].min(), r2_max=g['r2'].max(),
            null_p95_mean=g['null_p95'].mean(), wirings_beyond_null=int((g['r2'] > g['null_p95']).sum()),
            broadest_tenth_shared=g['broadest_tenth_shared'].mean(),
            candidate=bool((g['r2'] >= R2_CANDIDATE).sum() >= WIRINGS_NEEDED))
    summary['provenance'] = H.code_commits()
    (out / 'summary.json').write_text(json.dumps(summary, indent=1, default=str))
    print(json.dumps({k: v for k, v in summary.items() if k != 'provenance'}, indent=1, default=str))


if __name__ == '__main__':
    main()
