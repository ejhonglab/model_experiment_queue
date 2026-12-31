#!/usr/bin/env python3
"""How a model KC's breadth depends on the odors it is computed over (Tom's question, 2026-12-31).

The breadth weighting of APL->KC scales a KC's weight by ((breadth + 1) / mean(breadth + 1))^2, with breadth the KC's
total spike count with APL off. This reads the saved APL-off runs (E134's and E136's, no simulation) of the family and of
the fitted model (E136's A1) and compares the breadth computed over each panel, and over groups of megamat's odors.
Every value is a mean over the wirings that have a run on every panel.

Writes to the shared directory's results/kc_breadth_by_panel/: panels.csv (each panel's distribution), panel_pairs.csv
(agreement between panels, and with the breadth of record that the fits use), odor_groups.csv (single odors within and
across groups) and leave_group_out.csv.

Usage: ./venv/bin/python analyses/kc_breadth_by_panel.py [--record-wirings real P3 M3]
(a wiring's breadth of record takes one simulation of about 1 min)
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

from data_prep.stage_population_data import CMIX_ODORS, KMIX_ODORS
from experiments import E160_coresponders as E160
from kcq import harness as H

MODELS = {'family': 'family', 'E136:A1': 'fitted model (A1)'}
INPUTS = ('apl16', 'megamat', 'validation2', 'mixtures')
GROUPS: Dict[str, Tuple[str, ...]] = {
    '2h, IaA, pa': ('2h', 'IaA', 'pa'), '2-but, eb, ep': ('2-but', 'eb', 'ep'),
    'alcohols': ('1-5ol', '1-6ol', '1-8ol'), 'aldehydes': ('6al', 't2h'), 'acids': ('aa', 'va'),
    'aromatics': ('benz', 'ms'), 'terpenoids': ('Lin', 'B-cit')}
# the fraction of KCs counted as the broadest
TOP = 0.1


def load_counts(job: Tuple[str, str]) -> Dict[Tuple[str, str, str], pd.DataFrame]:
    """(model, input, wiring) -> the saved APL-off spike counts (KCs x odors, abbreviated)."""
    model, inp = job
    runs = E160.setting_runs(model, inp, E160.WIRINGS)
    return {(model, inp, w): H.abbrev_columns(r.conditions['off']['spike_counts']) for w, r in runs.items()}


def record_breadth(wiring: str) -> Tuple[str, pd.Series]:
    """The breadth the fits use on a wiring (E83's `wiring_parts`: the earlier bouton base, APL16 odors, APL off)."""
    from experiments import E83_cross_wiring_fit as E83
    return wiring, E83.wiring_parts(wiring)['breadth']


def weight(b: np.ndarray) -> np.ndarray:
    """The factor on a KC's APL->KC weight."""
    return ((b + 1) / (b + 1).mean())**2


def agreement(m: np.ndarray) -> Dict[str, np.ndarray]:
    """Column-by-column agreement of breadths (KCs x sets): Pearson r of log(breadth + 1), and the fraction of the
    broadest KCs shared."""
    k = int(len(m) * TOP)
    t = np.zeros(m.shape)
    for j in range(m.shape[1]):
        t[np.argsort(-m[:, j], kind='stable')[:k], j] = 1
    return {'log_r': np.corrcoef(np.log(m + 1).T), 'top_shared': t.T @ t / k}


def panel_sets(c: Dict[str, pd.DataFrame]) -> Tuple[pd.DataFrame, pd.Series]:
    """The breadth over each panel (KCs x panels), and each panel's number of stimuli."""
    mega, apl = c['megamat'], c['apl16']
    sets = {'APL16': apl, 'megamat': mega, 'megamat, 5 not in APL16': mega[[o for o in mega if o not in apl]],
        'validation2': c['validation2'], 'kiwi mixtures': c['mixtures'][list(KMIX_ODORS)],
        'control mixtures': c['mixtures'][list(CMIX_ODORS)]}
    b = pd.DataFrame({k: v.to_numpy(float).sum(1) for k, v in sets.items()})
    n = pd.Series({k: v.shape[1] for k, v in sets.items()})
    pooled = ['APL16', 'megamat', 'validation2', 'kiwi mixtures', 'control mixtures']
    b['all panels'] = b[pooled].sum(axis=1)
    n['all panels'] = n[pooled].sum()
    return b, n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--record-wirings', nargs='*', default=['real', 'P3', 'M3'])
    args = ap.parse_args()
    counts = {}
    with ProcessPoolExecutor(8) as ex, ProcessPoolExecutor(3) as ex_rec:
        rec_jobs = ex_rec.map(record_breadth, args.record_wirings)
        for part in ex.map(load_counts, [(m, i) for m in MODELS for i in INPUTS]):
            counts.update(part)
        record = dict(rec_jobs)

    out = H.shared_dir() / 'results' / 'kc_breadth_by_panel'
    out.mkdir(parents=True, exist_ok=True)
    order = [o for g in GROUPS.values() for o in g]
    ix = {g: [order.index(o) for o in odors] for g, odors in GROUPS.items()}
    panels: List[dict] = []
    pairs: List[dict] = []
    groups: List[dict] = []
    left: List[dict] = []
    for model, label in MODELS.items():
        ws = [w for w in E160.WIRINGS if all((model, i, w) in counts for i in INPUTS)]
        for w in ws:
            c = {i: counts[model, i, w] for i in INPUTS}
            key = dict(model=label, wiring=w)
            b, n = panel_sets(c)
            for p in b:
                x = b[p].to_numpy()
                wt = weight(x)
                panels.append(dict(key, panel=p, n_stimuli=n[p], silent=(x == 0).mean(), median_spikes=np.median(x),
                    spikes_per_kc_and_stimulus=x.mean() / n[p],
                    top_weight_share=np.sort(wt)[-int(len(wt) * TOP):].sum() / wt.sum()))
            if w in record:
                kcs = c['apl16'].index.get_level_values('kc_id')
                r = record[w].reindex(kcs)
                assert r.notna().all()
                b['breadth of record'] = r.to_numpy(float)
            for stat, a in agreement(b.to_numpy()).items():
                pairs += [dict(key, statistic=stat, a=p, b=q, value=a[i, j])
                    for i, p in enumerate(b) for j, q in enumerate(b) if i < j]

            x = c['megamat'][order].to_numpy(float)
            for stat, a in agreement(x).items():
                groups += [dict(key, statistic=stat, a=g, b=h,
                    value=np.mean([a[i, j] for i in ix[g] for j in ix[h] if i != j])) for g in GROUPS for h in GROUPS]
            total = x.sum(1)
            for g in GROUPS:
                own = x[:, ix[g]].sum(1)
                a = agreement(np.column_stack([total, total - own, own]))
                left.append(dict(key, group=g, spike_share=own.sum() / total.sum(), silent=(own == 0).mean(),
                    group_vs_rest_log_r=a['log_r'][1, 2], group_vs_rest_top_shared=a['top_shared'][1, 2],
                    all_vs_without_log_r=a['log_r'][0, 1], all_vs_without_top_shared=a['top_shared'][0, 1]))

    pd.set_option('display.width', 200, 'display.max_columns', 20)
    for name, rows, by in (('panels', panels, ['model', 'panel']), ('panel_pairs', pairs, ['model', 'statistic', 'a', 'b']),
            ('odor_groups', groups, ['model', 'statistic', 'a', 'b']), ('leave_group_out', left, ['model', 'group'])):
        df = pd.DataFrame(rows)
        num = [k for k in df.columns if k not in by + ['wiring']]
        g = df.groupby(by, sort=False)
        res = g[num].mean().join(g['wiring'].nunique().rename('n_wirings')).reset_index()
        res.to_csv(out / f'{name}.csv', index=False)
        print(f'\n{name}\n{res.round(3).to_string()}')


if __name__ == '__main__':
    main()
