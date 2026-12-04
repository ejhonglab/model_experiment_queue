#!/usr/bin/env python3
"""E164's part V, no simulation: an arm's change of the strength error at validation2's sets i and j, each set read by
its own flies on its own odors as E151 read them (experiment_priorities.md, E164, design item 6 and the class "found
again"; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-04 08:55; atlas's part, claimed
2026-12-04 09:18; code by atlas's session, claude-opus-5-5). hal's experiments/E164_apl_evenness_stages.py holds the
experiment's lock, arms and score; this module reads saved runs only.

What it reads. For each arm (E161's D2 and DL, and later any E164 arm whose validation2 change lies beyond the spread)
and each of its wirings: the arm's saved validation2 run and the family's (E161's `start_point`: the run every arm of
E161 started from), each read at set i and at set j by E151's `set_reading(set)` (the set's flies on its own odors set
the curve and the noise; strength a multiple of the mean over those odors) through E151's `read_run_at_set`; the
change is the arm's strength error minus the family's on the same wiring, and the arm's value the mean of the changes
over its wirings. The set's spread is E151's `set_spread`: the SD (ddof 1) over the family's eight wirings of its
strength error by the set's own reading. The six's sign is the sign of the arm's mean change at validation2's six as
E161 scored it (its score_panels.csv, strength, APL on).

The class (the entry's): "found again" if, in both sets, the change has the six's sign and exceeds the set's spread;
"the six's alone" if in neither; "in one set" otherwise. A description beside: every view's change, each wiring's
change and the share of wirings with the six's sign.

The identity: the family through this path returns E151's saved errors at sets i and j (views/errors.parquet, the
family, own odors, all flies) on all eight wirings within IDENTITY_TOL; a set whose identity fails gets no class.

Outputs (results/E164_apl_evenness_stages/): part_v_wirings.csv (per arm, set and wiring), part_v.csv (per arm and
set), part_v.json (the classes), provenance_part_v.json; every table has a `key` column of plain ASCII row names.

Usage (from the repository root):
    OMP_NUM_THREADS=4 nice -n 10 ./venv/bin/python -u -m experiments.E164_part_v --arms D2 DL
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from types import SimpleNamespace
from typing import Callable, Dict, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E164_apl_evenness_stages'
SETS: Tuple[str, ...] = ('i', 'j')
E161_ARMS: Tuple[str, ...] = ('D2', 'DL')
IDENTITY_TOL = 1e-9
VIEWS: Tuple[str, ...] = ('strength', 'sharing', 'breadth', 'all')
DIRS: Dict[str, Path] = {}       # 'results' in tests


def results_dir() -> Path:
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def wirings() -> Tuple[str, ...]:
    from experiments import E151_validation2_other_flies as P
    return tuple(P.WIRINGS)


# ---------------------------------------------------------------------------
# the runs

def family_run(wiring: str):
    """The family's saved validation2 run on a wiring (E161's `start_point`)."""
    from experiments import E161_kc_specific_gains as G
    return G.start_point(wiring, 'validation2')[1]


def e161_arm_run(arm: str, wiring: str):
    """An E161 arm's saved validation2 run on a wiring (E161's `load_variant_run`; None if absent)."""
    from experiments import E161_kc_specific_gains as G
    return G.load_variant_run(SimpleNamespace(arm=arm, panel='validation2', wiring=wiring))


# ---------------------------------------------------------------------------
# reading at a set

def view_values(scores) -> Dict[str, float]:
    """A read's errors by view from E151's `read_run_at_set` scores (PF.score_views' Score): each view's error
    (`views`) and all views together (`error`), as E151's errors table records them."""
    out = {v: float(scores.views[v]) for v in VIEWS if v != 'all' and v in scores.views}
    out['all'] = float(scores.error)
    return out


def set_errors(runs: Mapping[str, object], set_name: str, reading=None) -> pd.DataFrame:
    """Each run's errors at a set by its own reading: rows wiring and one column per view."""
    from experiments import E151_validation2_other_flies as P
    reading = reading if reading is not None else P.set_reading(set_name)
    rows = []
    for w, run in runs.items():
        if run is None:
            continue
        _, scores = P.read_run_at_set(run, w, reading)
        rows.append(dict(wiring=w, **view_values(scores)))
    return pd.DataFrame(rows)


def saved_family_errors(set_name: str) -> pd.DataFrame:
    """E151's saved errors of the family at a set (own odors, all flies), per wiring."""
    from experiments import E151_validation2_other_flies as P
    e = P.errors_table()
    x = e[(e['name'] == 'family') & (e['set'] == set_name) & (e['odors'] == P.OWN) & (e['half'] == P.HALF_ALL)]
    return x.drop_duplicates('wiring').set_index('wiring')[list(VIEWS)]


def spread(family: pd.DataFrame, view: str = 'strength') -> float:
    """E151's `set_spread` for a set: the SD (ddof 1) over the family's eight wirings of its error."""
    x = family.set_index('wiring')[view] if 'wiring' in family.columns else family[view]
    x = x.reindex(list(wirings()))
    if x.isna().any():
        return float('nan')
    return float(np.std(x.to_numpy(dtype=float), ddof=1))


# where each source's score keeps its held-out panels' values (score_panels.csv: arm, panel, views, condition, wiring,
# view_strength; the family's rows have arm 'family')
SOURCE_EXPERIMENTS: Dict[str, str] = {'E161': 'E161_kc_specific_gains', 'E164': EXPERIMENT}


def six_change(arm: str, source: str = 'E161') -> Tuple[float, int]:
    """The arm's mean change of the strength error at validation2's six as `source` scored it, and its sign (the
    source's score_panels.csv: strength, APL on, the arm minus the family on each of the arm's wirings)."""
    if source not in SOURCE_EXPERIMENTS:
        raise NotImplementedError(f'{source=}')
    d = pd.read_csv(H.results_dir(SOURCE_EXPERIMENTS[source]) / 'score_panels.csv')
    v = d[(d['panel'] == 'validation2') & (d['views'] == 'strength') & (d['condition'] == 'on')]
    p = v.pivot_table(index='wiring', columns='arm', values='view_strength')
    w = [x for x in wirings() if x in p.index and np.isfinite(p.loc[x, arm]) and np.isfinite(p.loc[x, 'family'])]
    c = float(np.mean([p.loc[x, arm] - p.loc[x, 'family'] for x in w]))
    return c, int(np.sign(c))


def classify(changes: Mapping[str, float], spreads: Mapping[str, float], sign: int) -> str:
    """The entry's class from each set's mean change and spread: 'found again' (both sets beyond their spread with the
    six's sign), 'the six's alone' (neither), 'in one set'."""
    hit = [np.isfinite(changes[s]) and np.isfinite(spreads[s]) and np.sign(changes[s]) == sign and
           abs(changes[s]) > spreads[s] for s in SETS]
    return 'found again' if all(hit) else ('the six\'s alone' if not any(hit) else 'in one set')


# ---------------------------------------------------------------------------
# the part

def part_v(arms: Sequence[str] = E161_ARMS, arm_run: Callable[[str, str], object] = e161_arm_run,
           source: str = 'E161', write: bool = True) -> dict:
    """Part V for `arms` (module docstring): the family's identity at each set first, then each arm's changes."""
    from experiments import E151_validation2_other_flies as P
    t0 = time.time()
    ws = wirings()
    fam_runs = {w: family_run(w) for w in ws}
    readings = {s: P.set_reading(s) for s in SETS}
    fam = {s: set_errors(fam_runs, s, readings[s]) for s in SETS}
    ident, ok = [], {}
    for s in SETS:
        saved = saved_family_errors(s)
        mine = fam[s].set_index('wiring')
        d = max(float(np.max(np.abs(mine[v].reindex(ws).to_numpy(float) - saved[v].reindex(ws).to_numpy(float))))
                for v in VIEWS)
        ok[s] = bool(np.isfinite(d) and d <= IDENTITY_TOL)
        ident.append(dict(key=f'identity__{s}', set=s, max_abs_diff=d, holds=ok[s], n_wirings=len(mine)))
    spreads = {s: spread(fam[s]) for s in SETS}
    per_w, per_arm, classes = [], [], {}
    for arm in arms:
        runs = {w: arm_run(arm, w) for w in ws}
        have = [w for w, r in runs.items() if r is not None]
        c6, sign = six_change(arm, source)
        means = {}
        for s in SETS:
            e = set_errors({w: runs[w] for w in have}, s, readings[s]).set_index('wiring')
            f = fam[s].set_index('wiring')
            ch = {v: (e[v] - f[v].reindex(e.index)) for v in VIEWS}
            for w in e.index:
                per_w.append(dict(key=f'{arm}__{s}__{w}', arm=arm, set=s, wiring=w,
                                  **{f'{v}': float(e.loc[w, v]) for v in VIEWS},
                                  **{f'family_{v}': float(f.loc[w, v]) for v in VIEWS},
                                  **{f'change_{v}': float(ch[v][w]) for v in VIEWS}))
            means[s] = float(ch['strength'].mean()) if len(e) else float('nan')
            share = float(np.mean(np.sign(ch['strength'].to_numpy(float)) == sign)) if len(e) else float('nan')
            per_arm.append(dict(key=f'{arm}__{s}', arm=arm, set=s, n_wirings=len(e), change_strength=means[s],
                                spread=spreads[s], six_change=c6, six_sign=sign,
                                beyond=bool(np.sign(means[s]) == sign and abs(means[s]) > spreads[s]),
                                share_six_sign=share, identity=ok[s],
                                **{f'change_{v}': float(ch[v].mean()) for v in VIEWS if v != 'strength'}))
        classes[arm] = (classify(means, spreads, sign) if all(ok.values()) and len(have) == len(ws)
                        else None)
    out = dict(classes=classes, identity=ident, spreads=spreads, source=source, arms=list(arms),
               seconds=round(time.time() - t0, 1))
    if write:
        d = results_dir()
        pd.DataFrame(per_w).to_csv(d / 'part_v_wirings.csv', index=False)
        pd.DataFrame(per_arm + ident).to_csv(d / 'part_v.csv', index=False)
        (d / 'part_v.json').write_text(json.dumps(out, indent=1, default=str))
        import socket
        prov = dict(script='experiments/E164_part_v.py', host=socket.gethostname().split('.')[0],
                    time=time.strftime('%Y-%m-%d %H:%M'), **H.code_commits())
        (d / 'provenance_part_v.json').write_text(json.dumps(prov, indent=1, default=str))
    return out


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--arms', nargs='+', default=list(E161_ARMS))
    a = ap.parse_args(argv)
    print(json.dumps(part_v(a.arms), indent=1, default=str), flush=True)


if __name__ == '__main__':
    main()
