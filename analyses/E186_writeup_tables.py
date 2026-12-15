"""The tables of E186's write-up (a plasticity rule for APL's weights onto the KCs), from saved reads and the score's
tables only (no simulation):
- the views: megamat's KC-soma population error split by view (strength, sharing, breadth), beside the error over every
  view that the shares of the weighting's work read, against all flies, per wiring on every wiring a name is read on;
  the error over every view is the root mean square of the three (checked, `views_rms`);
- the held-out half: megamat's stage error and its stages on T against E136's held-out half, which the entry puts
  beside the gate ("a class that differs there is a near-tie"), each arm classed by E136's `classify` on T against the
  family with the score's bars, its held-out panels as the score read them (score_panels*.csv) and its realism flags
  (score_apl16.csv); the score of record classes on T against all flies;
- G-A on M2 and M3 (its steady states on P3 and P4 did not settle, so the score, which reads an arm on all of T, leaves
  its two wirings out): their APL16 rows with the four bands (E136's `apl16_rows`) and their errors over every view at
  megamat's and the APL16 somata beside G-B's on the same wirings ((e), the experience).

Writes results/E186_apl_plasticity_rule/writeup_views.csv, writeup_t_held.csv, writeup_t_held_classes.csv,
writeup_ga_apl16.csv, writeup_experience_g.csv and writeup.json.

Usage (from the repository root):
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m analyses.E186_writeup_tables
"""
from __future__ import annotations

import argparse
import json
from typing import Dict, List, Mapping, Optional, Sequence

import numpy as np
import pandas as pd

from experiments import E186_apl_plasticity_rule as E

VIEWS = ('strength', 'sharing', 'breadth')
GA_WIRINGS = ('M2', 'M3')
SOMA_APL16 = ('apl16', 'apl16', 'on')


def views_rms(parts: Mapping[str, float]) -> float:
    """The error over every view from its three views: the root mean square of `parts`' VIEWS."""
    v = np.array([float(parts[k]) for k in VIEWS])
    return float(np.sqrt(np.mean(v ** 2)))


def soma_views(F, name: str, wirings: Sequence[str]) -> Optional[Dict[str, Dict[str, float]]]:
    """A name's megamat KC-soma population error per view and over every view ('all'), per wiring, against all flies
    (E136's `StageLoss` on the runs `megamat_runs` reads); None while a run is missing."""
    runs = F.megamat_runs(name, tuple(wirings), None)
    if runs is None:
        return None
    lock = F.R.require_lock()
    out = {}
    for view in (*VIEWS, None):
        flies = F.Flies(None, ['kc_soma'], views=None if view is None else (view,))
        vals = F.megamat_values(F.StageLoss(['kc_soma'], flies, lock, split=False)(runs), ['kc_soma'], tuple(wirings))
        out[view or 'all'] = {w: float(vals[w]['kc_soma']) for w in wirings}
    return out


def view_rows(name: str, vals: Mapping[str, Mapping[str, float]]) -> List[dict]:
    """`soma_views`' values as rows (name, wiring, the views, 'all', 'rms' of the three, their difference)."""
    rows = []
    for w in vals['all']:
        r = dict(name=name, wiring=w, **{v: vals[v][w] for v in VIEWS}, all=vals['all'][w])
        r['rms'] = views_rms(r)
        r['all_minus_rms'] = r['all'] - r['rms']
        rows.append(r)
    return rows


def class_row(name: str, rec: Mapping, on_t_all: Optional[Mapping]) -> dict:
    """One arm's class on T against the held-out half (E136's `classify` record `rec`) beside its class on T against
    all flies (score.json's 'on_T', or None), as a row; 'near_tie' where the two classes differ."""
    m = rec['megamat']
    row = dict(name=name, ref=m.get('ref'), arm=m.get('arm'), change=m.get('change'), se=m.get('se'),
               improves=bool(m.get('improves')), stage_worse=','.join(rec.get('stage_worse') or []),
               guard_worse=','.join(rec.get('guard_worse') or []), panel_worse=','.join(rec.get('panel_worse') or []),
               cls_held=rec.get('cls'), cls_all=(on_t_all or {}).get('cls'))
    for s, v in (rec.get('stages') or {}).items():
        row[f'{s}_change'] = v.get('change')
    row['near_tie'] = bool(row['cls_all'] is not None and row['cls_held'] != row['cls_all'])
    return row


def main(argv: Optional[Sequence[str]] = None) -> dict:
    argparse.ArgumentParser(description=__doc__.split('\n\n')[0]).parse_args(argv)
    out_dir = E.out_dir()
    score = json.loads((out_dir / 'score.json').read_text())
    lock = E.require_lock()
    if score.get('lock_sha256') != lock['sha256']:
        raise RuntimeError('score.json is of another lock')
    reads = E.lock_reads(lock)
    arms = [a for a in score['arms'] if a in set(reads.arm)]
    tags = set(reads.tag)
    panels = pd.read_csv(out_dir / 'score_panels.csv')
    g_panels = pd.read_csv(out_dir / 'score_panels_all_views.csv')
    apl = pd.read_csv(out_dir / 'score_apl16.csv')
    spreads, g_spreads = score['spreads'], score['spreads_all_views']
    vrows, hrows, crows = [], [], []
    with E._family_module() as F:
        stages = tuple(F.LOSS_STAGES)
        T = tuple(F.T_WIRINGS)
        n8 = len(F.WIRINGS)
        E.register_on_record(F)
        E.register_arms(F, arms)
        names = [F.FAMILY, *E.ON_RECORD, *arms]
        for v in names:
            ws = [w for w in F.WIRINGS if E.read_tag(v, 'megamat', w) in tags] if v in arms else list(F.WIRINGS)
            if ws:
                vals = soma_views(F, v, ws)
                if vals is not None:
                    vrows += view_rows(v, vals)
            print('views', v, len(ws), flush=True)
        mega, g_mega = {}, {}
        for v in names:
            sc = F.score_megamat(v, stages, 'held', T)
            gs = F.score_megamat(v, stages, 'held', T, views=None)
            if sc is None or gs is None:
                continue
            mega[v], g_mega[v] = F.megamat_values(sc, stages, T), F.megamat_values(gs, stages, T)
            for w, x in mega[v].items():
                hrows.append(dict(name=v, half='held', wiring=w, stage=x['stage'], **{s: x[s] for s in stages}))
        pv = {v: F.panel_values(panels, v) for v in mega}
        g_pv = {v: F.panel_values(g_panels, v) for v in mega}
        realism = {v: F.realism_of(apl[apl.name == v]) for v in mega}
        guard = dict(mega=g_mega, panels=g_pv, spreads=g_spreads)
        classes = {}
        for v in arms:
            if v not in mega:
                continue
            rec = F.classify(v, stages, mega, pv, spreads, realism, {}, None, guard, wirings=T)
            classes[v] = rec
            crows.append(class_row(v, rec, (score['classes'].get(v) or {}).get('on_T')))
        ga = F.apl16_rows('G-A') if 'G-A' in arms else pd.DataFrame()
        ga_panels = F.score_panels('G-A', views=None, wirings=GA_WIRINGS) if 'G-A' in arms else pd.DataFrame()
    views = pd.DataFrame(vrows)
    bad = views[views.all_minus_rms.abs() > 1e-9] if len(views) else views
    if len(bad):
        raise RuntimeError(f'the error over every view is not the root mean square of the three on {len(bad)} rows')
    E._write_csv(views, out_dir / 'writeup_views.csv')
    E._write_csv(pd.DataFrame(hrows), out_dir / 'writeup_t_held.csv')
    E._write_csv(pd.DataFrame(crows), out_dir / 'writeup_t_held_classes.csv')
    E._write_csv(ga, out_dir / 'writeup_ga_apl16.csv')
    exp_rows = []
    if len(ga_panels) and len(views):
        a16 = ga_panels[(ga_panels.input == SOMA_APL16[0]) & (ga_panels.panel == SOMA_APL16[1])
                        & (ga_panels.condition == SOMA_APL16[2])]
        gb16 = g_panels[(g_panels.arm == 'G-B') & (g_panels.input == SOMA_APL16[0])
                        & (g_panels.panel == SOMA_APL16[1]) & (g_panels.condition == SOMA_APL16[2])]
        for w in GA_WIRINGS:
            ma = views[(views.name == 'G-A') & (views.wiring == w)]['all']
            mb = views[(views.name == 'G-B') & (views.wiring == w)]['all']
            aa, ab = a16[a16.wiring == w]['error'], gb16[gb16.wiring == w]['error']
            if not (len(ma) and len(mb) and len(aa) and len(ab)):
                continue
            r = dict(wiring=w, megamat_soma_a=float(ma.iloc[0]), megamat_soma_b=float(mb.iloc[0]),
                     apl16_on_a=float(aa.iloc[0]), apl16_on_b=float(ab.iloc[0]), bar_megamat=g_spreads['kc_soma'],
                     bar_apl16_on=g_spreads['apl16/apl16/on'])
            r['differ'] = bool(abs(r['megamat_soma_a'] - r['megamat_soma_b']) > r['bar_megamat']
                               or abs(r['apl16_on_a'] - r['apl16_on_b']) > r['bar_apl16_on'])
            exp_rows.append(r)
    E._write_csv(pd.DataFrame(exp_rows), out_dir / 'writeup_experience_g.csv')
    summary = dict(
        views_T={v: {k: float(g[k].mean()) for k in (*VIEWS, 'all')}
                 for v, g in views[views.wiring.isin(T)].groupby('name')} if len(views) else {},
        views_eight={v: {k: float(g[k].mean()) for k in (*VIEWS, 'all')}
                     for v, g in views.groupby('name') if g.wiring.nunique() == n8}
        if len(views) else {},
        t_held={v: dict(stage=float(np.mean([x['stage'] for x in m.values()])),
                        **{s: float(np.mean([x[s] for x in m.values()])) for s in stages}) for v, m in mega.items()},
        t_held_classes={r['name']: {k: r[k] for k in ('change', 'se', 'cls_held', 'cls_all', 'near_tie')} for r in crows},
        ga_flags={str(r.wiring): (r.realism_flag if isinstance(r.realism_flag, str) else '') for r in ga.itertuples()}
        if len(ga) else {},
        experience_g=exp_rows, lock_sha256=lock['sha256'], time=E._now(), host=E._host(), **E._commits())
    E._write_json(out_dir / 'writeup.json', summary)
    return summary


if __name__ == '__main__':
    main()
