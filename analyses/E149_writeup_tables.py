"""The tables of E149's write-up (the megamat fits' picks under strength and sharing read where they were not fitted),
from the files its parts wrote to results/E149_two_view_picks/: the lock (the picks, the prediction, the revisions);
step 0's step0.json, step0_identities.csv, step0_probe.csv, step0_e145_classes.csv, step0_settings_summary.csv,
step0_every_split_summary.csv; the reads' rows (reads_*.csv); the score's classes.json and score_*.csv. No simulation and
no fit. It runs before the reads exist (each table that waits says so) and fully once they are in.

Writes writeup_tables.md and writeup_values.csv (the same numbers, long: arm, stage, panel, condition, half, statistic,
value, via E136's Values; the arm is a pick, a cell, a set of the saved settings or 'family') beside the parts' files.

Usage (from the repository root): ./venv/bin/python -m analyses.E149_writeup_tables [--score-dir <dir>]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, List, Mapping, Optional

import numpy as np
import pandas as pd

from analyses import E136_writeup_tables as W
from experiments import E149_two_view_picks as P

STAGES = W.STAGES
STAGE_NAMES = W.STAGE_NAMES
PANEL_NAMES = W.PANEL_NAMES
FACTORS = P.COORDS
FACTOR_NAMES = {'aplpn': 'APL→bouton', 'kckc': 'KC–KC', 'inhadd': 'additive term', 'inhsc': 'gain on pn_inhsc'}
LOSS_NAMES = {'L1': "L1's pick", 'L0': "F's L0 pick", 'L0_stopped': 'the strength pick stopped early'}
CELL_NAMES = {'A1': 'A1 (S, half a)', 'X': 'X (T, half b)', 'F': 'F (S, half b)', 'W': 'W (T, half a)'}
_f, _mr, _yn = W._f, W._mr, W._yn


def _rng(x, fmt: str = '.3f') -> str:
    x = pd.Series(x, dtype=float).dropna()
    if not len(x):
        return '–'
    lo, hi = _f(x.min(), fmt), _f(x.max(), fmt)
    return lo if lo == hi else f'{lo} to {hi}'


def _truth(v) -> bool:
    return str(v) in ('True', '1', '1.0', 'true')


def _waits(what: str) -> List[str]:
    return [f'*Waits: {what}.*', '']


# ---------------------------------------------------------------------------
# inputs

def _rd(p: Path) -> pd.DataFrame:
    return pd.read_csv(p, float_precision='round_trip') if p.exists() else pd.DataFrame()


def load(score_dir: Path) -> dict:
    """Everything the tables read from `score_dir` (no other folder)."""
    d = {n: _rd(score_dir / f'{n}.csv') for n in (
        'step0_identities', 'step0_probe', 'step0_e145_classes', 'step0_settings_summary', 'step0_every_split_summary',
        'score_megamat', 'score_panels', 'score_panels_all_views', 'score_apl16', 'score_sites', 'score_without_aa',
        'score_views', 'score_stage_table_saved', 'score_beside_extended')}
    for n in ('lock', 'step0', 'classes', 'prediction', 'provenance_score', 'provenance_step0'):
        d[n] = W._read_json(score_dir / f'{n}.json')
    fs = [pd.read_csv(f) for f in sorted(score_dir.glob('reads_*.csv'))]
    d['reads'] = pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last') if fs else pd.DataFrame()
    return d


def picks_of(d: dict) -> Dict[str, P.Pick]:
    return {r['name']: P._pick_of(r) for r in (d['lock'] or {}).get('picks') or []}


def recs(d: dict) -> Dict[str, dict]:
    return (d['classes'] or {}).get('picks') or {}


# ---------------------------------------------------------------------------
# step 0

def picks_table(d: dict, V: W.Values) -> List[str]:
    """The picks as the lock fixes them: their evaluation, the four factors (× the family's), the PN terms, where each
    is read and in which step."""
    ps = picks_of(d)
    if not ps:
        return _waits('the lock')
    L = ["The picks (the lock's, from E148's losses_picks.csv and the cells' fit histories). Factors as multiples of the "
         "family's; pn_inhadd and pn_inhsc absolute; read on the cell's four read wirings against its read half.", '',
         '| pick | cell | what | eval | ' + ' | '.join(FACTOR_NAMES[f] for f in FACTORS) +
         ' | pn_inhadd | pn_inhsc | read on | half | step |', '|---|---|---|---:|' + '---:|' * len(FACTORS) +
         '---:|---:|---|---|---|']
    for p in ps.values():
        fac = p.factors
        L.append(f"| {p.name} | {CELL_NAMES[p.cell]} | {LOSS_NAMES[p.loss]} | {p.eval} | " +
                 ' | '.join(('×' + _f(fac[f], '.3f')) for f in FACTORS) +
                 f" | {_f(p.pn_kws.get('pn_inhadd'), '.0f')} | {_f(p.pn_kws.get('pn_inhsc'), '.0f')} | "
                 f"{', '.join(p.read)} | {p.read_half} | {', '.join(str(s) for s in p.steps)} |")
        for f in FACTORS:
            V.add(p.name, 'megamat', f'factor_{f}', fac[f], half='all', condition='pick')
        V.add(p.name, 'megamat', 'pn_inhadd', p.pn_kws.get('pn_inhadd'), half='all', condition='pick')
    return L + ['']


def step0_tables(d: dict, V: W.Values) -> List[str]:
    """Step 0: the picks against E148's table, the probe's rows, E145's four classes by this score's path."""
    L = []
    pid = d['step0_identities']
    if not len(pid):
        return _waits('step 0 (--part step0)')
    L += ["The picks against E148's table, recomputed from the rescore tables (the held evaluation with the lowest L1 and "
          "L0 against the fit half of E136's split; the strength pick stopped early; megamat's part of \"holds\" at L1's "
          "pick).", '', '| cell | what | recomputed | E148 / the probe | passed |', '|---|---|---:|---:|---|']
    for r in pid.itertuples():
        L.append(f'| {r.cell} | {r.what} | {r.got} | {r.e148} | {_yn(_truth(r.passed))} |')
    pr = d['step0_probe']
    if len(pr):
        L += ['', "The entry's probe (on each fit's searched wirings, the wirings' mean views, against the half the fit "
              "did not see): the family (evaluation 0), L0's pick and L1's pick, as printed and as reproduced.", '',
              '| statistic | cell | family | L0 pick | L1 pick | printed | reproduced |', '|---|---|---:|---:|---:|---|---|']
        for r in pr.itertuples():
            L.append(f'| {r.statistic} | {r.cell} | {_f(r.family)} | {_f(r.l0_pick)} | {_f(r.l1_pick)} | '
                     f'{" / ".join(_f(x) for x in json.loads(r.printed))} | {_yn(_truth(r.reproduced))} |')
            for k in ('family', 'l0_pick', 'l1_pick'):
                V.add(r.cell, 'megamat', f'probe_{r.statistic}', getattr(r, k), condition=k, half='unseen')
    e = d['step0_e145_classes']
    if len(e):
        L += ['', "E145's four classes by this score's path from E145's saved reads (E145's score_cell given the classed "
              "point as another point), against E145's classes.json.", '',
              '| cell | class | E145 | the largest difference of any change | comparisons | passed |',
              '|---|---|---|---:|---:|---|']
        for r in e.itertuples():
            L.append(f'| {r.cell} | {r.cls} | {r.cls_e145} | {_f(r.max_abs_diff, ".1e")} | {r.n_compared} | '
                     f'{_yn(_truth(r.passed))} |')
    s0 = d['step0'] or {}
    if s0:
        L += ['', f"L1's spread (the SD over the family's eight wirings of its L1 against E136's held-out half): "
              f"{_f(s0.get('l1_spread'), '.4f')}."]
        V.add('family', 'megamat', 'l1_spread', s0.get('l1_spread'), half='held')
    return L + ['']


def settings_tables(d: dict, V: W.Values) -> List[str]:
    """The saved settings' consistencies by the fits' own reading against the read-once reading: on the saved splits and
    on every split read anew, the classes that move ((g)), the joint splits, and the classed points' megamat part."""
    L = []
    s = d['step0_settings_summary']
    if not len(s):
        return _waits('step 0')
    sets = ('settings', 'settings_without_e135', 'inhadd1000')

    def block(df, caption):
        out = [caption, '', '| stage | view | set | splits | own: median / min | read once: median / min | decided own / '
               'read once | moves |', '|---|---|---|---:|---:|---:|---|---|']
        for r in df[df.set.isin(sets) & df.view.isin(['strength', 'sharing', 'breadth'])].itertuples():
            out.append(f'| {STAGE_NAMES.get(r.stage, r.stage)} | {r.view} | {r.set} | {r.n_splits} | '
                       f'{_f(r.median_own, ".2f")} / {_f(r.min_own, ".2f")} | {_f(r.median_read_once, ".2f")} / '
                       f'{_f(r.min_read_once, ".2f")} | {_yn(_truth(r.decided_own))} / {_yn(_truth(r.decided_read_once))}'
                       f' | {"**yes**" if _truth(r.moves) else "no"} |')
        return out + ['']
    L += block(s[s.stage.isin(['kc_claw', 'kc_soma'])], "The saved settings' consistency between the halves of each saved "
               "split (the claws' and somata's three), by the fits' own reading and read once (E148's).")
    e = d['step0_every_split_summary']
    if len(e):
        L += block(e, "The same on every split of every stage, each half read anew by its own flies "
                      "(views/settings_every_split.parquet).")
        for r in e.itertuples():
            V.add(r.set, r.stage, 'consistency_median_own', r.median_own, condition=r.view, half='every_split')
            V.add(r.set, r.stage, 'consistency_min_own', r.min_own, condition=r.view, half='every_split')
    else:
        L += _waits('every split read anew (--part step0_views, then --part step0_splits)')
    es = (d['step0'] or {}).get('every_split') or {}
    if es:
        L += ["The megamat stage error on strength on E143's 200 joint splits over the settings, by the fits' own reading "
              "and read once (E143's table).", '', '| set | own: median / min | decided | read once: median / min |',
              '|---|---:|---|---:|']
        for k, v in (es.get('joint') or {}).items():
            L.append(f"| {k} | {_f(v['median'], '.3f')} / {_f(v['min'], '.3f')} | {_yn(v['decided'])} | "
                     f"{_f(v.get('median_read_once'), '.3f')} / {_f(v.get('min_read_once'), '.3f')} |")
            V.add(k, 'megamat', 'joint_median_own', v['median'], half='joint200')
        L += ['', "Megamat's part of the four L0 classed points' classes on the 200 joint splits, each half read by its own "
              "flies: the share of joint splits on which it stands, against half a and half b.", '',
              '| cell | half a | half b |', '|---|---:|---:|']
        for c, v in (es.get('classed_shares') or {}).items():
            L.append(f"| {c} | {_f(v.get('a'), '.3f')} | {_f(v.get('b'), '.3f')} |")
            for h in ('a', 'b'):
                V.add(c, 'megamat', 'classed_part_share', v.get(h), half=h, condition='joint200')
        L += ['', f"(g) (the lock's first revision): {_yn((d['step0'] or {}).get('g'))}; the classes that move: "
              + ('; '.join(f"{m['stage']} {m['view']} over {m['set']}" for m in es.get('moves') or []) or 'none') +
              f"; the joint splits' classes that move: {', '.join(es.get('joint_moves') or []) or 'none'}.", '']
    return L


# ---------------------------------------------------------------------------
# the score

def class_table(d: dict, V: W.Values) -> List[str]:
    """Per pick its class with what it rests on: the megamat change and the bar, the stages and views worse, the panels
    worse, E139's price, the entry's per-pick classes, the reads left out."""
    rc = recs(d)
    if not rc:
        return _waits("the reads (the score runs once each pick's reads are in)")
    L = ["Each pick where its cell is read (its four read wirings, its read half), against the unrefitted family there "
         "(E136's classes as E145 scored a cell). The bar is twice the standard error over the read wirings; a fall must "
         "also exceed the control fit's 0.040.", '',
         '| pick | class | megamat change | bar | stages worse | views worse (guard) | panels worse | price | '
         'fall transfers | gain on sharing transfers | better than E145\'s point | megamat part | unheld megamat |',
         '|---|---|---:|---:|---|---|---|---|---|---|---|---|---:|']
    for k, r in rc.items():
        c = r.get('cls') or {}
        m = c.get('megamat') or {}
        pr = r.get('price') or {}
        cl = r.get('classes') or {}
        L.append(f"| {k} | {r.get('cls_final')} | {_f(m.get('change'), '+.3f')} | "
                 f"{_f(2 * m['se'] if m.get('se') is not None else None)} | {', '.join(c.get('stage_worse') or []) or 'none'} | "
                 f"{', '.join(c.get('guard_worse') or []) or 'none'} | "
                 f"{'; '.join(PANEL_NAMES.get(x, x) for x in c.get('panel_worse') or []) or 'none'} | "
                 f"{_yn(pr.get('price'))} ({_f(pr.get('price_value'), '+.4f')}) | {_yn(cl.get('fall_transfers'))} | "
                 f"{_yn(cl.get('sharing_transfers'))} | {_yn(cl.get('better_where_neither_chosen'))} | "
                 f"{_yn(cl.get('holds_part'))} | {len(r.get('megamat_unheld') or [])} |")
        V.add(k, 'megamat', 'change', m.get('change'), half='read')
        V.add(k, 'megamat', 'se', m.get('se'), half='read')
        V.add(k, 'kc_soma', 'sharing_change', (r.get('compare_sharing_somata') or {}).get('change'), half='read')
        V.add(k, 'megamat', 'price_value', pr.get('price_value'), panel='apl16', half='all')
        reasons = r.get('no_class_reasons') or []
        if reasons:
            L.append(f'| | no class: {"; ".join(reasons)} | | | | | | | | | | | |')
    return L + ['']


def stages_table(d: dict, V: W.Values) -> List[str]:
    """Per pick and stage: strength, sharing and the error over all views against the read half, the fit half and all
    the flies, the family and E145's classed point beside (score_views.csv, the wirings' mean views)."""
    v = d['score_views']
    if not len(v):
        return _waits("the reads")
    v = v[v.wiring.astype(str) == 'common']
    L = ["Per pick and stage, the error of the four read wirings' mean views (one-fly units) against the read half, the "
         "fit half and all the flies, for the pick, the family and E145's classed point on the same wirings and flies.",
         '', '| pick | model | views | half | megamat stage error | ' + ' | '.join(STAGE_NAMES[s] for s in STAGES) + ' |',
         '|---|---|---|---|---:|' + '---:|' * len(STAGES)]
    for (pk, name, views, half), x in v.groupby(['pick', 'name', 'views', 'half'], sort=False):
        r = x.iloc[0]
        lab = 'the pick' if str(name).startswith('E149_') else 'the family' if name == 'family' else "E145's point"
        L.append(f'| {pk} | {lab} | {views} | {half} | {_f(r.stage)} | ' + ' | '.join(_f(r[s]) for s in STAGES) + ' |')
        for s in ('stage',) + tuple(STAGES):
            V.add(f'{pk}:{lab}', s, 'error_common', r[s], condition=views, half=half)
    return L + ['']


def panels_table(d: dict, V: W.Values) -> List[str]:
    """The held-out panels per pick: each panel's change from the family on the read wirings (strength, and over all
    views in the guard), with its spread."""
    rc = recs(d)
    if not rc:
        return _waits('the reads')
    keys = [k for k in PANEL_NAMES if any(k in ((r.get('cls') or {}).get('panels') or {}) for r in rc.values())]
    L = ["The held-out panels' KC somata, each pick's change from the family on the four read wirings (strength by odor; "
         "over all views in brackets), \"worse\" beyond the panel's spread.", '',
         '| pick | ' + ' | '.join(PANEL_NAMES[k] for k in keys) + ' |', '|---|' + '---:|' * len(keys)]
    for k, r in rc.items():
        c = r.get('cls') or {}
        cells = []
        for key in keys:
            x = (c.get('panels') or {}).get(key) or (c.get('panels_beside') or {}).get(key) or {}
            g = (c.get('guard') or {}).get(key) or {}
            t = f"{_f(x.get('change'), '+.3f')} ({_f(g.get('change'), '+.3f')})"
            if x.get('worse_than_spread') or g.get('worse_than_spread'):
                t += ' worse'
            cells.append(t)
            V.add(k, 'kc_soma', 'panel_change', x.get('change'), panel=key, half='read')
        L.append(f'| {k} | ' + ' | '.join(cells) + ' |')
    return L + ['']


def realism_table(d: dict, V: W.Values) -> List[str]:
    """The realism bands on the APL16 input per pick: each wiring's rates, ratio, response rate ρ with APL on, the
    odors-per-KC distances and flags, and the eight together."""
    a = d['score_apl16']
    rc = recs(d)
    if not len(a) or not rc:
        return _waits('the APL16 reads')
    L = ["The realism bands on the APL16 input (the pick's reads with both rates re-held at each wiring's own fit's "
         "counts): over the eight wirings, the response rates with APL on and off, their ratio, response rate ρ with APL "
         "on and the odors-per-KC distances, the wirings flagged, and the eight together (the lock's judgment).", '',
         '| pick | rate, APL on | APL off | ratio | response rate ρ, APL on | odors per KC, on / off | wirings flagged | '
         'together |', '|---|---:|---:|---:|---:|---:|---|---|']
    for k, r in rc.items():
        x = a[a['pick'] == k] if 'pick' in a else a.iloc[0:0]
        x = x[x['arm'].astype(str) == f'E149_{k}'] if 'arm' in x else x
        rt = r.get('realism_together') or {}
        fl = [str(w) for w, f in (rt.get('each') or {}).items() if f]
        L.append(f"| {k} | {_rng(x.get('rate_on'), '.3f')} | {_rng(x.get('rate_off'), '.3f')} | "
                 f"{_rng(x.get('ratio'), '.2f')} | {_rng(x.get('rate_rho_on'), '.2f')} | "
                 f"{_rng(x.get('opk_on_tv'), '.3f')} / {_rng(x.get('opk_off_tv'), '.3f')} | {', '.join(fl) or 'none'} | "
                 f"{rt.get('flag') or 'inside'} |")
        for col in ('rate_on', 'rate_off', 'rate_rho_on'):
            if col in x:
                V.add(k, 'kc_soma', f'{col}_mean', x[col].mean(), panel='apl16', half='all')
    return L + ['']


def operating_table(d: dict, V: W.Values) -> List[str]:
    """The operating point and the scales of every read (reads_*.csv): the response rates against their targets, the
    threshold and the scales after the re-hold, the hold's factors (and against the fit's own where the runner gives
    them), the largest spike counts, per pick and panel."""
    r = d['reads']
    if not len(r):
        return _waits('the reads (reads_*.csv)')
    L = ["Every read's operating point (both response rates re-held at the panel's operating point; megamat's flies' rate "
         "with APL on 0.0915), the somatic threshold and the scales after the hold (range over the reads), the hold's "
         "factors against the start (the wiring's held megamat point with the pick's factors), and the largest spike "
         "counts.", '', '| pick | panel | reads | held | rate, APL on | APL off | threshold | APL→KC | APL→bouton | KC–KC | '
         'threshold factor | APL factor | largest counts on / off |', '|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|'
         '---:|---:|']
    for (pk, pan), x in r.groupby(['pick', 'panel'], sort=False):
        held = sum(P.is_held(row) for row in x.to_dict('records'))
        col = lambda k, fmt='.3f': _rng(x[k], fmt) if k in x else '–'
        L.append(f'| {pk} | {pan} | {len(x)} | {held} | {col("rate_on", ".4f")} | {col("rate_off", ".4f")} | '
                 f'{col("fixed_thr", ".1f")} | {col("wAPLKC_scale")} | {col("wAPLPN_scale", ".4f")} | '
                 f'{col("wKCKC_scale", ".1f")} | {col("thr_factor", ".2f")} | {col("apl_factor", ".2f")} | '
                 f'{col("max_count_on", ".0f")} / {col("max_count_off", ".0f")} |')
        V.add(pk, 'reads', 'n_held', held, panel=pan, half='all')
    return L + ['']


def sites_table(d: dict, V: W.Values) -> List[str]:
    """Where APL's inhibition is made (score_sites.csv)."""
    s = d['score_sites']
    if not len(s):
        return _waits('the reads')
    from experiments import E94_bouton_share as E94
    L = ["Where APL's inhibition is made (E145's sites): the share of the claws' summed drive APL removes and the share of "
         "that loss made at the PN boutons, mean over the wirings (range), per panel; the connectome's share of APL's "
         f"calyx synapses on the PN boutons is {E94.ANATOMICAL_SHARE:g} (E94).", '',
         '| pick | variant | panel | drive removed | at the boutons |', '|---|---|---|---:|---:|']
    for (pk, v, pan), x in s.groupby(['pick', 'variant', 'panel'], sort=False):
        L.append(f'| {pk} | {v} | {pan} | {_mr(x.drive_removed)} | {_mr(x.bouton_share)} |')
        V.add(pk, 'calyx', 'bouton_share_mean', x.bouton_share.mean(), panel=pan, condition=str(v), half='all')
    return L + ['']


def apl_effect_table(d: dict, V: W.Values) -> List[str]:
    """The APL effect, held out (score_apl16.csv, the calibrated readout), mean over the eight wirings."""
    a = d['score_apl16']
    if not len(a):
        return _waits('the APL16 reads')
    cols = (('cal_loss', 'loss', '.4f'), ('cal_mean', 'mean APL effect', '+.3f'), ('cal_pattern', 'pattern part', '.4f'),
            ('cal_rho', 'ρ on the per-pair APL effect', '.2f'))
    cols = [c for c in cols if c[0] in a]
    L = ['The APL effect on odor-odor distances (a held-out test; gates nothing), under the calibrated readout, mean over '
         'the eight wirings (range).', '', '| pick | model | ' + ' | '.join(n for _, n, _ in cols) + ' |',
         '|---|---|' + '---:|' * len(cols)]
    for (pk, arm), x in a.groupby(['pick', 'arm'], sort=False):
        L.append(f'| {pk} | {arm} | ' + ' | '.join(_mr(x[c], fmt) for c, _, fmt in cols) + ' |')
        for c, _, _ in cols:
            V.add(f'{pk}:{arm}', 'kc_soma', c, x[c].mean(), panel='apl16', half='all')
    return L + ['']


def beside_tables(d: dict, V: W.Values) -> List[str]:
    """Beside, classing nothing: the four-factor control's 0.050 and E147's spreads, the somata without aa, each pick's
    saved evaluation against all the flies."""
    rc = recs(d)
    if not rc:
        return _waits('the reads')
    L = ["The classes read with the four-factor control's fall and with E147's spreads over model flies (beside, classing "
         "nothing).", '', "| pick | fall | four-factor control | fall transfers there | class with E147's spreads |",
         '|---|---:|---:|---|---|']
    for k, r in rc.items():
        b = r.get('beside') or {}
        ff, e147 = b.get('four_factor_control') or {}, b.get('e147_spreads') or {}
        L.append(f"| {k} | {_f(ff.get('fall'), '+.3f')} | {_f(ff.get('control_fall'))} | {_yn(ff.get('fall_transfers'))} "
                 f"| {e147.get('cls_new', e147.get('error', '–'))} |")
    wo = d['score_without_aa']
    if len(wo):
        L += ['', "The megamat somata without aa's entry (E136's stage_without_odor): the view's error with and without it, "
              "and aa's share.", '', '| pick | model | row | with aa | without | aa\'s share |', '|---|---|---|---:|---:|---:|']
        for r in wo.itertuples():
            L.append(f'| {r.pick} | {r.arm} | {r.row} | {_f(r.view_error)} | {_f(r.view_error_without)} | '
                     f'{_f(r.view_share, ".2f")} |')
    st = d['score_stage_table_saved']
    if len(st):
        x = st[(st.views == 'strength') & (st.wiring != 'common')]
        L += ['', "Each pick's saved evaluation on its four searched wirings against all the flies (E148's views), "
              "strength by odor, mean over the wirings (range); the four new wirings are in the stages table (half "
              "'all').", '', '| pick | ' + ' | '.join(STAGE_NAMES[s] for s in STAGES) + ' |', '|---|' + '---:|' * len(STAGES)]
        for pk, y in x.groupby('pick', sort=False):
            L.append(f'| {pk} | ' + ' | '.join(_mr(y[y.stage == s].error) for s in STAGES) + ' |')
    return L + ['']


def step2_tables(d: dict, V: W.Values) -> List[str]:
    """Step 2: F's L0 pick as picked (its class beside F's L1 pick's) and the extended input read by E102's rules (the
    KCs at low concentration, the flies' APL along concentration), with E139's and E102's rows beside."""
    rc = recs(d)
    L = []
    f0 = rc.get('Fe116')
    if f0:
        m = (f0.get('cls') or {}).get('megamat') or {}
        L += [f"F's L0 pick as picked (Fe116): {f0.get('cls_final')}, megamat change {_f(m.get('change'), '+.3f')} "
              f"(F's L1 pick Fe86: {(rc.get('Fe86') or {}).get('cls_final', '–')}).", '']
    else:
        L += _waits("F's L0 pick's 28 reads")
    e = d['score_beside_extended']
    if not len(e):
        return L + _waits('the extended reads (step 2)')
    cols = [c for c in ('n_wirings', 'v2', 'v2_held', 'w1', 'low_on', 'low_off', 'low_flies_on', 'low_flies_off',
                        'low_class_on', 'low_class_off', 'silences') if c in e]
    L += ["The extended input read by E102's rules (E139's beside_readings): E98's verdict on the flies' APL along "
          "concentration (V2, held), E100's W1, the KCs' response rate at ma 10^-7 (median over the wirings, the flies' "
          "beside) and E102's class against C2's; \"silences\" is (f)'s rule (the lock's second revision).", '',
          '| variant | source | ' + ' | '.join(cols) + ' |', '|---|---|' + '---|' * len(cols)]
    def cell(v):
        if isinstance(v, (bool, np.bool_)):
            return _yn(v)
        if isinstance(v, (int, np.integer)) or (isinstance(v, float) and np.isfinite(v) and float(v).is_integer()
                                                and abs(v) >= 1):
            return str(int(v))
        if isinstance(v, (float, np.floating)):
            return _f(v, '.4f')
        return '–' if v is None else str(v)
    for r in e.to_dict('records'):
        L.append(f"| {r.get('variant')} | {r.get('source')} | " + ' | '.join(cell(r.get(c)) for c in cols) + ' |')
        for c in ('low_on', 'low_off'):
            V.add(str(r.get('variant')), 'kc_soma', c, r.get(c), panel='extended', half='all',
                  condition=str(r.get('source')))
    miss = ((d['classes'] or {}).get('experiment') or {}).get('extended_missing') or []
    if miss:
        L += ['', f"Not read yet on the extended input: {', '.join(miss)}."]
    return L + ['']


def prediction_table(d: dict, V: W.Values) -> List[str]:
    """The prediction per pick (the lock's, written before any read) against what was scored."""
    pr = (d['lock'] or {}).get('prediction') or d['prediction'] or {}
    if not pr:
        return _waits('the lock')
    rc = recs(d)
    L = ["The prediction per pick (the lock's, before any read: mechanical, from the probe on the searched wirings against "
         "the unseen half) against the score where the cell is read.", '',
         '| pick | fall, unseen half | sharing gain, unseen half | predicted: fall / sharing / holds | scored: fall / '
         'sharing / holds |', '|---|---:|---:|---|---|']
    for k, v in (pr.get('per_pick') or {}).items():
        r = (rc.get(k) or {}).get('classes') or {}
        sc = f"{_yn(r.get('fall_transfers'))} / {_yn(r.get('sharing_transfers'))} / {_yn(r.get('holds'))}" if r \
            else 'waits'
        L.append(f"| {k} | {_f(v.get('fall_unseen_half'), '+.3f')} | {_f(v.get('sharing_gain_unseen_half'), '+.3f')} | "
                 f"{_yn(v.get('fall_transfers'))} / {_yn(v.get('sharing_transfers'))} / {_yn(v.get('holds'))} | {sc} |")
    ex = (d['classes'] or {}).get('experiment') or {}
    ch = pr.get('chances') or {}
    if ch:
        L += ['', "The planner's chances and the events as scored.", '', "| event | chance | predicted | scored |",
              '|---|---|---|---|']
        scored = {'fall_transfers_in_three_or_more': ex.get('fall_transfers', 0) >= 3 if ex else None,
                  'sharing_transfers_in_all_four': ex.get('sharing_transfers', 0) == 4 if ex else None,
                  'sharing_transfers_in_three_or_more': ex.get('sharing_transfers', 0) >= 3 if ex else None,
                  'two_or_more_hold': ex.get('hold_found_twice') if ex else None,
                  'three_or_more_with_a_held_out_panel_worse': ex.get('megamat_only_under_l1') if ex else None,
                  'a_pick_outside_a_band': any(bool((r.get('realism_together') or {}).get('flag'))
                                               for r in rc.values()) if rc else None}
        for c in P.CELLS:
            k = next((n for n, r in rc.items() if r.get('loss') == 'L1' and n.startswith(f'{c}e')), None)
            scored[f'{c}_holds'] = (rc[k].get('cls_final') == 'holds') if k else None
        for k, c in ch.items():
            if k == 'source':
                continue
            pe = (pr.get('events') or {}).get(k)
            L.append(f"| {k} | {c} | {_yn(pe) if pe is not None else '–'} | "
                     f"{_yn(scored[k]) if scored.get(k) is not None else 'waits' if k in scored else '–'} |")
    return L + ['']


def outcomes_table(d: dict, V: W.Values) -> List[str]:
    """The experiment's classes and outcome letters (classes.json)."""
    ex = (d['classes'] or {}).get('experiment') or {}
    if not ex:
        return _waits('the score')
    lock = d['lock'] or {}
    L = ['| class | scored |', '|---|---|',
         f"| picks scored (L1's) | {ex.get('n_picks')} |",
         f"| the fall on strength transfers | {ex.get('fall_transfers')} of {ex.get('n_picks')} |",
         f"| the gain on sharing transfers | {ex.get('sharing_transfers')} of {ex.get('n_picks')} |",
         f"| picks that hold | {ex.get('holds')} |", f"| a hold found twice | {_yn(ex.get('hold_found_twice'))} |",
         f"| megamat only under strength and sharing | {_yn(ex.get('megamat_only_under_l1'))} |",
         f"| the read half's | {_yn(ex.get('read_half'))} |", '',
         'Outcomes: ' + (', '.join(ex.get('outcomes') or []) or 'none') + '.', '']
    complete = (d['classes'] or {}).get('complete') or {}
    if complete and not all(complete.values()):
        L += [f"Provisional: the reads of {', '.join(k for k, v in complete.items() if not v)} are not all in.", '']
    for k in ex.get('outcomes') or []:
        L.append(f"- ({k}) {(lock.get('outcomes') or P.OUTCOMES).get(k, '')}")
        V.add('experiment', 'megamat', f'outcome_{k}', 1.0, condition='score', half='all')
    return L + ['']


def main(score_dir: Optional[Path] = None) -> Path:
    score_dir = Path(score_dir) if score_dir is not None else P.results_dir()
    d = load(score_dir)
    V = W.Values()
    ps, p0 = d['provenance_score'], d['provenance_step0']
    head = ['# E149 write-up tables', '',
            'From results/E149_two_view_picks/ (' + (f"the score at queue {str(ps.get('queue_commit'))[:7]}, {ps.get('time')}"
                                                     if ps else 'no score yet') +
            (f"; step 0 at queue {str(p0.get('queue_commit'))[:7]}, {p0.get('time')}" if p0 else '') +
            f"; {len(d['reads'])} reads in); written by analyses/E149_writeup_tables.py. One-fly units, lower is better.",
            '']
    parts = [('The picks', picks_table), ('Step 0: the identities', step0_tables),
             ("Step 0: the saved settings by the fits' own reading", settings_tables), ('The classes', class_table),
             ('The megamat stages and views', stages_table), ('The held-out panels', panels_table),
             ('Realism: the bands', realism_table), ('Realism: the operating point and the scales', operating_table),
             ("Where APL's inhibition is made", sites_table), ('The APL effect, held out', apl_effect_table),
             ('Beside', beside_tables), ("Step 2: F's L0 pick and the extended input", step2_tables),
             ('The prediction', prediction_table), ('The outcomes', outcomes_table)]
    lines = head
    for title, fn in parts:
        lines += [f'## {title}', ''] + fn(d, V)
    out = score_dir / 'writeup_tables.md'
    out.write_text('\n'.join(lines) + '\n')
    V.frame().to_csv(score_dir / 'writeup_values.csv', index=False)
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--score-dir', type=Path, default=None)
    a = ap.parse_args()
    print(main(a.score_dir))
