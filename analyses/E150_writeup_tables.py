"""The tables of E150's write-up (what each panel's flies can decide about the calyx and about the additive term of the
antennal lobe's normalization), from the files its parts wrote to results/E150_heldout_panels_calyx/: the lock; step 0's
step0.json, step0_probe.csv, step0_e149_panels.csv and prediction.json; part A's part_a_*.csv and part_a_classes.json;
the score's classes.json (with part B's, atlas's score, once its reads are in). No simulation and no fit. It runs before
part B's reads exist (each table that waits says so).

Writes writeup_tables.md and writeup_values.csv (the same numbers, long: arm, stage, panel, condition, half, statistic,
value, via E136's Values; the arm is a setting, a set of the saved settings or a ladder) beside the parts' files.

Usage (from the repository root): ./venv/bin/python -m analyses.E150_writeup_tables [--score-dir <dir>]
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

from analyses import E136_writeup_tables as W
from experiments import E150_heldout_panels_calyx as P

_f, _yn = W._f, W._yn
KEY_NAMES = {'kc_soma/validation2/on': 'validation2', 'kc_soma/cmix/on': 'control mixtures',
             'kc_soma/apl16/on': 'APL16, APL on', 'kc_soma/apl16/off': 'APL16, APL off',
             'kc_soma/kmix/on': 'kiwi mixtures (beside)'}
VIEW_NAMES = {'strength': 'strength by odor', 'sharing': 'sharing between odors', 'breadth': 'breadth among units',
              'all': 'all three views'}
SET_NAMES = {'inhadd1000': 'the nine at pn_inhadd 1000', 'all': 'all 27', 'family_norm': "the family's five",
             'fit_points': 'the nine fit points'}
MEGAMAT_NAMES = {'megamat/kc_soma/sharing': "megamat's KC somata, sharing",
                 'megamat/stage_error/strength': 'the megamat stage error, strength',
                 'apl16/cal_pattern': 'the calibrated pattern part (APL16)',
                 'megamat/pn_dendrite/strength': "megamat's PN dendrites, strength",
                 'megamat/pn_bouton/strength': "megamat's PN boutons, strength",
                 'megamat/kc_claw/strength': "megamat's KC claws, strength",
                 'megamat/kc_soma/strength': "megamat's KC somata, strength"}
# the probe's readings as part A's (key, view); megamat's are E148's, not part A's
PROBE_KEYS = {'validation2 somata, strength': ('kc_soma/validation2/on', 'strength'),
              'validation2 somata, all views': ('kc_soma/validation2/on', 'all'),
              "control mixtures' somata, strength": ('kc_soma/cmix/on', 'strength'),
              "control mixtures' somata, all views": ('kc_soma/cmix/on', 'all'),
              'APL16 somata, APL on, strength': ('kc_soma/apl16/on', 'strength'),
              'APL16 somata, APL off, strength': ('kc_soma/apl16/off', 'strength'),
              "kiwi mixtures' somata, strength (beside)": ('kc_soma/kmix/on', 'strength')}


def reading_name(r: str) -> str:
    """A reading's name in the tables ('<key>|<view>', or megamat's and the pattern part's)."""
    if r in MEGAMAT_NAMES:
        return MEGAMAT_NAMES[r]
    k, v = r.split('|')
    return f'{KEY_NAMES.get(k, k)}, {v}'


# the experiments whose classes.json keys a saved setting's class by its arm ('E141:S_inhadd1000' -> E141's
# classes['S_inhadd1000'])
CLASS_DIRS = {'E139': P.E139, 'E141': P.E141}


def _rd(p: Path) -> pd.DataFrame:
    return pd.read_csv(p, float_precision='round_trip') if p.exists() else pd.DataFrame()


def _js(p: Path) -> dict:
    return json.loads(p.read_text()) if p.exists() else {}


def _waits(what: str) -> List[str]:
    return [f'*Waits: {what}.*', '']


def load(score_dir: Path) -> dict:
    """Everything the tables read from `score_dir`, and the saved settings' classes as their own experiments scored
    them (classes.json in the folders beside `score_dir`, for outcome (a)'s settings)."""
    d = {n: _rd(score_dir / f'{n}.csv') for n in (
        'step0_probe', 'step0_e149_panels', 'part_a_consistency_summary', 'part_a_read_once_check',
        'part_a_agreement', 'part_a_ladders', 'part_a_fit_points', 'part_a_megamat_pick')}
    for n in ('lock', 'step0', 'prediction', 'part_a_classes', 'classes', 'provenance_part_a', 'provenance_step0',
              'provenance_score'):
        d[n] = _js(score_dir / f'{n}.json')
    d['setting_classes'] = {e: (_js(score_dir.parent / f / 'classes.json').get('classes') or {})
                            for e, f in CLASS_DIRS.items()}
    d['e139_apl16'] = _rd(score_dir.parent / P.E139 / 'score_apl16.csv')
    d['targets'] = _js(score_dir.parent / 'data_targets' / 'data_targets.json')
    lp = score_dir / 'lock.json'
    d['lock_sha256'] = hashlib.sha256(lp.read_bytes()).hexdigest() if lp.exists() else '–'
    return d


def lock_table(d: dict, V) -> List[str]:
    lk = d['lock']
    if not lk:
        return _waits('the lock')
    revs = lk.get('revisions') or []
    return [f"Written {lk.get('time', '–')} on {lk.get('host', '–')}; sha256 {str(d.get('lock_sha256', '–'))[:12]}; "
            f"{len(lk.get('files') or {})} files checked; revisions: "
            f"{len(revs)}; atlas's part-B section ('input_flies'): {_yn(lk.get('input_flies'))}.", '']


def step0_tables(d: dict, V) -> List[str]:
    out = []
    pr = d['step0_probe']
    if len(pr):
        out += ["The entry's probe from saved tables (the family's error: E149's tables; the nine's changes: E143's "
                "intervals_changes.csv). Printed in the entry / computed.", '',
                '| reading | the family | SD of the nine | half-width over resampled flies | agreement with '
                "validation2's strength | reproduced |", '|---|---|---|---|---|---|']
        for r in pr.itertuples():
            out.append(f'| {r.reading} | {_f(r.family_printed)} / {_f(r.family)} | {_f(r.sd_nine_printed)} / '
                       f'{_f(r.sd_nine)} | {_f(r.half_width_printed)} / {_f(r.half_width)} | '
                       f'{_f(r.agreement_printed, ".2f")} / {_f(r.agreement_v2_strength, ".2f")} | '
                       f'{_yn(W_bool(r.reproduced))} |')
            V.add('family', 'kc_soma', f'probe: {r.reading}: the family', r.family, panel='probe', half='all')
        out.append('')
    e = d['step0_e149_panels']
    if len(e):
        out += [f"E149's panel table through this score's path (E149's five picks, five panel keys, strength and all "
                f"views, on T): largest difference {float(e['max_abs_diff'].max()):.1e}.", '']
    s0 = d['step0']
    if s0.get('not_reproduced_here'):
        out += ['Not reproduced here: ' + '; '.join(s0['not_reproduced_here']) + '.', '']
    return out or _waits('step 0')


def W_bool(v) -> bool:
    return str(v) in ('True', '1', '1.0', 'true')


def consistency_tables(d: dict, V) -> List[str]:
    s = d['part_a_consistency_summary']
    if not len(s):
        return _waits('part A')
    out = ["Consistency: ρ over the set's settings between their values against one half of a split and against the "
           "other, each half read by its own flies. \"Decided\": median 0.8 or more and the least 0.5 or more (the "
           "5th percentile with more than 35 splits).", '',
           '| panel | view | splits | median | least | decided |', '|---|---|---|---|---|---|']
    x = s[s['set'] == 'inhadd1000']
    for r in x.itertuples():
        out.append(f'| {KEY_NAMES.get(r.key, r.key)} | {r.view} | {int(r.n_splits)} | {_f(r.median, ".2f")} | '
                   f'{_f(r.least, ".2f")} | {_yn(W_bool(r.decided))} |')
        pan, cond = r.key.split('/')[1:]
        V.add('inhadd1000', 'kc_soma', f'consistency median, {r.view}', r.median, panel=pan, condition=cond,
              half='splits')
        V.add('inhadd1000', 'kc_soma', f'consistency least, {r.view}', r.least, panel=pan, condition=cond,
              half='splits')
    out += ['', 'The other sets beside (median / least):', '',
            '| panel | view | ' + ' | '.join(SET_NAMES[k] for k in ('all', 'family_norm', 'fit_points')) + ' |',
            '|---|---|---|---|---|']
    for (k, v), g in s.groupby(['key', 'view'], sort=False):
        cells = []
        for sn in ('all', 'family_norm', 'fit_points'):
            y = g[g['set'] == sn]
            cells.append(f"{_f(y['median'].iloc[0], '.2f')} / {_f(y['least'].iloc[0], '.2f')}" if len(y) else '–')
        out.append(f'| {KEY_NAMES.get(k, k)} | {v} | ' + ' | '.join(cells) + ' |')
    return out + ['']


def check_table(d: dict, V) -> List[str]:
    c = d['part_a_read_once_check']
    if not len(c):
        return _waits('part A')
    out = [f"E143's read-once check: the family's strength error against each half of the panel's first split, by "
           f"the half's own reading and read once (all the flies' reading), within {P.CHECK_TOL}. A panel that misses "
           "is read by its halves alone (outcome (i)).", '',
           "| panel | half | the half's own reading | read once | difference | within |", '|---|---|---|---|---|---|']
    for r in c.itertuples():
        out.append(f'| {KEY_NAMES.get(r.key, r.key)} | {r.half} | {_f(r.own)} | {_f(r.once)} | {_f(r.diff)} | '
                   f'{_yn(W_bool(r.passed))} |')
    return out + ['']


def agreement_tables(d: dict, V) -> List[str]:
    a, cl = d['part_a_agreement'], d['part_a_classes']
    if not len(a) or not cl:
        return _waits('part A')
    cal = set(cl.get('calyx_readings') or [])
    x = a[a['set'] == 'inhadd1000'].copy()
    x['cls'] = [P.agreement_class(r) for r in x.to_dict('records')]
    out = ["Over the nine at pn_inhadd 1000: ρ over the settings between two readings of different panels (against "
           "all the flies), its median over the joint draws and the shares above and below 0. The draws: 1,000 joint "
           "resamples, read once, or a panel's halves by their own reading where its read-once check missed.", '',
           '**Between readings that read the calyx:**', '',
           '| reading | reading | ρ | median | share > 0 | share < 0 | draws | class |',
           '|---|---|---|---|---|---|---|---|']
    both = x[x['a'].isin(cal) & x['b'].isin(cal)]
    for r in both.itertuples():
        out.append(_agree_row(r))
    beside = ('megamat/kc_soma/sharing', 'megamat/stage_error/strength', 'apl16/cal_pattern')
    out += ['', "**Megamat's soma sharing, the megamat stage error and the calibrated pattern part against them:**", '',
            '| reading | reading | ρ | median | share > 0 | share < 0 | draws | class |',
            '|---|---|---|---|---|---|---|---|']
    for m in beside:
        y = x[((x['a'] == m) & x['b'].isin(cal)) | ((x['b'] == m) & x['a'].isin(cal))]
        for r in y.itertuples():
            out.append(_agree_row(r))
    for r in x.itertuples():
        V.add('inhadd1000', 'agreement', f'rho {r.a} ~ {r.b}', r.rho, panel='pair', half='all')
        V.add('inhadd1000', 'agreement', f'median {r.a} ~ {r.b}', r.median, panel='pair', half='draws')
    return out + ['']


def _agree_row(r) -> str:
    return (f'| {reading_name(r.a)} | {reading_name(r.b)} | {_f(r.rho, ".2f")} | {_f(r.median, ".2f")} | '
            f'{_f(r.share_above, ".2f")} | {_f(r.share_below, ".2f")} | {r.draws_a} / {r.draws_b} '
            f'({int(r.n_draws)}) | {r.cls} |')


def ladder_tables(d: dict, V) -> List[str]:
    lad = d['part_a_ladders']
    if not len(lad):
        return _waits('part A')
    out = ["Along each ladder, the value at each level (against all the flies, the mean over T), the shares of draws "
           "whose lowest level is the low end, an interior level or the high end, the range against the spread as "
           "scored, and the class (places: interior on 80 %; pushes: one end on 80 %, 'down' to the low end; silent "
           "otherwise or when the range is under the spread).", '']
    for name, steps in P.LADDERS.items():
        levels = ' / '.join(f'{lv:g}' for _, lv in steps)
        what = 'pn_inhadd' if name == 'additive_term' else 'the dose of the inhibition among KCs (× B)'
        out += [f'**{name.replace("_", " ")}** ({what}: {levels}):', '',
                '| reading | values | low / interior / high | range | spread | class |', '|---|---|---|---|---|---|']
        for r in lad[lad['ladder'] == name].itertuples():
            vals = ' / '.join(_f(v) for v in json.loads(r.values))
            cls = r.cls + (f' {r.direction}' if isinstance(r.direction, str) else '')
            out.append(f'| {reading_name(r.reading)} | {vals} | {_f(r.share_low, ".2f")} / '
                       f'{_f(r.share_interior, ".2f")} / {_f(r.share_high, ".2f")} | {_f(r.range)} | '
                       f'{_f(r.spread)} | {cls} |')
            for (s, _), v in zip(steps, json.loads(r.values)):
                V.add(s, 'ladder', f'{name}: {r.reading}', v, panel='ladder', half='all')
        out.append('')
    return out


def fit_point_tables(d: dict, V) -> List[str]:
    f = d['part_a_fit_points']
    if not len(f):
        return _waits('part A')
    out = ["Over the nine fit points (a description): ρ between each reading's change from the family and the point's "
           "pn_inhadd, APL→bouton factor and KC–KC factor.", '',
           '| reading | ρ with pn_inhadd | ρ with APL→bouton | ρ with KC–KC |', '|---|---|---|---|']
    for r in f.itertuples():
        out.append(f'| {reading_name(r.reading)} | {_f(r.rho_pn_inhadd, ".2f")} | {_f(r.rho_aplpn, ".2f")} | '
                   f'{_f(r.rho_kckc, ".2f")} |')
    return out + ['']


def pick_table(d: dict, V) -> List[str]:
    p = d['part_a_megamat_pick']
    if not len(p):
        return _waits('part A')
    out = ["Megamat's pick over the nine by its somata's sharing against each half of E136's split (by the half's own "
           "reading), and its regret at each held-out reading that reads the calyx: (the pick's value − the nine's "
           "lowest) / (the family's − the nine's lowest), against all the flies (a description).", '',
           "| megamat half | pick | reading | the pick | the nine's lowest (setting) | the family | regret |",
           '|---|---|---|---|---|---|---|']
    for r in p.itertuples():
        if not isinstance(getattr(r, 'pick_value', None), float) or not np.isfinite(r.pick_value):
            out.append(f'| {r.megamat_half} | {r.pick} | {r.reading} | – | – | – | – |')
            continue
        out.append(f'| {r.megamat_half} | {r.pick} | {reading_name(r.reading)} | {_f(r.pick_value)} | '
                   f'{_f(r.lowest)} ({r.lowest_setting}) | {_f(r.family)} | {_f(r.regret, ".2f")} |')
    return out + ['']


def setting_class(d: dict, setting: str) -> str:
    """A saved setting's class as its own experiment scored it, with the reasons for no class and the panels it is
    worse at ('–' where its experiment keeps no classes.json for it)."""
    exp, _, arm = str(setting).partition(':')
    c = (d.get('setting_classes') or {}).get(exp, {}).get(arm) if arm else None
    if not c:
        return '–'
    extra = [f"{', '.join(c['reasons'])}"] if c.get('reasons') else []
    if c.get('panel_worse'):
        extra.append('worse at ' + ', '.join(c['panel_worse']))
    return str(c.get('cls')) + (f" ({'; '.join(extra)})" if extra else '')


def lowest_table(d: dict, V) -> List[str]:
    p = d['part_a_megamat_pick']
    if not len(p):
        return _waits('part A')
    out = ["Outcome (a)'s settings: over the nine, the setting that each held-out reading that reads the calyx puts "
           "lowest (against all the flies, the mean over T), the family's value beside, and the setting's class as its "
           "own experiment scored it (E139's or E141's classes.json; strength by odor, on the read wirings and half).",
           '', "| reading | the nine's lowest | its value | the family | its class as scored |", '|---|---|---|---|---|']
    for r in p.drop_duplicates('reading').itertuples():
        out.append(f'| {reading_name(r.reading)} | {r.lowest_setting} | {_f(r.lowest)} | {_f(r.family)} | '
                   f'{setting_class(d, r.lowest_setting)} |')
        V.add(str(r.lowest_setting), 'kc_soma', f'lowest over the nine: {r.reading}', r.lowest, panel='lowest',
              half='all')
    return out + ['']


# part B's settings as E139's score_apl16.csv names them (the APL16 reads its realism bands were scored on)
REALISM_ARMS = {'family': 'family', 'A1': 'A1', 'F1000': 'F_inhadd1000', 'K1000': 'K_inhadd1000'}


def _range(x: pd.Series, spec: str = '.3f') -> str:
    x = pd.to_numeric(x, errors='coerce').dropna()
    if not len(x):
        return '–'
    lo, hi = format(x.min(), spec), format(x.max(), spec)
    return lo if lo == hi else f'{lo} to {hi}'


def realism_table(d: dict, V) -> List[str]:
    """The realism bands of part B's settings on the APL16 input as E139 scored them (no run on that input here), over
    the eight wirings, beside the KC data's values and the bands (kcq/apl_effect.py's)."""
    from kcq import apl_effect as AE
    a = d['e139_apl16']
    if not len(a):
        return _waits("E139's score_apl16.csv")
    tg = d.get('targets') or {}
    val = lambda k, spec='.3f': format(tg[k]['value'], spec) if k in tg and 'value' in tg[k] else '–'
    out = ["The realism bands on the APL16 input for part B's settings, as E139 scored them (score_apl16.csv; E150 makes "
           "no run on that input), range over the eight wirings; the KC data's values from the registry (baseline-noise "
           "units) and the bands from kcq/apl_effect.py.", '',
           '| setting | rate, APL on | APL off | ratio | response rate ρ, APL on | odors per KC, on / off | wirings flagged |',
           '|---|---:|---:|---:|---:|---:|---:|',
           f"| KC data | {val('noise_ctrl_frac')} | {val('noise_tnt_frac')} | {val('noise_rate_ratio_fraction', '.2f')} | – "
           f"| – | – |",
           f'| band | {AE.RATE_ON_BAND[0]} to {AE.RATE_ON_BAND[1]} | – | {AE.RATE_RATIO_BAND[0]} to {AE.RATE_RATIO_BAND[1]} '
           f"| {AE.RATE_RHO_MIN:.2f} or more | {AE.opk_band('on', 'noise'):.3f} / {AE.opk_band('off', 'noise'):.3f} "
           f'or less | – |']
    for s, arm in REALISM_ARMS.items():
        x = a[a['arm'] == arm]
        if not len(x):
            out.append(f'| {s} | – | – | – | – | – | – |')
            continue
        flagged = int(x['realism_flag'].fillna('').astype(str).str.len().gt(0).sum())
        out.append(f"| {s} | {_range(x['rate_on'])} | {_range(x['rate_off'])} | {_range(x['ratio'], '.2f')} | "
                   f"{_range(x['rate_rho_on'], '.2f')} | {_range(x['opk_on_tv'])} / {_range(x['opk_off_tv'])} | "
                   f'{flagged} of {len(x)} |')
        for c in ('rate_on', 'rate_off', 'ratio', 'rate_rho_on', 'opk_on_tv', 'opk_off_tv'):
            for fn, nm in ((np.nanmin, 'min'), (np.nanmax, 'max')):
                V.add(s, 'kc_soma', f'E139 apl16 {c} {nm}', fn(pd.to_numeric(x[c], errors='coerce')), panel='apl16',
                      half='all')
    return out + ['']


def prediction_table(d: dict, V) -> List[str]:
    pr, s = d['prediction'], d['part_a_consistency_summary']
    if not pr:
        return _waits('the prediction')
    out = ["The lock's prediction (a reading reads the calyx where the probe's SD of the nine's changes is at least "
           "twice its half-width) against part A's \"decided\" over the nine.", '',
           '| reading | SD of the nine | half-width | predicted | found |', '|---|---|---|---|---|']
    for reading, v in (pr.get('per_reading') or {}).items():
        found = '– (megamat: E148)'
        if reading in PROBE_KEYS and len(s):
            k, view = PROBE_KEYS[reading]
            y = s[(s['set'] == 'inhadd1000') & (s['key'] == k) & (s['view'] == view)]
            found = _yn(W_bool(y['decided'].iloc[0])) if len(y) else '–'
        out.append(f"| {reading} | {_f(v.get('sd_nine'))} | {_f(v.get('half_width'))} | "
                   f"{_yn(v.get('reads_calyx'))} | {found} |")
    return out + ['']


def outcomes_table(d: dict, V) -> List[str]:
    cl = d['classes'] or {}
    pa = cl.get('part_a') or d['part_a_classes']
    if not pa:
        return _waits('part A')
    rc = pa.get('reads_calyx') or {}
    out = ['**Reads the calyx** (decided over the nine):', '', '| panel | ' + ' | '.join(P.VIEWS) + ' |',
           '|---|' + '---|' * len(P.VIEWS)]
    for k, vs in rc.items():
        out.append(f'| {KEY_NAMES.get(k, k)} | ' + ' | '.join(_yn(vs.get(v)) for v in P.VIEWS) + ' |')
    cost = pa.get('cost_is_the_additive_terms') or {}
    out += ['', f"Agree: {len(pa.get('agree') or [])} pairs; oppose: {len(pa.get('oppose') or [])}. Megamat's soma "
            f"sharing agrees with: {', '.join(reading_name(r) for r in pa.get('megamat_sharing_agrees') or []) or 'none'}"
            f"; opposes: {', '.join(reading_name(r) for r in pa.get('megamat_sharing_opposes') or []) or 'none'}. "
            f"The cost is the additive term's: {_yn(cost.get('holds'))} (megamat's PN stages push it up: "
            f"{_yn(cost.get('pn_stages_push_up'))}; pushed down on strength: "
            f"{', '.join(KEY_NAMES.get(k, k) for k in cost.get('pushed_down') or []) or 'none'}). Read by halves "
            f"(the read-once check missed): {', '.join(KEY_NAMES.get(k, k) for k in pa.get('read_by_halves') or []) or 'none'}.",
            '']
    letters = cl.get('outcomes') or pa.get('outcomes') or []
    texts = cl.get('outcome_text') or pa.get('outcome_text') or {}
    out += ['| outcome | |', '|---|---|'] + [f'| ({k}) | {texts.get(k, P.OUTCOMES.get(k, ""))} |' for k in letters]
    out.append('')
    if cl and not cl.get('part_b'):
        out += _waits(f"part B ((g) and (h), atlas's score): {cl.get('part_b_waits')}")
    elif not cl:
        out += _waits("the score (--part score) and part B ((g) and (h), atlas's score)")
    return out


def main(score_dir: Optional[Path] = None) -> Path:
    score_dir = Path(score_dir) if score_dir is not None else P.results_dir()
    d = load(score_dir)
    V = W.Values()
    pa = d['provenance_part_a']
    head = ['# E150 write-up tables', '',
            'From results/E150_heldout_panels_calyx/ (' + (f"part A at queue {str(pa.get('queue_commit'))[:7]}, "
                                                           f"{pa.get('time')}" if pa else 'no part A yet') +
            '); written by analyses/E150_writeup_tables.py. One-fly units, lower is better; a value is the mean over '
            'T of each wiring\'s error, against all the flies unless stated.', '']
    parts = [('The lock', lock_table), ('Step 0: the probe and the identities', step0_tables),
             ('The prediction', prediction_table), ('Step 1: what each panel decides', consistency_tables),
             ('The read-once check', check_table), ('Step 2: the panels against each other', agreement_tables),
             ('Step 3: the ladders', ladder_tables), ('Step 3, beside: the fit points', fit_point_tables),
             ("Step 4: megamat's pick at the panels", pick_table),
             ("The settings the agreeing readings put lowest", lowest_table),
             ('The classes and outcomes', outcomes_table), ('Realism', realism_table)]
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
