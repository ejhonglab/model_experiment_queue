"""The tables of E151's write-up (validation2's reading of the calyx on its other flies and odors and with each ORN
fly's own input), from the files its parts wrote to results/E151_validation2_other_flies/: the lock; step 0's
step0.json, step0_identity.csv, step0_spreads.csv, step0_e137.csv, step0_flies.csv and prediction.json; part A's
part_a_*.csv and part_a_classes.json; the score's classes.json (with part B's, atlas's score, once it is in); part B's
reads (reads_*.csv: the realism of every read). No simulation and no fit. Each table that waits for a part says so.

Writes writeup_tables.md and writeup_values.csv (the same numbers, long: arm, stage, panel, condition, half, statistic,
value, via E136's Values; the arm is a setting, a set of the saved settings or a ladder, the panel a set of flies)
beside the parts' files.

Usage (from the repository root): ./venv/bin/python -m analyses.E151_writeup_tables [--score-dir <dir>]
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import List, Optional

import numpy as np
import pandas as pd

from analyses import E136_writeup_tables as W
from experiments import E151_validation2_other_flies as P

_f, _yn = W._f, W._yn
SET_NAMES = {'k': 'set k (the six)', 'i': 'set i', 'j': 'set j', 'all20': 'all 20'}
SETTINGS_NAMES = {'inhadd1000': 'the nine at pn_inhadd 1000', 'all': 'all 27', 'family_norm': "the family's five",
                  'fit_points': 'the nine fit points'}
ODORS_NAMES = {'own': 'its odors', 'k|i': "k and i's six", 'k|j': "k and j's seven", 'i|j': "i and j's six",
               'anchor': 'anchor rule', 'scale_per_fly': 'a scale per fly'}


def reading_name(r: str) -> str:
    """'<set>/<odors>' (or 'cmix/<view>') in the tables."""
    s, _, o = str(r).partition('/')
    if s == 'cmix':
        return f'control mixtures, {o}'
    return f'{SET_NAMES.get(s, s)}, {ODORS_NAMES.get(o, o)}'


def _rd(p: Path) -> pd.DataFrame:
    return pd.read_csv(p, float_precision='round_trip') if p.exists() else pd.DataFrame()


def _js(p: Path) -> dict:
    return json.loads(p.read_text()) if p.exists() else {}


def _waits(what: str) -> List[str]:
    return [f'*Waits: {what}.*', '']


def _b(v) -> bool:
    return str(v) in ('True', '1', '1.0', 'true')


def load(score_dir: Path) -> dict:
    """Everything the tables read from `score_dir`."""
    d = {n: _rd(score_dir / f'{n}.csv') for n in (
        'step0_identity', 'step0_spreads', 'step0_e137', 'step0_flies', 'part_a_consistency_summary',
        'part_a_agreement', 'part_a_ladders', 'part_a_picks', 'part_a_cmix', 'part_a_groups',
        'part_a_consistency_summary_all8', 'part_a_agreement_all8')}
    for n in ('lock', 'step0', 'prediction', 'part_a_classes', 'classes', 'provenance_part_a', 'provenance_step0',
              'provenance_views', 'provenance_score'):
        d[n] = _js(score_dir / f'{n}.json')
    reads = [pd.read_csv(f) for f in sorted(score_dir.glob('reads_*.csv'))]
    d['reads'] = (pd.concat(reads, ignore_index=True, sort=False).drop_duplicates('tag', keep='last')
                  if reads else pd.DataFrame())
    d['score_b_files'] = sorted(p.name for p in score_dir.glob('score_part_b_*'))
    lp = score_dir / 'lock.json'
    d['lock_sha256'] = hashlib.sha256(lp.read_bytes()).hexdigest() if lp.exists() else '–'
    return d


def lock_table(d: dict, V) -> List[str]:
    lk = d['lock']
    if not lk:
        return _waits('the lock')
    c = lk.get('commits') or {}
    return [f"Written {lk.get('time', '–')} on {lk.get('host', '–')} from queue {str(c.get('queue_commit'))[:7]} "
            f"(dirty: {_yn(c.get('queue_dirty'))}); sha256 {str(d.get('lock_sha256'))[:12]}; "
            f"{len(lk.get('files') or {})} files checked; revisions: {len(lk.get('revisions') or [])}; "
            f"{len(lk.get('judgments') or []) - 1} readings where the entry is silent.", '']


def step0_tables(d: dict, V) -> List[str]:
    s0 = d['step0']
    if not s0:
        return _waits('step 0')
    out = ['| identity | rows | largest difference | passed |', '|---|---:|---:|---|',
           f"| E150's validation2 rows through this path (27 settings, T, set k as scored and each half by its own "
           f"reading) | {s0.get('identity_rows')} | {float(s0.get('identity_max_abs_diff', np.nan)):.1e} | "
           f"{_yn(s0.get('identity_passed'))} |"]
    sp = d['step0_spreads']
    for r in sp.itertuples():
        out.append(f"| E136's spread of validation2, {r.view}, from the family's {int(r.n_wirings)} wirings as scored "
                   f'| 1 | {float(r.abs_diff):.1e} | {_yn(float(r.abs_diff) <= 1e-12)} |')
    for r in d['step0_e137'].itertuples():
        out.append(f"| E137's floors and one fly against the others on the 20, {r.rule} "
                   f'| {int(r.n_columns)} | {float(r.max_abs_diff):.1e} | {_yn(_b(r.passed))} |')
    failed = ', '.join(s0.get('identity_failed_settings') or []) or 'none'
    out += ['', f"Settings with no class (their identity failed): {failed}. Beside: set k's own reading of all six "
            f"(the six set the curve and the noise) against E150's 'all' (all 20 set them): median difference on "
            f"strength {_f(s0.get('own_all_six_vs_e150_all_median_abs_diff_strength'))}, largest over the views "
            f"{_f(s0.get('own_all_six_vs_e150_all_max_abs_diff'))}. The control mixtures' readings that read the calyx "
            f"in E150: {', '.join(s0.get('cmix_calyx_views') or [])} (as locked: {_yn(s0.get('cmix_calyx_as_locked'))}).",
            '']
    V.add('family', 'kc_soma', 'step 0 identity: largest difference', s0.get('identity_max_abs_diff'), panel='k',
          half='all')
    return out


def flies_table(d: dict, V) -> List[str]:
    fl = d['step0_flies']
    if not len(fl):
        return _waits('step 0')
    out = ["Each reading's flies (no model): the floor (resampled sets of the same flies) and one fly against the "
           'others, strength by odor and all views, in the reading\'s one-fly units.', '',
           '| set | odors | flies | odors read | floor, strength | one fly vs the others, strength (mean / largest) | '
           'floor, all views | most atypical fly |', '|---|---|---:|---:|---:|---:|---:|---|']
    for r in fl.itertuples():
        lab = r.odors if str(r.half) == 'all' else f'{r.odors}, {r.half}'
        out.append(f'| {SET_NAMES.get(r.set, r.set)} | {ODORS_NAMES.get(lab, lab)} | {int(r.n_flies)} | '
                   f"{_f(getattr(r, 'n_odors', np.nan), '.0f')} | {_f(getattr(r, 'floor_view_strength', np.nan))} | "
                   f"{_f(getattr(r, 'loo_mean_view_strength', np.nan))} / {_f(getattr(r, 'loo_max_view_strength', np.nan))} | "
                   f"{_f(getattr(r, 'floor_error', np.nan))} | {getattr(r, 'loo_max_fly', '–')} |")
        V.add('flies', 'kc_soma', f'floor strength, {r.odors}', getattr(r, 'floor_view_strength', np.nan),
              panel=str(r.set), half=str(r.half))
    return out + ['']


def prediction_table(d: dict, V) -> List[str]:
    pr, pa = d['prediction'], d['part_a_classes']
    if not pr:
        return _waits('the prediction')
    found = {}
    if pa:
        found = {'found_again_i': pa['found_again']['i'], 'found_again_j': pa['found_again']['j'],
                 'found_again_both': pa['found_again']['i'] and pa['found_again']['j'],
                 'i_reads_calyx_strength': pa['reads_calyx']['i']['strength'],
                 'j_reads_calyx_strength': pa['reads_calyx']['j']['strength']}
        for x in 'abcdefgj':
            found[x] = x in (pa.get('outcomes') or [])
    cl = d['classes'] or {}
    for x in (cl.get('outcomes') or []):
        found[x] = True
    out = ["The lock's prediction from the planner's chances (holds above 1 in 2, does not hold below, even at 1 in 2) "
           "against what part A (and the score) found.", '', '| class | chance | predicted | found |',
           '|---|---|---|---|']
    for k, v in (pr.get('per_class') or {}).items():
        f = found.get(k)
        out.append(f"| {k} | {v.get('chance')} | {v.get('predicted')} | {'–' if f is None else _yn(f)} |")
    return out + ['', f"Predicted outcome: ({pr.get('predicted_outcome')}).", '']


def consistency_tables(d: dict, V) -> List[str]:
    s = d['part_a_consistency_summary']
    if not len(s):
        return _waits('part A')
    out = ["Consistency over the nine at pn_inhadd 1000, median / least over the splits (each half read by its own "
           "flies); \"decided\" (a mark) at a median of 0.8 or more and a least of 0.5 or more (the 5th percentile with "
           "more than 35 splits).", '', '| reading | splits | ' + ' | '.join(P.VIEWS) + ' |',
           '|---|---:|' + '---|' * len(P.VIEWS)]
    for (st, od), g in s[s['settings'] == P.NINE].groupby(['set', 'odors'], sort=False):
        cells = []
        for v in P.VIEWS:
            y = g[g['view'] == v]
            if not len(y):
                cells.append('–')
                continue
            r = y.iloc[0]
            cells.append(f"{_f(r['median'], '.2f')} / {_f(r['least'], '.2f')}" + (', decided' if _b(r['decided'])
                                                                                    else ''))
            V.add(P.NINE, 'kc_soma', f'consistency median, {v}, {od}', r['median'], panel=st, half='splits')
            V.add(P.NINE, 'kc_soma', f'consistency least, {v}, {od}', r['least'], panel=st, half='splits')
        out.append(f"| {reading_name(f'{st}/{od}')} | {int(g['n_splits'].max())} | " + ' | '.join(cells) + ' |')
    out += ['', 'The other sets of settings beside, on the sets\' own odors (median / least):', '',
            '| set | view | ' + ' | '.join(SETTINGS_NAMES[k] for k in ('all', 'family_norm', 'fit_points')) + ' |',
            '|---|---|---|---|---|']
    own = s[s['odors'] == P.OWN]
    for (st, v), g in own.groupby(['set', 'view'], sort=False):
        cells = []
        for sn in ('all', 'family_norm', 'fit_points'):
            y = g[g['settings'] == sn]
            cells.append(f"{_f(y['median'].iloc[0], '.2f')} / {_f(y['least'].iloc[0], '.2f')}"
                         + (', decided' if _b(y['decided'].iloc[0]) else '') if len(y) else '–')
        out.append(f'| {SET_NAMES.get(st, st)} | {v} | ' + ' | '.join(cells) + ' |')
    s8 = d['part_a_consistency_summary_all8']
    if len(s8):
        out += ['', 'Beside, on all eight wirings (the nine, median / least):', '',
                '| set | ' + ' | '.join(P.VIEWS) + ' |', '|---|' + '---|' * len(P.VIEWS)]
        for st, g in s8[s8['settings'] == P.NINE].groupby('set', sort=False):
            out.append(f'| {SET_NAMES.get(st, st)} | ' + ' | '.join(
                f"{_f(g[g.view == v]['median'].iloc[0], '.2f')} / {_f(g[g.view == v]['least'].iloc[0], '.2f')}"
                if (g.view == v).any() else '–' for v in P.VIEWS) + ' |')
    return out + ['']


def _agree_rows(x: pd.DataFrame) -> List[str]:
    out = ['| reading | reading | view | ρ | median | share > 0 | share < 0 | draws | class |',
           '|---|---|---|---:|---:|---:|---:|---:|---|']
    for r in x.itertuples():
        out.append(f'| {reading_name(r.a)} | {reading_name(r.b)} | {r.view} | {_f(r.rho, ".2f")} | '
                   f'{_f(r.median, ".2f")} | {_f(r.share_above, ".2f")} | {_f(r.share_below, ".2f")} | '
                   f'{int(r.n_draws)} | {r.cls} |')
    return out


def agreement_tables(d: dict, V) -> List[str]:
    a = d['part_a_agreement']
    if not len(a):
        return _waits('part A')
    out = ["ρ over the settings between two readings' values against all their flies (each set by its own reading), "
           "its median over the joint draws (every combination of one half of each, up to 1,000, else 1,000 seeded) "
           "and the shares above and below 0; agree: median 0.5 or more and above 0 on 95 %; oppose: the mirror.", '']
    for sn in (P.NINE, 'all'):
        for kind, title in (('own', "the sets on their own odors"), ('shared', 'on the odors two sets share'),
                            ('all20', 'all 20 under each rule against each set (beside)')):
            x = a[(a['settings'] == sn) & (a['kind'] == kind)]
            if not len(x):
                continue
            out += [f'**{SETTINGS_NAMES[sn]}, {title}:**', ''] + _agree_rows(x) + ['']
            for r in x.itertuples():
                V.add(sn, 'agreement', f'rho {r.a} ~ {r.b}, {r.view}', r.rho, panel=kind, half='all')
                V.add(sn, 'agreement', f'median {r.a} ~ {r.b}, {r.view}', r.median, panel=kind, half='draws')
    k = a[(a['settings'] == P.NINE) & (a['kind'] == 'own') & a['a'].eq('k/own')]
    if 'rho_k_as_scored' in k.columns and len(k):
        out += ["Beside, ρ with set k as scored (all 20 set the curve; E150's reading): " + '; '.join(
            f"{reading_name(r.b)}, {r.view} {_f(r.rho_k_as_scored, '.2f')}" for r in k.itertuples()) + '.', '']
    a8 = d['part_a_agreement_all8']
    if len(a8):
        out += [f'**Beside, on all eight wirings ({SETTINGS_NAMES[P.NINE]}):**', ''] + _agree_rows(
            a8[a8['settings'] == P.NINE]) + ['']
    return out


def ladder_tables(d: dict, V) -> List[str]:
    lad = d['part_a_ladders']
    if not len(lad):
        return _waits('part A')
    out = ["Along each ladder, each level's value against all the set's flies (its own reading; set k as scored "
           "beside), the shares of its halves whose lowest level is the low end, an interior level or the high end, the "
           "range against the set's spread, and the class.", '']
    for name, steps in P.LADDERS.items():
        levels = ' / '.join(f'{lv:g}' for _, lv in steps)
        what = 'pn_inhadd' if name == 'additive_term' else 'the dose of the inhibition among KCs (× B)'
        out += [f'**{name.replace("_", " ")}** ({what}: {levels}):', '',
                '| set | view | values | low / interior / high | range | spread | class |',
                '|---|---|---|---|---:|---:|---|']
        for r in lad[lad['ladder'] == name].itertuples():
            vals = ' / '.join(_f(v) for v in json.loads(r.values))
            cls = r.cls + (f' {r.direction}' if isinstance(getattr(r, 'direction', None), str) else '')
            st = SET_NAMES.get(r.set, r.set) + (' as scored' if r.full == P.HALF_AS_SCORED else '')
            out.append(f'| {st} | {r.view} | {vals} | {_f(r.share_low, ".2f")} / {_f(r.share_interior, ".2f")} / '
                       f'{_f(r.share_high, ".2f")} | {_f(r.range)} | {_f(r.spread)} | {cls} |')
            for (s, _), v in zip(steps, json.loads(r.values)):
                V.add(s, 'ladder', f'{name}: {r.view}, {r.full}', v, panel=str(r.set), half='all')
        out.append('')
    return out


def picks_table(d: dict, V) -> List[str]:
    p = d['part_a_picks']
    if not len(p):
        return _waits('part A')
    out = ["A description: over the nine, the setting each set puts lowest on each view (against all its flies), its "
           "regret at each other set ((the pick's value − the nine's lowest) / (the family's − the nine's lowest), "
           "the other set's own reading) and its class as its own experiment scored it.", '',
           "| set | view | pick | its value | the family | at | the pick there | the nine's lowest there | regret | "
           "class as scored |", '|---|---|---|---:|---:|---|---:|---|---:|---|']
    for r in p.itertuples():
        st = SET_NAMES.get(r.set, r.set) + (' as scored' if r.full == P.HALF_AS_SCORED else '')
        out.append(f'| {st} | {r.view} | {r.pick} | {_f(r.pick_value)} | {_f(r.family)} | {SET_NAMES.get(r.at, r.at)} '
                   f'| {_f(r.value_at)} | {_f(r.lowest_at)} ({r.lowest_setting_at}) | {_f(r.regret, ".2f")} | '
                   f'{r.class_as_scored} |')
        V.add(str(r.pick), 'kc_soma', f'pick of {r.set} ({r.full}), {r.view}: regret at {r.at}', r.regret,
              panel=str(r.set), half=str(r.full))
    return out + ['']


def cmix_table(d: dict, V) -> List[str]:
    c = d['part_a_cmix']
    if not len(c):
        return _waits('part A')
    x = c[c['settings'] == P.NINE].copy()
    x['b'] = x['b'].astype(str)
    return (["Each set's views against the control mixtures' readings that read the calyx in E150 (over the nine; the "
             "draws every combination of the set's halves and the mixtures' six).", ''] + _agree_rows(x) + [''])


def groups_table(d: dict, V) -> List[str]:
    g = d['part_a_groups']
    if not len(g):
        return _waits('part A')
    out = ["Each set by its two groups of recordings (ThorImage name ending in _tsub03, or not), each read by its own "
           "flies: ρ over the nine between the settings' values against the two groups, beside the median consistency "
           "over the set's splits.", '', '| set | tsub03 / other flies | view | ρ between the groups | median over '
           'splits | the groups are split |', '|---|---|---|---:|---:|---|']
    for r in g[g['settings'] == P.NINE].itertuples():
        sp = '–' if pd.isna(r.group_split) else f'{int(r.group_split)} of the set\'s splits'
        out.append(f'| {SET_NAMES.get(r.set, r.set)} | {int(r.n_tsub03)} / {int(r.n_other)} | {r.view} | '
                   f'{_f(r.rho_groups, ".2f")} | {_f(r.median_splits, ".2f")} | {sp} |')
        V.add(P.NINE, 'kc_soma', f'groups rho, {r.view}', r.rho_groups, panel=str(r.set), half='groups')
    return out + ['']


def outcomes_table(d: dict, V) -> List[str]:
    cl = d['classes'] or {}
    pa = cl.get('part_a') or d['part_a_classes']
    if not pa:
        return _waits('part A')
    rc = pa.get('reads_calyx') or {}
    out = ['**Reads the calyx** (decided over the nine, on the set\'s own odors; all 20 under each rule beside):', '',
           '| reading | ' + ' | '.join(P.VIEWS) + ' |', '|---|' + '---|' * len(P.VIEWS)]
    for s, vs in rc.items():
        out.append(f'| {SET_NAMES.get(s, s)} | ' + ' | '.join(_yn(vs.get(v)) for v in P.VIEWS) + ' |')
    for r, vs in (pa.get('reads_calyx_all20') or {}).items():
        out.append(f'| all 20, {ODORS_NAMES.get(r, r)} | ' + ' | '.join(_yn(vs.get(v)) for v in P.VIEWS) + ' |')
    ag = pa.get('agreement_with_k') or {}
    sh = pa.get('agreement_with_k_shared_odors') or {}
    out += ['', "**The six against sets i and j** (over the nine; on the sets' own odors, and on the odors each pair "
            'shares):', '', '| view | k with i | k with j | k with i, shared odors | k with j, shared odors |',
            '|---|---|---|---|---|']
    for v in P.VIEWS:
        out.append(f"| {v} | {(ag.get(v) or {}).get('i', '–')} | {(ag.get(v) or {}).get('j', '–')} | "
                   f"{(sh.get(v) or {}).get('i', '–')} | {(sh.get(v) or {}).get('j', '–')} |")
    lit = pa.get('literal_conditions') or {}
    f, g, j = pa.get('f') or {}, pa.get('g') or {}, pa.get('j') or {}
    letters = cl.get('outcomes') or pa.get('outcomes') or []
    why = {
        'a': f"found again in i: {_yn((pa.get('found_again') or {}).get('i'))}, in j: "
             f"{_yn((pa.get('found_again') or {}).get('j'))}",
        'b': f"literal condition: {_yn(lit.get('b'))}", 'c': f"literal condition: {_yn(lit.get('c'))}",
        'd': f"opposed by i: {_yn((pa.get('opposed') or {}).get('i'))}, by j: {_yn((pa.get('opposed') or {}).get('j'))}",
        'e': 'sharing: ' + ', '.join(f'{s} {c}' for s, c in ((pa.get('e') or {}).get('by_view') or {}).get(
            'sharing', {}).items()),
        'f': '; '.join(f"{s}: dose up {_yn(x.get('dose_up'))}, additive term down {_yn(x.get('additive_down'))}"
                       for s, x in (f.get('sets') or {}).items()),
        'g': '; '.join(f"{ODORS_NAMES.get(r, r)}: reads the calyx {_yn(x.get('reads_calyx_strength'))}, with the six "
                       f"{x.get('agreement_with_k_strength')}" for r, x in (g.get('strength') or {}).items()),
        'j': f"step 0's identity passed: {_yn(j.get('step0_identity_passed'))}, E137's: {_yn(j.get('e137_passed'))}"}
    holds = {'a': pa.get('first_of_a_to_d') == 'a', 'b': pa.get('first_of_a_to_d') == 'b',
             'c': pa.get('first_of_a_to_d') == 'c', 'd': pa.get('first_of_a_to_d') == 'd',
             'e': (pa.get('e') or {}).get('holds'), 'f': f.get('holds'), 'g': g.get('holds'), 'j': j.get('holds')}
    out += ['', '| outcome | applies | why |', '|---|---|---|']
    for x in 'abcdefgj':
        tag = 'yes, the outcome' if x == pa.get('first_of_a_to_d') else _yn(holds[x])
        out.append(f'| ({x}) {P.OUTCOMES[x]} | {tag} | {why[x]} |')
    out += ['', 'Letters: ' + ', '.join(f'({x})' for x in letters) + '.', '']
    if cl and not cl.get('part_b'):
        out += _waits(f"part B ((h), (i) and part B's identities for (j), atlas's score): {cl.get('part_b_waits')}")
    elif not cl:
        out += _waits("the score (--part score) and part B ((h) to (j), atlas's score)")
    return out


def part_b_tables(d: dict, V) -> List[str]:
    """Part B's score (atlas's): its outcome letters and its tables' files where the score has run; the reads'
    realism (from the rows, every read) beside."""
    cl = d['classes'] or {}
    out = []
    pb = cl.get('part_b')
    if pb:
        out += [f"Part B's score: outcomes {', '.join(f'({x})' for x in (pb.get('outcomes') or [])) or 'none'}; its "
                f"tables: {', '.join(d['score_b_files']) or '–'}.", '']
    else:
        out += _waits("atlas's part-B score (experiments/E151_part_b_score.py, `score_part_b`): " + str(
            cl.get('part_b_waits') or 'the score has not run'))
    r = d['reads']
    if not len(r):
        return out + _waits("part B's reads")
    out += ["Every part-B read (the reads' rows): the response rates beside validation2's operating point (the hold's "
            "targets), the somatic threshold and APL→KC after the re-hold beside the setting's own at the lab's input "
            "on the same wiring, and the largest spike counts per KC and odor.", '',
            '| setting | step | reads | held | rate, APL on (target) | APL off (target) | threshold vs own | '
            'APL→KC vs own | largest counts on / off |', '|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    rng = lambda x, s='.3f': (lambda y: '–' if not len(y) else (format(y.min(), s) if format(y.min(), s) == format(
        y.max(), s) else f'{format(y.min(), s)} to {format(y.max(), s)}'))(pd.to_numeric(x, errors='coerce').dropna())
    for (st, s), x in r.groupby(['step', 'setting'], sort=True):
        held = int(x['held'].map(_b).sum()) if 'held' in x else 0
        out.append(f"| {s} | {int(st)} | {len(x)} | {held} | {rng(x['rate_on'], '.4f')} ({rng(x['frac_on_target'], '.4f')}) "
                   f"| {rng(x['rate_off'], '.4f')} ({rng(x['frac_off_target'], '.4f')}) | "
                   f"{rng(x.get('thr_vs_own', pd.Series(dtype=float)), '.2f')} | "
                   f"{rng(x.get('apl_vs_own', pd.Series(dtype=float)), '.2f')} | "
                   f"{rng(x['max_count_on'], '.0f')} / {rng(x['max_count_off'], '.0f')} |")
        for c in ('rate_on', 'rate_off', 'thr_vs_own', 'apl_vs_own', 'max_count_on', 'max_count_off'):
            if c in x:
                v = pd.to_numeric(x[c], errors='coerce')
                V.add(s, 'kc_soma', f'part B step {int(st)} {c} min', v.min(), panel='validation2', half='reads')
                V.add(s, 'kc_soma', f'part B step {int(st)} {c} max', v.max(), panel='validation2', half='reads')
    return out + ['']


def main(score_dir: Optional[Path] = None) -> Path:
    score_dir = Path(score_dir) if score_dir is not None else P.results_dir()
    d = load(score_dir)
    V = W.Values()
    pa = d['provenance_part_a']
    head = ['# E151 write-up tables', '',
            'From results/E151_validation2_other_flies/ (' + (f"part A at queue {str(pa.get('queue_commit'))[:7]}, "
                                                              f"{pa.get('time')}" if pa else 'no part A yet') +
            '); written by analyses/E151_writeup_tables.py. One-fly units of each set\'s own flies, lower is better; a '
            "value is the mean over T of each wiring's error, against all the set's flies unless stated.", '']
    parts = [('The lock', lock_table), ('Step 0: the identities', step0_tables),
             ("Step 0: each reading's flies", flies_table), ('The prediction', prediction_table),
             ('Step 1: what each set decides', consistency_tables), ('Step 2: the sets against each other',
                                                                     agreement_tables),
             ('Step 3: the ladders', ladder_tables), ("Step 4: one set's pick at the others", picks_table),
             ("Step 5: the control mixtures' readings of the calyx", cmix_table),
             ('Step 5: the groups of recordings', groups_table), ('The classes and outcomes', outcomes_table),
             ("Part B: validation2's input flies", part_b_tables)]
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
