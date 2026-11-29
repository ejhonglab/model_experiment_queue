"""The tables of E153's write-up (the classes since the fit of all megamat stages read under strength with sharing and
under sharing alone, through the flies' and the odors' sampling), from the files its parts wrote to
results/E153_classes_with_sharing/: the lock; step 0's step0.json and step0_*.csv; step 1's step1_*.csv; the score's
classes.json (with hal's steps 2 and 3 and viki's steps 4 and 5 once their scores have run). No simulation and no fit.
Each table that waits for a part says so. A class under a gate other than the adopted one is written "would hold under
..." and the like (the classes' `wording`), never as a class of record.

Every table has a `key` column of plain ASCII row names (lowercase letters, digits and '_'), so that the Summary can
fill from it. Writes writeup_tables.md, writeup_values.csv (table, key, column, value) and tables/<table>.csv beside the
parts' files.

Usage (from the repository root): ./venv/bin/python -m analyses.E153_writeup_tables [--score-dir <dir>]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import List, Optional

import numpy as np
import pandas as pd

from analyses import E152_writeup_tables as W
from experiments import E153_classes_with_sharing as G

_f, _yn, Tables = W._f, W._yn, W.Tables
NINE = list(G.P.SETTING_SETS[G.P.NINE])
GATE_NAMES = G.GATE_NAMES
READING_NAMES = dict(W.READING_NAMES)


def _rd(p: Path) -> pd.DataFrame:
    return pd.read_csv(p, float_precision='round_trip') if p.exists() else pd.DataFrame()


def _js(p: Path) -> dict:
    return json.loads(p.read_text()) if p.exists() else {}


def _waits(what: str) -> List[str]:
    return [f'*Waits: {what}.*', '']


def load(d: Path) -> dict:
    out = {n: _rd(d / f'{n}.csv') for n in ('step0_identity_adopted', 'step0_identity_fits_l1',
                                            'step0_identity_heldout_views', 'step1_classes', 'step1_rule2_summary',
                                            'step1_odor_halves_summary')}
    for n in ('lock', 'step0', 'step1', 'prediction', 'classes', 'provenance_step1'):
        out[n] = _js(d / f'{n}.json')
    return out


def step0_table(d: dict, T: Tables) -> List[str]:
    s0 = d['step0']
    if not s0:
        return _waits('step 0')
    ids = s0.get('identities') or {}
    rows = [dict(key='identity_adopted', what='the adopted gate: every class as scored', rows=ids['adopted']['rows'],
                 max_abs_diff=ids['adopted']['max_abs_diff'], passed=_yn(ids['adopted']['passed'])),
            dict(key='identity_a1_two_view', what="A1's megamat change under strength with sharing against E136's",
                 rows=1, max_abs_diff=ids['a1_two_view']['max_abs_diff'], passed=_yn(ids['a1_two_view']['passed'])),
            dict(key='identity_fits_l1', what="the four fits' L1 at their picks against E148's", rows=ids['fits_l1']['rows'],
                 max_abs_diff=ids['fits_l1']['max_abs_diff'], passed=_yn(ids['fits_l1']['passed'])),
            dict(key='identity_heldout_views', what="the held-out somata's sharing and all views against E150's",
                 rows=ids['heldout_views']['rows'], max_abs_diff=ids['heldout_views']['max_abs_diff'],
                 passed=_yn(ids['heldout_views']['passed']))]
    return T.add('step0_identities', pd.DataFrame(rows), dict(what='identity', rows='rows', max_abs_diff='largest '
                                                              'difference', passed='passed'), dict(max_abs_diff='.1e'))


def classes_tables(d: dict, T: Tables) -> List[str]:
    c = d['step1_classes']
    if not len(c):
        return _waits('step 1')
    out = ["Every class record under each gate, read once (on T; megamat against the record's half of the first fit's "
           "split, the held-out panels against all their flies). A class under a gate other than strength by odor is "
           "written as what it would be; the class as scored beside.", '']
    piv = c.pivot_table(index=['table', 'arm', 'name', 'cls_scored'], columns='gate', values='wording',
                        aggfunc='first').reset_index()
    piv['key'] = [G._key('class', r.table, r.arm) for r in piv.itertuples()]
    cols = dict(table='table', arm='record', cls_scored='as scored')
    for g in G.STEP1_GATES:
        if g in piv.columns:
            cols[g] = GATE_NAMES[g]
    out += T.add('classes_by_gate', piv, cols)
    for g in G.STEP1_GATES:
        x = c[c['gate'] == g].copy()
        if not len(x):
            continue
        x['key'] = [G._key('cmp', g, r.table, r.arm) for r in x.itertuples()]
        x['fall'] = -x['megamat:change']
        colsg = {'arm': 'record', 'wording': 'class', 'fall': 'megamat fall', 'megamat:bar': 'bar',
                 'stage_worse': 'stages worse', 'panel_worse': 'panels worse', 'marks': 'marks'}
        for k in G.B.HOLDS_PANELS:
            col = f'panel/{k}:change'
            if col in x.columns:
                colsg[col] = f"{READING_NAMES.get(G.B.HOLDS_PANELS[k], k)}: change"
        out += [f'**{GATE_NAMES[g]}:** megamat\'s fall against its bar, each held-out panel\'s change (lower is better), '
                'the stages and panels beyond their spreads, the marks.', '']
        out += T.add(f'comparisons_{g}', x[x['table'].isin(['E136', 'E139', 'E141', 'E145', 'E149'])], colsg,
                     {'fall': '.3f', 'megamat:bar': '.3f', **{k: '+.3f' for k in colsg if k.startswith('panel/')}})
    return out


def rule2_table(d: dict, T: Tables) -> List[str]:
    s = d['step1_rule2_summary']
    if not len(s):
        return _waits('step 1')
    x = s.copy()
    x['reading_name'] = x['reading'].map(READING_NAMES)
    x['gate_name'] = x['gate'].map(GATE_NAMES)
    x['passes_'] = x['passes'].map(_yn)
    return ["Rule 2 per gate: ρ over the settings between the halves of the flies (each by its own reading), median and "
            "least over the splits; 'passes' at a median of 0.8 or more.", ''] + T.add(
        'rule2', x, dict(gate_name='gate', reading_name='reading', settings='settings', n_splits='splits',
                         median='median', least='least', passes_='passes'),
        dict(n_splits='.0f', median='.2f', least='.2f'))


def odor_halves_table(d: dict, T: Tables) -> List[str]:
    s = d['step1_odor_halves_summary']
    if not len(s):
        return _waits('step 1')
    x = s.copy()
    x['reading_name'] = x['reading'].map(READING_NAMES)
    x['gate_name'] = x['gate'].map(GATE_NAMES)
    return ["E152's halves of the odors read under a gate with sharing: ρ over the nine between the settings' values "
            "on the two halves of each split (all the reading's flies; the held-out somata from E152's re-reads), with "
            "E152's class.", ''] + T.add(
        'odor_halves', x, dict(gate_name='gate', reading_name='reading', n='splits', median='median', p5='5th',
                               share_above='> 0', share_below='< 0', cls='class'),
        dict(n='.0f', median='.2f', p5='.2f', share_above='.2f', share_below='.2f'))


def outcomes_table(d: dict, T: Tables) -> List[str]:
    cl = d['classes']
    if not cl:
        return _waits('the score (--part score)')
    letters = cl.get('outcomes') or []
    first = cl.get('first_of_a_to_c')
    waits = cl.get('waits') or {}
    sl = cl.get('step1') or {}
    by_part = (d['lock'] or {}).get('letters_by_part') or G.LETTERS_BY_PART
    rows = []
    for x in 'abcdefghi':
        part = by_part.get(x, '')
        if x in 'abc':
            applies = 'yes, the outcome' if first == x else ('waits for steps 2 and 3' if first is None and x in 'ab'
                                                            and 'steps_2_3' in waits else 'no')
        elif x in 'deg' and 'steps_2_3' in waits:
            applies = 'waits for steps 2 and 3'
        elif x == 'f' and 'steps_4_5' in waits:
            applies = 'waits for steps 4 and 5'
        else:
            applies = _yn(x in letters)
        rows.append(dict(key=f'outcome_{x}', outcome=f'({x}) {G.OUTCOMES[x]}', applies=applies, part=part))
    out = T.add('outcomes', pd.DataFrame(rows), dict(outcome='outcome', applies='applies', part='from'))
    out += [f"Settings at fixed scales that would hold under strength with sharing, read once: "
            f"{', '.join(sl.get('holds_once_fixed_scale') or []) or 'none'}. Rule 2 missed by a gate with sharing at: "
            f"{'; '.join(f'{GATE_NAMES[g]} at {READING_NAMES.get(r, r)}' for g, r in sl.get('h_misses') or []) or 'none'}.",
            '']
    for k, w in waits.items():
        out += _waits(f"{'steps 2 and 3 (hal)' if k == 'steps_2_3' else 'steps 4 and 5 (viki)'}: {w}")
    return out


def main(score_dir: Optional[Path] = None) -> Path:
    d_ = Path(score_dir) if score_dir is not None else G.results_dir()
    d = load(d_)
    T = Tables()
    pv = d['provenance_step1']
    head = ['# E153 write-up tables', '',
            'From results/E153_classes_with_sharing/ (' + (f"step 1 at queue {str(pv.get('queue_commit'))[:7]}, "
                                                           f"{pv.get('time')}" if pv else 'no step 1 yet') +
            '); written by analyses/E153_writeup_tables.py. No gate is adopted: strength by odor alone chooses and '
            'gates, and a class under another gate is what it would be. Every table has a `key` column of ASCII row '
            'names.', '']
    parts = [('Step 0: the identities', step0_table), ('Step 1: the classes under each gate, read once', classes_tables),
             ('Step 1: rule 2 per gate', rule2_table), ("Step 1: E152's halves of the odors under a gate with sharing",
                                                       odor_halves_table),
             ('The outcomes', outcomes_table)]
    lines = head
    for title, fn in parts:
        lines += [f'## {title}', ''] + fn(d, T)
    out = d_ / 'writeup_tables.md'
    out.write_text('\n'.join(lines) + '\n')
    T.values().to_csv(d_ / 'writeup_values.csv', index=False)
    td = d_ / 'tables'
    td.mkdir(exist_ok=True)
    for name, df in T.frames.items():
        df.to_csv(td / f'{name}.csv', index=False)
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--score-dir', type=Path, default=None)
    a = ap.parse_args()
    print(main(a.score_dir))
