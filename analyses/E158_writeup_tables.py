"""The tables of E158's write-up (the calyx read on a grid and fitted with validation2's baseline flies and the APL16
recordings in its loss), from the files its parts wrote to results/E158_calyx_released_panels/: the lock; step 0's
step0.json and step0_identity_*.csv; step 1's step1_entries.csv, step1_bounds.csv, step1_slopes.csv,
step1_without_pea.csv and step1_shares.csv; step 4's step4.json and tables (once all 24 cells are in); the score's
classes.json. No simulation and no fit. Each table that waits for a part says so. Under strength with the pattern of
sharing every class is a description.

Every table has a `key` column of plain ASCII row names (lowercase letters, digits and '_'). Writes writeup_tables.md,
writeup_values.csv (table, key, column, value) and tables/<table>.csv beside the parts' files.

Usage (from the repository root): ./venv/bin/python -m analyses.E158_writeup_tables [--score-dir <dir>]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import List, Optional

import pandas as pd

from analyses import E152_writeup_tables as W
from experiments import E158_calyx_released_panels as M

_f, _yn, Tables = W._f, W._yn, W.Tables
READING_NAMES = {'megamat/kc_soma': "megamat's somata", 'validation2/k': "validation2's six", 'validation2/i': 'set i', 'validation2/j': 'set j',
                 'apl16/on': 'APL16 somata, APL on', 'apl16/off': 'APL16 somata, APL off'}


def _rd(p: Path) -> pd.DataFrame:
    return pd.read_csv(p, float_precision='round_trip') if p.exists() else pd.DataFrame()


def _js(p: Path) -> dict:
    return json.loads(p.read_text()) if p.exists() else {}


def _waits(what: str) -> List[str]:
    return [f'*Waits: {what}.*', '']


def load(d: Path) -> dict:
    out = {n: _rd(d / f'{n}.csv') for n in ('step1_entries', 'step1_bounds', 'step1_slopes', 'step1_without_pea',
                                             'step1_shares', 'step4_choices', 'step4_classes', 'step4_determined',
                                             'step4_six', 'step4_rule2')}
    for n in ('lock', 'step0', 'step1', 'step4', 'classes', 'provenance_step1'):
        out[n] = _js(d / f'{n}.json')
    return out


def step0_table(d: dict, T: Tables) -> List[str]:
    s0 = d['step0']
    if not s0:
        return _waits('step 0')
    rows = [dict(key=f'identity_{k}', what=k, rows=v.get('rows'), max_abs_diff=v.get('max_abs_diff'),
                 passed=_yn(v.get('passed'))) for k, v in (s0.get('identities') or {}).items()]
    return T.add('step0_identities', pd.DataFrame(rows), dict(what='identity', rows='rows',
                                                              max_abs_diff='largest difference', passed='passed'),
                 dict(max_abs_diff='.1e'))


def step1_tables(d: dict, T: Tables) -> List[str]:
    e = d['step1_entries']
    if not len(e):
        return _waits('step 1')
    out = ["Each odor's response rate at the somata as a multiple of the mean over the reading's odors (strength by "
           "odor, its response-rate part): the flies' mean and range, the ORN recordings, the family and the 27 saved "
           "settings (the mean view over T). Leads, rule 4.", '']
    x = e.copy()
    x['reading_name'] = x['reading'].map(lambda s: READING_NAMES.get(s, s))
    out += T.add('entries', x, dict(reading_name='reading', odor='odor', flies='flies', flies_min='least',
                                    flies_max='most', orn='ORN flies', family='the family',
                                    settings_min='settings: lowest', settings_max='highest'),
                 {c: '.2f' for c in ('flies', 'flies_min', 'flies_max', 'orn', 'family', 'settings_min',
                                     'settings_max')})
    b = d['step1_bounds']
    if len(b):
        b = b.assign(reading_name=b['reading'].map(lambda s: READING_NAMES.get(s, s)))
        out += ["The saved settings taken odor by odor (per part and odor the entry nearest the flies), strength by "
                "odor against all the flies (one-fly units), the family beside: a bound no one setting reaches.", '']
        out += T.add('bounds', b, dict(reading_name='reading', bound='bound', family='the family'),
                     dict(bound='.3f', family='.3f'))
    sl = d['step1_slopes']
    if len(sl):
        x = sl[sl['who'].isin(['flies', 'family', 'E136:A1', 'E141:D5.8_inhadd1000'])].copy()
        x['reading_name'] = x['reading'].map(lambda s: READING_NAMES.get(s, s))
        out += ["How steeply the somata's strength follows the input's (the probe's slope: the flies on the ORN "
                "recordings, a setting on the model's own input).", '']
        cols = dict(reading_name='reading', who='who', slope='slope')
        fmt = dict(slope='.2f')
        for c, h in (('r', 'Pearson r'), ('lo', 'least / 5 %'), ('hi', 'most / 95 %'), ('on_orn', 'on the ORN entries')):
            if c in x:
                cols[c], fmt[c] = h, '.2f'
        out += T.add('slopes', x, cols, fmt)
    wp = d['step1_without_pea']
    if len(wp):
        x = wp[wp['setting'].isin(['family', 'E136:A1', 'E141:D5.8_inhadd1000'])].copy()
        x['reading_name'] = x['reading'].map(lambda s: READING_NAMES.get(s, s))
        out += ["Strength at validation2 with and without PEA's entry (E143's 'without'), the mean over T.", '']
        out += T.add('without_pea', x, dict(reading_name='reading', setting='setting', with_pea='with PEA',
                                            without_pea='without PEA'), dict(with_pea='.3f', without_pea='.3f'))
    sh = d['step1_shares']
    if len(sh):
        x = sh[(sh['setting'] == 'family') & (sh['part'] == 'strength/rate')]
        top = x.sort_values('share', ascending=False).groupby(['reading', 'half'], sort=False).head(3).copy()
        top['key'] = [M._key('top_share', a, b, c) for a, b, c in zip(top['reading'], top['half'], top['odor'])]
        top['reading_name'] = top['reading'].map(lambda s: READING_NAMES.get(s, s))
        out += ["The three odors that carry most of the family's squared error on the response-rate part, per reading "
                "and half (leads, rule 4).", '']
        out += T.add('top_shares', top, dict(reading_name='reading', half='flies', odor='odor', share='share'),
                     dict(share='.2f'))
    return out


def step4_tables(d: dict, T: Tables) -> List[str]:
    s4 = d['step4']
    if not s4 or s4.get('waits'):
        return _waits(f"step 4: {s4.get('waits') if s4 else 'all 24 cells'}")
    out = []
    r2 = s4.get('rule2') or {}
    rows = []
    for k, forms in r2.items():
        parts = k.split('|')
        g, w, rr = parts[0], parts[1], (parts[2] if len(parts) > 2 else 'record')
        for f, v in forms.items():
            rows.append(dict(key=M._key('rule2', g, w, rr, f), gate=g, wirings=w, reading=rr, form=f,
                             median=v.get('median'),
                             least=v.get('least'), p5=v.get('p5'), own=v.get('own'), decides=_yn(v.get('decides'))))
    if rows:
        out += ["Rule 2: ρ over the cells between each loss against one half of the flies and the other (median and "
                "minimum decide; E150's 5th percentile and the choice's own split beside). The record: after N11's guard "
                "missed, megamat's term by each half's own reading on E143's 20 fallback joint splits (ruled after the "
                "lock, with the guard's table in view); a minimum over 20 splits is a weaker test than over 200. "
                "Beside: megamat by its own reading on N4's 200 ('own200'), and rule 2 as first ruled, megamat read "
                "once on the 200 ('once200', the reading whose guard missed).", '']
        out += T.add('rule2', pd.DataFrame(rows), dict(gate='gate', wirings='wirings', reading='reading', form='loss',
                                                       median='median',
                                                       least='least', p5='5th percentile', own='own split',
                                                       decides='decides'),
                     dict(median='.2f', least='.2f', p5='.2f', own='.2f'))
    ch = d['step4_choices']
    if len(ch):
        out += ['The two choices per loss (over the cells that keep a class), their control choices.', '']
        out += T.add('choices', ch, dict(gate='gate', form='loss', side='side', cell='cell', loss='loss',
                                         lowest_all24='lowest of all 24', control_cell='control choice',
                                         control_fall='control fall'), dict(loss='.3f', control_fall='.3f'))
    kc = d['step4_classes']
    if len(kc):
        out += ["The choices' classes where read (under strength with the pattern a description), with \"stands\".", '']
        out += T.add('classes', kc, dict(gate='gate', side='side', cell='cell', wording='class', fall='fall', bar='bar',
                                         control_fall='control fall', share='share of resamples',
                                         stands='stands'), dict(fall='.3f', bar='.3f', control_fall='.3f',
                                                                share='.2f'))
    dt = d['step4_determined']
    if len(dt):
        out += T.add('determined', dt, dict(gate='gate', factor='factor', determined='determined',
                                            within_one_step='within one step'))
    six = d['step4_six']
    if len(six):
        out += ["The cells at the six against no step (mean view over T; E155's and E156's pairings), and PEA's entry.",
                '']
        out += T.add('six', six, {'cell': 'cell', 'value:strength': 'strength', 'scored:strength': 'as scored',
                                  'own:strength': 'against its own input', 'value:pattern': 'pattern',
                                  'scored:pattern': 'pattern as scored', 'own:pattern': 'pattern, own input',
                                  'pea': "PEA's entry"},
                     {'value:strength': '.3f', 'value:pattern': '.3f', 'pea': '.2f'})
    return out


def outcomes_table(d: dict, T: Tables) -> List[str]:
    cl = d['classes']
    if not cl:
        return _waits('the score (--part score)')
    letters = cl.get('outcomes') or []
    waits = cl.get('waits') or {}
    by_part = (d['lock'] or {}).get('letters_by_part') or M.LETTERS_BY_PART
    rows = []
    for x in 'abcdefghijk':
        applies = ('yes, the outcome' if x in 'abcde' else 'yes') if x in letters else (
            'waits' if waits else 'no')
        rows.append(dict(key=f'outcome_{x}', outcome=f'({x}) {M.OUTCOMES[x]}', applies=applies, part=by_part.get(x, '')))
    out = T.add('outcomes', pd.DataFrame(rows), dict(outcome='outcome', applies='applies', part='from'))
    for k, w in waits.items():
        out += _waits(f'{k}: {w}')
    return out


def main(score_dir: Optional[Path] = None) -> Path:
    d_ = Path(score_dir) if score_dir is not None else M.results_dir()
    d = load(d_)
    T = Tables()
    pv = d['provenance_step1']
    head = ['# E158 write-up tables', '',
            'From results/E158_calyx_released_panels/ (' + (f"queue {str(pv.get('queue_commit'))[:7]}, "
                                                             f"{pv.get('time')}" if pv else 'no step 1 yet') +
            '); written by analyses/E158_writeup_tables.py. No gate is adopted, no cell becomes a base; under strength '
            'with the pattern of sharing a class is a description. Every table has a `key` column of ASCII row names.',
            '']
    parts = [('Step 0: the identities', step0_table), ('Step 1: what a calyx can reach', step1_tables),
             ('Step 4: the grid under each loss', step4_tables), ('The outcomes', outcomes_table)]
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
