"""The tables of E154's write-up (the sharing error split into its level and its pattern, with the classes since the fit
of all megamat stages read under strength with the pattern of sharing), from the files its parts wrote to
results/E154_sharing_level_pattern/: the lock; step 0's step0.json and step0_*.csv; step 1's step1_*.csv; step 3's
step3_*.csv; the score's classes.json (with hal's step 4 and viki's steps 2 and 5 once their scores have run). No
simulation and no fit. Each table that waits for a part says so. A class under a gate other than the adopted one is
written "would hold under ..." and the like (the classes' `wording`), never as a class of record.

Every table has a `key` column of plain ASCII row names (lowercase letters, digits and '_'), so that the Summary can
fill from it. Writes writeup_tables.md, writeup_values.csv (table, key, column, value) and tables/<table>.csv beside the
parts' files.

Usage (from the repository root): ./venv/bin/python -m analyses.E154_writeup_tables [--score-dir <dir>]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import List, Optional

import numpy as np
import pandas as pd

from analyses import E152_writeup_tables as W
from experiments import E154_sharing_level_pattern as S

_f, _yn, Tables = W._f, W._yn, W.Tables
GATE_NAMES = S.GATE_NAMES
READING_NAMES = dict(W.READING_NAMES)
PART_NAMES = {'sharing/who': 'who responds', 'sharing/how_strongly': 'how strongly'}
# the records the write-up reads first: the outcomes' two, the family's other fixed-scale settings and the first fit
LEAD_RECORDS = ('E139_F_inhadd314', 'E141_D1.8_inhadd1000', 'E139_F_inhadd1000', 'E139_F_inhadd3141',
                'E139_B_inhadd1000', 'E139_K_inhadd1000', 'E141_D5.8_inhadd1000', 'E141_N_inhadd1000',
                'E141_G_inhadd1000', 'E141_S_inhadd1000', 'E136_A1')


def _rd(p: Path) -> pd.DataFrame:
    return pd.read_csv(p, float_precision='round_trip') if p.exists() else pd.DataFrame()


def _js(p: Path) -> dict:
    return json.loads(p.read_text()) if p.exists() else {}


def _waits(what: str) -> List[str]:
    return [f'*Waits: {what}.*', '']


def load(d: Path) -> dict:
    out = {n: _rd(d / f'{n}.csv') for n in ('step1_split', 'step1_flies', 'step1_one_sided', 'step3_classes',
                                            'step3_rule2_summary', 'step3_odor_halves_summary')}
    for n in ('lock', 'step0', 'step1', 'step3', 'prediction', 'classes', 'provenance_step3', 'provenance_step1'):
        out[n] = _js(d / f'{n}.json')
    return out


IDENTITY_WHAT = {
    'e153': "E153's 99 class rows under its three gates, through this path",
    'decomposition': "level² + spread² + order² against every part's saved error, every reading and half",
    'e148': "E148's split of the sharing parts on its four sets of saved settings",
    'probe': "the entry's probe table (the family, its SD over T, ten settings' changes)",
    'shared_responders': 'shared responders summed over pairs against Σ k(k − 1)/2, planted tables'}


def step0_table(d: dict, T: Tables) -> List[str]:
    s0 = d['step0']
    if not s0:
        return _waits('step 0')
    ids = s0.get('identities') or {}
    rows = [dict(key=f'identity_{k}', what=IDENTITY_WHAT.get(k, k), rows=v.get('rows', v.get('tables')),
                 max_abs_diff=v.get('max_abs_diff'), passed=_yn(v.get('passed'))) for k, v in ids.items()]
    out = T.add('step0_identities', pd.DataFrame(rows), dict(what='identity', rows='rows', max_abs_diff='largest '
                                                             'difference', passed='passed'), dict(max_abs_diff='.1e'))
    nc = s0.get('no_class_records') or []
    return out + [f"Records with no class (an identity failed): {', '.join(nc) or 'none'}.", '']


def split_tables(d: dict, T: Tables) -> List[str]:
    sp = d['step1_split']
    if not len(sp):
        return _waits('step 1')
    out = ["The split of the sharing error, read once (the mean over the record's T wirings; megamat against the "
           "record's half of the first fit's split by that half's own reading, the held-out somata against all their "
           "flies). Level and pattern in one-fly units, each the root mean square over the two sharing parts (their "
           "squares add to the squared sharing error); each part's level keeps its sign (negative: the model's "
           "distances below the flies', more sharing).", '']
    fam = sp[sp['record'].isin(['family', 'family_a', 'family_b'])].copy()
    fam = fam[(fam['against'] != 'all') | (fam['record'] == 'family')]
    fam['reading_name'] = [READING_NAMES.get(r, r) + (f' (half {h[-1]})' if str(h).startswith('e136_') else '')
                           for r, h in zip(fam['reading'], fam['half'])]
    cols = dict(reading_name='reading', sharing='sharing', level='level', pattern='pattern')
    for q in S.SHARING_PARTS:
        cols[f'{q}:level'] = f'{PART_NAMES[q]}: level'
    fmt = {c: '.3f' for c in cols if c != 'reading_name'}
    fmt.update({f'{q}:level': '+.3f' for q in S.SHARING_PARTS})
    out += ["**The family:**", ''] + T.add('split_family', fam, cols, fmt)
    x = sp[sp['record'].isin(LEAD_RECORDS) & ((sp['against'] == 'half') | ~sp['reading'].str.startswith('megamat/'))]
    x = x.copy()
    x['reading_name'] = x['reading'].map(lambda r: READING_NAMES.get(r, r))
    x['the_levels_'] = x['the_levels'].map(_yn)
    out += ["**The settings' falls from the family** (on the record's wirings): of the squared sharing error and of "
            "the squared level, the level's share of the fall, and \"the level's\" (the fall positive and the level's "
            "share two thirds or more).", '']
    out += T.add('split_falls', x, dict(record='record', reading_name='reading', level='level', pattern='pattern',
                                        fall_sharing2='fall of sharing²', fall_level2='fall of level²',
                                        share_level="level's share", the_levels_="the level's"),
                 dict(level='.3f', pattern='.3f', fall_sharing2='+.3f', fall_level2='+.3f', share_level='.2f'))
    return out


def flies_table(d: dict, T: Tables) -> List[str]:
    f = d['step1_flies']
    if not len(f):
        return _waits('step 1')
    rows = []
    for (r, q), x in f.groupby(['reading', 'part'], sort=False):
        lv, pt = x['level'].to_numpy(dtype=float), x['pattern'].to_numpy(dtype=float)
        rows.append(dict(key=S._key('flies', r, q), reading=READING_NAMES.get(r, r), part=PART_NAMES[q],
                         flies=int(len(x)), level=float(np.sqrt(np.nanmean(lv ** 2))),
                         pattern=float(np.sqrt(np.nanmean(pt ** 2))),
                         level_share=float(np.nanmean(lv ** 2) / np.nanmean(x['error'].to_numpy(dtype=float) ** 2))))
    return ["One fly against the others, split the same way (root mean square over the flies, in one-fly units, so "
            "level² + pattern² is 1 over the flies): how much of the flies' own sharing differences is a level.", ''
            ] + T.add('flies_split', pd.DataFrame(rows), dict(reading='reading', part='part', flies='flies',
                                                              level='level', pattern='pattern',
                                                              level_share="level's share"),
                      dict(flies='.0f', level='.3f', pattern='.3f', level_share='.2f'))


def one_sided_table(d: dict, T: Tables) -> List[str]:
    o = d['step1_one_sided']
    if not len(o):
        return _waits('step 1')
    x = o.copy()
    x['reading_name'] = x['reading'].map(lambda r: READING_NAMES.get(r, r))
    x['part_name'] = x['part'].map(PART_NAMES)
    x['one_sided_'] = x['one_sided'].map(_yn)
    x['reading_one_sided_'] = x['reading_one_sided'].map(_yn)
    return ["The sign of every saved setting's level, on every saved wiring and half (E143's 23 at megamat, E150's 27 "
            "at the held-out somata): above (the model's distances above the flies') and below.", ''] + T.add(
        'one_sided', x, dict(reading_name='reading', part_name='part', halves='halves', n='levels', above='above',
                             below='below', one_sided_='one-sided', reading_one_sided_='reading one-sided'),
        dict(halves='.0f', n='.0f', above='.0f', below='.0f'))


def classes_tables(d: dict, T: Tables) -> List[str]:
    c = d['step3_classes']
    if not len(c):
        return _waits('step 3')
    out = ["Every class record under each gate, read once (on T; megamat against the record's half of the first fit's "
           "split, the held-out panels against all their flies). A class under a gate other than strength by odor is "
           "written as what it would be; the class as scored beside.", '']
    piv = c.pivot_table(index=['table', 'arm', 'name', 'cls_scored'], columns='gate', values='wording',
                        aggfunc='first').reset_index()
    piv['key'] = [S._key('class', r.table, r.arm) for r in piv.itertuples()]
    cols = dict(table='table', arm='record', cls_scored='as scored')
    for g in ('strength_sharing', 'strength_pattern', 'strength_level', 'sharing', 'pattern', 'level',
              'strength_breadth'):
        if g in piv.columns:
            cols[g] = GATE_NAMES[g]
    out += T.add('classes_by_gate', piv, cols)
    for g in ('strength_pattern', 'strength_level'):
        x = c[c['gate'] == g].copy()
        if not len(x):
            continue
        x['key'] = [S._key('cmp', g, r.table, r.arm) for r in x.itertuples()]
        x['fall'] = -x['megamat:change']
        colsg = {'arm': 'record', 'wording': 'class', 'fall': 'megamat fall', 'megamat:bar': 'bar',
                 'stage_worse': 'stages worse', 'panel_worse': 'panels worse', 'marks': 'marks'}
        for k in S.B.HOLDS_PANELS:
            col = f'panel/{k}:change'
            if col in x.columns:
                colsg[col] = f"{READING_NAMES.get(S.B.HOLDS_PANELS[k], k)}: change"
        out += [f'**{GATE_NAMES[g]}:** megamat\'s fall against its bar, each held-out panel\'s change (lower is better), '
                'the stages and panels beyond their spreads, the marks.', '']
        out += T.add(f'comparisons_{g}', x[x['table'].isin(['E136', 'E139', 'E141', 'E145', 'E149'])], colsg,
                     {'fall': '.3f', 'megamat:bar': '.3f', **{k: '+.3f' for k in colsg if k.startswith('panel/')}})
    return out


def rule2_table(d: dict, T: Tables) -> List[str]:
    s = d['step3_rule2_summary']
    if not len(s):
        return _waits('step 3')
    x = s.copy()
    x['reading_name'] = x['reading'].map(lambda r: READING_NAMES.get(r, r))
    x['gate_name'] = x['gate'].map(GATE_NAMES)
    x['settings_name'] = x['settings'].map(lambda v: W.SETTINGS_NAMES.get(v, v))
    x['passes_'] = x['passes'].map(_yn)
    return ["Rule 2 per gate: ρ over the settings between the halves of the flies (each by its own reading), median and "
            "least over the splits; 'passes' at a median of 0.8 or more.", ''] + T.add(
        'rule2', x, dict(gate_name='gate', reading_name='reading', settings_name='settings', n_splits='splits',
                         median='median', least='least', passes_='passes'),
        dict(n_splits='.0f', median='.2f', least='.2f'))


def odor_halves_table(d: dict, T: Tables) -> List[str]:
    s = d['step3_odor_halves_summary']
    if not len(s):
        return _waits('step 3')
    x = s.copy()
    x['reading_name'] = x['reading'].map(lambda r: READING_NAMES.get(r, r))
    x['gate_name'] = x['gate'].map(GATE_NAMES)
    return ["E152's halves of megamat's odors read under the two new gates: ρ over the nine between the settings' "
            "values on the two halves of each split (all the flies), with E152's class.", ''] + T.add(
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
    mine = cl.get('mine') or {}
    by_part = (d['lock'] or {}).get('letters_by_part') or S.LETTERS_BY_PART
    rows = []
    for x in 'abcdefghij':
        part = by_part.get(x, '')
        if x in 'abc':
            applies = 'yes, the outcome' if first == x else ('waits for step 4' if first is None and 'step4' in waits
                                                            else 'no')
        elif x in 'di' and 'step4' in waits:
            applies = 'waits for step 4'
        elif x in 'eh' and 'steps25' in waits:
            applies = 'waits for steps 2 and 5'
        else:
            applies = _yn(x in letters)
        rows.append(dict(key=f'outcome_{x}', outcome=f'({x}) {S.OUTCOMES[x]}', applies=applies, part=part))
    out = T.add('outcomes', pd.DataFrame(rows), dict(outcome='outcome', applies='applies', part='from'))
    fb = mine.get('f_by') or {}
    gb = mine.get('g_by') or {}
    if fb:
        out += ['(f), the pattern alone under rule 2 at each soma reading: ' +
                '; '.join(f"{READING_NAMES.get(r, r)} {'passes' if v else 'misses' if v is False else 'not read'}"
                          for r, v in fb.items()) + '.', '']
    if gb:
        out += ['(g), the level alone under rule 2 against one-sided: ' +
                '; '.join(f"{READING_NAMES.get(r, r)} {'passes' if v.get('level_passes') else 'misses'}, "
                          f"{'one-sided' if v.get('one_sided') else 'not one-sided'}" for r, v in gb.items()) + '.', '']
    names = {'step4': 'step 4 (hal)', 'steps25': 'steps 2 and 5 (viki)'}
    for k, w in waits.items():
        out += _waits(f'{names.get(k, k)}: {w}')
    return out


def main(score_dir: Optional[Path] = None) -> Path:
    d_ = Path(score_dir) if score_dir is not None else S.results_dir()
    d = load(d_)
    T = Tables()
    pv = d['provenance_step3'] or d['provenance_step1']
    head = ['# E154 write-up tables', '',
            'From results/E154_sharing_level_pattern/ (' + (f"queue {str(pv.get('queue_commit'))[:7]}, "
                                                             f"{pv.get('time')}" if pv else 'no step 1 or 3 yet') +
            '); written by analyses/E154_writeup_tables.py. No gate is adopted: strength by odor alone chooses and '
            'gates, and a class under another gate is what it would be. Every table has a `key` column of ASCII row '
            'names.', '']
    parts = [('Step 0: the identities', step0_table), ('Step 1: the split, read once', split_tables),
             ("Step 1: the flies' own split", flies_table), ('Step 1: one-sided readings', one_sided_table),
             ('Step 3: the classes under each gate, read once', classes_tables), ('Step 3: rule 2 per gate', rule2_table),
             ("Step 3: E152's halves of megamat's odors under the new gates", odor_halves_table),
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
