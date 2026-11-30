"""The tables of E157's write-up (the dendrite recordings read as the model's boutons are read: the four rungs of the
flies' own dendrites and of the mean table, the rise's parts, and the saved settings against rung 4 of the mean table),
from the files its parts wrote to results/E157_bouton_step_like_for_like/: the lock; step 0's step0.json and
step0_identity_*.csv; step 1's step1_rungs.csv and step1.json; step 2's step2_settings.csv and step2.json; the score's
classes.json (with viki's steps 3 to 5 once her score has run). No simulation and no fit. Each table that waits for a
part says so. On the pattern of sharing every class is a description.

Every table has a `key` column of plain ASCII row names (lowercase letters, digits and '_'), so that the Summary can
fill from it. Writes writeup_tables.md, writeup_values.csv (table, key, column, value) and tables/<table>.csv beside the
parts' files.

Usage (from the repository root): ./venv/bin/python -m analyses.E157_writeup_tables [--score-dir <dir>]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import List, Optional

import pandas as pd

from analyses import E152_writeup_tables as W
from analyses import E155_writeup_tables as W5
from experiments import E157_bouton_step_like_for_like as M

_f, _yn, Tables = W._f, W._yn, W.Tables
TERM_NAMES = dict(W5.TERM_NAMES)
WHICH_NAMES = {'each_flys_own': "each fly's own tables", 'mean_table': 'the mean table'}
RUNG_NAMES = {1: 'counted once, the dendrite reading', 2: "counted by the hemibrain's boutons, the dendrite reading",
              3: 'counted once, the bouton reading', 4: 'counted by its boutons, the bouton reading'}
CLS = ('nearer than no step', 'level with no step', 'further than no step')


def _rd(p: Path) -> pd.DataFrame:
    return pd.read_csv(p, float_precision='round_trip') if p.exists() else pd.DataFrame()


def _js(p: Path) -> dict:
    return json.loads(p.read_text()) if p.exists() else {}


def _waits(what: str) -> List[str]:
    return [f'*Waits: {what}.*', '']


def load(d: Path) -> dict:
    out = {n: _rd(d / f'{n}.csv') for n in ('step1_rungs', 'step1_option_i', 'step2_settings')}
    for n in ('lock', 'step0', 'step1', 'step2', 'classes', 'provenance_step1', 'provenance_step2'):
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


def rungs_tables(d: dict, T: Tables) -> List[str]:
    r = d['step1_rungs']
    if not len(r):
        return _waits('step 1')
    out = ["The dendrite recordings through the four rungs, as predictions for the bouton flies (one-fly units, lower "
           "is nearer): (1) " + RUNG_NAMES[1] + '; (2) ' + RUNG_NAMES[2] + '; (3) ' + RUNG_NAMES[3] + '; (4) ' +
           RUNG_NAMES[4] + ". The rise is rung 4 minus rung 1; the counting's and the reading's parts are the means "
           "over the two orders and add to it. 'Share above' is the share of the resamples of the bouton flies on "
           "which rung 4 lies above the yardstick as scored (paired: the dendrite flies redrawn beside).", '']
    for (units, noise), g in r.groupby(['units', 'noise'], sort=False):
        x = g[g['term'].isin(list(M.CLASS_TERMS))].copy()
        x['which_name'] = x['which'].map(lambda s: WHICH_NAMES.get(s, s))
        x['term_name'] = x['term'].map(lambda s: TERM_NAMES.get(s, s))
        x['readings_wording'] = [f'{c} (a description)' if t == 'pattern' else c
                                 for c, t in zip(x['readings_class'], x['term'])]
        x['rise_wording'] = [f'{c} (a description)' if (t == 'pattern' or k == 'description') else c
                             for c, t, k in zip(x['rise_class'], x['term'], x.get('rise_kind', ['decides'] * len(x)))]
        noise_s = 'with the bouton flies\' noise' if bool(noise) else 'without the added noise (beside)'
        out += [f"**In {'noise units (the lock' + chr(39) + 's)' if units == 'noise' else 'the dF/F ladder (beside: rungs 1 and 2 the lock' + chr(39) + 's, rungs 3 and 4 the dF/F tables; the rise a description)'}, "
                f"{noise_s}:**", '']
        cols = dict(which_name='tables', term_name='term', rung1='rung 1', rung2='rung 2', rung3='rung 3',
                    rung4='rung 4', rise='rise', counting="counting's part", reading="reading's part",
                    above_yardstick='share above', paired_above='share above (paired)',
                    rise_above_zero='rise above zero', readings_wording='the yardstick', rise_wording='the rise')
        fmt = {c: '.3f' for c in ('rung1', 'rung2', 'rung3', 'rung4', 'rise', 'counting', 'reading')}
        fmt.update(above_yardstick='.2f', paired_above='.2f', rise_above_zero='.2f')
        out += T.add(f"rungs_{units}_{'noise' if bool(noise) else 'no_noise'}", x, cols, fmt)
    b = r[(r['which'] == 'each_flys_own') & (r['units'] == 'noise') & r['noise'].astype(bool) &
          r['term'].isin(list(M.CLASS_TERMS))].copy() if 'rung1_28' in r else pd.DataFrame()
    if len(b):
        b['key'] = [M._key('shared28', t) for t in b['term']]
        b['term_name'] = b['term'].map(lambda s: TERM_NAMES.get(s, s))
        out += ["Beside, a lead (rule 4): rungs 1 and 2 of each fly's own tables on the 28 alone (VA4 left out), the "
                "rise and its class with them, and whether the class differs (a near-tie, rule 5).", '']
        out += T.add('shared28', b, dict(term_name='term', rung1='rung 1', rung1_28='rung 1, the 28',
                                         rung2='rung 2', rung2_28='rung 2, the 28', rise_28='rise, the 28',
                                         counting_28="counting's part, the 28", rise_class='the rise',
                                         rise_class_28='the rise, the 28', rise_near_tie='near-tie'),
                     {c: '.3f' for c in ('rung1', 'rung1_28', 'rung2', 'rung2_28', 'rise_28', 'counting_28')})
    oi = d.get('step1_option_i')
    if oi is not None and len(oi):
        x = oi[oi['term'].isin(list(M.CLASS_TERMS))].copy()
        x['which_name'] = x['which'].map(lambda s: WHICH_NAMES.get(s, s))
        x['term_name'] = x['term'].map(lambda s: TERM_NAMES.get(s, s))
        out += ["Beside, as a description and no rung: the lock's responders with dF/F as the graded values, by the "
                "dendrite reading, counted once and by the boutons.", '']
        out += T.add('option_i', x, dict(which_name='tables', term_name='term', once='counted once',
                                         by_boutons='counted by the boutons'), dict(once='.3f', by_boutons='.3f'))
    return out


def step1_table(d: dict, T: Tables) -> List[str]:
    s1 = d['step1']
    if not s1:
        return _waits('step 1')
    rows = []
    for c, v in (s1.get('by_term') or {}).items():
        rows.append(dict(key=M._key('readings', c), term=TERM_NAMES.get(c, c), readings=v.get('readings'),
                         above=v.get('above'), rise=v.get('rise'), rise_above_zero=v.get('rise_above_zero')))
    out = [f"Outcome on each fly's own tables in noise units: ({s1.get('outcome')}).", '']
    out += T.add('step1_terms', pd.DataFrame(rows), dict(term='term', readings='the yardstick', above='share above',
                                                         rise='the rise', rise_above_zero='rise above zero'),
                 dict(above='.2f', rise_above_zero='.2f'))
    j = s1.get('j') or {}
    jr = [dict(key=M._key('dff', c), term=TERM_NAMES.get(c, c), noise=v.get('noise'), dff=v.get('dff'),
               same=v.get('status')) for c, v in (j.get('by_term') or {}).items()]
    if jr:
        out += [f"In dF/F (beside): outcome ({j.get('outcome_dff')}) against ({j.get('outcome_noise')}) in noise "
                f"units.", '']
        out += T.add('step1_dff', pd.DataFrame(jr), dict(term='term', noise='noise units', dff='dF/F', same='(j)'))
    nt = s1.get('near_ties') or []
    if nt:
        x = pd.DataFrame(nt)
        x['key'] = [M._key('near_tie', k.split(',')[0], u, t) for k, u, t in zip(x['kind'], x['units'], x['term'])]
        out += ["Near-ties (rule 5): a class of the yardstick that differs for the mean table, and a rise class that "
                "differs with rungs 1 and 2 on the 28 alone.", '']
        out += T.add('near_ties', x, dict(kind='class', units='units', term='term', each_flys_own="each fly's own",
                                          other='the other reading'))
    return out


def settings_tables(d: dict, T: Tables) -> List[str]:
    st = d['step2_settings']
    if not len(st):
        return _waits('step 2')
    x = st[st['read'].astype(bool)].copy()
    classed = x[~x['name'].isin(list(M.NO_CLASS)) & ~x.get('no_class', pd.Series(False, index=x.index)).astype(bool)]
    rows = []
    for c in M.CLASS_TERMS:
        cnt = lambda col: ' / '.join(str(int((classed[col] == k).sum())) for k in CLS)  # noqa: E731
        rows.append(dict(key=M._key('counts', c), term=TERM_NAMES.get(c, c),
                         mean_table=float(x[f'mean_table:{c}'].iloc[0]) if len(x) else None,
                         each_flys_own=float(x[f'own:{c}'].iloc[0]) if len(x) else None,
                         yardstick=float(x[f'yardstick:{c}'].iloc[0]) if len(x) else None,
                         lowest=float(classed[f'value:{c}'].min()) if len(classed) else None,
                         highest=float(classed[f'value:{c}'].max()) if len(classed) else None,
                         mean_table_cls=cnt(f'mean_table:{c}:cls'), own_cls=cnt(f'own:{c}:cls'),
                         e155_cls=cnt(f'e155_cls:{c}'), dff_cls=cnt(f'dff_mean_table:{c}:cls'),
                         near_ties=int(classed.get(f'near_tie:{c}', pd.Series(dtype=bool)).astype(bool).sum())))
    out = ["Megamat's 23 at the boutons against rung 4 of the mean table (the class of record), with the class against "
           "rung 4 of each fly's own tables and E155's class as scored beside (the classed settings, nearer / level / "
           "further; on the pattern a description).", '']
    out += T.add('counts', pd.DataFrame(rows),
                 dict(term='term', mean_table='rung 4, the mean table', each_flys_own="rung 4, each fly's own",
                      yardstick='as scored', lowest='settings: lowest', highest='highest',
                      mean_table_cls='against the mean table', own_cls="against each fly's own",
                      e155_cls='as scored (E155)', dff_cls='against the mean table in dF/F',
                      near_ties='near-ties'),
                 dict(mean_table='.3f', each_flys_own='.3f', yardstick='.3f', lowest='.3f', highest='.3f'))
    for c in M.CLASS_TERMS:
        y = x.copy()
        y['key'] = [M._key('setting', c, n) for n in y['name']]
        out += [f'**{TERM_NAMES.get(c, c)}:**', '']
        out += T.add(f'settings_{c}', y, {'name': 'setting', f'value:{c}': 'value',
                                          f'mean_table:{c}': 'rung 4, the mean table',
                                          f'mean_table:{c}:below': 'share below', f'mean_table:{c}:above': 'share above',
                                          f'mean_table:{c}:wording': 'class', f'own:{c}:cls': "against each fly's own",
                                          f'e155_cls:{c}': 'as scored', f'dff_mean_table:{c}:cls': 'in dF/F'},
                     {f'value:{c}': '.3f', f'mean_table:{c}': '.3f', f'mean_table:{c}:below': '.2f',
                      f'mean_table:{c}:above': '.2f'})
    return out


def outcomes_table(d: dict, T: Tables) -> List[str]:
    cl = d['classes']
    if not cl:
        return _waits('the score (--part score)')
    letters = cl.get('outcomes') or []
    waits = cl.get('waits') or {}
    by_part = (d['lock'] or {}).get('letters_by_part') or M.LETTERS_BY_PART
    clauses = cl.get('clauses') or {}
    steps35 = cl.get('steps35') or {}
    rows = []
    for x in 'abcdefghijk':
        sub = [k for k in (('e_settings', 'e_family') if x == 'e' else ('j_pattern', 'j_strength') if x == 'j' else
                           tuple(k for k in clauses if k.startswith('g_')) if x == 'g' else ())]
        if x in 'ghi' and 'steps35' in waits:
            applies = "waits for viki's steps 3 to 5"
        elif sub:
            applies = '; '.join(f'{k}: {clauses.get(k, "not read")}' for k in sub)
        elif x in 'hi' and isinstance(steps35.get(x), dict) and steps35[x].get('applies', False) is None:
            # viki's score gives applies None where the letter is not read (e.g. (i) when every arm fails its identity)
            by_term = steps35[x].get('by_term') or {}
            applies = 'not read' + (' (' + '; '.join(f'{k}: {v}' for k, v in by_term.items()) + ')' if by_term else '')
        else:
            applies = ('yes, the outcome' if x in 'abc' else 'yes') if x in letters else 'no'
        rows.append(dict(key=f'outcome_{x}', outcome=f'({x}) {M.OUTCOMES[x]}', applies=applies, part=by_part.get(x, '')))
    out = T.add('outcomes', pd.DataFrame(rows), dict(outcome='outcome', applies='applies', part='from'))
    for k, w in waits.items():
        out += _waits(f"{'steps 3 to 5 (viki)' if k == 'steps35' else k}: {w}")
    return out


def main(score_dir: Optional[Path] = None) -> Path:
    d_ = Path(score_dir) if score_dir is not None else M.results_dir()
    d = load(d_)
    T = Tables()
    pv = d['provenance_step2'] or d['provenance_step1']
    head = ['# E157 write-up tables', '',
            'From results/E157_bouton_step_like_for_like/ (' + (f"queue {str(pv.get('queue_commit'))[:7]}, "
                                                                f"{pv.get('time')}" if pv else 'no step 1 or 2 yet') +
            '); written by analyses/E157_writeup_tables.py. No gate is adopted and no setting is chosen; a class on the '
            'pattern is a description. Every table has a `key` column of ASCII row names.', '']
    parts = [('Step 0: the identities', step0_table), ('Step 1: the dendrite recordings through the four rungs',
                                                       rungs_tables),
             ('Step 1: the yardstick, the rise and dF/F', step1_table),
             ('Step 2: the settings against the like-for-like yardstick', settings_tables),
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
