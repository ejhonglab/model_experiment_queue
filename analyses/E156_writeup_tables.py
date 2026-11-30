"""The tables of E156's write-up (the no-step yardstick read as the model is read: the saved settings against their own
input, the populations of model flies against theirs, and each setting's own stage before as the prediction for its
next), from the files its parts wrote to results/E156_yardstick_like_for_like/: the lock; step 0's step0.json and
step0_identity_*.csv; step 1's step1_yardsticks.csv and step1.json; step 2's step2_settings.csv, step2_loo.csv and
step2.json; step 4's step4_pairings.csv and step4.json; the score's classes.json (with viki's steps 3, 5 and 6 once
their scores have run). No simulation and no fit. Each table that waits for a part says so. On the pattern of sharing
every class is a description.

Every table has a `key` column of plain ASCII row names (lowercase letters, digits and '_'), so that the Summary can
fill from it. Writes writeup_tables.md, writeup_values.csv (table, key, column, value) and tables/<table>.csv beside the
parts' files.

Usage (from the repository root): ./venv/bin/python -m analyses.E156_writeup_tables [--score-dir <dir>]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import List, Optional

import pandas as pd

from analyses import E152_writeup_tables as W
from analyses import E155_writeup_tables as W5
from experiments import E156_yardstick_like_for_like as M

_f, _yn, Tables = W._f, W._yn, W.Tables
STEP_NAMES = dict(W5.STEP_NAMES)
TERM_NAMES = dict(W5.TERM_NAMES)


def _rd(p: Path) -> pd.DataFrame:
    return pd.read_csv(p, float_precision='round_trip') if p.exists() else pd.DataFrame()


def _js(p: Path) -> dict:
    return json.loads(p.read_text()) if p.exists() else {}


def _waits(what: str) -> List[str]:
    return [f'*Waits: {what}.*', '']


def load(d: Path) -> dict:
    out = {n: _rd(d / f'{n}.csv') for n in ('step1_yardsticks', 'step2_settings', 'step2_loo', 'step4_pairings')}
    for n in ('lock', 'step0', 'step1', 'step2', 'step4', 'classes', 'provenance_step2', 'provenance_step1'):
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


def yardsticks_table(d: dict, T: Tables) -> List[str]:
    y = d['step1_yardsticks']
    if not len(y):
        return _waits('step 1')
    x = y[~y['which'].astype(str).str.startswith('upstream_fly:')].copy()
    x['step_name'] = x['step'].map(lambda s: STEP_NAMES.get(s, s))
    out = ["Every yardstick and reading at a step from the ORNs against the yardstick as scored (one-fly units, lower is "
           "nearer; the share of the resamples of the downstream flies on which it lies above).", '']
    out += T.add('yardsticks', x, dict(step_name='step', what='reading', term='term', n_readings='readings',
                                       value='value', yardstick='as scored', above='share above'),
                 dict(n_readings='.0f', value='.3f', yardstick='.3f', above='.2f'))
    up = y[y['which'].astype(str).str.startswith('upstream_fly:')]
    if len(up):
        g = up.groupby(['step', 'term']).agg(n=('value', 'size'), mean=('value', 'mean'), least=('value', 'min'),
                                             most=('value', 'max'), mean_above=('above', 'mean')).reset_index()
        g['key'] = [M._key('upstream', a, b) for a, b in zip(g['step'], g['term'])]
        g['step_name'] = g['step'].map(lambda s: STEP_NAMES.get(s, s))
        out += ['Each upstream fly as the prediction (beside): mean, least and most over the flies, and their mean share '
                'above the yardstick as scored.', '']
        out += T.add('upstream_flies', g, dict(step_name='step', term='term', n='flies', mean='mean', least='least',
                                              most='most', mean_above='share above'),
                     dict(n='.0f', mean='.3f', least='.3f', most='.3f', mean_above='.2f'))
    return out


def settings_tables(d: dict, T: Tables) -> List[str]:
    st = d['step2_settings']
    if not len(st):
        return _waits('step 2')
    out = []
    x = st[st['wirings'] == 'T'].copy()
    rows = []
    for (n, c), g in ((k, v) for k, v in [((n, c), x[x['step'] == n]) for n in M.ORN_STEPS for c in M.CLASS_TERMS]):
        classed = g[~g['name'].isin(list(M.NO_CLASS))]
        sc, ow = M._counts(classed[f'scored:{c}:cls']), M._counts(classed[f'own:{c}:cls'])
        rows.append(dict(key=M._key('counts', n, c), step=STEP_NAMES.get(n, n), term=TERM_NAMES.get(c, c),
                         yardstick=float(g[f'yardstick:{c}'].iloc[0]) if len(g) else None,
                         own_input=float(g[f'own_input:{c}'].iloc[0]) if len(g) and f'own_input:{c}' in g else None,
                         lowest=float(classed[f'value:{c}'].min()) if len(classed) else None,
                         highest=float(classed[f'value:{c}'].max()) if len(classed) else None,
                         as_scored=' / '.join(map(str, sc)), own=' / '.join(map(str, ow))))
    out += ["The saved settings against the yardstick as scored and against their own input (the classed settings, "
            "nearer / level / further; on the pattern a description).", '']
    out += T.add('counts', pd.DataFrame(rows), dict(step='step', term='term', yardstick='as scored',
                                                    own_input="the model's own input", lowest='settings: lowest',
                                                    highest='highest', as_scored='as scored',
                                                    own='against their own input'),
                 dict(yardstick='.3f', own_input='.3f', lowest='.3f', highest='.3f'))
    for c in M.CLASS_TERMS:
        y = x[x['step'].isin(list(M.OUTCOME_STEPS)) & x['name'].isin(list(M.ELEVEN))].copy()
        y['key'] = [M._key('eleven', c, a, b) for a, b in zip(y['step'], y['name'])]
        y['step_name'] = y['step'].map(lambda s: STEP_NAMES.get(s, s))
        out += [f'**{TERM_NAMES.get(c, c)}, the eleven at the outcome readings:**', '']
        out += T.add(f'eleven_{c}', y, {'step_name': 'step', 'name': 'setting', f'value:{c}': 'value',
                                        f'yardstick:{c}': 'as scored', f'scored:{c}:below': 'share below',
                                        f'own_input:{c}': 'own input', f'own:{c}:below': 'share below (own)',
                                        f'own:{c}:wording': 'class against its own input'},
                     {f'value:{c}': '.3f', f'yardstick:{c}': '.3f', f'scored:{c}:below': '.2f',
                      f'own_input:{c}': '.3f', f'own:{c}:below': '.2f'})
    return out


def pairings_table(d: dict, T: Tables) -> List[str]:
    pr = d['step4_pairings']
    if not len(pr):
        return _waits("step 4 (after viki's step 3)")
    x = pr.copy()
    x['step_name'] = x['step'].map(lambda s: STEP_NAMES.get(s, s))
    return ["The pairings side by side, per cell that both readings hold: the two classes as scored, the two like for "
            "like, and how each pair relates (agree, adjacent, oppose).", ''] + T.add(
        'pairings', x, dict(step_name='step', setting='setting', term='term', averaged_as_scored='averaged, as scored',
                            population_as_scored='population, as scored',
                            averaged_like_for_like='averaged, like for like',
                            population_like_for_like='population, like for like',
                            relation_as_scored='relation as scored', relation_like_for_like='relation like for like'))


def outcomes_table(d: dict, T: Tables) -> List[str]:
    cl = d['classes']
    if not cl:
        return _waits('the score (--part score)')
    letters = cl.get('outcomes') or []
    waits = cl.get('waits') or {}
    by_part = (d['lock'] or {}).get('letters_by_part') or M.LETTERS_BY_PART
    rows = []
    for x in 'abcdefghij':
        if x in 'abc' and 'step4' in waits:
            applies = 'waits for step 4'
        elif x in 'gh' and 'steps56' in waits:
            applies = 'waits for steps 5 and 6'
        elif x == 'g' and 'step5' in waits:
            applies = 'waits for step 5'
        elif x == 'h' and 'step6' in waits:
            applies = 'waits for step 6'
        elif x == 'f' and 'step4' in waits:
            applies = 'waits for step 4'
        else:
            applies = ('yes, the outcome' if x in 'abc' else 'yes') if x in letters else 'no'
        rows.append(dict(key=f'outcome_{x}', outcome=f'({x}) {M.OUTCOMES[x]}', applies=applies, part=by_part.get(x, '')))
    out = T.add('outcomes', pd.DataFrame(rows), dict(outcome='outcome', applies='applies', part='from'))
    names = {'step3': "step 3 (viki)", 'steps56': 'steps 5 and 6 (viki)', 'step4': 'step 4', 'step5': 'step 5 (viki)',
             'step6': 'step 6 (viki)'}
    for k, w in waits.items():
        out += _waits(f'{names.get(k, k)}: {w}')
    return out


def main(score_dir: Optional[Path] = None) -> Path:
    d_ = Path(score_dir) if score_dir is not None else M.results_dir()
    d = load(d_)
    T = Tables()
    pv = d['provenance_step2'] or d['provenance_step1']
    head = ['# E156 write-up tables', '',
            'From results/E156_yardstick_like_for_like/ (' + (f"queue {str(pv.get('queue_commit'))[:7]}, "
                                                              f"{pv.get('time')}" if pv else 'no step 1 or 2 yet') +
            '); written by analyses/E156_writeup_tables.py. No gate is adopted and no setting is chosen; a class on the '
            'pattern is a description. Every table has a `key` column of ASCII row names.', '']
    parts = [('Step 0: the identities', step0_table), ('Step 1: the yardsticks', yardsticks_table),
             ('Step 2: the settings against their own input', settings_tables),
             ('Step 4: the pairings side by side', pairings_table), ('The outcomes', outcomes_table)]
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
