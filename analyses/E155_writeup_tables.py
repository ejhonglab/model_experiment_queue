"""The tables of E155's write-up (the saved settings against the no-step yardstick on the pattern of sharing and on
strength by odor, at every megamat stage and at the held-out somata), from the files its parts wrote to
results/E155_no_step_by_term/: the lock; step 0's step0.json and step0_identity_*.csv; step 1's step1_*.csv and
step1.json; step 2's step2_*.csv and step2_released.json; the score's classes.json (with hal's step 3 and viki's steps 4
and 5 once their scores have run). No simulation and no fit. Each table that waits for a part says so. A class on the
pattern of sharing (a view that does not gate) is written as a description, never as a class of record.

Every table has a `key` column of plain ASCII row names (lowercase letters, digits and '_'), so that the Summary can
fill from it. Writes writeup_tables.md, writeup_values.csv (table, key, column, value) and tables/<table>.csv beside the
parts' files.

Usage (from the repository root): ./venv/bin/python -m analyses.E155_writeup_tables [--score-dir <dir>]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import List, Optional

import pandas as pd

from analyses import E152_writeup_tables as W
from experiments import E155_no_step_by_term as E

_f, _yn, Tables = W._f, W._yn, W.Tables
READING_NAMES = dict(W.READING_NAMES)
STEP_NAMES = {
    'orn->pn_dendrite': "megamat's PN dendrites from the ORNs", 'orn->pn_bouton': "megamat's PN boutons from the ORNs",
    'orn->kc_claw': "megamat's KC claws from the ORNs", 'orn->kc_soma': "megamat's KC somata from the ORNs",
    'pn_dendrite->pn_bouton': 'PN dendrites to PN boutons', 'pn_bouton->kc_claw': 'PN boutons to KC claws',
    'kc_claw->kc_soma': 'KC claws to KC somata', 'orn->validation2/k': "validation2's six from the ORNs",
    'orn->cmix': 'the control mixtures from the ORNs', 'orn->kmix': 'the kiwi mixtures from the ORNs',
    'orn->validation2/i': "validation2's set i from the ORNs (beside)",
    'orn->validation2/j': "validation2's set j from the ORNs (beside)",
    'orn->apl16/on': 'the APL16 somata, APL on, from megamat\'s ORNs (beside)',
    'orn->apl16/off': 'the APL16 somata, APL off, from megamat\'s ORNs (beside)'}
TERM_NAMES = {'pattern': 'the pattern of sharing', 'strength': 'strength by odor', 'level': 'the level of sharing'}


def _rd(p: Path) -> pd.DataFrame:
    return pd.read_csv(p, float_precision='round_trip') if p.exists() else pd.DataFrame()


def _js(p: Path) -> dict:
    return json.loads(p.read_text()) if p.exists() else {}


def _waits(what: str) -> List[str]:
    return [f'*Waits: {what}.*', '']


def load(d: Path) -> dict:
    out = {n: _rd(d / f'{n}.csv') for n in ('step1_yardsticks', 'step2_settings', 'step2_loo', 'step2_loo_rereads',
                                            'step3_agree',
                                            'step3_paired', 'step3_mean_views', 'step3_claws_somata')}
    for n in ('lock', 'step0', 'step1', 'step2', 'step2_released', 'prediction', 'classes', 'provenance_step2',
              'provenance_step1', 'step3', 'step3_identities'):
        out[n] = _js(d / f'{n}.json')
    return out


IDENTITY_WHAT = {
    'e134': "E134's 72 no-step rows from the locked populations, and this path's on its seven steps",
    'e154': "E154's step-1 rows against all the flies",
    'e150_dose': "E150's ladders along the dose",
    'decomposition': "level² + spread² + order² against each yardstick's whole error",
    'probe': "the entry's three probe tables"}


def step0_table(d: dict, T: Tables) -> List[str]:
    s0 = d['step0']
    if not s0:
        return _waits('step 0')
    rows = [dict(key=f'identity_{k}', what=IDENTITY_WHAT.get(k, k), rows=v.get('rows'),
                 max_abs_diff=v.get('max_abs_diff'), passed=_yn(v.get('passed')))
            for k, v in (s0.get('identities') or {}).items()]
    out = T.add('step0_identities', pd.DataFrame(rows), dict(what='identity', rows='rows', max_abs_diff='largest '
                                                             'difference', passed='passed'), dict(max_abs_diff='.1e'))
    nc = s0.get('no_class_settings') or []
    return out + [f"Settings with no class (an identity failed): {', '.join(nc) or 'none'}.", '']


def yardstick_table(d: dict, T: Tables) -> List[str]:
    y = d['step1_yardsticks']
    if not len(y):
        return _waits('step 1')
    x = y[y['term'].isin(['pattern', 'strength', 'level', 'sharing'])].copy()
    x['step_name'] = x['step'].map(lambda s: STEP_NAMES.get(s, s))
    cols = dict(step_name='step', term='term', n_odors='odors', yardstick='no step', p5='5 %', p95='95 %',
                upstream_fly_mean='one upstream fly (mean)', one_fly_against_others='one fly against the others',
                own_unit='in that unit')
    fmt = {c: '.3f' for c in cols if c not in ('step_name', 'term', 'n_odors')}
    fmt['n_odors'] = '.0f'
    if 'model_input' in x:
        cols['model_input'] = "the model's input"
        fmt['model_input'] = '.3f'
        x['outside_'] = x['model_input_outside'].map(lambda v: '–' if pd.isna(v) else _yn(v))
        cols['outside_'] = 'outside'
    return ["The no-step yardstick by term, the flies alone (one-fly units of the downstream flies, lower is nearer): "
            "read once, its 5 to 95 % interval with both stages' flies resampled, each upstream fly as the prediction, "
            "one downstream fly against the others, the yardstick in that unit, and the model's input read as the ORN "
            "stage.", ''] + T.add('yardsticks', x, cols, fmt)


def settings_tables(d: dict, T: Tables) -> List[str]:
    st = d['step2_settings']
    if not len(st):
        return _waits('step 2')
    lock = d['lock'] or {}
    dec = (lock.get('resampling') or {}).get('decides') or (d['step2'] or {}).get('modes', ['fixed'])[0]
    bes = (lock.get('resampling') or {}).get('beside')
    out = [f"Every saved setting against its yardstick (the mean view over T against all the downstream flies; "
           f"resamples read {dec}" + (f", {bes} beside" if bes else '') + "). On the pattern each class is a "
           "description under a view that does not gate.", '']
    for term in ('pattern', 'strength'):
        x = st[~st['beside'].astype(bool) & ~st.get('e135_arm', pd.Series(False, index=st.index)).astype(bool)].copy()
        x['step_name'] = x['step'].map(lambda s: STEP_NAMES.get(s, s))
        x['key'] = [E._key(term, a, b) for a, b in zip(x['step'], x['name'])]
        cols = {'step_name': 'step', 'name': 'setting', f'value:{term}': 'value', f'yardstick:{term}': 'no step',
                f'{dec}:{term}:below': 'share below', f'{dec}:{term}:above': 'share above',
                f'{dec}:{term}:wording': 'class'}
        fmt = {f'value:{term}': '.3f', f'yardstick:{term}': '.3f', f'{dec}:{term}:below': '.2f',
               f'{dec}:{term}:above': '.2f'}
        if bes and f'{bes}:{term}:below' in x:
            cols[f'{bes}:{term}:below'] = f'share below ({bes})'
            fmt[f'{bes}:{term}:below'] = '.2f'
        if f'paired:{term}:control_below' in x:
            cols[f'paired:{term}:control_below'] = 'control (upstream mean as a model)'
            fmt[f'paired:{term}:control_below'] = '.2f'
        if f'{term}:modes_differ' in x:
            x['marked_'] = x[f'{term}:modes_differ'].map(lambda v: 'differs with both stages redrawn' if
                                                          str(v) == 'True' else '')
            cols['marked_'] = 'mark'
        out += [f'**{TERM_NAMES[term]}:**', ''] + T.add(f'settings_{term}', x, cols, fmt)
    return out


def loo_table(d: dict, T: Tables) -> List[str]:
    lo = d['step2_loo']
    if not len(lo):
        return _waits('step 2')
    lock = d['lock'] or {}
    dec = (lock.get('resampling') or {}).get('decides') or 'fixed'
    rows = []
    for (stp, nm), g in lo.groupby(['step', 'name'], sort=False):
        rec = dict(key=E._key('loo', stp, nm), step=STEP_NAMES.get(stp, stp), name=nm, parts=int(len(g)))
        for term in ('pattern', 'strength'):
            c = f'{dec}:{term}:cls'
            if c in g and g[c].notna().any():
                rec[f'{term}_classes'] = '; '.join(f'{k} {v}' for k, v in g[c].value_counts().items())
            elif f'{term}:turns' in g:
                t = g[g['read'].astype(bool)] if 'read' in g else g
                rec[f'{term}_classes'] = (f"turns on {int(t[f'{term}:turns'].astype(bool).sum())} of {len(t)} parts "
                                          "(read once)")
        rows.append(rec)
    return ["The eleven with one odor left out (megamat from E148's parts with the resamples, the held-out somata from "
            "E154's re-reads read once): the classes over the parts; a part on which a class turns is a lead (rule 4).",
            ''] + T.add('one_odor_left_out', pd.DataFrame(rows), dict(step='step', name='setting', parts='parts',
                                                                      pattern_classes='the pattern',
                                                                      strength_classes='strength'), dict(parts='.0f'))


def rereads_table(d: dict, T: Tables) -> List[str]:
    """E154's re-reads beside (no class): the odors where a re-read and the restricted saved part fall on opposite
    sides of the yardstick, by setting and step."""
    rr = d['step2_loo_rereads']
    if not len(rr) or not any(c.endswith(':marked') for c in rr.columns):
        return _waits('step 2 (the re-reads beside)')
    rows = []
    for (stp, nm), g in rr.groupby(['step', 'name'], sort=False):
        rec = dict(key=E._key('rereads', stp, nm), step=STEP_NAMES.get(stp, stp), name=nm, parts=int(len(g)))
        for c in ('pattern', 'strength'):
            col = f'{c}:marked'
            m = g[g[col].fillna(False).astype(bool)] if col in g else g.iloc[0:0]
            rec[f'{c}_marked'] = ' '.join(m['left_out'].astype(str)) or '–'
        rows.append(rec)
    return ["E154's re-reads with the split kept, beside and with no class: the odors left out on which the re-read and "
            "the restricted saved part fall on opposite sides of the yardstick.", ''] + T.add(
        'rereads_marked', pd.DataFrame(rows), dict(step='step', name='setting', parts='parts',
                                                   pattern_marked='the pattern', strength_marked='strength'),
        dict(parts='.0f'))


def released_table(d: dict, T: Tables) -> List[str]:
    rel = d['step2_released']
    if not rel:
        return _waits('step 2 (the released panels)')
    v = pd.DataFrame(rel['values'])
    v['key'] = [E._key('released', n) for n in v['name']]
    sh = rel.get('shares') or {}
    v['share_together'] = v['name'].map(lambda n: (sh.get('together') or {}).get(n, 0.0))
    cols = {'name': 'setting', 'validation2/k': "validation2's six", 'apl16/on': 'APL16, APL on',
            'apl16/off': 'APL16, APL off', 'together': 'the three together', 'share_together': 'share as the choice'}
    fmt = {c: '.3f' for c in ('validation2/k', 'apl16/on', 'apl16/off', 'together')}
    fmt['share_together'] = '.2f'
    tg = rel.get('together') or {}
    out = ["What the released panels would choose on strength by odor (a description; no setting is chosen): each "
           "setting's strength error, the mean over T of its wirings', each reading whole as scored, and the share of "
           "E143's resamples of the three readings' flies on which it is the choice together.", '']
    out += T.add('released', v, cols, fmt)
    ch = rel.get('choice') or {}
    out += [f"The choice: validation2's six {ch.get('validation2/k')}, APL on {ch.get('apl16/on')}, APL off "
            f"{ch.get('apl16/off')}, together {ch.get('together')} (on {_f(tg.get('share'), '.2f')} of the resamples; "
            f"{'a near-tie' if tg.get('near_tie') else 'not a near-tie'}; "
            f"{'at an end of the range' if tg.get('end_of_range') else 'inside the range'}; dose "
            f"{tg.get('dose') if tg.get('dose') is not None else '–'}; at validation2's six, in step 2's reading (its "
            f"mean view, {_f(tg.get('v2_mean_view'), '.3f')}), {_f(tg.get('v2_minus_yardstick'), '+.3f')} from the ORN "
            f"recordings' {_f(tg.get('v2_yardstick'), '.3f')}, its own reading (the mean over T) "
            f"{_f(tg.get('v2_minus_yardstick_mean_over_t'), '+.3f')} beside; class as scored {tg.get('cls_scored')}).", '']
    wo = (rel.get('without_a1') or {}).get('together') or {}
    if wo:
        out += [f"Beside, the choice without A1: {wo.get('choice')} (on {_f(wo.get('share'), '.2f')} of the resamples; "
                f"{'a near-tie' if wo.get('near_tie') else 'not a near-tie'}; "
                f"{'at an end of the range' if wo.get('end_of_range') else 'inside the range'})"
                + ("; (k) is marked: the two differ." if rel.get('k_marked') else '.'), '']
    return out


def step3_tables(d: dict, T: Tables) -> List[str]:
    """Step 3: the guards, the readings' agreement (with 'not readable'), each model fly against its own ORN fly, and
    the model flies' mean view at megamat's claws-to-somata step beside."""
    ag = d['step3_agree']
    if not len(ag):
        return _waits('step 3 (the model flies)')
    out = []
    ids = (d['step3_identities'] or {}).get('identities') or {}
    if ids:
        rows = [dict(key=f'step3_identity_{k}', what=k, rows=v.get('rows'), max_abs_diff=v.get('max_abs_diff'),
                     passed=_yn(v.get('passed'))) for k, v in ids.items()]
        out += T.add('step3_identities', pd.DataFrame(rows), dict(what='guard', rows='rows',
                                                                  max_abs_diff='largest difference', passed='passed'),
                     dict(max_abs_diff='.1e'))
    x = ag.copy()
    x['step_name'] = x['step'].map(lambda s: STEP_NAMES.get(s, s))
    out += ["The readings by input fly: step 2's class at the averaged input beside the model flies' mean view's (on T, "
            "against their ORN flies' mean view, the yardstick fixed), per term; 'not readable' marks a cell where "
            "they differ, beside the class as scored, which is kept. On the pattern the classes are descriptions.", '']
    out += T.add('step3_agree', x, dict(step_name='step', setting='setting', term='term',
                                        averaged_input='averaged input', averaged_input_below='its share below',
                                        model_flies='model flies', model_flies_below='their share below',
                                        readable='readable'),
                 dict(averaged_input_below='.2f', model_flies_below='.2f'))
    pa = d['step3_paired']
    if len(pa):
        y = pa[(pa['wirings'] == 'T') & pa['term'].isin(['pattern', 'strength'])].copy()
        y['step_name'] = y['step'].map(lambda s: STEP_NAMES.get(s, s))
        out += ["Each model fly against its own ORN fly (a description, leaning to the model's side): the mean "
                "difference over the model flies on T with its standard error, the means of the model flies' and the "
                "ORN flies' own terms, and the two mean views' terms.", '']
        out += T.add('step3_paired', y, dict(step_name='step', setting='setting', term='term', n='model flies',
                                             mean_difference='mean difference', se='SE',
                                             mean_model_term='model flies', mean_orn_term='ORN flies',
                                             mean_view_model='mean view, model', mean_view_orn='mean view, ORN'),
                     dict(n='.0f', mean_difference='+.3f', se='.3f', mean_model_term='.3f', mean_orn_term='.3f',
                          mean_view_model='.3f', mean_view_orn='.3f'))
    cs = d['step3_claws_somata']
    if len(cs):
        out += ["Beside: the family's and A1's model flies' mean view at megamat's somata classed from the claws (the "
                "outcome's step), with step 2's class; a difference is marked and changes nothing.", '']
        out += T.add('step3_claws_somata', cs, dict(setting='setting', term='term', value='value', below='share below',
                                                    model_flies='model flies', averaged_input='averaged input',
                                                    differs='differs'), dict(value='.3f', below='.2f'))
    lm = (d['step3'] or {}).get('letters_on_marked') or {}
    out += [("Letters already scored that rest on a 'not readable' cell: " +
             '; '.join(f"({k}) on {', '.join(f'{c['setting']} at {STEP_NAMES.get(c['step'], c['step'])}' for c in v)}"
                       for k, v in lm.items())) if lm else
            "No letter already scored rests on a 'not readable' cell.", '']
    return out


def outcomes_table(d: dict, T: Tables) -> List[str]:
    cl = d['classes']
    if not cl:
        return _waits('the score (--part score)')
    letters = cl.get('outcomes') or []
    first = cl.get('first_of_a_to_c')
    waits = cl.get('waits') or {}
    by_part = (d['lock'] or {}).get('letters_by_part') or E.LETTERS_BY_PART
    rows = []
    fl = [y for y in letters if y.startswith('f')]
    f_rows = ('f_pattern', 'f_strength') if any(y.startswith('f_') for y in fl) or \
        ('f_pattern' in str((cl.get('step3') or {}).get('f'))) else ('f',)
    for x in ('a', 'b', 'c', 'd', 'e', *f_rows, 'g', 'h', 'i', 'j_pattern', 'j_strength', 'k', 'l'):
        if x in 'abc':
            applies = 'yes, the outcome' if first == x else 'no'
        elif x.startswith('f') and 'step3' in waits:
            applies = 'waits for step 3'
        elif x.startswith('f') and (d['step3'].get('f') or {}).get(x):
            applies = d['step3']['f'][x]['status']
        elif x in ('e', 'h') and 'steps45' in waits:
            applies = 'waits for steps 4 and 5'
        else:
            applies = _yn(x in letters)
        if x == 'k' and (cl.get('mine') or {}).get('k_marked'):
            applies += ' (marked: the choice without A1 differs)'
        if x == 'd' and (cl.get('mine') or {}).get('d_marked'):
            applies += ' (marked: S, without a class, would not be further)'
        if x == 'd' and (cl.get('mine') or {}).get('d_all_23'):
            applies += ' (S, without a class, would be further too: all 23)'
        lab = f'({x[0]}), on {E.TERM_LABELS[x[2:]]}:' if x[:2] in ('j_', 'f_') else f'({x})'
        rows.append(dict(key=f'outcome_{x}', outcome=f'{lab} {E.OUTCOMES[x[0]]}', applies=applies,
                         part=by_part.get(x[0], '')))
    out = T.add('outcomes', pd.DataFrame(rows), dict(outcome='outcome', applies='applies', part='from'))
    mine = cl.get('mine') or {}
    out += [f"On the pattern at megamat's somata from the claws, nearer than no step (described): "
            f"{', '.join(mine.get('megamat_nearer') or []) or 'none'}; at validation2's six: "
            f"{', '.join((mine.get('heldout_nearer') or {}).get('validation2') or []) or 'none'}; at the control "
            f"mixtures: {', '.join((mine.get('heldout_nearer') or {}).get('cmix') or []) or 'none'}.", '']
    names = {'step3': 'step 3 (hal)', 'steps45': 'steps 4 and 5 (viki)'}
    for k, w in waits.items():
        out += _waits(f'{names.get(k, k)}: {w}')
    return out


def main(score_dir: Optional[Path] = None) -> Path:
    d_ = Path(score_dir) if score_dir is not None else E.results_dir()
    d = load(d_)
    T = Tables()
    pv = d['provenance_step2'] or d['provenance_step1']
    head = ['# E155 write-up tables', '',
            'From results/E155_no_step_by_term/ (' + (f"queue {str(pv.get('queue_commit'))[:7]}, {pv.get('time')}"
                                                     if pv else 'no step 1 or 2 yet') +
            '); written by analyses/E155_writeup_tables.py. No gate is adopted and no setting is chosen; a class on the '
            'pattern is a description. Every table has a `key` column of ASCII row names.', '']
    parts = [('Step 0: the identities', step0_table), ('Step 1: the yardsticks by term', yardstick_table),
             ('Step 2: the saved settings against the yardsticks', settings_tables),
             ('Step 2: one odor left out', loo_table), ("Step 2, beside: E154's re-reads", rereads_table),
             ("Step 2, beside: the released panels' choice", released_table),
             ('Step 3: the model flies against their own ORN flies', step3_tables),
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
