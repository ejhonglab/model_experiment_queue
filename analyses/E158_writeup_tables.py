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
from typing import Dict, List, Optional, Tuple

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
                                             'step4_six', 'step4_rule2', 'step2_own', 'step5_classes',
                                             'step5_verdicts', 'score_apl16')}
    for n in ('lock', 'step0', 'step1', 'step4', 'classes', 'provenance_step1', 'step2_h', 'step5'):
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


BAND_NAMES = (('APL-on response rate', 'APL-on response rate'), ('APL-off / APL-on', 'APL-off / APL-on ratio'),
              ('response rate ρ', 'response rate ρ, APL on'), ('odors per KC, APL on', 'odors per KC, APL on'),
              ('odors per KC, APL off', 'odors per KC, APL off'))
MEGAMAT_RATE_FLIES = 0.0915        # the lock's operating point (E134's: Remy's four megamat flies)


def realism_rows() -> pd.DataFrame:
    """Per cell (the 24, the family among them, and A1), the APL16 reads' realism bands as E136's `apl16_realism` /
    `realism_of` read them: the mean over T (all eight beside) of the APL-on response rate, the APL-off / APL-on ratio,
    the response rate ρ with APL on and the odors per KC's distance from the flies (APL on, APL off); which band is
    left on which wirings; the megamat response rate with APL on at the operating point (the megamat reads, two
    spikes)."""
    import numpy as np
    from experiments import E136_stage_population_fit as F
    from kcq import stage_readings as R
    rows = []
    for name, c in [(c.name, c) for c in M.CELLS] + [('A1', None)]:
        runs = M.cell_runs(c, 'apl16', M.WIRINGS) if c is not None else M.saved_runs(M.A1_BESIDE, 'apl16', M.WIRINGS)
        mruns = M.cell_runs(c, 'megamat', M.WIRINGS) if c is not None else M.saved_runs(M.A1_BESIDE, 'megamat',
                                                                                         M.WIRINGS)
        per = {}
        for w, run in runs.items():
            o = {k: run.conditions[k]['responses'] for k in R.CONDITIONS}
            per[w] = F.apl16_realism(o['on'], o['off'])
        mrate = {w: float((r.conditions['on']['responses'].to_numpy(dtype=float) > 0.5).mean())
                 for w, r in mruns.items()}
        left = {}
        for w in M.WIRINGS:
            f = (per.get(w) or {}).get('realism_flag')
            if isinstance(f, str) and f:
                for pat, nm in BAND_NAMES:
                    if pat in f:
                        left.setdefault(nm, []).append(w)
        bands = '; '.join(f"{nm}: {', '.join(ws)}" for nm, ws in left.items()) or 'none'
        for which, wir in (('T', M.T_WIRINGS), ('all8', M.WIRINGS)):
            ws = [w for w in wir if w in per]
            mean = lambda k: float(np.mean([per[w][k] for w in ws])) if ws else float('nan')  # noqa: E731
            mw = [mrate[w] for w in wir if w in mrate]
            rows.append(dict(key=M._key('realism', name, which), cell=name, wirings=which, n=len(ws),
                             rate_on=mean('rate_on'), ratio=mean('rate_ratio'), rho_on=mean('rate_rho_on'),
                             opk_on=mean('opk_on_tv'), opk_off=mean('opk_off_tv'),
                             megamat_rate_on=float(np.mean(mw)) if mw else float('nan'), bands_left=bands,
                             family=name == 'a31p4_k1_b1'))
    return pd.DataFrame(rows)


def step2_tables(d: dict, T: Tables) -> List[str]:
    x = d.get('step2_own')
    out = []
    if x is None or not len(x):
        return _waits("step 2's tables (--part step2_tables)")
    out += ["Step 2 (viki's runner), beside: the family and A1 with each panel's own glomeruli added as measured "
            "('measured'), against the lab's input ('base') and against the added rows with their odor labels permuted "
            "('perm1'); the mean over the wirings (A1 on megamat on T), the changes from the lab's input and the "
            "spread (D8). Under strength with the pattern a description.", '']
    out += T.add('step2_own', x, dict(gate='gate', setting='setting', input='input', reading='reading', n='wirings',
                                      base="the lab's input", measured='measured rows', perm1='permuted control',
                                      measured_change='measured change', perm1_change='permuted change',
                                      spread='spread', measured_beyond_spread='beyond the spread'),
                 {c: '.3f' for c in ('base', 'measured', 'perm1', 'measured_change', 'perm1_change', 'spread')})
    h = d.get('step2_h') or {}
    if h:
        rows = [dict(key=M._key('h_vm4', st), setting=st, pea=v.get('pea'), half=h.get('half'), holds=_yn(v.get('holds')))
                for st, v in (h.get('settings') or {}).items()]
        out += ["(h)'s second clause: PEA's response-rate entry at the six with VM4 in the input (the measured rows), the "
                "mean view over T, against half the flies' value.", '']
        out += T.add('h_vm4', pd.DataFrame(rows), dict(setting='setting', pea="PEA's entry", half="half the flies'",
                                                       holds='under it'), dict(pea='.3f', half='.3f'))
    return out


def step5_tables(d: dict, T: Tables) -> List[str]:
    x = d.get('step5_classes')
    if x is None or not len(x):
        return _waits('step 5 (--part step5)')
    s5 = d.get('step5') or {}
    g = s5.get('guards') or {}
    out = ["Step 5 (ruled after step 4's score and before step 5's values were read): each chosen cell of the S side, "
           "read on T against half b, as a population of model flies (each ORN fly's own input; the family's from E147 "
           "and E150) beside its class at the averaged input. The T side's choices read on S have no model flies: "
           "'not read'. The APL16 readings keep their averaged-input verdicts, so 'readable' says nothing about them. "
           f"Guards: {g.get('pairs')} pairs, inputs equal ({g.get('hash_equal')} by hash, the rest by value, largest "
           f"{g.get('max_diff_hz')} Hz), {g.get('unheld_pairs')} unheld; the family's model flies return E147's and "
           f"E150's values (largest {(g.get('family_guard') or {}).get('max_abs_diff')}).", '']
    out += T.add('step5', x, dict(gate='gate', role='role', cell='cell', cls_averaged='at the averaged input',
                                  cls_flies='as model flies', readable='readable', j='(j)',
                                  fall_averaged='fall (averaged)', fall_flies='fall (model flies)', se_flies='SE',
                                  bar_flies='bar', control_fall='control fall', n_pairs='pairs',
                                  cls_flies_no_floor='as model flies, bar without the floor',
                                  cls_averaged_no_apl16='averaged, without APL16',
                                  cls_flies_no_apl16='model flies, without APL16',
                                  cls_flies_family_fly_spreads="model flies, the family's model flies' spreads"),
                 dict(fall_averaged='.3f', fall_flies='.3f', se_flies='.4f', bar_flies='.4f', control_fall='.4f',
                      n_pairs='.0f'))
    v = d.get('step5_verdicts')
    if v is not None and len(v):
        out += ["Every reading's mean change both ways (cell minus family; negative is better).", '']
        out += T.add('step5_verdicts', v, dict(gate='gate', role='role', reading='reading',
                                               change_averaged='averaged input', change_flies='model flies',
                                               guard_change_flies='model flies, every view'),
                     dict(change_averaged='.4f', change_flies='.4f', guard_change_flies='.4f'))
    return out


APL_COLS: Tuple[str, ...] = ('price_z8_loss', 'price_mean_effect', 'price_z8_pattern', 'price_z8_amplitude',
                             'price_z8_shape', 'price_z8_rho', 'price_z8_pearson', 'price_halfA_pattern',
                             'price_halfB_pattern')
APL_FLIES: Dict[str, str] = {'price_z8_loss': 'apl_effect_rmse_floor', 'price_mean_effect': 'apl_effect_mean',
                             'price_z8_pattern': 'apl_effect_pattern_floor',
                             'price_z8_amplitude': 'apl_effect_amplitude_floor',
                             'price_z8_shape': 'apl_effect_shape_floor', 'price_z8_rho': 'apl_effect_rho_ceiling',
                             'price_z8_pearson': 'apl_effect_pearson_ceiling'}


def apl_effect_table(d: dict, T: Tables) -> List[str]:
    x = d.get('score_apl16')
    if x is None or not len(x):
        return _waits('the APL-effect statistics (--part apl_effect)')
    import numpy as np
    from kcq import harness as H
    rows = [dict(key='apl_flies', cell='the flies (floors and ceilings)', wirings='',
                 **{c: (float(H.data_target(APL_FLIES[c])) if c in APL_FLIES else np.nan) for c in APL_COLS})]
    for cell, g in x.groupby('cell', sort=False):
        for which, wir in (('T', M.T_WIRINGS), ('all8', M.WIRINGS)):
            y = g[g['wiring'].isin(list(wir))]
            rows.append(dict(key=M._key('apl', cell, which), cell=cell, wirings=f'{which} ({len(y)})',
                             **{c: float(y[c].mean()) if c in y and len(y) else np.nan for c in APL_COLS}))
    out = ["The APL-effect statistics of every cell's APL16 reads, as the normalization ladder's price reads them "
           "(E139's `apl_effect_parts`: the calibrated readout against all the recordings, z8, and against halves A and "
           "B), the mean over T and over all eight wirings. No class changes. For a cell chosen with the APL16 "
           "recordings in its loss (every choice of this experiment) they are no held-out test: the APL16 panel is in "
           "that cell's loss. The flies' row gives the floors of the loss, the pattern part and its two parts, the "
           "data's mean APL effect and the ceilings of the two correlations.", '']
    cols = dict(cell='cell (the family is a31p4_k1_b1)', wirings='wirings', price_z8_loss='loss',
                price_mean_effect='mean APL effect', price_z8_pattern='pattern part',
                price_z8_amplitude='amplitude part', price_z8_shape='shape part',
                price_z8_rho='ρ on the per-pair APL effect', price_z8_pearson='Pearson r on the per-pair APL effect',
                price_halfA_pattern='pattern part, half A', price_halfB_pattern='pattern part, half B')
    return out + T.add('apl_effect', pd.DataFrame(rows), cols, {c: '.3f' for c in APL_COLS})


def realism_table(d: dict, T: Tables) -> List[str]:
    if not d.get('step4') or d['step4'].get('waits') or not d['step4'].get('rule2_names'):
        return _waits('step 4')
    from kcq import apl_effect as A
    x = realism_rows()
    on, off = A.frac_data('on', 'noise').mean(), A.frac_data('off', 'noise').mean()
    ratio = A.data_rate_ratio('noise')[0]
    cols = dict(cell='cell (the family is a31p4_k1_b1)', wirings='wirings', n='n',
                rate_on=f'APL-on response rate (flies {on:.3f}; band {A.RATE_ON_BAND[0]}-{A.RATE_ON_BAND[1]})',
                ratio=f'APL-off / APL-on (flies {ratio:.2f}; band {A.RATE_RATIO_BAND[0]}-{A.RATE_RATIO_BAND[1]})',
                rho_on=f'response rate ρ, APL on (band {A.RATE_RHO_MIN:.2f} or more)',
                opk_on=f"odors per KC, APL on, from the flies (band {A.opk_band('on', 'noise'):.3f})",
                opk_off=f"odors per KC, APL off, from the flies (band {A.opk_band('off', 'noise'):.3f})",
                megamat_rate_on=f'megamat APL-on response rate (flies {MEGAMAT_RATE_FLIES})',
                bands_left='bands left (wirings)')
    out = ["The realism bands of every cell's APL16 reads (E136's `apl16_realism`, the KC data in baseline-noise units; "
           "the mean over T, all eight beside), with the megamat APL-on response rate at the operating point. The flies' "
           f"APL-off response rate is {off:.3f}.", '']
    return out + T.add('realism', x, cols, dict(n='.0f', rate_on='.3f', ratio='.2f', rho_on='.2f', opk_on='.3f',
                                                opk_off='.3f', megamat_rate_on='.4f'))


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
             ('Step 4: the grid under each loss', step4_tables), ('Step 2: each panel\'s own glomeruli', step2_tables),
             ('Step 5: the chosen cells as model flies', step5_tables),
             ('Realism', realism_table), ('APL effect', apl_effect_table),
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
