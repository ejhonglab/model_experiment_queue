"""The tables of E152's write-up (the stage errors through the odors' sampling, with the two rules for partial panels
on planted partial panels), from the files its parts wrote to results/E152_odor_sampling/: the lock; step 0's step0.json
and step0_*.csv; part A's part_a_*.csv and part_a_classes.json; the score's classes.json (with part B's and part C's
once their scores have run). No simulation and no fit. Each table that waits for a part says so.

Every table has a `key` column of plain ASCII row names (lowercase, digits, '_' and '.'), so that the Summary can fill
from it (the entry's design item 8). Writes writeup_tables.md, writeup_values.csv (key, table, column, value: every
number of every table, long) and one tables/<table>.csv per table beside the parts' files.

Usage (from the repository root): ./venv/bin/python -m analyses.E152_writeup_tables [--score-dir <dir>]
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

from experiments import E152_odor_sampling as P

READING_NAMES = {'megamat/pn_dendrite': "megamat's PN dendrites", 'megamat/pn_bouton': "megamat's PN boutons",
                 'megamat/kc_claw': "megamat's KC claws", 'megamat/kc_soma': "megamat's KC somata",
                 'megamat/stage_error': 'the megamat stage error', 'validation2/k': "validation2's six",
                 'cmix': 'the control mixtures', 'apl16/on': 'the APL16 somata, APL on',
                 'apl16/off': 'the APL16 somata, APL off', 'kmix': 'the kiwi mixtures (beside)',
                 'validation2/i': "validation2's set i (beside)", 'validation2/j': "validation2's set j (beside)"}
SETTINGS_NAMES = {'inhadd1000': 'the nine', 'all': 'all 27', 'family_norm': "the family's five",
                  'fit_points': 'the nine fit points', 'megamat23': "E143's 23", 'megamat19': "E143's 19"}


def key_of(*parts) -> str:
    """A plain ASCII row name from its parts: a part's leading '-' or '+' (an odor's, '-aPine', '+pul') read 'm' or
    'p', then lowercase letters, digits and '.', every run of other characters one '_'."""
    segs = []
    for p in parts:
        if p is None or str(p) == '':
            continue
        x = str(p)
        x = ('m' + x[1:]) if x.startswith('-') else ('p' + x[1:]) if x.startswith('+') else x
        segs.append(x)
    return re.sub(r'[^A-Za-z0-9.]+', '_', '_'.join(segs)).strip('_').lower()


def _f(v, fmt: str = '.3f') -> str:
    try:
        v = float(v)
    except (TypeError, ValueError):
        return '–'
    return '–' if not np.isfinite(v) else f'{v:{fmt}}'


def _yn(v) -> str:
    return 'yes' if str(v) in ('True', '1', '1.0', 'true') or v is True else 'no'


def _rd(p: Path) -> pd.DataFrame:
    return pd.read_csv(p, float_precision='round_trip') if p.exists() else pd.DataFrame()


def _js(p: Path) -> dict:
    return json.loads(p.read_text()) if p.exists() else {}


class Tables:
    """The tables written (name -> DataFrame with a 'key' column first) and their markdown."""

    def __init__(self):
        self.frames: Dict[str, pd.DataFrame] = {}

    def add(self, name: str, df: pd.DataFrame, cols: Dict[str, str], fmt: Optional[Dict[str, str]] = None
            ) -> List[str]:
        """Records the table (its 'key' column and `cols`) and returns its markdown (headers from `cols`)."""
        fmt = fmt or {}
        df = df.reset_index(drop=True)
        if 'key' not in df.columns:
            raise ValueError(f'{name}: no key column')
        if df['key'].duplicated().any():
            raise ValueError(f'{name}: keys repeat: {df.loc[df.key.duplicated(), "key"].tolist()[:3]}')
        self.frames[name] = df[['key'] + list(cols)]
        out = ['| key | ' + ' | '.join(cols.values()) + ' |', '|---|' + '---|' * len(cols)]
        for r in df.to_dict('records'):
            cells = []
            for c in cols:
                v = r.get(c)
                cells.append(_f(v, fmt[c]) if c in fmt else ('–' if v is None or (isinstance(v, float) and
                                                                                  np.isnan(v)) else str(v)))
            out.append(f"| {r['key']} | " + ' | '.join(cells) + ' |')
        return out + ['']

    def values(self) -> pd.DataFrame:
        rows = []
        for name, df in self.frames.items():
            for r in df.to_dict('records'):
                for c, v in r.items():
                    if c == 'key':
                        continue
                    try:
                        x = float(v)
                    except (TypeError, ValueError):
                        continue
                    if np.isfinite(x):
                        rows.append(dict(table=name, key=r['key'], column=c, value=x))
        return pd.DataFrame(rows, columns=['table', 'key', 'column', 'value'])


def _waits(what: str) -> List[str]:
    return [f'*Waits: {what}.*', '']


def load(d: Path) -> dict:
    out = {n: _rd(d / f'{n}.csv') for n in (
        'step0_identity_heldout', 'step0_identity_megamat', 'step0_identity_e151_shared', 'step0_identity_e143_no_aa',
        'step0_reread_check', 'part_a_halves_summary', 'part_a_crossed_summary', 'part_a_by_size',
        'part_a_leave_one_out', 'part_a_sets_ij', 'part_a_ladders', 'part_a_falls_summary')}
    for n in ('lock', 'step0', 'prediction', 'part_a_classes', 'classes', 'provenance_part_a'):
        out[n] = _js(d / f'{n}.json')
    return out


def step0_tables(d: dict, T: Tables) -> List[str]:
    s0 = d['step0']
    if not s0:
        return _waits('step 0')
    rows = []
    for k, v in (s0.get('identities') or {}).items():
        rows.append(dict(key=key_of('identity', k), what=k, rows=v.get('rows'), max_abs_diff=v.get('max_abs_diff'),
                         passed=_yn(v.get('passed'))))
    rc = s0.get('reread_check') or {}
    rows.append(dict(key='reread_check_validation2_k', what="the re-read check at validation2's six",
                     rows=rc.get('parts'), max_abs_diff=rc.get('max_abs_diff'), passed=_yn(rc.get('passed'))))
    out = T.add('step0_identities', pd.DataFrame(rows), dict(what='identity', rows='rows', max_abs_diff='largest '
                                                              'difference', passed='passed'),
                dict(max_abs_diff='.1e'))
    if rc.get('failed_parts'):
        out += [f"The re-read check missed on: {', '.join(rc['failed_parts'])} (lowest ρ over the nine "
                f"{_f(rc.get('min_rho'), '.2f')}).", '']
    return out


def halves_tables(d: dict, T: Tables) -> List[str]:
    s = d['part_a_halves_summary']
    if not len(s):
        return _waits('part A')
    x = s[s['settings'].isin(['inhadd1000', 'megamat19', 'all', 'megamat23'])].copy()
    x['key'] = [key_of('halves', r.reading, r.half, r.view, r.settings) for r in x.itertuples()]
    x['reading_name'] = x['reading'].map(READING_NAMES)
    x['settings_name'] = x['settings'].map(SETTINGS_NAMES)
    x['rule2'] = x['reaches_rule2'].map(_yn) if 'reaches_rule2' in x else '–'
    return ["ρ over the settings between their errors on the two halves of each split of a reading's odors (all its "
            "flies; 'e136_b' E136's held-out half; 're-read' the re-read reading on the first 20 splits): the median, "
            "5th and 95th percentiles, the shares above and below 0, and the class.", ''] + T.add(
        'halves', x, dict(reading_name='reading', half='flies', view='view', settings_name='settings', n='splits',
                          median='median', p5='5th', p95='95th', share_above='> 0', share_below='< 0', cls='class',
                          rule2='median ≥ 0.8'),
        dict(n='.0f', median='.2f', p5='.2f', p95='.2f', share_above='.2f', share_below='.2f'))


def crossed_table(d: dict, T: Tables) -> List[str]:
    s = d['part_a_crossed_summary']
    if not len(s):
        return _waits('part A')
    x = s[s['settings'].isin(['inhadd1000', 'megamat19'])].copy()
    x['key'] = [key_of('crossed', r.reading, r.view, r.settings) for r in x.itertuples()]
    x['reading_name'] = x['reading'].map(READING_NAMES)
    return ["The crossed draws: one half of the flies on one half of the odors against the other flies on the other "
            "odors (each half of the flies by its own reading).", ''] + T.add(
        'crossed', x, dict(reading_name='reading', view='view', settings='settings', n='draws', median='median',
                           p5='5th', share_above='> 0', share_below='< 0', cls='class'),
        dict(n='.0f', median='.2f', p5='.2f', share_above='.2f', share_below='.2f'))


def size_table(d: dict, T: Tables) -> List[str]:
    s = d['part_a_by_size']
    if not len(s):
        return _waits('part A')
    x = s[(s['settings'].isin(['inhadd1000', 'megamat19'])) & (s['view'] == 'strength')].copy()
    x['key'] = [key_of('size', r.reading, r.size, r.settings) for r in x.itertuples()]
    x['reading_name'] = x['reading'].map(READING_NAMES)
    return ["A part's order against the whole panel's by the size of the part (strength; ρ over the settings).", ''] + \
        T.add('by_size', x, dict(reading_name='reading', size='odors', settings='settings', median='median', p5='5th',
                                 share_above='> 0'), dict(size='.0f', median='.2f', p5='.2f', share_above='.2f'))


def loo_table(d: dict, T: Tables) -> List[str]:
    s = d['part_a_leave_one_out']
    if not len(s):
        return _waits('part A')
    x = s[s['view'] == 'strength'].copy()
    x['key'] = [key_of('loo', r.reading, r.left_out) for r in x.itertuples()]
    x['reading_name'] = x['reading'].map(READING_NAMES)
    for c in ('reads_calyx', 'reads_calyx_whole'):
        if c in x:
            x[c] = x[c].map(lambda v: '–' if v is None or (isinstance(v, float) and np.isnan(v)) else _yn(v))
    x['rests'] = x['rests_on_it'].map(_yn)
    cols = dict(reading_name='reading', left_out='left out', rho_nine='ρ with the whole, the nine')
    if 'rho_megamat19' in x:
        cols['rho_megamat19'] = "ρ, E143's 19"
    cols.update(reads_calyx='reads the calyx', reads_calyx_whole='whole panel', rests='rests on it')
    return ["Each odor left out (strength): the order's ρ with the whole panel's over the nine, and \"reads the calyx\" "
            "on halves of the flies on the part against the whole panel's (held-out somata).", ''] + \
        T.add('leave_one_out', x, cols, dict(rho_nine='.2f', rho_megamat19='.2f'))


def ij_table(d: dict, T: Tables) -> List[str]:
    s = d['part_a_sets_ij']
    if not len(s):
        return _waits('part A')
    x = s.copy()
    x['key'] = [key_of('sets_ij', r.reading, r.view, r.left_out) for r in x.itertuples()]
    x['reading_name'] = x['reading'].map(READING_NAMES)
    return ["Sets i and j with each of their odors left out against the six (set k by its own reading), over the nine: "
            "E151's agreement (every combination of halves of both sets, up to 1,000).", ''] + T.add(
        'sets_ij', x, dict(reading_name='set', view='view', left_out='left out', rho='ρ', median='median',
                           share_above='> 0', share_below='< 0', cls='class'),
        dict(rho='.2f', median='.2f', share_above='.2f', share_below='.2f'))


def ladders_table(d: dict, T: Tables) -> List[str]:
    s = d['part_a_ladders']
    if not len(s):
        return _waits('part A')
    x = s[s['view'] == 'strength'].copy()
    x['key'] = [key_of('ladder', r.ladder, r.reading) for r in x.itertuples()]
    x['reading_name'] = x['reading'].map(READING_NAMES)
    x['class'] = [r.cls + (f' {r.direction}' if isinstance(getattr(r, 'direction', None), str) else '')
                  for r in x.itertuples()]
    return ["The ladders on the halves of the odors (strength): the shares of the 400 halves whose lowest level is the "
            "low end, an interior level or the high end, the range on the whole panel against the spread as scored, "
            "and E150's class.", ''] + T.add(
        'ladders', x, dict(ladder='ladder', reading_name='reading', share_low='low', share_interior='interior',
                           share_high='high', range='range', spread='spread', **{'class': 'class'}),
        dict(share_low='.2f', share_interior='.2f', share_high='.2f', range='.3f', spread='.3f'))


def falls_table(d: dict, T: Tables) -> List[str]:
    s = d['part_a_falls_summary']
    if not len(s):
        return _waits('part A')
    x = s.copy()
    x['key'] = [key_of('fall', r.setting, r.against) for r in x.itertuples()]
    x['stands_'] = x['stands'].map(_yn)
    return ["Megamat's falls (the family's stage error on strength minus the setting's, the mean over T; above 0 is "
            "lower), against all the flies ('all') and against E136's held-out half ('e136_b'): on the whole panel, "
            "the range over the one-odor-left-out parts, the halves' median and 5th to 95th percentiles, the shares "
            "of halves with a fall and beyond the bar (the family's spread on the half), and \"stands through the "
            "odors\".", ''] + T.add(
        'falls', x, dict(setting='setting', name='saved setting', against='against', fall_whole='all 17',
                         loo_min='left out: least', loo_max='largest', half_median='halves: median', half_p5='5th',
                         half_p95='95th', share_halves_fall='share falling', share_halves_beyond_bar='beyond the bar',
                         stands_='stands'),
        dict(fall_whole='.3f', loo_min='.3f', loo_max='.3f', half_median='.3f', half_p5='.3f', half_p95='.3f',
             share_halves_fall='.2f', share_halves_beyond_bar='.2f'))


def outcomes_table(d: dict, T: Tables) -> List[str]:
    cl = d['classes'] or {}
    pa = cl.get('part_a') or d['part_a_classes']
    if not pa:
        return _waits('part A')
    rows = [dict(key=key_of('strength_nine', r), reading=READING_NAMES.get(r, r), strength=c,
                 sharing=(pa.get('sharing_nine') or {}).get(r), crossed=(pa.get('crossed_strength_nine') or {}).get(r))
            for r, c in (pa.get('strength_nine') or {}).items()]
    src = pa.get('heldout_source')
    out = ([f"The held-out somata are read from {src}; megamat's readings from its saved parts (no re-read is needed "
            "there).", ''] if src else [])
    out += ['On the halves of the odors over the nine (all the flies), and on the crossed draws:', ''] + T.add(
        'verdict_readings', pd.DataFrame(rows), dict(reading='reading', strength='strength', sharing='sharing',
                                                     crossed='strength, flies and odors'))
    letters = cl.get('outcomes') or pa.get('outcomes') or []
    first = pa.get('first_of_a_to_d')
    lrows = []
    for x in 'abcdefghij':
        if x in 'abcd':
            applies = 'yes, the outcome' if first == x else 'no'
        else:
            applies = _yn(x in letters) if x not in 'hi' or cl.get('part_b' if x == 'h' else 'part_c') else 'waits'
        lrows.append(dict(key=f'outcome_{x}', outcome=f'({x}) {P.OUTCOMES[x]}', applies=applies))
    out += T.add('outcomes', pd.DataFrame(lrows), dict(outcome='outcome', applies='applies'))
    if first is None and pa.get('carry_without_validation2'):
        out += [f"No letter of (a) to (d): it carries at {', '.join(pa['carry_without_validation2'])} without "
                "validation2's six (the lock's JUDGMENTS 7).", '']
    for k, w in (cl.get('waits') or {}).items():
        out += _waits(f"{'part B (h)' if k == 'part_b' else 'part C (i)'}: {w}")
    return out


def main(score_dir: Optional[Path] = None) -> Path:
    d_ = Path(score_dir) if score_dir is not None else P.results_dir()
    d = load(d_)
    T = Tables()
    pa = d['provenance_part_a']
    head = ['# E152 write-up tables', '',
            'From results/E152_odor_sampling/ (' + (f"part A at queue {str(pa.get('queue_commit'))[:7]}, "
                                                    f"{pa.get('time')}" if pa else 'no part A yet') +
            '); written by analyses/E152_writeup_tables.py. ρ is over the settings; a value is the mean over T of '
            "each wiring's error in the part's one-fly units. Every table has a `key` column of ASCII row names.", '']
    parts = [('Step 0: the identities and the re-read check', step0_tables),
             ('Step 1: each reading on halves of its odors', halves_tables),
             ('Step 2: flies and odors at once', crossed_table), ('Step 3: by size', size_table),
             ('Step 3: one odor left out', loo_table), ('Step 3: sets i and j against the six', ij_table),
             ('Step 3: the ladders', ladders_table), ("Step 4: megamat's falls", falls_table),
             ('The classes and outcomes', outcomes_table)]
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
