"""analyses/E157_writeup_tables.py on planted files (no shared data)."""
import json
import re

import pandas as pd

from analyses import E157_writeup_tables as T

M = T.M
KEY = re.compile(r'^[a-z0-9_]+$')


def test_tables_wait_without_files(tmp_path):
    out = T.main(tmp_path).read_text()
    assert out.count('*Waits:') >= 5 and '## The outcomes' in out


def test_tables_on_planted_files(tmp_path):
    rows = []
    for which in ('each_flys_own', 'mean_table'):
        for units in ('noise', 'dff'):
            for noise in (True, False):
                for c in M.CLASS_TERMS + ('level',):
                    rows.append(dict(key=M._key('rungs', which, units, 'noise' if noise else 'no_noise', c),
                                     which=which, units=units, noise=noise, term=c, rung1=0.7, rung2=0.71, rung3=0.9,
                                     rung4=0.95, rise=0.25, counting=0.03, reading=0.22, above_yardstick=0.99,
                                     paired_above=0.9, rise_above_zero=0.99,
                                     readings_class="the yardstick is the reading's", rise_class="the reading's",
                                     rise_kind='decides' if units == 'noise' else 'description', rung1_28=0.71,
                                     rung2_28=0.72, rise_28=0.24, counting_28=0.02, rise_class_28="the reading's",
                                     rise_near_tie=False))
    pd.DataFrame(rows).to_csv(tmp_path / 'step1_rungs.csv', index=False)
    s2 = []
    for n in M.MEGAMAT_23:
        rec = dict(key=M._key('setting', n), name=n, read=True, no_class=n in M.NO_CLASS)
        for c in M.CLASS_TERMS:
            rec.update({f'value:{c}': 0.9, f'mean_table:{c}': 0.95, f'own:{c}': 0.96, f'yardstick:{c}': 0.7,
                        f'mean_table:{c}:below': 0.85, f'mean_table:{c}:above': 0.1,
                        f'mean_table:{c}:cls': 'nearer than no step',
                        f'mean_table:{c}:wording': M.wording('nearer than no step', c),
                        f'own:{c}:cls': 'nearer than no step', f'e155_cls:{c}': 'further than no step',
                        f'dff_mean_table:{c}:cls': 'level with no step', f'near_tie:{c}': False})
        s2.append(rec)
    pd.DataFrame(s2).to_csv(tmp_path / 'step2_settings.csv', index=False)
    (tmp_path / 'classes.json').write_text(json.dumps(dict(outcomes=['a', 'f', 'j_pattern'], waits=dict(
        steps35='not yet'), clauses=dict(e_settings='holds', e_family='does not hold', j_pattern='holds',
                                         j_strength='does not hold'))))
    pd.DataFrame([dict(key=M._key('option_i', w, c), which=w, term=c, once=0.7, by_boutons=0.71,
                       kind='a description, no rung') for w in ('each_flys_own', 'mean_table')
                  for c in M.CLASS_TERMS]).to_csv(tmp_path / 'step1_option_i.csv', index=False)
    out = T.main(tmp_path).read_text()
    assert 'a description' in out and '| counts_strength |' in out and "waits for viki's steps 3 to 5" in out
    assert '| outcome_f |' in out and '| rungs_each_flys_own_noise_noise_pattern |' in out
    assert 'e_settings: holds; e_family: does not hold' in out and '| shared28_strength |' in out
    assert '| option_i_mean_table_pattern |' in out
    v = pd.read_csv(tmp_path / 'writeup_values.csv')
    assert v['key'].map(lambda k: bool(KEY.match(k))).all()


def test_outcomes_letter_not_read(tmp_path):
    """A letter of viki's that her score gives as not read (applies None) is written 'not read', not 'no'."""
    (tmp_path / 'classes.json').write_text(json.dumps(dict(
        outcomes=['b', 'h', 'k'], waits={}, clauses=dict(g_a1='holds', g_family='holds'),
        steps35=dict(h=dict(applies=True), i=dict(applies=None, by_term=dict(pattern='not read', strength='not read'))))))
    out = T.main(tmp_path).read_text()
    row_i = next(l for l in out.splitlines() if l.startswith('| outcome_i |'))
    assert 'not read (pattern: not read; strength: not read)' in row_i and '| no |' not in row_i
    row_h = next(l for l in out.splitlines() if l.startswith('| outcome_h |'))
    assert '| yes |' in row_h
