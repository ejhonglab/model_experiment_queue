"""analyses/E158_writeup_tables.py on planted files (no shared data)."""
import json
import re

import pandas as pd

from analyses import E158_writeup_tables as T

M = T.M
KEY = re.compile(r'^[a-z0-9_]+$')


def test_tables_wait_without_files(tmp_path):
    out = T.main(tmp_path).read_text()
    assert out.count('*Waits:') >= 3 and '## The outcomes' in out


def test_tables_on_planted_files(tmp_path):
    e = pd.DataFrame([dict(reading=r, odor=o, flies=1.1, flies_min=0.5, flies_max=1.7, orn=0.7, family=0.14,
                           settings_min=0.02, settings_max=0.32) for r in ('validation2/k', 'validation2/i')
                      for o in ('PEA', '-bCar')])
    e.insert(0, 'key', [M._key('entry', a, b) for a, b in zip(e['reading'], e['odor'])])
    e.to_csv(tmp_path / 'step1_entries.csv', index=False)
    pd.DataFrame([dict(key='bound_validation2_k', reading='validation2/k', bound=0.89, family=1.09)]).to_csv(
        tmp_path / 'step1_bounds.csv', index=False)
    pd.DataFrame([dict(key=M._key('slope', 'validation2/k', w), reading='validation2/k', who=w, slope=0.5)
                  for w in ('flies', 'family')]).to_csv(tmp_path / 'step1_slopes.csv', index=False)
    pd.DataFrame([dict(key=M._key('without_pea', 'validation2/k', 'family'), reading='validation2/k',
                       setting='family', with_pea=1.09, without_pea=0.95)]).to_csv(tmp_path / 'step1_without_pea.csv',
                                                                                    index=False)
    pd.DataFrame([dict(reading='validation2/k', setting='family', half='all', part='strength/rate', odor=o, share=s)
                  for o, s in (('PEA', 0.4), ('-bCar', 0.3), ('Z4-7al', 0.2), ('long', 0.1))]).to_csv(
        tmp_path / 'step1_shares.csv', index=False)
    (tmp_path / 'step0.json').write_text(json.dumps(dict(identities=dict(probe=dict(rows=3, passed=True,
                                                                                    max_abs_diff=1e-4)))))
    (tmp_path / 'step4.json').write_text(json.dumps(dict(waits='cells not read')))
    (tmp_path / 'classes.json').write_text(json.dumps(dict(outcomes=[], waits=dict(step4='cells not read'))))
    out = T.main(tmp_path).read_text()
    assert '| entry_validation2_k_pea |' in out and '| bound_validation2_k |' in out and 'Waits: step 4' in out
    assert '| top_share_validation2_k_all_pea |' in out and '| outcome_a |' in out
    v = pd.read_csv(tmp_path / 'writeup_values.csv')
    assert v['key'].map(lambda k: bool(KEY.match(k))).all()


def test_step4_tables_on_planted_files(tmp_path):
    (tmp_path / 'step4.json').write_text(json.dumps(dict(rule2={'strength|S': {'joint': dict(
        median=0.9, least=0.6, p5=0.7, own=0.85, decides=True)}})))
    pd.DataFrame([dict(key='choice_strength_joint_s_a', gate='strength', form='joint', side='S_a', cell='a314_k1_b1',
                       loss=0.9, lowest_all24='a314_k1_b1', control_cell='a31p4_k1_b1', control_fall=0.01)]).to_csv(
        tmp_path / 'step4_choices.csv', index=False)
    out = T.main(tmp_path).read_text()
    assert '| rule2_strength_s_record_joint |' in out and '| choice_strength_joint_s_a |' in out


def test_step2_tables_on_planted_files(tmp_path):
    pd.DataFrame([dict(key='step2_strength_family_validation2_validation2_k', gate='strength', setting='family',
                       input='validation2', reading='validation2/k', n=8, spread=0.04, base=1.09, measured=1.10,
                       perm1=1.11, measured_change=0.01, perm1_change=0.02, measured_beyond_spread=False)]).to_csv(
        tmp_path / 'step2_own.csv', index=False)
    (tmp_path / 'step2_h.json').write_text(json.dumps(dict(flies=1.114, half=0.557, holds=True, settings=dict(
        family=dict(pea=0.2, n=4, holds=True)))))
    out = T.main(tmp_path).read_text()
    assert '| step2_strength_family_validation2_validation2_k |' in out and '| h_vm4_family |' in out


def test_apl_effect_table_on_planted_files(tmp_path, monkeypatch):
    from kcq import harness as H
    monkeypatch.setattr(H, 'data_target', lambda name: 0.03)
    rows = [dict(key=M._key('apl', 'a31p4_k1_b1', w), arm='a31p4_k1_b1', cell='a31p4_k1_b1', wiring=w,
                 **{c: 0.05 for c in T.APL_COLS}) for w in M.WIRINGS]
    pd.DataFrame(rows).to_csv(tmp_path / 'score_apl16.csv', index=False)
    out = T.main(tmp_path).read_text()
    assert '| apl_a31p4_k1_b1_t |' in out and '| apl_flies |' in out and 'no held-out test' in out
