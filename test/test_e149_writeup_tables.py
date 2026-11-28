"""Tests of E149's write-up tables (analyses/E149_writeup_tables.py) on planted records; no shared-directory reads and
no simulation."""
import json

import numpy as np
import pandas as pd

from analyses import E149_writeup_tables as T


S, TT = list(T.P.S_WIRINGS), list(T.P.T_WIRINGS)


def _pick(cell, i, loss, steps, searched, read, fit_half, read_half):
    z = dict(aplpn=-1.0, kckc=1.0, inhadd=3.5, inhsc=0.1)
    return dict(name=f'{cell}e{i}', cell=cell, eval=i, loss=loss, z=z, pn_kws=dict(pn_inhadd=1000.0, pn_inhsc=500.0),
                searched=list(searched), read=list(read), fit_half=fit_half, read_half=read_half, steps=list(steps))


def _lock():
    lock = dict(picks=[_pick('A1', 46, 'L1', (1, 2), S, TT, 'a', 'b'), _pick('X', 21, 'L1', (1, 2), TT, S, 'b', 'a'),
                       _pick('F', 116, 'L0', (2,), S, TT, 'b', 'a')])
    lock['prediction'] = dict(per_pick={'A1e46': dict(fall_unseen_half=0.137, sharing_gain_unseen_half=0.091,
                                                      fall_transfers=True, sharing_transfers=True, holds=True)},
                              events=dict(two_or_more_hold=True), chances=dict(two_or_more_hold='about 1 in 5',
                                                                               source='the planner'))
    lock['outcomes'] = {'a': 'A hold found twice.', 'e': "The read half's."}
    return lock


def _cmp(change, se=0.01, worse=False):
    return dict(complete=True, change=change, se=se, spread=0.05, worse_than_spread=worse)


def _classes():
    rec = dict(cls_final='holds', cls=dict(cls='holds', megamat=_cmp(-0.12, 0.01), stage_worse=[], guard_worse=[],
                                           panel_worse=[], panels={'validation2/validation2/on': _cmp(0.01)},
                                           guard={'validation2/validation2/on': _cmp(0.02)}),
               price=dict(price=True, price_value=0.012),
               classes=dict(fall_transfers=True, sharing_transfers=True, better_where_neither_chosen=False,
                            holds_part=True, holds=True, panel_worse=[]),
               megamat_unheld=[], no_class_reasons=[], realism_together=dict(flag='', each={'P3': ''}),
               beside=dict(four_factor_control=dict(fall=0.12, control_fall=0.05, fall_transfers=True),
                           e147_spreads=dict(cls_new='holds')),
               compare_sharing_somata=dict(change=-0.2))
    return dict(picks={'A1e46': rec}, complete={'A1e46': True},
                experiment=dict(n_picks=4, fall_transfers=3, sharing_transfers=4, holds=2, hold_found_twice=True,
                                megamat_only_under_l1=False, read_half=True, outcomes=['a', 'e']))


def test_before_any_read(tmp_path):
    (tmp_path / 'lock.json').write_text(json.dumps(_lock()))
    out = T.main(tmp_path)
    txt = out.read_text()
    assert '## The picks' in txt and '| A1e46 | A1 (S, half a) |' in txt
    assert txt.count('*Waits:') >= 8 and 'no score yet' in txt and '0 reads in' in txt
    v = pd.read_csv(tmp_path / 'writeup_values.csv')
    assert ((v.arm == 'A1e46') & (v.statistic == 'factor_kckc')).any()


def test_with_a_planted_score(tmp_path):
    (tmp_path / 'lock.json').write_text(json.dumps(_lock()))
    (tmp_path / 'classes.json').write_text(json.dumps(_classes()))
    (tmp_path / 'provenance_score.json').write_text(json.dumps(dict(queue_commit='abc1234', time='t')))
    pd.DataFrame([dict(tag='A1e46_megamat_P3', pick='A1e46', panel='megamat', rate_on=0.0915, frac_on_target=0.0915,
                       rate_off=0.2, frac_off_target=0.2, at_bound_thr=False, at_bound_apl=False, fixed_thr=50.0,
                       wAPLKC_scale=0.6, wAPLPN_scale=0.07, wKCKC_scale=80.0, thr_factor=1.1, apl_factor=0.9,
                       max_count_on=100, max_count_off=150)]).to_csv(tmp_path / 'reads_h_h.csv', index=False)
    pd.DataFrame([dict(pick='A1e46', arm='E149_A1e46', wiring=w, rate_on=0.07, rate_off=0.15, ratio=2.1,
                       rate_rho_on=0.6, opk_on_tv=0.05, opk_off_tv=0.06, cal_loss=0.06, cal_mean=0.17,
                       cal_pattern=0.05, cal_rho=0.4) for w in ('P3', 'P4')]).to_csv(tmp_path / 'score_apl16.csv',
                                                                                    index=False)
    pd.DataFrame([dict(variant='A1e46', source='E149:step2', n_wirings=8, low_on=0.008, low_off=0.04,
                       low_class_on='further', low_class_off='about the same', silences=True)]).to_csv(
        tmp_path / 'score_beside_extended.csv', index=False)
    txt = T.main(tmp_path).read_text()
    row = next(r for r in txt.split('\n') if r.startswith('| A1e46 | holds |'))
    assert '| -0.120 | 0.020 | none | none | none | yes (+0.0120) | yes | yes | no | yes | 0 |' in row
    assert '| A1e46 | megamat | 1 | 1 | 0.0915 | 0.2000 | 50.0 |' in txt
    assert '| A1e46 | 0.070 | 0.150 | 2.10 | 0.60 | 0.050 / 0.060 | none | inside |' in txt
    assert '| A1e46 | E149:step2 | 8 |' in txt and 'further' in txt
    assert '| A1e46 | +0.137 | +0.091 | yes / yes / yes | yes / yes / yes |' in txt
    assert 'Outcomes: a, e.' in txt and '- (a) A hold found twice.' in txt
    assert '| two_or_more_hold | about 1 in 5 | yes | yes |' in txt
    v = pd.read_csv(tmp_path / 'writeup_values.csv')
    assert ((v.arm == 'A1e46') & (v.statistic == 'change')).any() and ((v.statistic == 'outcome_a')).any()
