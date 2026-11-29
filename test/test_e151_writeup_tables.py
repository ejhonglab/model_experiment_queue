"""analyses/E151_writeup_tables.py on planted files (no shared data)."""
import json

import pandas as pd

from analyses import E151_writeup_tables as T

P = T.P


def test_tables_wait_without_files(tmp_path):
    out = T.main(tmp_path).read_text()
    assert out.count('*Waits:') >= 10 and '## The classes and outcomes' in out and '## Part B' in out


def _part_a_classes():
    rc = {s: {v: s != 'j' for v in P.VIEWS} for s in P.PRIMARY_SETS}
    return dict(reads_calyx=rc, reads_calyx_all20={r: {v: True for v in P.VIEWS} for r in P.ALL20_RULES},
                agreement_with_k={v: dict(i='agree', j='unrelated') for v in P.VIEWS},
                agreement_with_k_shared_odors={v: dict(i='agree', j='agree') for v in P.VIEWS},
                found_again=dict(i=True, j=False), opposed=dict(i=False, j=False),
                literal_conditions=dict(a=False, b=True, c=False, d=False), first_of_a_to_d='b',
                e=dict(holds=False, by_view=dict(sharing=dict(i='agree', j='unrelated'))),
                f=dict(holds=False, sets={s: dict(dose_up=True, additive_down=s != 'j') for s in P.PRIMARY_SETS}),
                g=dict(holds=True, strength={'anchor': dict(reads_calyx_strength=True, agreement_with_k_strength='agree'),
                                             'scale_per_fly': dict(reads_calyx_strength=False,
                                                                   agreement_with_k_strength='unrelated')}),
                j=dict(holds=False, step0_identity_passed=True, e137_passed=True), outcomes=['b', 'g'])


def test_tables_on_planted_parts(tmp_path):
    (tmp_path / 'lock.json').write_text(json.dumps(dict(time='t', host='h', commits=dict(queue_commit='abcdef1'),
                                                        revisions=[{}], files={'a': 1}, judgments=['h', '1', '2'])))
    (tmp_path / 'step0.json').write_text(json.dumps(dict(identity_rows=2268, identity_max_abs_diff=0.0,
                                                         identity_passed=True, identity_failed_settings=[],
                                                         cmix_calyx_views=['sharing'], cmix_calyx_as_locked=True)))
    pd.DataFrame([dict(view='strength', n_wirings=8, abs_diff=0.0)]).to_csv(tmp_path / 'step0_spreads.csv', index=False)
    rows = [dict(set=s, odors='own', view=v, settings=sn, n_splits=dict(k=10, i=35, j=10)[s], median=0.9, least=0.6,
                 decided=s != 'j') for s in P.PRIMARY_SETS for v in P.VIEWS for sn in P.SETTING_SETS]
    pd.DataFrame(rows).to_csv(tmp_path / 'part_a_consistency_summary.csv', index=False)
    pd.DataFrame([dict(settings=P.NINE, kind='own', a='k/own', b='i/own', view='strength', rho=0.83, n_draws=1000,
                       median=0.7, share_above=0.99, share_below=0.01, cls='agree', rho_k_as_scored=0.8)]
                 ).to_csv(tmp_path / 'part_a_agreement.csv', index=False)
    pd.DataFrame([dict(set='i', full='all', view='strength', pick='E141:S_inhadd1000', pick_value=1.0, family=1.1,
                       at='j', value_at=1.2, lowest_at=1.15, lowest_setting_at='E139:K_inhadd1000', family_at=1.25,
                       regret=0.5, class_as_scored='no class (leaves a band)')]).to_csv(tmp_path / 'part_a_picks.csv',
                                                                                         index=False)
    (tmp_path / 'part_a_classes.json').write_text(json.dumps(_part_a_classes()))
    pd.DataFrame([dict(tag='B_validation2_f0_P3', step=7, setting='B', held=True, rate_on=0.0504,
                       frac_on_target=0.0504, rate_off=0.11, frac_off_target=0.11, thr_vs_own=0.9, apl_vs_own=1.1,
                       max_count_on=80, max_count_off=120)]).to_csv(tmp_path / 'reads_h_h.csv', index=False)
    out = T.main(tmp_path).read_text()
    assert 'from queue abcdef1' in out and '| 2268 | 0.0e+00 | yes |' in out
    assert "| set i, its odors | 35 | 0.90 / 0.60, decided |" in out
    assert '| set k (the six), its odors | set i, its odors | strength | 0.83 | 0.70 | 0.99 | 0.01 | 1000 | agree |' in out
    assert '| (b) Found again in one set only (about 1 in 3). | yes, the outcome |' in out
    assert '| (g) ' in out and 'Letters: (b), (g).' in out and 'regret' in out and '| 0.50 | no class' in out
    assert '| B | 7 | 1 | 1 | 0.0504 (0.0504) |' in out and "*Waits: atlas's part-B score" in out
    v = pd.read_csv(tmp_path / 'writeup_values.csv')
    assert ((v['arm'] == P.NINE) & (v['statistic'] == 'consistency median, strength, own')).sum() == 3
