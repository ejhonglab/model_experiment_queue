"""analyses/E150_writeup_tables.py on planted files (no shared data)."""
import json

import pandas as pd

from analyses import E150_writeup_tables as T


def test_tables_wait_without_files(tmp_path):
    out = T.main(tmp_path).read_text()
    assert out.count('*Waits:') >= 8 and '## The classes and outcomes' in out


def test_tables_on_planted_part_a(tmp_path):
    (tmp_path / 'lock.json').write_text(json.dumps(dict(time='t', host='h', revisions=[], files={'a': 1})))
    rows = [dict(key=k, view=v, set=s, n_splits=3, median=0.9, least=0.6, decided=k.endswith('validation2/on'))
            for k in T.KEY_NAMES for v in T.P.VIEWS for s in ('inhadd1000', 'all', 'family_norm', 'fit_points')]
    pd.DataFrame(rows).to_csv(tmp_path / 'part_a_consistency_summary.csv', index=False)
    pd.DataFrame([dict(set='inhadd1000', a='kc_soma/validation2/on|strength', b='kc_soma/cmix/on|sharing',
                       draws_a='halves', draws_b='halves', n_draws=120, rho=0.87, median=0.72, share_above=1.0,
                       share_below=0.0, n=9)]).to_csv(tmp_path / 'part_a_agreement.csv', index=False)
    cl = dict(reads_calyx={'kc_soma/validation2/on': {v: True for v in T.P.VIEWS}},
              calyx_readings=['kc_soma/validation2/on|strength', 'kc_soma/cmix/on|sharing'], agree=[[1, 2]],
              oppose=[], megamat_sharing_agrees=[], megamat_sharing_opposes=[], read_by_halves=['kc_soma/cmix/on'],
              cost_is_the_additive_terms=dict(holds=False), outcomes=['a', 'i'])
    (tmp_path / 'part_a_classes.json').write_text(json.dumps(cl))
    out = T.main(tmp_path).read_text()
    assert '| validation2 | strength | 3 | 0.90 | 0.60 | yes |' in out
    assert '| validation2, strength | control mixtures, sharing | 0.87 | 0.72 | 1.00 | 0.00 | halves / halves (120) | ' \
           'agree |' in out
    assert '| (a) |' in out and '| (i) |' in out and 'Read by halves (the read-once check missed): control mixtures' in out
    v = pd.read_csv(tmp_path / 'writeup_values.csv')
    assert ((v['arm'] == 'inhadd1000') & (v['statistic'] == 'consistency median, strength')).sum() == 5


def test_lowest_table_reads_the_settings_classes(tmp_path):
    sd = tmp_path / 'E150_heldout_panels_calyx'
    sd.mkdir()
    pd.DataFrame([dict(megamat_half=h, pick='E141:S_inhadd1000', reading=rd, pick_value=1.06, lowest=lo,
                       lowest_setting=s, family=1.10, regret=0.0)
                  for h in ('a', 'b') for rd, lo, s in (('kc_soma/validation2/on|strength', 1.062, 'E141:S_inhadd1000'),
                                                        ('kc_soma/cmix/on|breadth', 1.589, 'E139:K_inhadd1000'),
                                                        ('kc_soma/cmix/on|all', 1.81, 'E136:A1'))]
                 ).to_csv(sd / 'part_a_megamat_pick.csv', index=False)
    for e, arm, c in (('E141_kckc_rise_forms', 'S_inhadd1000', dict(cls='no class', reasons=['leaves a band'])),
                      ('E139_normalization_ladder', 'K_inhadd1000', dict(cls='megamat only', reasons=[],
                                                                          panel_worse=['apl16/apl16/on']))):
        (tmp_path / e).mkdir()
        (tmp_path / e / 'classes.json').write_text(json.dumps(dict(classes={arm: c})))
    out = T.main(sd).read_text()
    assert '| validation2, strength | E141:S_inhadd1000 | 1.062 | 1.100 | no class (leaves a band) |' in out
    assert '| control mixtures, breadth | E139:K_inhadd1000 | 1.589 | 1.100 | megamat only (worse at apl16/apl16/on) |' in out
    assert '| control mixtures, all | E136:A1 | 1.810 | 1.100 | – |' in out
    v = pd.read_csv(sd / 'writeup_values.csv')
    assert (v['panel'] == 'lowest').sum() == 3


def test_realism_table_from_e139(tmp_path):
    sd = tmp_path / 'E150_heldout_panels_calyx'
    sd.mkdir()
    (tmp_path / 'E139_normalization_ladder').mkdir()
    pd.DataFrame([dict(arm=a, wiring=w, rate_on=0.068, rate_off=0.15 + 0.01 * i, ratio=2.2, rate_rho_on=0.6,
                       opk_on_tv=0.02, opk_off_tv=0.04, realism_flag='x' if (a == 'A1' and w == 'P3') else None)
                  for a in ('family', 'A1', 'F_inhadd1000') for i, w in enumerate(('P3', 'P4'))]
                 ).to_csv(tmp_path / 'E139_normalization_ladder' / 'score_apl16.csv', index=False)
    (tmp_path / 'data_targets').mkdir()
    (tmp_path / 'data_targets' / 'data_targets.json').write_text(json.dumps(dict(
        noise_ctrl_frac=dict(value=0.0683), noise_tnt_frac=dict(value=0.1557), noise_rate_ratio_fraction=dict(value=2.279))))
    out = T.main(sd).read_text()
    assert '| KC data | 0.068 | 0.156 | 2.28 | – | – | – |' in out
    assert '| family | 0.068 | 0.150 to 0.160 | 2.20 | 0.60 | 0.020 / 0.040 | 0 of 2 |' in out
    assert '| A1 | 0.068 | 0.150 to 0.160 | 2.20 | 0.60 | 0.020 / 0.040 | 1 of 2 |' in out
    assert '| K1000 | – | – | – | – | – | – |' in out
