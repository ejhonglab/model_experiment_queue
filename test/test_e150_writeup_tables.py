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
