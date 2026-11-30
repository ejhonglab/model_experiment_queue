"""analyses/E154_writeup_tables.py on planted files (no shared data)."""
import json
import re

import pandas as pd

from analyses import E154_writeup_tables as T

S = T.S
KEY = re.compile(r'^[a-z0-9_]+$')


def test_tables_wait_without_files(tmp_path):
    out = T.main(tmp_path).read_text()
    assert out.count('*Waits:') >= 7 and '## The outcomes' in out


def test_tables_on_planted_files(tmp_path):
    rows = []
    for g in S.GATES:
        for table, arm, cls in (('E139', 'F_inhadd314', 'holds' if g in ('strength_sharing', 'strength_pattern')
                                 else 'megamat only'), ('E136', 'A1', 'holds')):
            rows.append({'table': table, 'arm': arm, 'name': f'{table}:{arm}', 'gate': g, 'cls_scored': 'megamat only'
                         if table == 'E139' else 'holds', 'cls': cls, 'wording': S.wording(cls, g),
                         'megamat:change': -0.03, 'megamat:bar': 0.02, 'stage_worse': '', 'panel_worse': '',
                         'marks': '', 'panel/apl16/apl16/on:change': 0.004})
    pd.DataFrame(rows).to_csv(tmp_path / 'step3_classes.csv', index=False)
    sp = [dict(key='split_family_megamat_kc_soma_half', record='family_a', name='family', reading='megamat/kc_soma',
               against='half', half='e136_a', sharing=1.5, level=1.0, pattern=1.1, **{'sharing/who:level': -1.0,
                                                                                    'sharing/how_strongly:level': -0.9}),
          dict(key='split_e139_f_inhadd314_cmix_all', record='E139_F_inhadd314', name='E139:F_inhadd314',
               reading='cmix', against='all', half='all', sharing=3.1, level=2.6, pattern=1.6, fall_sharing2=-0.06,
               fall_level2=0.11, share_level=-1.8, the_levels=False)]
    pd.DataFrame(sp).to_csv(tmp_path / 'step1_split.csv', index=False)
    (tmp_path / 'classes.json').write_text(json.dumps(dict(
        outcomes=['f'], first_of_a_to_c=None, waits=dict(step4='not yet', steps25='not yet'),
        mine=dict(f=True, f_by={'cmix': True}, g=False, g_by={'cmix': dict(level_passes=False, one_sided=True)}))))
    out = T.main(tmp_path).read_text()
    assert 'would hold under strength with the pattern of sharing' in out and '| class_e139_f_inhadd314 |' in out
    assert '| outcome_a | (a) ' in out and 'waits for step 4' in out and 'waits for steps 2 and 5' in out
    assert '| outcome_f | (f) ' in out and "the control mixtures misses, one-sided" in out
    assert '| split_family_megamat_kc_soma_half |' in out and '-1.000' in out
    v = pd.read_csv(tmp_path / 'writeup_values.csv')
    assert v['key'].map(lambda k: bool(KEY.match(k))).all()
    t = pd.read_csv(tmp_path / 'tables' / 'classes_by_gate.csv')
    assert list(t.columns)[0] == 'key' and t['key'].is_unique
