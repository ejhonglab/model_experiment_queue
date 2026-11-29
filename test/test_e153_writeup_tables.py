"""analyses/E153_writeup_tables.py on planted files (no shared data)."""
import json
import re

import pandas as pd

from analyses import E153_writeup_tables as T

G = T.G
KEY = re.compile(r'^[a-z0-9_]+$')


def test_tables_wait_without_files(tmp_path):
    out = T.main(tmp_path).read_text()
    assert out.count('*Waits:') >= 4 and '## The outcomes' in out


def test_tables_on_planted_files(tmp_path):
    rows = []
    for g in G.STEP1_GATES:
        for table, arm, cls in (('E141', 'K_inhadd1000', 'holds' if g == 'strength_sharing' else 'megamat only'),
                                ('E136', 'A1', 'holds')):
            rows.append({'table': table, 'arm': arm, 'name': f'{table}:{arm}', 'gate': g, 'cls_scored': 'megamat only'
                         if table == 'E141' else 'holds', 'cls': cls, 'wording': G.wording(cls, g),
                         'megamat:change': -0.09, 'megamat:bar': 0.02, 'stage_worse': '', 'panel_worse': '',
                         'marks': '', 'panel/apl16/apl16/on:change': 0.004})
    pd.DataFrame(rows).to_csv(tmp_path / 'step1_classes.csv', index=False)
    (tmp_path / 'classes.json').write_text(json.dumps(dict(
        outcomes=['h'], first_of_a_to_c=None, waits=dict(steps_2_3='not yet', steps_4_5='not yet'),
        step1=dict(holds_once_fixed_scale=['E141:K_inhadd1000'], h_misses=[['sharing', 'apl16/off']]))))
    out = T.main(tmp_path).read_text()
    assert 'would hold under strength with sharing' in out and '| class_e141_k_inhadd1000 |' in out
    assert '| outcome_a | (a) ' in out and 'waits for steps 2 and 3' in out and '| outcome_h |' in out
    v = pd.read_csv(tmp_path / 'writeup_values.csv')
    assert v['key'].map(lambda k: bool(KEY.match(k))).all()
    t = pd.read_csv(tmp_path / 'tables' / 'classes_by_gate.csv')
    assert list(t.columns)[0] == 'key' and t['key'].is_unique
