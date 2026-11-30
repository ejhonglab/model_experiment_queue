"""analyses/E156_writeup_tables.py on planted files (no shared data)."""
import json
import re

import pandas as pd

from analyses import E156_writeup_tables as T

M = T.M
KEY = re.compile(r'^[a-z0-9_]+$')


def test_tables_wait_without_files(tmp_path):
    out = T.main(tmp_path).read_text()
    assert out.count('*Waits:') >= 5 and '## The outcomes' in out


def test_tables_on_planted_files(tmp_path):
    rows = []
    for n in M.ORN_STEPS:
        for s in (M.MEGAMAT_23 if n.split('->')[1] in ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma') else M.ELEVEN):
            rec = dict(step=n, name=s, wirings='T')
            for c in M.CLASS_TERMS:
                rec.update({f'value:{c}': 1.0, f'yardstick:{c}': 1.1, f'scored:{c}:below': 0.9, f'scored:{c}:cls':
                            'nearer than no step', f'own_input:{c}': 1.2, f'own:{c}:below': 0.95,
                            f'own:{c}:cls': 'nearer than no step',
                            f'own:{c}:wording': M.wording('nearer than no step', c)})
            rows.append(rec)
    pd.DataFrame(rows).to_csv(tmp_path / 'step2_settings.csv', index=False)
    (tmp_path / 'classes.json').write_text(json.dumps(dict(outcomes=['a', 'd'], waits=dict(step4='not yet',
                                                                                             steps56='not yet'))))
    out = T.main(tmp_path).read_text()
    assert 'a description' in out and '| counts_orn_validation2_k_pattern |' in out
    assert 'waits for step 4' in out and 'waits for steps 5 and 6' in out and '| outcome_d |' in out
    v = pd.read_csv(tmp_path / 'writeup_values.csv')
    assert v['key'].map(lambda k: bool(KEY.match(k))).all()
