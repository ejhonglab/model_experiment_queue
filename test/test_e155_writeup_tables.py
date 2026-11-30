"""analyses/E155_writeup_tables.py on planted files (no shared data)."""
import json
import re

import pandas as pd

from analyses import E155_writeup_tables as T

E = T.E
KEY = re.compile(r'^[a-z0-9_]+$')


def test_tables_wait_without_files(tmp_path):
    out = T.main(tmp_path).read_text()
    assert out.count('*Waits:') >= 5 and '## The outcomes' in out


def test_tables_on_planted_files(tmp_path):
    (tmp_path / 'lock.json').write_text(json.dumps(dict(resampling=dict(decides='fixed', beside='paired'),
                                                        letters_by_part=E.LETTERS_BY_PART)))
    rows = []
    for n, nm, cls in (('kc_claw->kc_soma', 'E139:F_inhadd314', 'nearer than no step'),
                       ('orn->validation2/k', 'family', 'further than no step')):
        rec = dict(step=n, name=nm, beside=False, e135_arm=False)
        for term in ('pattern', 'strength'):
            rec.update({f'value:{term}': 0.9, f'yardstick:{term}': 1.0, f'fixed:{term}:below': 0.95,
                        f'fixed:{term}:above': 0.05, f'fixed:{term}:cls': cls, f'fixed:{term}:wording': E.wording(cls, term),
                        f'paired:{term}:below': 0.97, f'paired:{term}:control_below': 0.7})
        rows.append(rec)
    pd.DataFrame(rows).to_csv(tmp_path / 'step2_settings.csv', index=False)
    (tmp_path / 'classes.json').write_text(json.dumps(dict(
        outcomes=['a', 'd'], first_of_a_to_c='a', waits=dict(step3='not yet', steps45='not yet'),
        mine=dict(megamat_nearer=['E139:F_inhadd314'], heldout_nearer=dict(validation2=[], cmix=[])))))
    out = T.main(tmp_path).read_text()
    assert 'a description' in out and '| pattern_kc_claw_kc_soma_e139_f_inhadd314 |' in out
    assert '| outcome_a | (a) ' in out and 'yes, the outcome' in out and 'waits for step 3' in out
    assert 'waits for steps 4 and 5' in out and 'E139:F_inhadd314' in out
    v = pd.read_csv(tmp_path / 'writeup_values.csv')
    assert v['key'].map(lambda k: bool(KEY.match(k))).all()
    t = pd.read_csv(tmp_path / 'tables' / 'settings_pattern.csv')
    assert list(t.columns)[0] == 'key' and t['key'].is_unique
