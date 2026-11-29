"""analyses/E152_writeup_tables.py on planted files (no shared data)."""
import json
import re

import pandas as pd

from analyses import E152_writeup_tables as T

P = T.P
KEY = re.compile(r'^[a-z0-9._]+$')


def test_keys():
    assert T.key_of('loo', 'apl16/on', '-aPine') == 'loo_apl16_on_mapine'
    assert T.key_of('loo', 'validation2/i', '+pul') == 'loo_validation2_i_ppul'
    assert T.key_of('halves', 'megamat/kc_soma', 'e136_b', 'strength', 'megamat19') == \
        'halves_megamat_kc_soma_e136_b_strength_megamat19'
    assert KEY.match(T.key_of('loo', 'validation2/k', '1-3ol'))


def test_tables_wait_without_files(tmp_path):
    out = T.main(tmp_path).read_text()
    assert out.count('*Waits:') >= 8 and '## The classes and outcomes' in out


def test_tables_on_planted_files(tmp_path):
    (tmp_path / 'step0.json').write_text(json.dumps(dict(
        identities=dict(heldout=dict(rows=10, max_abs_diff=1e-15, passed=True)),
        reread_check=dict(parts=55, max_abs_diff=0.01, passed=True, failed_parts=[]))))
    rows = [dict(reading=r, half='all', view=v, settings='inhadd1000', n=200, median=0.7, p5=-0.2, p95=0.9,
                 share_above=0.97, share_below=0.03, cls='carries', reaches_rule2=False)
            for r in P.READINGS for v in ('strength', 'sharing')]
    pd.DataFrame(rows).to_csv(tmp_path / 'part_a_halves_summary.csv', index=False)
    pd.DataFrame([dict(reading='apl16/on', view='strength', left_out='-aPine', n_odors=15, rho_nine=0.4,
                       reads_calyx=False, reads_calyx_whole=False, rests_on_it=True)]
                 ).to_csv(tmp_path / 'part_a_leave_one_out.csv', index=False)
    pd.DataFrame([dict(against='all', setting='A1', name='E136:A1', fall_whole=0.1, loo_min=0.09, loo_max=0.11,
                       half_median=0.1, half_p5=0.06, half_p95=0.15, share_halves_fall=1.0,
                       share_halves_beyond_bar=0.9, stands=True)]).to_csv(tmp_path / 'part_a_falls_summary.csv',
                                                                         index=False)
    pa = dict(strength_nine={r: 'carries' if r == 'validation2/k' else 'neither' for r in P.VERDICT_READINGS},
              sharing_nine={r: 'neither' for r in P.VERDICT_READINGS}, first_of_a_to_d='b', outcomes=['b', 'f'])
    (tmp_path / 'part_a_classes.json').write_text(json.dumps(pa))
    out = T.main(tmp_path).read_text()
    assert '| identity_heldout | heldout | 10 | 1.0e-15 | yes |' in out
    assert '| halves_validation2_k_all_strength_inhadd1000 |' in out and '| loo_apl16_on_mapine |' in out
    assert '| outcome_b | (b) ' in out and 'yes, the outcome' in out and '| fall_a1_all |' in out
    v = pd.read_csv(tmp_path / 'writeup_values.csv')
    assert v['key'].map(lambda k: bool(KEY.match(k))).all()
    assert (tmp_path / 'tables' / 'halves.csv').exists()
    t = pd.read_csv(tmp_path / 'tables' / 'halves.csv')
    assert list(t.columns)[0] == 'key' and t['key'].is_unique
