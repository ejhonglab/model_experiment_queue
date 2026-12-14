"""analyses/E14_coresponse_probe.py on planted files (no shared data)."""
import json

import numpy as np
import pandas as pd
import pytest

from analyses import E14_coresponse_probe as Q
from kcq import harness as H

COLS = [f'{o} @ -3' for o in H.APL16_ODORS]


def _plant(d, tag='claw-dynamics_sp0.05_f4'):
    rng = np.random.default_rng(0)
    idx = pd.MultiIndex.from_arrays([np.arange(50), ['ab'] * 50], names=['kc_id', 'kc_type'])
    for c, p in (('on', 0.1), ('acute_off', 0.2)):
        sc = pd.DataFrame(rng.binomial(4, p, size=(50, len(COLS))).astype(float), index=idx,
                          columns=pd.Index(COLS, name='odor'))
        sc.to_parquet(d / f'{tag}_{c}_spike_counts.parquet')
        (sc >= 2).astype(float).to_parquet(d / f'{tag}_{c}_responses.parquet')
    (d / f'{tag}_info.json').write_text(json.dumps(dict(
        base='claw-dynamics', variant='f4', target=0.05, tag=tag, kc_set='coresponders', factor=4.0,
        params=dict(fixed_thr=170.0, wAPLKC=0.15), n_kcs=50, rate_on=0.05, rate_off=0.1)))
    return tag


def test_load_e14_run(tmp_path):
    tag = _plant(tmp_path)
    assert Q.e14_tags(tmp_path) == [tag]
    run = Q.load_e14_run(tag, tmp_path)
    assert set(run.conditions) == {'on', 'off'} and run.input_panel == 'apl16' and run.wiring == 'real'
    assert run.info['kc_set'] == 'coresponders' and run.info['dose'] == 4.0 and run.info['apl_scale'] == 0.15
    from kcq import stage_readings as R
    assert R.run_odors(run) == tuple(H.APL16_ODORS)
    assert R.stage_changes(run, 'kc_soma', 'off', H.MEGAMAT12).shape == (50, 12)


def test_odors_per_kc_and_spike_shares():
    resp = pd.DataFrame([[1, 1, 0, 0], [0, 0, 0, 0], [1, 1, 1, 1]], dtype=float)
    o = Q.odors_per_kc(resp)
    assert o['odors_per_kc'] == pytest.approx(2.0) and o['odors_per_responder'] == pytest.approx(3.0)
    vals = pd.DataFrame([[3.0, 0.5], [2.5, 2.2]])
    raw = pd.DataFrame([[2.0, 0.0], [1.0, 0.0]])
    s = Q.spike_shares(vals, raw, 2.0)
    assert s['below2'] == pytest.approx(2 / 3) and s['zero'] == pytest.approx(1 / 3)
    with pytest.raises(ValueError):
        Q.spike_shares(vals, raw.iloc[:1], 2.0)
