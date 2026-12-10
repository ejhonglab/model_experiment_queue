"""Tests of experiments/E173_stage_windows.py on planted values (no recording, saved run or shared file is read)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from experiments import E173_stage_windows as E


@pytest.fixture
def tmp_dirs(tmp_path, monkeypatch):
    monkeypatch.setitem(E.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(E.DIRS, 'local', tmp_path / 'local')
    return tmp_path


# ---------------------------------------------------------------------------
# the windows

def test_window_frames_closed():
    assert E.window_frames(E.WINDOWS['onset']) == [0.0, 0.2, 0.4]
    assert E.window_frames(E.WINDOWS['early']) == [0.6, 0.8, 1.0]
    assert E.window_frames(E.WINDOWS['mid']) == [1.0, 1.2, 1.4, 1.6, 1.8, 2.0]
    assert E.window_frames(E.WINDOWS['late']) == [2.0, 2.2, 2.4, 2.6, 2.8, 3.0]
    rec = E.window_frames(E.WINDOWS['record'])
    assert rec[0] == 0.6 and rec[-1] == 3.0 and len(rec) == 13
    assert len(E.frame_times()) == 125


def test_window_table_planted():
    t = E.frame_times()
    x = np.broadcast_to(t, (2, 3, len(t))).copy()        # every ROI's value is the frame time
    x[1] += 10.0
    wm = E.window_table(x, t, {'onset': (0.0, 0.5), 'late': (2.0, 3.0), 'pre': E.PRE_WINDOW})
    assert np.allclose(wm['onset'][0], 0.2)
    assert np.allclose(wm['onset'][1], 10.2)
    assert np.allclose(wm['late'][0], 2.5)
    assert np.allclose(wm['pre'][0], np.mean(np.round(np.arange(-5.0, -0.1, 0.2), 6)))


def test_window_trials_planted():
    odors = E.odors()
    rows = []
    for rep in range(2):
        for roi, (w, pre) in {7: (5.0, 1.0), 9: (3.0, 3.0), 11: (4.0, 0.0)}.items():
            for k, o in enumerate(odors):
                rows.append(dict(stage='claw', acq='fly_a', trial=rep * 17 + k, roi=roi, odor=o, repeat=rep,
                                 Fc__x=w + k + rep, Fc__pre=pre))
    wm = pd.DataFrame(rows)
    ns = pd.DataFrame(dict(stage='claw', acq='fly_a', roi=[7, 9, 11], Fc=[2.0, 0.0, 4.0]))
    out = E.window_trials(wm, ns, 'claw', 'x')
    d = out['fly_a']
    assert list(d['rois']) == [7, 11]                        # the zero-SD ROI left out
    assert d['noise'].shape == (2, 2, 17)
    assert np.isclose(d['noise'][0, 0, 0], (5.0 - 1.0) / 2.0)
    assert np.isclose(d['noise'][1, 1, 3], (4.0 + 3 + 1 - 0.0) / 4.0)


# ---------------------------------------------------------------------------
# probe 2's pieces

def test_step7_spread_pearson_crude():
    od = list(E.SEVEN_ODORS) + ['x']
    up = pd.Series(1.0, index=od)
    down = pd.Series([1.3, 1.4, 0.8, 0.6, 1.0, 1.2, 0.9, 5.0], index=od)
    want = np.sqrt(np.mean(np.square([0.3, 0.4, -0.2, -0.4, 0.0, 0.2, -0.1])))
    assert np.isclose(E.step7_rms(down, up), want)
    s = pd.Series([1.0, 3.0])
    assert np.isclose(E.spread(s), 1.0)                      # ddof 0
    a = pd.Series([1.0, 2.0, 3.0, 4.0], index=list('abcd'))
    assert np.isclose(E.pearson(a, 2 * a + 1), 1.0)
    assert np.isclose(E.pearson(a, -a.reindex(list('dcba'))), -1.0)
    assert np.isclose(E.crude_error(a + 0.5, a, 0.25), 2.0)


def test_probe_ok_two_decimals():
    assert E.probe_ok(0.64, 0.6446)
    assert not E.probe_ok(0.64, 0.6460)                      # rounds to 0.65
    assert E.probe_ok(1.08, 1.079005)
    assert not E.probe_ok(0.30, np.nan)


def test_fly_rates_by_odor_planted():
    class Pop:
        criterion = 2.0
        flies = ('f1', 'f2')
        tables = {'f1': pd.DataFrame({'a': [3.0, 1.0], 'b': [2.0, 2.5]}),
                  'f2': pd.DataFrame({'a': [np.nan, 5.0], 'b': [0.0, 0.0]})}
    r = E.fly_rates_by_odor(Pop, ['a', 'b'])
    assert r.loc['f1', 'a'] == 0.5 and r.loc['f1', 'b'] == 0.5      # 2.0 is not above the criterion
    assert r.loc['f2', 'a'] == 1.0 and r.loc['f2', 'b'] == 0.0      # NaN not counted


def test_criterion_at_rate_planted():
    t = [pd.DataFrame(np.arange(1, 101, dtype=float).reshape(10, 10))]
    c = E.criterion_at_rate(t, 0.25)
    assert 75.0 <= c < 76.0
    assert c == round(c, E.CRITERION_DECIMALS)


# ---------------------------------------------------------------------------
# the classes and the outcome

def _s7(fit, held, part='rate'):
    rows = []
    for s, (e, l) in (('fit', fit), ('held', held)):
        rows += [dict(window='early', fly_set=s, part=part, rms=e), dict(window='late', fly_set=s, part=part, rms=l)]
    return pd.DataFrame(rows)


def test_step_grows_class():
    assert E.step_grows(0.30, 0.45)                           # exactly half the early value: grows
    assert not E.step_grows(0.30, 0.4499)
    assert not E.step_grows(np.nan, 1.0)
    c = E.step_grows_class(_s7((0.30, 0.47), (0.28, 0.50)))
    assert c['holds'] and c['sets']['fit']['grows'] and c['sets']['held']['grows']
    c = E.step_grows_class(_s7((0.30, 0.47), (0.30, 0.40)))
    assert not c['holds'] and c['sets']['fit']['grows'] and not c['sets']['held']['grows']
    c = E.step_grows_class(_s7((0.30, 0.47), (0.30, 0.47), part='mean'))
    assert not c['holds']                                     # the class reads the rate part


def test_window_nearer_class():
    a1 = {'record': {'fit': 1.00, 'held': 1.00}, 'early': {'fit': 0.95, 'held': 0.96},
          'late': {'fit': 0.96, 'held': 1.01}, 'mid': {'fit': 0.98, 'held': 0.95}}
    c = E.window_nearer_class(a1)
    assert c['windows'] == ['early'] and c['holds']           # mid falls by more than 0.030 on one half only
    assert not c['per_window']['mid']['nearer']
    assert not E.window_nearer_class({'record': {'fit': 1.0, 'held': 1.0}, 'late': {'fit': 0.9, 'held': 0.99}})['holds']


def test_class_turns():
    cl = {'record': {'a': 'holds', 'b': 'does not hold'}, 'early': {'a': 'holds', 'b': 'does not hold'},
          'late': {'a': 'no class', 'b': 'does not hold'}}
    t = E.class_turns(cl)
    assert t['holds'] and t['turns'] == {'late': ['a']}
    assert not E.class_turns({'record': {'a': 'x'}, 'mid': {'a': 'x'}})['holds']


def test_outcome_order():
    assert E.outcome(False, True, True, True)['outcome'] == 'z'
    assert E.outcome(False, True, True, True)['beside'] == []
    assert E.outcome(True, True, True, False)['outcome'] == 'a'
    assert E.outcome(True, True, False, False)['outcome'] == 'b'
    assert E.outcome(True, False, True, False)['outcome'] == 'c'
    o = E.outcome(True, False, False, True)
    assert o['outcome'] == 'c' and o['beside'] == ['d']
    assert tuple(E.OUTCOME_ORDER) == ('z', 'a', 'b', 'c') and tuple(E.BESIDE) == ('d',)


def test_paired_change_planted():
    early = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
    late = early + np.array([0.5, -1.0])                      # every fly shifts the same
    r = E.paired_change(early, late, n_boot=200, seed=1)
    assert np.allclose(r['change'], [0.5, -1.0])
    assert np.allclose(r['lo'], [0.5, -1.0]) and np.allclose(r['hi'], [0.5, -1.0])
    late2 = early.copy()
    late2[0, 0] += 3.0                                        # one fly's change only
    r2 = E.paired_change(early, late2, n_boot=500, seed=0)
    assert np.isclose(r2['change'][0], 1.0) and r2['lo'][0] < 1.0 < r2['hi'][0] + 1e-12
    assert E.outside_zero(0.1, 0.2) == 1 and E.outside_zero(-0.2, -0.1) == -1 and E.outside_zero(-0.1, 0.1) == 0


def test_with_stage_error():
    v = E.with_stage_error({'P3': dict(pn_dendrite=1.0, pn_bouton=2.0, kc_claw=2.0, kc_soma=1.0)})
    assert np.isclose(v['P3']['stage'], np.sqrt(2.5))
    assert np.isclose(v['P3']['downstream'], np.sqrt(3.0))


def test_family_spreads():
    fam = {w: dict(pn_dendrite=1.0, pn_bouton=1.0 + 0.01 * i, kc_claw=1.0, kc_soma=1.0, stage=1.0, downstream=1.0)
           for i, w in enumerate(E.WIRINGS)}
    fam['common'] = dict(pn_dendrite=9.0, pn_bouton=9.0, kc_claw=9.0, kc_soma=9.0, stage=9.0, downstream=9.0)
    s = E.family_spreads({E.FAMILY: fam})
    assert np.isclose(s['pn_bouton'], np.std(0.01 * np.arange(8), ddof=1))   # 'common' left out
    assert s['kc_claw'] == 0.0


# ---------------------------------------------------------------------------
# the lock and its guards

def test_lock_sha_rule():
    rec = dict(a=1, b=[1.0, 2.0], time='x', host='y')
    s = E._lock_sha(rec)
    assert s == E._lock_sha(dict(rec, time='z', host='w', sha256='q'))
    assert s != E._lock_sha(dict(rec, a=2))


def test_make_lock_refuses_after_statistics(tmp_dirs):
    (E.results_dir() / 'identity.csv').write_text('x\n')
    with pytest.raises(PermissionError):
        E.make_lock(log=lambda m: None)


def test_require_lock_refuses(tmp_path):
    with pytest.raises(PermissionError):
        E.require_lock(copy=tmp_path / 'none.json', shared=tmp_path / 'none2.json')
    p = tmp_path / 'lock.json'
    p.write_text('{}')
    with pytest.raises(PermissionError):                      # not committed in the repository
        E.require_lock(copy=p, shared=p)


def test_rulings_and_later_parts_refuse(tmp_dirs, monkeypatch):
    monkeypatch.setattr(E, 'RULINGS', None)
    with pytest.raises(PermissionError):
        E.require_rulings()
    with pytest.raises(PermissionError):
        E.make_rulings_record()


def test_constants():
    assert list(E.WINDOWS) == ['onset', 'early', 'mid', 'late', 'remy', 'record']
    assert E.WINDOWS['record'] == (0.5, 3.0) and E.WINDOWS['onset'] == (0.0, 0.5)
    assert set(E.PARQUET_WINDOW) | set(E.FRAME_WINDOWS) == set(E.WINDOWS)
    assert len(E.SEVEN_ODORS) == 7 and set(E.SEVEN_ODORS) <= set(E.odors())
    ids = [p['id'] for p in E.OPEN_POINTS]
    assert len(ids) == len(set(ids)) and all({'id', 'point', 'chosen', 'why'} <= set(p) for p in E.OPEN_POINTS)
    for row, vals in E.PROBE2.items():
        assert set(vals) == set(E.PROBE2_WINDOWS), row
    assert set(E.CLASSES) == {'step_grows', 'window_nearer', 'dendrites_carry_in_window', 'class_turns'}
    assert set(E.OUTCOMES) == {'z', 'a', 'b', 'c', 'd'}
    assert E.NEARER_MARGIN == 0.030 and E.STEP_GROWS_FACTOR == 1.5 and E.CRITERION == 2.0
    assert E.MODEL_VARIANTS['A1'][1] == E.T_WIRINGS
    assert sorted(E.IDENTITY_PARTS) == sorted(E.IDENTITIES)


def test_committed_lock_matches_code():
    """Once the lock is committed: its sha256 is its contents', and the code's constants are its."""
    if not E.LOCK_COPY.exists():
        pytest.skip('no lock yet')
    lock = json.loads(E.LOCK_COPY.read_text())
    assert lock['sha256'] == E._lock_sha(lock)
    E.check_lock_constants(lock)
    assert [p['id'] for p in lock['open_points']] == [p['id'] for p in E.OPEN_POINTS]
    assert all(e['missing'] or e['digest'] for e in lock['inventory'])
