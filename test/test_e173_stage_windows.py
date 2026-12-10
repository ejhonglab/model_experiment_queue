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


# ---------------------------------------------------------------------------
# the rulings' edits (notes/E173_rulings.md, "The edits", item 8)

def test_probe_reproduced_as_ruled():
    assert E.PROBE_TOL_RULED == 0.010
    assert E.probe_reproduced(0.38, 0.3747) and E.probe_reproduced(0.92, 0.9133)
    assert not E.probe_reproduced(0.38, 0.3699)
    assert not E.probe_reproduced(0.38, np.nan)
    assert not E.probe_ok(0.38, 0.3747) and not E.probe_ok(0.92, 0.9133)      # the lock's reading, as before
    assert E.probe_ok(0.64, 0.6446)


def _first_files(d):
    """The first identities' three files and the frames' table, planted."""
    frames = pd.DataFrame(dict(stage=['claw', 'claw'], acq=['a', 'a'], trial=[0, 1], roi=[3, 3], odor=['2h', 'IaA'],
                               repeat=[0, 0], Fc__onset=[1.0, np.nan]))
    d.mkdir(parents=True, exist_ok=True)
    fp = d / E.FRAMES_TABLE
    frames.to_parquet(fp, index=False)
    (d / E.IDENTITY_JSON).write_text(json.dumps(dict(passed=False, frames_table_sha256=E._sha256_file(fp))))
    (d / E.IDENTITY_CSV).write_text('first\n')
    (d / E.IDENTITY_PROBE2).write_text('first probe\n')
    return frames


def _plant_identities(monkeypatch, frames):
    monkeypatch.setattr(E, 'require_lock', lambda *a, **k: dict(sha256='lock', frame_files={}))
    monkeypatch.setattr(E, 'check_inventory', lambda lock: [])
    monkeypatch.setattr(E, 'identity_frames', lambda lock, log=print: ([E._row('1_frames', 'x', 0.0)], frames))
    monkeypatch.setattr(E, 'identity_populations', lambda: [E._row('2_populations', 'x', 0.0)])
    monkeypatch.setattr(E, 'identity_references', lambda log=print: [E._row('3_references', 'x', 0.0)])
    monkeypatch.setattr(E, 'identity_step_table', lambda log=print: [E._row('4_step_table', 'x', 0.0)])
    monkeypatch.setattr(E, 'identity_models', lambda log=print: (
        [E._row('5_models', 'x', 0.0), E._row('5_models', 'y', 0.0, compared=False)], dict(classes={})))
    monkeypatch.setattr(E, 'identity_same_fly', lambda: [E._row('6_same_fly', 'x', 0.0)])
    pr = pd.DataFrame([dict(window='mid', stage='pn_bouton', row='step7', quoted=0.38, got=0.3747, ok=False,
                            abs_diff=0.0053, reproduced=True),
                       dict(window='mid', stage='pn_bouton', row='r_dendrites_entries', quoted=None, got=0.66,
                            ok=None, abs_diff=np.nan, reproduced=None)])
    monkeypatch.setattr(E, 'probe2_rows', lambda: pr)
    monkeypatch.setattr(E.H, 'code_commits', lambda: {})


def test_identities_write_beside_never_over(tmp_dirs, monkeypatch):
    d = E.results_dir()
    frames = _first_files(d)
    before = {n: (d / n).read_bytes() for n in (E.IDENTITY_JSON, E.IDENTITY_CSV, E.IDENTITY_PROBE2, E.FRAMES_TABLE)}
    _plant_identities(monkeypatch, frames)
    rec = E.identities(log=lambda m: None)
    assert {n: (d / n).read_bytes() for n in before} == before
    assert rec['passed'] and rec['frames_read_again_equal']
    assert (d / E.AFTER_CSV).exists() and (d / E.AFTER_PROBE2).exists() and (d / E.AFTER_JSON).exists()
    by = rec['by_identity']
    assert by['5_models']['n'] == 2 and by['5_models']['n_compared'] == 1 and by['5_models']['n_not_read'] == 1
    assert by['7_probe2']['n'] == 1 and by['7_probe2']['n_two_decimals'] == 0
    assert by['7_probe2']['not_two_decimals'] == ['pn_bouton|step7|mid']
    assert rec['script_sha256'] == E._sha256_file(E.H.HERE / E.SCRIPT) and E.SCRIPT in rec['code_sha256']


def test_identities_refuse_a_frames_table_that_differs(tmp_dirs, monkeypatch):
    d = E.results_dir()
    frames = _first_files(d)
    _plant_identities(monkeypatch, frames.assign(Fc__onset=[1.5, np.nan]))
    rec = E.identities(log=lambda m: None)                  # read again, it differs: the identity fails
    assert not rec['passed'] and not rec['frames_read_again_equal']
    frames.assign(Fc__onset=[2.0, np.nan]).to_parquet(d / E.FRAMES_TABLE, index=False)
    with pytest.raises(ValueError):                         # the table on disk is not identity.json's
        E.identities(log=lambda m: None)


def test_frames_match():
    a = pd.DataFrame(dict(x=[1.0, np.nan], y=['a', 'b']))
    assert E.frames_match(a, a.copy())
    assert not E.frames_match(a, a.assign(x=[1.0, 2.0]))
    assert not E.frames_match(a, a[['y', 'x']])


def test_gate_refuses_a_changed_script_or_a_failed_record(tmp_dirs, monkeypatch):
    d = E.results_dir()
    lock = dict(sha256='lock')
    monkeypatch.setattr(E, 'require_lock', lambda *a, **k: lock)
    monkeypatch.setattr(E, 'require_rulings', lambda *a, **k: dict(sha256='r'))
    ok = dict(passed=True, lock_sha256='lock', script_sha256=E._sha256_file(E.H.HERE / E.SCRIPT))
    with pytest.raises(RuntimeError):                      # no record
        E._gate()
    (d / E.AFTER_JSON).write_text(json.dumps(dict(ok, passed=False)))
    with pytest.raises(RuntimeError):
        E._gate()
    (d / E.AFTER_JSON).write_text(json.dumps(dict(ok, script_sha256='another')))
    with pytest.raises(RuntimeError):
        E._gate()
    (d / E.AFTER_JSON).write_text(json.dumps(dict(ok, lock_sha256='another')))
    with pytest.raises(RuntimeError):
        E._gate()
    (d / E.AFTER_JSON).write_text(json.dumps(ok))
    assert E._gate() == (lock, dict(sha256='r'))


def _steps(early_seven, late_seven, other=0.2):
    """A step table planted on the seven odors: each of them steps by +-`x`, the ten others by `other` (early and
    late alike)."""
    od = E.odors()
    seven = set(E.SEVEN_ODORS)
    rows = {}
    for w, x in (('early', early_seven), ('late', late_seven)):
        r = []
        for s in E.FLY_SETS:
            for part in ('rate', 'mean'):
                for i, o in enumerate(od):
                    ch = (x if i % 2 else -x) if o in seven else other
                    r.append(dict(step='pn_dendrite->pn_bouton', fly_set=s, part=part, odor=o, up=1.0, down=1.0 + ch))
        rows[w] = pd.DataFrame(r)
    return rows


def test_step_planted_on_the_seven_grows_on_seven_only():
    od = E.odors()
    tabs = []
    for w, st in _steps(0.30, 0.50).items():
        dend = {p: pd.Series(1.0, index=od) for p in E.STEP_PARTS}
        bh = {h: {p: pd.Series(1.3, index=od) for p in E.STEP_PARTS} for h in E.HALVES}   # 0.3 in both
        tabs.append(E.step7_table(st, w, 'stage', dend, bh))
    s7 = pd.concat(tabs, ignore_index=True)
    assert set(s7.odors) == {'seven', 'all17', 'other10'}
    x = s7[(s7.odors == 'seven') & (s7.fly_set == 'fit') & (s7.part == 'rate')].set_index('window').rms
    assert np.isclose(x['early'], 0.30) and np.isclose(x['late'], 0.50)
    assert E.step_grows_class(s7)['holds']                  # the class reads 'seven'
    assert not E.step_grows_class(s7, odors='other10')['holds']
    assert np.isclose(s7[(s7.odors == 'other10') & (s7.window == 'late')].query("part == 'rate'").rms.iloc[0], 0.2)
    assert E.step_grows_class(s7, part='strength')['holds']
    assert not E.step_grows_class(s7, sets=('fit_all_dendrites', 'held_all_dendrites'))['holds']   # planted level


def test_fly_change_table_returns_planted_flies():
    flies = ['f1', 'f2']
    e = {'rate': pd.DataFrame({'2h': [1.0, 2.0], 'IaA': [0.5, 0.5]}, index=flies)}
    l = {'rate': pd.DataFrame({'2h': [1.5, 1.0], 'IaA': [0.5, 1.5]}, index=flies)}
    t = E.fly_change_table(flies, e, l, [0.4, 0.2], [0.2, 0.3])
    r = t[t.quantity == 'response_rate'].set_index('fly')
    assert np.isclose(r.loc['f1', 'late_over_early'], 0.5) and np.isclose(r.loc['f2', 'late_over_early'], 1.5)
    q = t[(t.quantity == 'rate') & (t.fly == 'f2')].set_index('odor')
    assert np.isclose(q.loc['2h', 'change'], -1.0) and np.isclose(q.loc['IaA', 'change'], 1.0)
    assert len(t) == 2 + 2 * 2


def test_doubled_units_read_nearer_in_own_units_only():
    common = {'record': {h: {'rate': 1.0, 'mean': 1.0} for h in E.HALVES},
              'late': {h: {'rate': 0.5, 'mean': 0.5} for h in E.HALVES}}      # the distances unchanged, units doubled
    units = {'record': {h: {'rate': 0.2, 'mean': 0.3} for h in E.HALVES},
             'late': {h: {'rate': 0.4, 'mean': 0.6} for h in E.HALVES}}
    err = {w: {h: E._rms(common[w][h].values()) for h in E.HALVES} for w in common}
    own = E.window_nearer_class(err)
    rec = E.window_nearer_record_units(common, units, err)
    assert own['holds'] and own['windows'] == ['late']
    assert not rec['holds'] and np.isclose(rec['errors']['late']['fit'], 1.0)
    with pytest.raises(RuntimeError):                       # the record must return its own 'common' error
        E.window_nearer_record_units(common, units, {w: {h: 2.0 for h in E.HALVES} for w in common})


def test_nearer_wirings():
    pw = {'record': {h: {'P3': 1.0, 'P4': 1.0, 'M2': 1.0, 'M3': 1.0} for h in E.HALVES},
          'late': {h: {'P3': 0.95, 'P4': 0.98, 'M2': 0.96, 'M3': 1.1} for h in E.HALVES}}
    assert E.nearer_wirings(pw) == {'late': {'fit': 2, 'held': 2}}


def _res(letter='b', grows=True, all17=True, both=True, alld=True, nearer=False, common=False, recu=False):
    return dict(outcome=dict(outcome=letter), step_grows=dict(holds=grows),
                step_grows_all17=dict(halves=dict(holds=all17)), step_grows_both_parts=dict(holds=both),
                step_grows_all_dendrites=dict(holds=alld), window_nearer=dict(holds=nearer),
                window_nearer_common=dict(holds=common), window_nearer_record_units=dict(holds=recu))


def test_near_ties_each_case():
    assert E.near_ties(_res(), 'b') == []
    assert len(E.near_ties(_res(), 'c')) == 1 and 'matched' in E.near_ties(_res(), 'c')[0]
    assert 'all 17' in E.near_ties(_res(all17=False), 'b')[0]
    assert 'both parts' in E.near_ties(_res(both=False), 'b')[0]
    assert 'dendrite flies' in E.near_ties(_res(alld=False), 'b')[0]
    assert "wirings' mean views" in E.near_ties(_res(nearer=True, recu=True), 'b')[0]
    assert "record's" in E.near_ties(_res(nearer=True, common=True), 'b')[0]
    assert len(E.near_ties(_res(letter='a', all17=False, nearer=True), 'c')) == 4


def test_rulings_points(tmp_dirs, monkeypatch):
    E.check_points(E.RULINGS)                               # the record rules on every open point
    assert sorted(E.RULINGS['points'], key=lambda k: int(k[1:])) == [p['id'] for p in E.OPEN_POINTS]
    short = dict(E.RULINGS, points={k: v for k, v in E.RULINGS['points'].items() if k != 'P15'})
    with pytest.raises(PermissionError):
        E.check_points(short)
    monkeypatch.setattr(E, 'RULINGS', short)
    with pytest.raises(PermissionError):
        E.make_rulings_record()
    monkeypatch.setattr(E, 'RULINGS', dict(E.RULINGS))
    monkeypatch.setattr(E, 'RULINGS_NOTES', ('notes/no_such_note_E173.md',))
    with pytest.raises(PermissionError):                    # the ruling's note is not in the shared directory
        E.make_rulings_record()
