"""Tests of experiments/E165_shared_odors_coresponse.py on planted values (no simulation; no run is read on the shared
odors; no shared data)."""
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from data_prep import stage_population_data as D
from experiments import E160_coresponders as E160
from experiments import E165_shared_odors_coresponse as S

ODORS = list(S.SHARED_ODORS)
W8 = list(S.WIRINGS)


def _independent(rng, n_units, rates, odors=ODORS):
    """A table of trial means: 10 where a unit responds (independently, at each odor's rate), 0 elsewhere."""
    r = (rng.random((n_units, len(rates))) < np.asarray(rates)[None, :]).astype(float)
    return pd.DataFrame(10.0 * r, columns=list(odors))


def _packed(rng, n_units, base, broad_share, broad_rate, odors=ODORS):
    """A table whose responders are packed into a share of broad units (co-response above 1)."""
    n_b = int(broad_share * n_units)
    r = np.zeros((n_units, len(odors)))
    r[:n_b] = rng.random((n_b, len(odors))) < broad_rate
    r[n_b:] = rng.random((n_units - n_b, len(odors))) < base
    return pd.DataFrame(10.0 * r, columns=list(odors))


def _sets(rng, m_center=2.2, c_center=3.0, m_sd=0.1, c_sd=0.1):
    m = m_center + m_sd * rng.standard_normal(4)
    c = c_center + c_sd * rng.standard_normal(11)
    return m, c


# ---------------------------------------------------------------------------
# the entry's planted-value tests

def test_independent_responders_read_one():
    rng = np.random.default_rng(0)
    rates = np.linspace(0.03, 0.3, len(ODORS))
    vals = [S.table_stats(_independent(rng, 3000, rates), 5.0)['co_response'] for _ in range(20)]
    assert abs(np.mean(vals) - 1.0) < 0.01
    assert all(abs(v - 1.0) < 0.1 for v in vals)
    # through a set at footing A: every fly reads about 1
    tabs = {f'f{i}': _independent(rng, 2000, rates) for i in range(4)}
    st = S.set_stats(tabs, S.footing_criteria(tabs, 'A', 5.0))
    assert np.allclose(S.set_values(st).to_numpy(), 1.0, atol=0.15)
    assert st['reached'].all() and (st['criterion'] == 5.0).all()


def test_planted_gap_is_returned():
    rng = np.random.default_rng(1)
    m, c = _sets(rng)
    g = S.gap(m, c)
    assert g['G'] == pytest.approx(c.mean() - m.mean(), abs=1e-12)
    assert g['G_lo'] <= g['G'] <= g['G_hi'] and g['sets_differ']
    assert g['G_in_megamat_units'] == pytest.approx(g['G'] / E160.one_fly_unit(m))
    # the interval is the 5th to 95th percentile over the joint resamples (megamat's draws first)
    dm, dc = S.joint_draws(4, 11)
    boots = c[dc].mean(axis=1) - m[dm].mean(axis=1)
    assert (g['G_lo'], g['G_hi']) == pytest.approx(tuple(np.percentile(boots, [5, 95])))
    rng0 = np.random.default_rng(0)
    assert np.array_equal(dm, rng0.integers(0, 4, size=(1000, 4)))
    # no planted gap: the interval holds zero
    m0 = np.array([2.9, 3.1, 2.95, 3.05])
    c0 = 3.0 + 0.2 * np.array([-1, 1, -0.5, 0.5, 0, -0.8, 0.8, -0.3, 0.3, -0.1, 0.1])
    g0 = S.gap(m0, c0)
    assert g0['G'] == pytest.approx(0.0, abs=1e-12) and not g0['sets_differ']
    # the same through planted flies' tables: independent responders against packed ones
    mt = {f'm{i}': _independent(rng, 2000, np.full(len(ODORS), 0.1)) for i in range(4)}
    ct = {f'c{i}': _packed(rng, 2000, 0.05, 0.1, 0.5) for i in range(11)}
    ms = S.set_stats(mt, S.footing_criteria(mt, 'A', 5.0))
    cs = S.set_stats(ct, S.footing_criteria(ct, 'A', 5.0))
    want = np.mean([E160.co_response(E160.responses(t, 5.0)) for t in ct.values()]) - \
        np.mean([E160.co_response(E160.responses(t, 5.0)) for t in mt.values()])
    gt = S.gap(S.set_values(ms), S.set_values(cs))
    assert gt['G'] == pytest.approx(want, rel=1e-12) and gt['G'] > 1.0 and gt['sets_differ']


def test_model_at_one_sets_value_does_not_exceed_the_gap():
    rng = np.random.default_rng(2)
    m, c = _sets(rng)
    at_c = {w: float(c.mean()) for w in W8}
    rows = S.excess_rows(at_c, at_c, m, c)
    assert np.allclose(rows['X_minus_G'], 0.0, atol=1e-12)
    assert np.allclose(rows['X'], c.mean() - m.mean()) and np.allclose(rows['Y'], 0.0, atol=1e-12)
    assert np.allclose(rows['H'], 0.0)
    assert (rows['X_minus_G_lo'] < 0).all() and (rows['X_minus_G_hi'] > 0).all()
    ex = S.exceeds_gap(rows)
    assert ex['cls'] == 'does not exceed' and not ex['exceeds'] and ex['n_above_zero'] == 0
    # at megamat's flies' value: X is 0 and X minus G is minus G; inside megamat's flies
    at_m = {w: float(m.mean()) for w in W8}
    rows = S.excess_rows(at_m, at_c, m, c)
    assert np.allclose(rows['X_minus_G'], -(c.mean() - m.mean()))
    assert S.exceeds_gap(rows)['cls'] == 'does not exceed'
    assert S.above_class(list(at_m.values()), m)['cls'] == 'inside'
    # megamat's flies cancel: X* - G* is the run minus the control flies' resampled mean
    dm, dc = S.joint_draws(4, 11)
    lo, hi = np.percentile(c.mean() - c[dc].mean(axis=1), [5, 95])
    r = S.excess_rows(at_c, at_c, m, c).iloc[0]
    assert (r['X_minus_G_lo'], r['X_minus_G_hi']) == pytest.approx((lo, hi), abs=1e-12)


def test_model_above_both_sets_exceeds_the_gap():
    rng = np.random.default_rng(3)
    m, c = _sets(rng)
    above = {w: float(c.mean() + 1.0) for w in W8}
    rows = S.excess_rows(above, {w: float(c.mean()) for w in W8}, m, c)
    ex = S.exceeds_gap(rows)
    assert ex['cls'] == 'exceeds' and ex['n_above_zero'] == 8 and ex['need'] == 6
    assert S.above_class(list(above.values()), m)['cls'] == 'above'
    assert S.above_class(list(above.values()), c)['cls'] == 'above'
    # five of eight above both is not six of eight
    five = {w: float(c.mean() + (1.0 if i < 5 else -1.0)) for i, w in enumerate(W8)}
    assert S.exceeds_gap(S.excess_rows(five, five, m, c))['cls'] == 'does not exceed'
    # A1's four wirings: three of four
    four = {w: float(c.mean() + (1.0 if i < 3 else -1.0)) for i, w in enumerate(S.T_WIRINGS)}
    ex4 = S.exceeds_gap(S.excess_rows(four, four, m, c))
    assert ex4['cls'] == 'exceeds' and ex4['need'] == 3 and ex4['n_wirings'] == 4
    # a run that could not reach a rung (NaN) leaves its wiring out; under four wirings: not classed
    three = {w: (float(c.mean() + 1.0) if i < 3 else np.nan) for i, w in enumerate(W8)}
    assert S.exceeds_gap(S.excess_rows(three, three, m, c))['cls'] == S.NOT_CLASSED


# ---------------------------------------------------------------------------
# the footings, the room, the arms, the outcome

def test_reach_and_footings():
    rng = np.random.default_rng(4)
    v = rng.normal(size=(800, len(ODORS)))
    for rate in (0.05, 0.0746750171005289, 0.1029378021362704, 0.125):
        r = S.reach(v, rate)
        assert r['reached'] and abs(r['attained'] - rate) <= 0.5 / v.size + 1e-12
        assert E160.fly_rate(v, r['criterion']) == pytest.approx(r['attained'])
        assert r['criterion'] == E160.matched_criterion(v, rate)
    # ties: integer values cannot reach a rate between their attainable levels
    t = np.zeros((100, 12))
    t[:10] = 3.0
    r = S.reach(t, 0.05)
    assert not r['reached'] and abs(r['miss']) > 1.0 / t.size
    tabs = {'a': pd.DataFrame(v, columns=ODORS), 'b': pd.DataFrame(t, columns=ODORS)}
    fa = S.footing_criteria(tabs, 'A', 1.5)
    assert all(x['criterion'] == 1.5 and x['reached'] for x in fa.values())
    fb = S.footing_criteria(tabs, 'B', 1.5, 0.05)
    assert fb['a']['reached'] and not fb['b']['reached']
    st = S.set_stats(tabs, fb)
    assert list(S.set_values(st, 'rate').index) == ['a']
    with pytest.raises(ValueError):
        S.footing_criteria(tabs, 'B', 1.5)
    assert S.rung_label(0.05) == 'r0p05' and S.rung_label(0.125) == 'r0p125'
    rg = S.rungs({'control': pd.DataFrame({'rate': [0.07, 0.08]}), 'megamat': pd.DataFrame({'rate': [0.1, 0.11]})})
    assert rg == pytest.approx({'control': 0.075, 'megamat': 0.105, 'r0p05': 0.05, 'r0p125': 0.125})


def test_no_room_and_between_sets():
    m = np.array([2.0, 2.1, 2.2, 2.1])
    c = 3.0 + 0.05 * np.arange(-5, 6)
    nr = S.no_room(m, c)
    assert nr['no_room'] and not nr['room'] and nr['apart_either_way']
    assert nr['megamat_atypical'] == pytest.approx(S.atypical_distance(m))
    c2 = np.array([2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 2.3, 2.5])
    nr2 = S.no_room(m, c2)
    assert not nr2['no_room'] and nr2['room'] and nr2['room_lo'] <= nr2['room_hi']
    fm, fc = S.set_summary(m), S.set_summary(c)
    up = fm['mean'] + 5 * fm['one_fly_unit'] * max(fm['floor'], 0.1)
    down = fc['mean'] - 5 * fc['one_fly_unit'] * max(fc['floor'], 0.1)
    b = S.between_sets({w: up for w in W8}, {w: down for w in W8}, m, c)
    assert b['cls'] == 'between' and b['n_between'] == 8
    b5 = S.between_sets({w: up for w in W8}, {w: (down if i < 5 else fc['mean']) for i, w in enumerate(W8)}, m, c)
    assert b5['cls'] == 'not between' and b5['n_between'] == 5
    b3 = S.between_sets({w: up for w in W8[:3]}, {w: down for w in W8[:3]}, m, c)
    assert b3['cls'] == S.NOT_CLASSED


def test_outcome_order():
    above = dict(A='above', B_control='above', B_megamat='above')
    inside = dict(A='inside', B_control='inside', B_megamat='inside')
    turns = dict(A='above', B_control='inside', B_megamat='inside')
    rungs_differ = dict(A='above', B_control='above', B_megamat='inside')
    assert S.outcome(above, True, True, False)['letter'] == 'z'
    assert S.outcome(inside, True, True, True)['letter'] == 'e'
    assert S.outcome(turns, True, True, True)['letter'] == 'd'
    assert S.outcome(rungs_differ, True, True, True)['letter'] == 'd'
    assert S.outcome(above, False, True, True)['letter'] == 'b'
    assert S.outcome(above, True, False, True)['letter'] == 'a'
    assert S.outcome(above, False, False, True)['letter'] == 'c'
    assert S.outcome(dict(above, A=S.NOT_CLASSED), True, True, True)['letter'] is None
    assert S.OUTCOME_ORDER == ('z', 'e', 'd', 'b', 'a', 'c')


def test_shared_odors_checked(monkeypatch):
    assert S.shared_odors() == list(D.APL16_ODORS[:12])
    assert all(o in D.panel_odors('megamat') for o in S.shared_odors())
    monkeypatch.setattr(S, 'SHARED_ODORS', tuple(D.APL16_ODORS[1:13]))
    with pytest.raises(ValueError):
        S.shared_odors()


def test_arms_and_runs_are_the_entrys():
    assert S.ARMS == ('D1', 'K0', 'D1L', 'Q2', 'C1', 'A1')
    assert S.ARM_SOURCES['C1'] == ('E163', 'C1_fam') and S.ARM_SOURCES['A1'] == ('E160', 'E136:A1')
    assert S.ARM_WIRINGS['A1'] == S.T_WIRINGS and all(S.ARM_WIRINGS[a] == S.WIRINGS for a in S.ARMS if a != 'A1')
    assert S.RUNS == {'megamat': ('megamat', 'megamat/kc_soma'), 'apl16': ('apl16', 'apl16/on')}
    assert S.SETS == {'megamat': 'megamat/kc_soma', 'control': 'apl16/on'}
    ids = [p['id'] for p in S.OPEN_POINTS]
    assert len(ids) == len(set(ids)) and all(p['code_now'] and p['alternative'] for p in S.OPEN_POINTS)


# ---------------------------------------------------------------------------
# the lock and the gate before the rulings

def test_lock_written_once_and_required(tmp_path, monkeypatch):
    monkeypatch.setitem(S.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setattr(S, 'LOCK_COPY', tmp_path / 'E165_lock.json')
    planted = dict(experiment=S.EXPERIMENT, open_points=[dict(p) for p in S.OPEN_POINTS], time='t0', host='h',
                   commits={})
    monkeypatch.setattr(S, 'lock_contents', lambda: dict(planted))
    rec = S.make_lock()
    a, b = S.LOCK_COPY.read_bytes(), S.lock_path().read_bytes()
    assert a == b
    assert (S.results_dir() / 'lock.sha256').read_text().split()[0] == rec['sha256'] == S._sha256_file(S.LOCK_COPY)
    # the same contents at another time: not rewritten
    monkeypatch.setattr(S, 'lock_contents', lambda: dict(planted, time='t1'))
    assert S.make_lock()['sha256'] == rec['sha256'] and S.LOCK_COPY.read_bytes() == a
    # other contents: refused
    monkeypatch.setattr(S, 'lock_contents', lambda: dict(planted, open_points=[]))
    with pytest.raises(RuntimeError):
        S.make_lock()
    # a tmp file is not committed: require_lock refuses
    with pytest.raises(PermissionError):
        S.require_lock()
    # statistics before the lock: refused
    S.LOCK_COPY.unlink()
    S.lock_path().unlink()
    (S.results_dir() / 'part_f_flies.csv').write_text('x\n')
    with pytest.raises(PermissionError):
        S.make_lock()


def test_check_lock_constants():
    lock = dict(shared_odors=dict(odors=list(S.SHARED_ODORS)),
                sets={n: dict(flies=['f']) for n in S.SETS},
                arms={a: dict(wirings=list(S.ARM_WIRINGS[a]), name=S.ARM_SOURCES[a][1]) for a in S.ARMS},
                open_points=[dict(p) for p in S.OPEN_POINTS],
                footings=dict(B=dict(main_rungs=list(S.MAIN_RUNGS), beside_rungs=list(S.BESIDE_RUNGS))))
    with pytest.raises(ValueError, match='set'):
        S.check_lock_constants(lock)


def test_runs_are_not_read_on_the_shared_odors_before_the_rulings(tmp_path, monkeypatch):
    monkeypatch.setitem(S.DIRS, 'results', tmp_path)
    monkeypatch.setattr(S, 'RULINGS_COPY', tmp_path / 'E165_rulings.json')

    def never(*a, **k):
        raise AssertionError('a run was read')
    monkeypatch.setattr(S, 'panel_values', never)
    with pytest.raises(PermissionError):
        S.shared_values(object(), 'megamat/kc_soma', 'real')
    for fn in (S.part_m, S.part_t, S.score):
        with pytest.raises(PermissionError):
            fn()
    # written but not committed: still refused
    S.RULINGS_COPY.write_text('{}\n')
    (tmp_path / S.RULINGS_NAME).write_text('{}\n')
    with pytest.raises(PermissionError):
        S.shared_values(object(), 'megamat/kc_soma', 'real')


# ---------------------------------------------------------------------------
# the identities' code on planted flies and runs

def _plant_flies(monkeypatch, rng):
    od17 = list(D.panel_odors('megamat'))
    od16 = list(D.APL16_ODORS)

    def fly(n, odors, scale, crit):
        # heterogeneous flies (each its own spread and share of broad units), so that every statistic varies
        x = rng.normal(size=(n, len(odors))) * scale * rng.uniform(0.6, 1.2)
        nb = int(n * rng.uniform(0.05, 0.2))
        x[:nb] += crit * rng.uniform(0.8, 1.3)
        ns = int(n * rng.uniform(0.3, 0.6))                  # near-silent units at every criterion read
        x[n - ns:] = rng.normal(size=(ns, len(odors))) * 0.05
        return pd.DataFrame(x, columns=odors)
    # each fly its own number of KCs, as recorded (so that rates matched to one rung still differ by a hair)
    m = {f: fly(int(rng.integers(250, 350)), od17, 3.0, 5.9486)
         for f in ('2022-10-10/1', '2022-10-10/2', '2022-10-11/1', '2022-11-10/1')}
    c = {f'c{i}': fly(int(rng.integers(200, 300)), od16, 1.0, 1.9684) for i in range(11)}
    tabs = {'megamat/kc_soma': m, 'apl16/on': c}
    crit = {'megamat/kc_soma': 5.9486, 'apl16/on': 1.9684}

    def flies_of(reading, odors=None):
        od = list(odors) if odors is not None else list(tabs[reading][next(iter(tabs[reading]))].columns)
        return {f: t.reindex(columns=od) for f, t in tabs[reading].items()}
    monkeypatch.setattr(E160, 'flies_of', flies_of)
    monkeypatch.setattr(E160, 'criterion_of', lambda reading: crit[reading])
    return tabs, crit


def test_identity_flies_returns_e160s_part_f_on_planted_flies(monkeypatch):
    rng = np.random.default_rng(5)
    _plant_flies(monkeypatch, rng)
    saved = E160.part_f_megamat_vs_control()          # E160's own code on the planted flies
    df = S.identity_flies(saved=saved)
    assert df['passed'].all() and (df['identity'] == 'a').all()
    assert set(df['key']) == {f'mvc_{o}_co_response_{a}_{b}' for o in ('record', 'matched')
                              for a, b in (('control', 'megamat'), ('megamat', 'control'))}
    assert float(df['abs_diff'].max()) <= S.IDENTITY_TOL
    bad = saved.copy()
    i = bad.index[bad['key'] == 'mvc_matched_co_response_megamat_control'][0]
    bad.loc[i, 'reference_mean'] += 1e-6
    df2 = S.identity_flies(saved=bad)
    assert not df2['passed'].all()
    assert set(df2[~df2['passed']]['field']) == {'reference_mean'}


def test_identity_runs_on_planted_runs(monkeypatch):
    rng = np.random.default_rng(6)
    tabs, crit = _plant_flies(monkeypatch, rng)
    od = {'megamat/kc_soma': list(D.panel_odors('megamat')), 'apl16/on': list(D.APL16_ODORS)}
    monkeypatch.setattr(E160, 'reading_odors', lambda reading: od[reading])
    fly_co = {r: {f: E160.co_response(E160.responses(t, crit[r])) for f, t in tabs[r].items()} for r in tabs}
    monkeypatch.setattr(E160, 'flies_coresponse', lambda reading: dict(fly_co[reading]))
    ws = ['real', 'P1']
    vals = {(r, w): pd.DataFrame(rng.normal(size=(400, len(od[r]))) * 4.0, columns=od[r]) for r in od for w in ws}
    monkeypatch.setattr(S, 'family_runs', lambda inp, wirings: {w: SimpleNamespace(tag=f'{inp}_{w}') for w in wirings})
    monkeypatch.setattr(S, 'panel_values', lambda run, reading, wiring: vals[(reading, wiring)])
    rows = []
    for name, (inp, reading) in S.RUNS.items():
        for w in ws:
            v = vals[(reading, w)]
            st = E160.table_stats(v, crit[reading], E160.breadth_edges(v.shape[1]))
            co = list(fly_co[reading].values())
            rows.append(dict(group='saved', name='family', reading_name='curve_noise', reading=reading, wiring=w,
                             tag=f'{inp}_{w}', n_kcs=v.shape[0], error=E160.one_fly_error(st['co_response'], co),
                             flies_mean=float(np.mean(co)), flies_unit=E160.one_fly_unit(co), **st))
    saved = pd.DataFrame(rows)
    df = S.identity_runs(saved=saved, wirings=ws)
    assert df['passed'].all() and len(df) == 2 * 2 * 11
    saved.loc[0, 'co_response'] += 1e-6
    df2 = S.identity_runs(saved=saved, wirings=ws)
    assert set(df2[~df2['passed']]['field']) == {'co_response'}


def test_identity_summary_counts_and_failures():
    df = pd.DataFrame([dict(identity='a', key='k1', field='x', mine=1.0, saved=1.0, abs_diff=0.0, passed=True,
                            beside=False),
                       dict(identity='a', key='k2', field='y', mine=1.0, saved=2.0, abs_diff=1.0, passed=False,
                            beside=True)])
    s = S.identity_summary(df)['a']
    assert s['n'] == 2 and s['n_passed'] == 1 and not s['passed'] and s['max_abs_diff'] == 1.0
    assert s['failed'] == ['k2:y'] and s['n_beside'] == 1
