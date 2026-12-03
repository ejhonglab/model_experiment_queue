"""Tests of experiments/E160_coresponders.py on planted values (no simulation; no shared data except where marked)."""
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from experiments import E160_coresponders as C
from kcq import population_fit as P


def _independent(rng, n_units, rates):
    return pd.DataFrame((rng.random((n_units, len(rates))) < np.asarray(rates)[None, :]).astype(float),
                        columns=[f'o{i}' for i in range(len(rates))])


def test_responses_strict_and_nan():
    v = pd.DataFrame([[1.0, 2.0, np.nan], [3.0, 2.0, 0.5]], columns=['a', 'b', 'c'])
    r = C.responses(v, 2.0)
    assert r.to_numpy()[0, :2].tolist() == [0.0, 0.0] and np.isnan(r.iloc[0, 2])
    assert r.to_numpy()[1].tolist() == [1.0, 0.0, 0.0]
    assert C.responses(v, 2.0, at_or_above=True).iloc[0, 1] == 1.0
    assert C.fly_rate(v, 2.0) == pytest.approx(1 / 5)


def test_independent_responders_read_one():
    rng = np.random.default_rng(0)
    rates = np.linspace(0.03, 0.3, 17)
    vals = [C.co_response(_independent(rng, 4000, rates)) for _ in range(20)]
    assert abs(np.mean(vals) - 1.0) < 0.01          # 1 in expectation
    assert all(abs(v - 1.0) < 0.1 for v in vals)


def test_co_response_formula_and_planted_breadth():
    rng = np.random.default_rng(1)
    R = _independent(rng, 3000, np.full(12, 0.1))
    k = R.sum(axis=1).to_numpy()
    p = R.mean(axis=0).to_numpy()
    n = len(R)
    want = float(np.sum(k * (k - 1)) / (n * (p.sum() ** 2 - np.sum(p ** 2))))
    assert C.co_response(R) == pytest.approx(want, rel=1e-12)
    # broad units packed together raise it above 1 at the same response rate
    B = R.copy()
    B.iloc[:300] = (rng.random((300, 12)) < 0.6).astype(float)
    B.iloc[300:] = (rng.random((2700, 12)) < (0.1 - 0.06) / 0.9).astype(float)
    assert C.co_response(B) > 2.0
    # odors not given (NaN): each pair over the units given both, as the pairwise definition says
    X = R.to_numpy().copy()
    X[:500, 3] = np.nan
    obs = exp = 0.0
    for a in range(12):
        for b in range(a + 1, 12):
            ok = np.isfinite(X[:, a]) & np.isfinite(X[:, b])
            obs += float(np.sum(X[ok, a] * X[ok, b]))
            exp += ok.sum() * X[ok, a].mean() * X[ok, b].mean()
    assert C.co_response(X) == pytest.approx(obs / exp, rel=1e-12)
    assert np.isnan(C.co_response(np.zeros((10, 4))))


def test_breadth_shares_bins_and_beside():
    k = np.array([0, 0, 1, 2, 3, 4, 8, 9, 17, 5])
    R = np.zeros((len(k), 17))
    for i, x in enumerate(k):
        R[i, :x] = 1.0
    edges = ((0, 0), (1, 1), (2, 3), (4, 8), (9, 17))      # E134's bins for 17 odors
    s = C.breadth_shares(R, edges)
    assert list(s.index) == ['0', '1', '2_3', '4_8', '9_17', 'none', 'one_to_three', 'four_or_more']
    assert s.tolist() == pytest.approx([0.2, 0.1, 0.2, 0.3, 0.2, 0.2, 0.3, 0.5])
    # the same as kcq.population_fit's breadth counts
    assert C.breadth_shares(R, edges)[:5].tolist() == P.breadth_counts(pd.DataFrame(R), edges).tolist()


def test_matched_criterion():
    rng = np.random.default_rng(2)
    v = rng.normal(size=(500, 16))
    for rate in (0.05, 0.0915, 0.3):
        c = C.matched_criterion(v, rate)
        assert C.fly_rate(v, c) == pytest.approx(round(rate * v.size) / v.size)
    # ties: integer counts, the attainable rate nearest the target
    w = np.array([0, 0, 0, 0, 1, 1, 2, 3, 3, 5], dtype=float)
    assert C.fly_rate(w, C.matched_criterion(w, 0.3)) == pytest.approx(0.3)
    assert C.fly_rate(w, C.matched_criterion(w, 0.45)) == pytest.approx(0.4)     # 0.4 or 0.6: 0.4 nearer
    assert C.fly_rate(w, C.matched_criterion(w, 0.0)) == 0.0
    assert C.fly_rate(w, C.matched_criterion(w, 1.0)) == 1.0


def test_one_fly_error_and_summary():
    f = np.array([1.0, 2.0, 3.0, 6.0])
    loo = np.array([x - np.mean(np.delete(f, i)) for i, x in enumerate(f)])
    unit = float(np.sqrt(np.mean(loo ** 2)))
    assert C.one_fly_unit(f) == pytest.approx(unit)
    assert C.one_fly_error(3.0 + unit, f) == pytest.approx(1.0)
    s = C.fly_summary(f, ['a', 'b', 'c', 'd'])
    assert s['most_atypical_fly'] == 'd' and s['most_atypical'] == pytest.approx(loo[3] / unit)
    assert s['most_atypical_distance'] == pytest.approx(abs(loo[3]))
    # the floor of a vector is kcq.population_fit's floor of the same part
    rng = np.random.default_rng(3)
    X = rng.dirichlet(np.ones(5), size=7)
    df = pd.DataFrame(X, index=[f'f{i}' for i in range(7)], columns=list('abcde'))
    ref = P._reference_from_parts({'breadth/bins': df}, list(df.index), [], (0, 1, 2, 4, 8))
    fl = P.floor(ref, n_boot=C.N_RESAMPLES, seed=C.SEED)
    sv = C.fly_summary(X, list(df.index))
    assert sv['floor'] == pytest.approx(float(fl['part_breadth_bins'].mean()), rel=1e-12)
    assert sv['one_fly_unit'] == pytest.approx(ref.one_fly['breadth/bins'])
    model = X.mean(axis=0) + 0.05
    assert C.vector_error(model, X) == pytest.approx(
        float(P.score_views({'breadth/bins': pd.Series(model, index=list('abcde'))}, ref).parts['breadth/bins']))


def test_above_and_strong_classes():
    flies = [1.75, 1.9, 2.06, 1.8]
    a = C.above_class([2.6] * 6 + [1.9] * 2, flies)
    assert a['cls'] == 'above' and a['n_above'] == 6 and a['need'] == 6
    assert C.above_class([2.6] * 5 + [1.9] * 3, flies)['cls'] == 'inside'
    assert C.above_class([2.6, 2.6, 2.6, 1.9], flies)['need'] == 3
    assert C.above_class([2.6, 2.6, 2.6], flies)['cls'] == C.NOT_CLASSED      # ruling 6: under four wirings
    assert C.above_class([2.6] * 5, flies)['need'] == 4 and C.above_class([2.6] * 7, flies)['need'] == 6
    assert C.strong_class(2.8, 1.9, 1.36, 1.37)['cls'] == 'sits in the strong responses'
    assert C.strong_class(2.0, 1.9, 1.36, 1.37)['cls'] == 'no'


def _planted_kcs(rng, n=2000, broad_share=0.1):
    """KCs with a planted class (1 for the broad ones), a random class and a zone holding the broad ones."""
    broad = rng.random(n) < broad_share
    k = np.where(broad, rng.poisson(7.0, n), rng.poisson(0.8, n)).clip(0, 17)
    idx = pd.Index(np.arange(n), name='kc_id')
    planted = pd.Series(np.where(broad, 'broad', 'narrow'), index=idx)
    rand = pd.Series(rng.choice(['x', 'y', 'z'], n), index=idx)
    zone = pd.Series(np.where(broad, 'core', rng.choice(['middle', 'shell'], n)), index=idx)
    return pd.Series(k.astype(float), index=idx), planted, rand, zone


def test_planted_broad_kcs_found_by_their_class_only():
    rng = np.random.default_rng(4)
    res = {'planted': [], 'random': [], 'zone': [], 'zone_permuted': []}
    for w in range(8):
        k, planted, rand, zone = _planted_kcs(rng)
        for name, f in (('planted', planted), ('random', rand), ('zone', zone),
                        ('zone_permuted', pd.Series(rng.permutation(zone.to_numpy()), index=zone.index))):
            res[name].append(C.variance_explained(f, k, n_perm=200, seed=w))
    v = {name: C.class_verdict([r['share'] for r in rr], [r['perm_p95'] for r in rr]) for name, rr in res.items()}
    assert v['planted']['cls'] == 'carries' and v['zone']['cls'] == 'carries'
    assert v['random']['cls'] == 'none' and v['zone_permuted']['cls'] == 'none'
    assert all(r['share'] < 0.01 for r in res['random'])
    # a handle: above the permutations, below 0.10
    assert C.class_verdict([0.05] * 8, [0.01] * 8)['cls'] == 'a handle'
    assert C.class_verdict([0.05] * 4, [0.01] * 4)['need'] == 3
    assert C.class_verdict([0.5] * 3, [0.01] * 3)['cls'] == C.NOT_CLASSED      # ruling 6
    # ruling 10's guard: a share of 0.10 or more counts for "carries" only above its permutations' 95th percentile
    v = C.class_verdict([0.12] * 8, [0.2] * 8)
    assert v['cls'] == 'none' and v['n_carries'] == 0
    assert C.class_verdict([0.12] * 6 + [0.3] * 2, [0.05] * 6 + [0.4] * 2)['cls'] == 'carries'
    assert C.class_verdict([0.12] * 5 + [0.3] * 3, [0.05] * 5 + [0.4] * 3)['cls'] == 'none'
    assert C.class_verdict([0.12] * 5 + [0.08] * 3, [0.05] * 8)['cls'] == 'a handle'


def test_variance_explained_is_the_between_share():
    y = pd.Series([0.0, 1.0, 2.0, 10.0, 11.0, 12.0])
    f = pd.Series(['a', 'a', 'a', 'b', 'b', 'b'])
    r = C.variance_explained(f, y, n_perm=50)
    between = 3 * (1 - 6) ** 2 + 3 * (11 - 6) ** 2
    total = float(np.sum((y - y.mean()) ** 2))
    assert r['share'] == pytest.approx(between / total) and r['n_groups'] == 2
    # KCs without a class are left out
    f2 = f.copy()
    f2.iloc[0] = None
    assert C.variance_explained(f2, y, n_perm=0)['n_kcs'] == 5


def test_class_shares():
    s = C.class_shares(pd.Series(['a', 'a', 'b', 'b']), pd.Series([4.0, 0.0, 1.0, 2.0])).set_index('value')
    assert s.loc['a', 'coresponses'] == 6 and s.loc['b', 'coresponses'] == 1
    assert s.share_kcs.sum() == pytest.approx(1.0) and s.share_coresponses.sum() == pytest.approx(1.0)
    assert s.loc['a', 'coresponses_over_kcs'] == pytest.approx((6 / 7) / 0.5)


def test_kc_classes_on_a_planted_run():
    odors = ['2h', 'IaA', 'pa']
    kcs = [(10, 'ab'), (11, 'g'), (12, 'g')]
    sc = pd.DataFrame(0.0, index=pd.MultiIndex.from_tuples(kcs, names=['kc_id', 'kc_type']), columns=odors)
    # KC 10: three claws, one carries everything at 2h; KC 11: two even claws; KC 12: no positive drive
    claws = [(10, 0), (10, 1), (10, 2), (11, 0), (11, 1), (12, 0)]
    cidx = pd.MultiIndex.from_tuples(claws, names=['kc_id', 'claw_id'])
    win = pd.DataFrame([[10.0, 0.0, 2.0], [0.5, 1.0, 2.0], [0.5, 0.0, 2.0], [3.0, 3.0, 0.0], [3.0, 3.0, 0.0],
                        [-1.0, -1.0, -1.0]], index=cidx, columns=odors)
    pre = pd.DataFrame(0.0, index=cidx, columns=odors)
    run = SimpleNamespace(tag='planted', conditions={'on': {'spike_counts': sc, 'claw_win': win, 'claw_pre': pre}},
                          meta={'kc_of_claw': np.array([c[0] for c in claws]),
                                'claw_glomerulus': np.array(['DA1', 'DM1', 'VA1d', 'DL5', 'DM6', 'VM2'])})
    resp = pd.DataFrame([[1.0, 0.0, 1.0], [1.0, 1.0, 0.0], [0.0, 0.0, 0.0]], index=sc.index, columns=odors)
    apl = pd.Series([3.0, 1.0, 2.0], index=[10, 11, 12])
    zones = pd.DataFrame({'kc_id': [10, 11, 12], 'zone_radial': ['core', 'shell', 'middle']})
    out = C.kc_classes(run, odors, resp, apl_weights=apl, zones=zones)
    assert out.loc[10, 'n_claws'] == '3' and out.loc[11, 'n_claws'] == '2'
    assert out.loc[10, 'lead_glomerulus'] == 'DA1' and pd.isna(out.loc[12, 'lead_glomerulus'])
    # 2h: one claw carries half; pa: two of three even claws -> median of (1, 2) = 1.5, rounded down 1
    assert out.loc[10, 'claws_for_half_drive'] == '1' and out.loc[11, 'claws_for_half_drive'] == '1'
    assert pd.isna(out.loc[12, 'claws_for_half_drive'])
    assert out.loc[10, 'zone_radial'] == 'core' and out.loc[10, 'n_odors'] == 2 and out.loc[12, 'n_odors'] == 0
    assert set(out['apl_weight'].dropna()) <= {'q1', 'q2', 'q3', 'q4'}


def test_claws_for_half():
    assert C._claws_for_half([10, 0.5, 0.5]) == 1
    assert C._claws_for_half([1, 1, 1, 1]) == 2
    assert C._claws_for_half([1, 1, 1]) == 2
    assert np.isnan(C._claws_for_half([-1.0, 0.0]))


def test_guard_and_lock_refusals(tmp_path, monkeypatch):
    monkeypatch.setitem(C.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setattr(C, 'LOCK_COPY', tmp_path / 'E160_lock.json')
    with pytest.raises(PermissionError):
        C._guard('validation2/i')
    C._guard('apl16/on')                                    # an exploring reading is not guarded
    with pytest.raises(PermissionError):
        C.require_lock()                                    # no lock yet
    with pytest.raises(RuntimeError, match='identities'):
        C.make_lock()                                       # the identities come first
    (tmp_path / 'results' / 'identities.json').write_text(json.dumps({'passed': False, 'identities': {}}))
    with pytest.raises(RuntimeError, match=r'\(z\)'):
        C.make_lock()                                       # outcome (z): an identity failed
    (tmp_path / 'E160_lock.json').write_text('{}')
    (tmp_path / 'results' / 'lock.json').write_text('{}')
    with pytest.raises(PermissionError, match='not committed'):
        C.require_lock()                                    # not tracked by git
    monkeypatch.setattr(C, 'RULINGS_COPY', tmp_path / 'E160_rulings.json')
    with pytest.raises(PermissionError, match='no rulings record'):
        C.require_rulings()                                 # parts M onward refuse without the rulings' record
    (tmp_path / 'E160_rulings.json').write_text('{}')
    with pytest.raises(PermissionError, match='not committed'):
        C.require_rulings()
    assert C.RULINGS_NAME != 'lock_addendum.json' and not (tmp_path / 'results' / 'lock_addendum.json').exists()


def test_need_of_and_keys():
    assert C.need_of(8) == 6 and C.need_of(4) == 3 and C.need_of(7) == 6
    assert C._key('fly', 'apl16/on', 'ladder_1', '2024-07-10/2/L') == 'fly_apl16_on_ladder_1_2024_07_10_2_l'
    assert C.need_of(8) == int(np.ceil(C.ABOVE_SHARE * 8))


def test_coresponse_against_flies_planted():
    rng = np.random.default_rng(5)
    v = pd.DataFrame(rng.normal(size=(3000, 12)))
    flies = [1.8, 1.9, 2.0, 2.3]
    out = C.coresponse_against_flies(v, 1.5, flies)
    assert out['value'] == pytest.approx(C.co_response(C.responses(v, 1.5)))
    assert out['value'] == pytest.approx(1.0, abs=0.1)           # independent noise reads about 1
    unit = C.one_fly_unit(flies)
    assert out['error'] == pytest.approx((out['value'] - np.mean(flies)) / unit)
    loo = np.array([x - np.mean(np.delete(flies, i)) for i, x in enumerate(flies)])
    assert out['flies_max_error'] == pytest.approx(np.max(np.abs(loo)) / unit)
    # "above the flies'" by the hook's numbers is above_class's
    assert (out['error'] > out['flies_max_error']) == (C.above_class([out['value']], flies)['n_above'] == 1)


def test_run_coresponse_hook(tmp_path, monkeypatch):
    monkeypatch.setitem(C.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setattr(C, 'LOCK_COPY', tmp_path / 'E160_lock.json')
    monkeypatch.setattr(C, '_C', {})
    with pytest.raises(PermissionError):
        C.run_coresponse(None, 'validation2/i', 'P3')          # a confirming reading before the addendum
    with pytest.raises(PermissionError):
        C.run_coresponse(None, 'cmix', 'P3')
    with pytest.raises(PermissionError):
        C.run_coresponse(None, 'apl16/on', 'P3')               # no lock yet
    rng = np.random.default_rng(6)
    vals = pd.DataFrame(rng.normal(size=(2000, 16)))
    monkeypatch.setattr(C, 'require_lock', lambda: {})
    monkeypatch.setattr(C, 'model_population', lambda run, reading, wiring, calyx=None: P.Population(
        vals, C.responses(vals, 2.0)))
    monkeypatch.setattr(C, 'criterion_of', lambda reading: 2.0)
    monkeypatch.setattr(C, 'flies_coresponse', lambda reading: {'a': 1.7, 'b': 1.9, 'c': 2.1})
    out = C.run_coresponse(object(), 'apl16/on', 'P3')
    assert out['value'] == pytest.approx(C.co_response(C.responses(vals, 2.0)))
    assert out['error'] == pytest.approx(C.one_fly_error(out['value'], [1.7, 1.9, 2.1]))
    assert set(out) >= {'value', 'error', 'flies_max_error', 'reading', 'wiring'}


def test_hemibrain_yardstick():
    # the probe's values: the hemibrain outside the bare range of the seven, yet not further than their most atypical
    v = dict(zip(C.WIRINGS, [2.53, 2.54, 2.64, 2.55, 2.63, 2.56, 2.62, 2.58]))
    y = C.hemibrain_yardstick(v)
    assert y['outside_range'] and not y['differs']
    x = np.array([v[w] for w in C.WIRINGS[1:]])
    assert y['distance_real'] == pytest.approx(abs(2.53 - x.mean()))
    assert y['atypical_of_seven'] == pytest.approx(max(abs(a - np.delete(x, i).mean()) for i, a in enumerate(x)))
    v[C.REAL] = 3.5
    assert C.hemibrain_yardstick(v)['differs']


def test_held_criterion_keeps_the_rate_and_the_removed_out():
    rng = np.random.default_rng(7)
    V = rng.normal(size=(300, 12))
    k0 = int((V > 1.5).sum())
    mask = np.zeros(V.shape, dtype=bool)
    mask[:30] = True                                       # thirty KCs silenced
    c, R_ = C.held_criterion(V, mask, k0)
    assert R_.sum() == k0 and not R_[mask].any() and c < 1.5


def _planted_fly_side(monkeypatch, rng, rates=(0.06, 0.055, 0.125, 0.126), broad=0.0):
    names = list(C.MEGAMAT_LEVELS['low'] + C.MEGAMAT_LEVELS['high'])
    od = [f'o{i}' for i in range(17)]
    tabs = {}
    for f, r in zip(names, rates):
        x = rng.normal(size=(800, 17)) + 2.0 * (rng.random((800, 17)) < r)
        x[:int(broad * 800)] += 2.5 * (rng.random((int(broad * 800), 17)) < 0.5)
        tabs[f] = pd.DataFrame(x, columns=od)
    monkeypatch.setattr(C, '_C', {})
    monkeypatch.setattr(C, 'flies_of', lambda reading, odors=None: tabs)
    monkeypatch.setattr(C, 'criterion_of', lambda reading: 1.5)
    monkeypatch.setattr(C, 'reading_odors', lambda reading: od)
    return C.fly_side('megamat/kc_soma'), od


def test_model_stats_paired_matched_rates(monkeypatch):
    rng = np.random.default_rng(8)
    fs, od = _planted_fly_side(monkeypatch, rng)
    V = pd.DataFrame(rng.normal(size=(1500, 17)), columns=od)
    row, matched = C.model_stats(V, 'megamat/kc_soma', C.RECORD_READING)
    assert len(matched) == 4 and row['co_response'] == pytest.approx(C.co_response(C.responses(V, 1.5)))
    assert row['error'] == pytest.approx((row['co_response'] - fs['mean']) / fs['unit'])
    for m in matched:                                       # the model at each fly's response rate, paired
        assert m['attained_rate'] == pytest.approx(m['fly_rate'], abs=1.0 / V.size)
        assert m['paired_diff'] == pytest.approx(m['model_co'] - m['fly_co'])
    assert row['matched_value'] == pytest.approx(np.mean([m['model_co'] for m in matched]))
    assert row['matched_error'] == pytest.approx(np.mean([m['paired_diff'] for m in matched]) / fs['unit'])
    low = [m for m in matched if m['level'] == 'low']
    assert row['matched_low_diff'] == pytest.approx(np.mean([m['paired_diff'] for m in low]))
    assert {'co_ladder_2', 'co_ladder_8', 'rate_ladder_4'} <= set(row)
    raw, none = C.model_stats(V.round().clip(lower=0), 'megamat/kc_soma', C.SECOND_READING)
    assert none == [] and raw['criterion'] == 2.0 and 'matched_value' not in raw


def test_removal_held_and_unheld(monkeypatch):
    rng = np.random.default_rng(9)
    fs, od = _planted_fly_side(monkeypatch, rng, broad=0.03)
    assert fs['mean'] > 1.2
    monkeypatch.setattr(C, '_strength_error', lambda V, R_, template, ref: 0.0)
    n = 600
    V = rng.normal(size=(n, 17))
    broad = np.arange(n) < 60
    V[broad] += 2.5 * (rng.random((60, 17)) < 0.6)          # planted broad KCs carry the co-responses
    c0 = 1.5
    R0 = V > c0
    k0 = int(R0.sum())
    ids = np.arange(n)
    entries = {i: (np.full(17, i), np.arange(17)) for i in ids}
    order = list(rng.permutation(ids[broad]))
    held = C._run_removal(V, order, entries, k0, c0, fs, pd.DataFrame(V), None, True)
    unheld = C._run_removal(V, order, entries, k0, c0, fs, pd.DataFrame(V), None, False)
    assert held['rate'] == pytest.approx(k0 / V.size, abs=1.0 / V.size)    # the response rate held
    assert unheld['rate'] < k0 / V.size and unheld['criterion'] == c0
    assert held['reached'] and held['co_response'] <= fs['mean']
    assert held["n_entries_removed"] == 17 * held["n_kcs_removed"]
    assert held["co_min_path"] == pytest.approx(held["co_response"]) and held["n_kcs_at_min"] == held["n_kcs_removed"]


def test_confirmed_counts_not_classed_as_not_above():
    c = C.confirmed_of({'validation2/i': 'above', 'validation2/j': C.NOT_CLASSED, 'cmix/first': 'inside'})
    assert not c['confirmed'] and c['n_above'] == 1 and c['not_classed'] == ['validation2/j']
    assert c['wording'] == 'not confirmed for want of a reading (validation2/j)'
    assert C.confirmed_of({'validation2/i': 'above', 'validation2/j': 'above', 'cmix/first': None})['confirmed']
    assert C.confirmed_of({'validation2/i': 'inside', 'validation2/j': 'inside', 'cmix/first': 'above'})[
        'wording'] == 'not confirmed'
    assert [C.claim_status(x) for x in ('above', 'inside', C.NOT_CLASSED, None)] == [
        'held', 'did not hold', 'not classed', 'not classed']


def test_mixtures_path_returns_a_planted_tables_co_response():
    from data_prep import stage_population_data as D
    rng = np.random.default_rng(10)
    od = list(D.panel_odors('cmix'))
    x = rng.normal(size=(3000, len(od))) + 6.0 * (rng.random((3000, len(od))) < 0.08)
    x[:150] += 6.0 * (rng.random((150, len(od))) < 0.5)            # broad cells: a co-response above 1
    table = pd.DataFrame(x, columns=od)
    pop = D.Population(stage='kc_soma', panel='cmix', cohort='wild_type', odors=tuple(od), flies=('f',),
                       tables={'f': table}, criterion=5.9486, units=D.UNITS_BASELINE)
    V = C.e137_model_values(table.copy(), pop, None, 0)            # the model's units are the fly's own
    fly_co = C.co_response(C.responses(table, 5.9486))
    assert fly_co > 1.5
    assert C.co_response(C.responses(V, 5.9486)) == pytest.approx(fly_co, rel=0.03)
    from experiments import E137_heldout_readings as E137
    noisy = C.e137_model_values(table.copy(), pop, E137.TrialNoise(sd=1.0, n={o: 3 for o in od}), 0)
    assert not np.allclose(noisy.to_numpy(), V.to_numpy())          # the flies' trial noise after the curve


def test_hook_stays_closed_at_confirming_readings_after_the_addendum(tmp_path, monkeypatch):
    monkeypatch.setattr(C, 'addendum_open', lambda: True)
    monkeypatch.setattr(C, '_C', {})
    for reading in ('validation2/i', 'validation2/j', 'cmix'):
        with pytest.raises(PermissionError, match='own committed claims'):
            C.run_coresponse(None, reading, 'P3')
    claims = tmp_path / 'claims.json'
    claims.write_text('{}')
    with pytest.raises(PermissionError, match='own committed claims'):
        C.run_coresponse(None, 'cmix', 'P3', claims=claims)      # not committed in a repository
    C._guard('cmix/first')                                     # the addendum open: part C's own reads pass the guard
    assert C.is_confirming('cmix/second') and not C.is_confirming('kmix/first')
