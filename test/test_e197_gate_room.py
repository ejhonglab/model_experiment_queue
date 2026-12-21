"""Tests of experiments/E197_gate_room.py (E197, what megamat's gate can still tell at its bar, and where room is left),
on planted values, with no saved run read: the 15 sets, the resamples within each half and E143's split by position,
the weighted means and the errors against kcq.population_fit's own scorer, megamat's stage error, the stage-perfect
and entry-perfect falls against a brute-force recomputation, the shares, the room, the input's features, the lines,
"a feature is nearer", the near-tie and the letters; step 0's helpers on planted tables; and, where the shared
directory is on hand, the committed lock against the code's constants."""
import itertools
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E197_gate_room as E
from kcq import population_fit as PF


@pytest.fixture(autouse=True)
def folders(monkeypatch, tmp_path):
    """The results folders are temporary ones, and no cache is shared between tests."""
    monkeypatch.setitem(E.DIRS, 'results', tmp_path / 'results')
    monkeypatch.setitem(E.DIRS, 'local', tmp_path / 'local')
    monkeypatch.setattr(E, '_C', {})


# ---------------------------------------------------------------------------
# the sets and the draws

def test_stage_sets_are_the_15_in_order():
    s = E.stage_sets()
    assert len(s) == 15
    assert s[:4] == [(st,) for st in E.STAGES]
    assert s[4] == ('pn_dendrite', 'pn_bouton') and s[-1] == tuple(E.STAGES)
    assert len(set(s)) == 15
    assert E.set_label(('pn_bouton', 'kc_claw')) == 'pn_bouton+kc_claw'
    assert E.set_words(('pn_bouton', 'kc_claw')) == 'PN boutons and KC claws'


def test_within_half_draws_are_seeded_and_within_each_half():
    d1 = E.within_half_draws({'a': (2, 3), 'b': (3, 4)}, n_boot=50, seed=0)
    d2 = E.within_half_draws({'a': (2, 3), 'b': (3, 4)}, n_boot=50, seed=0)
    for k in d1:
        for x, y in zip(d1[k], d2[k]):
            assert np.array_equal(x, y)
    assert d1['a'][0].shape == (50, 2) and d1['a'][1].shape == (50, 3)
    assert d1['a'][0].max() <= 1 and d1['a'][1].max() <= 2
    # one generator in order: the fit half's draws first
    rng = np.random.default_rng(0)
    assert np.array_equal(d1['a'][0], rng.integers(0, 2, size=(50, 2)))
    assert np.array_equal(d1['a'][1], rng.integers(0, 3, size=(50, 3)))


def test_weights_keep_each_half_and_end_unresampled():
    draws = np.array([[0, 0], [1, 0]])
    W = E.weights_of(draws, [2, 4], 5)
    assert W.shape == (3, 5)
    assert np.allclose(W.sum(axis=1), 1.0)
    assert np.allclose(W[0], [0, 0, 1, 0, 0]) and np.allclose(W[1], [0, 0, 0.5, 0, 0.5])
    assert np.allclose(W[-1], [0, 0, 0.5, 0, 0.5])
    # E143's draws over all five flies, split by position: positions 1 and 3 of each draw
    d143 = np.array([[4, 0, 2, 0, 1], [3, 3, 3, 3, 3]])
    V = E.weights_of_e143(d143, [1, 3], 5)
    assert np.allclose(V[0], [1, 0, 0, 0, 0]) and np.allclose(V[1], [0, 0, 0, 1, 0])
    assert np.allclose(V[-1], [0, 0.5, 0, 0.5, 0])


def test_weighted_means_are_nan_aware():
    X = np.array([[1.0, np.nan], [3.0, 4.0]])
    m = E.weighted_means(X, np.array([[0.5, 0.5], [1.0, 0.0]]))
    assert np.allclose(m[0], [2.0, 4.0])
    assert m[1, 0] == 1.0 and np.isnan(m[1, 1])


# ---------------------------------------------------------------------------
# the errors

def test_part_and_strength_errors_are_kcq_population_fits():
    rng = np.random.default_rng(3)
    model = {q: rng.normal(1, 0.3, size=(4, 6)) for q in E.STRENGTH_PARTS}
    model['strength/mean'][1, 2] = np.nan
    means = {q: rng.normal(1, 0.3, size=(2, 6)) for q in E.STRENGTH_PARTS}
    units = {'strength/rate': 0.3, 'strength/mean': 0.25}
    mine = E.strength_errors(model, means, units)
    for k in range(2):
        ref = PF.score_rows({q: model[q] for q in E.STRENGTH_PARTS}, {q: means[q][k] for q in E.STRENGTH_PARTS},
                            units)
        assert np.allclose(mine[k], ref['view_strength'].to_numpy(), atol=1e-12)


def test_megamat_of_is_the_mean_over_wirings_of_each_rms():
    e = {'pn_dendrite': np.array([[1.0, 2.0]]), 'pn_bouton': np.array([[1.0, 2.0]]),
         'kc_claw': np.array([[1.0, 2.0]]), 'kc_soma': np.array([0.0])}
    got = E.megamat_of(e)
    want = np.mean([np.sqrt((1 + 1 + 1 + 0) / 4), np.sqrt((4 + 4 + 4 + 0) / 4)])
    assert np.isclose(got[0], want)


def test_perfect_falls_planted():
    e = {st: np.array([[1.0, 1.0, 1.0, 1.0]]) for st in E.STAGES}
    perfect = {st: np.array([0.5]) for st in E.STAGES}
    f = E.perfect_falls(e, perfect, E.stage_sets())
    assert np.isclose(f.loc[0, 'pn_bouton'], 1.0 - np.sqrt((3 + 0.25) / 4))
    assert np.isclose(f.loc[0, 'pn_bouton+kc_claw'], 1.0 - np.sqrt((2 + 0.5) / 4))
    assert np.isclose(f.loc[0, E.set_label(E.STAGES)], 0.5)
    # a perfect view worse than the model's error is a negative fall
    worse = {st: np.array([2.0]) for st in E.STAGES}
    assert E.perfect_falls(e, worse, [('kc_soma',)]).loc[0, 'kc_soma'] < 0


def _brute_entry(model, ref, perfect, units, j):
    """One stage's strength error per wiring with entry j of both parts at the perfect value, by kcq's scorer."""
    M = {q: model[q].copy() for q in model}
    for q in M:
        M[q][:, j] = perfect[q][0, j]
    return PF.score_rows(M, {q: ref[q][0] for q in M}, units)['view_strength'].to_numpy()


def test_entry_errors_and_falls_against_brute_force():
    rng = np.random.default_rng(7)
    W, O = 4, 5
    model = {q: rng.normal(1, 0.4, size=(W, O)) for q in E.STRENGTH_PARTS}
    model['strength/rate'][2, 3] = np.nan
    ref = {q: rng.normal(1, 0.2, size=(1, O)) for q in E.STRENGTH_PARTS}
    perfect = {q: rng.normal(1, 0.2, size=(1, O)) for q in E.STRENGTH_PARTS}
    units = {'strength/rate': 0.2, 'strength/mean': 0.3}
    ee = E.entry_stage_errors(model, ref, perfect, units)
    assert ee.shape == (1, W, O)
    for j in range(O):
        assert np.allclose(ee[0, :, j], _brute_entry(model, ref, perfect, units, j), atol=1e-12)
    stage_err = {st: rng.uniform(0.8, 1.2, size=(1, W)) for st in E.STAGES}
    stage_err['kc_claw'] = E.strength_errors(model, ref, units)
    fe = E.entry_falls(stage_err, 'kc_claw', ee)
    for j in range(O):
        alt = dict(stage_err, kc_claw=ee[:, :, j])
        assert np.isclose(fe[0, j], E.megamat_of(stage_err)[0] - E.megamat_of(alt)[0])


def test_perfect_errors_row_by_row():
    pm = {q: np.array([[1.0, 2.0], [0.0, 0.0]]) for q in E.STRENGTH_PARTS}
    rm = {q: np.array([[1.0, 1.0], [0.0, 1.0]]) for q in E.STRENGTH_PARTS}
    got = E._perfect_errors(pm, rm, {q: 0.5 for q in E.STRENGTH_PARTS})
    assert np.allclose(got, [np.sqrt(0.5) / 0.5, np.sqrt(0.5) / 0.5])


def test_setting_errors_on_a_planted_side():
    """The record direction's unresampled row: the model against the held-out half's mean, the perfect view the fit
    half's mean against it."""
    rng = np.random.default_rng(11)
    odors = ['o1', 'o2', 'o3']
    sides, rows = {}, []
    for st in E.STAGES:
        X = {q: rng.normal(1, 0.3, size=(4, 3)) for q in E.STRENGTH_PARTS}
        sides[st] = E.Side(flies=list('abcd'), odors=odors, parts=X, units={q: 0.3 for q in E.STRENGTH_PARTS},
                           halves={'fit': np.array([0, 1]), 'held': np.array([2, 3])})
        for h in E.HALVES:
            for w in E.T_WIRINGS:
                for q in E.STRENGTH_PARTS:
                    for o in odors:
                        rows.append(dict(setting='fitted', pulse='half', half=h, wiring=w, stage=st, part=q, odor=o,
                                         value=float(rng.normal(1, 0.3))))
    parts = pd.DataFrame(rows)
    W = {st: {'fit': E.weights_of(np.zeros((3, 2), int), [0, 1], 4),
              'held': E.weights_of(np.zeros((3, 2), int), [2, 3], 4)} for st in E.STAGES}
    Err, P, A = E.setting_errors(parts, sides, 'fitted', 'half', 'record', W)
    st = 'kc_claw'
    held = {q: sides[st].parts[q][2:].mean(axis=0) for q in E.STRENGTH_PARTS}
    fit = {q: sides[st].parts[q][:2].mean(axis=0) for q in E.STRENGTH_PARTS}
    M = E.model_arrays(parts, 'fitted', 'half', 'held', sides[st], st)
    want = PF.score_rows(M, held, sides[st].units)['view_strength'].to_numpy()
    assert np.allclose(Err[st][-1], want)
    wantp = PF.score_rows({q: fit[q][None, :] for q in E.STRENGTH_PARTS}, held, sides[st].units)['view_strength']
    assert np.isclose(P[st][-1], float(wantp.iloc[0]))
    # the 'reference' draws keep the perfect view at the measured fit half on every row
    Err2, P2, A2 = E.setting_errors(parts, sides, 'fitted', 'half', 'record', W, fixed_pred=True)
    for q in E.STRENGTH_PARTS:
        assert np.allclose(A2[st]['perfect'][q], fit[q][None, :])
        assert np.allclose(A[st]['perfect'][q][0], sides[st].parts[q][0])     # resampled: the first fit fly twice
    assert np.allclose(Err2[st], Err[st]) and np.isclose(P2[st][-1], P[st][-1])


# ---------------------------------------------------------------------------
# shares, room, features, lines

def test_share_interval_and_passes():
    f = np.array([0.1, 0.05, 0.07, 0.0, 0.2])     # the last is the unresampled split
    assert E.share_beyond(f, 0.063) == 0.5
    assert not E.passes(0.5) and E.passes(0.501)
    lo, hi = E.interval(np.array([0.0, 1.0, 2.0, 99.0]), (0.0, 1.0))
    assert (lo, hi) == (0.0, 2.0)
    assert E.room(1.072, 0.919, 0.038) == pytest.approx((1.072 - 0.919) / 0.038)


def test_input_features_planted():
    inp = pd.DataFrame({'x': [1.0, 3.0, -1.0], 'y': [2.0, 2.0, 0.0]}, index=['G1', 'G2', 'G3'])
    share = pd.Series({'G1': 0.5, 'G2': 0.25, 'G9': 0.25})
    f = E.input_features(inp, share)
    assert f.loc['x', 'summed'] == 3.0 and f.loc['x', 'largest'] == 3.0
    assert f.loc['x', 'effective_number'] == pytest.approx(16 / 10)
    assert f.loc['y', 'effective_number'] == pytest.approx(2.0)
    assert f.loc['x', 'claw_weighted'] == pytest.approx(0.5 * 1 + 0.25 * 3)
    assert list(f.columns) == list(E.FEATURES)


def test_random_weights_are_positive_and_seeded():
    w1 = E.random_weights(['a', 'b', 'c'], n=10, seed=5)
    w2 = E.random_weights(['a', 'b', 'c'], n=10, seed=5)
    assert (w1.to_numpy() > 0).all() and w1.equals(w2)
    inp = pd.DataFrame({'o': [1.0, np.nan, 2.0]}, index=['a', 'b', 'c'])
    r = E.weighted_inputs(inp, w1)
    assert np.allclose(r.loc['o'].to_numpy(), w1['a'].to_numpy() + 2 * w1['c'].to_numpy())


def test_lines_recover_a_planted_line_and_agree():
    fit_odors, read_odors = ['a', 'b', 'c', 'd'], ['e', 'f']
    Ff = pd.DataFrame({'f1': [1.0, 2.0, 3.0, 4.0], 'f2': [0.0, 1.0, 0.0, 1.0]}, index=fit_odors)
    Fr = pd.DataFrame({'f1': [5.0, 6.0], 'f2': [2.0, 3.0]}, index=read_odors)
    target = {'strength/rate': pd.Series([1.5, 2.0, 2.5, 3.0], index=fit_odors),
              'strength/mean': pd.Series([0.5, 1.0, 1.5, 2.0], index=fit_odors)}
    many = E.line_views_many(Ff, Fr, target, fit_odors, read_odors)
    one = E.line_view(Ff['f1'], target, Fr['f1'], read_odors)
    pred = np.array([1.0 + 0.5 * 5, 1.0 + 0.5 * 6])
    assert np.allclose(one['strength/rate'].to_numpy(), pred / pred.mean())
    assert np.allclose(many['strength/rate'][0], one['strength/rate'].to_numpy())
    assert np.allclose(many['strength/mean'][1], E.line_view(Ff['f2'], target, Fr['f2'],
                                                             read_odors)['strength/mean'].to_numpy())
    # a line whose mean over the read odors is not positive is undefined
    neg = {'strength/rate': pd.Series([3.0, 2.0, 1.0, 0.0], index=fit_odors)}
    m = E.line_views_many(Ff[['f1']], Fr[['f1']], neg, fit_odors, read_odors)
    assert np.isnan(m['strength/rate']).all()


def test_feature_nearer_needs_both_halves():
    rnd = {'first': np.linspace(0.5, 1.5, 101), 'second': np.linspace(0.5, 1.5, 101)}
    r = E.feature_nearer({'first': 0.50, 'second': 0.52}, {'first': 1.0, 'second': 1.0}, rnd, 0.038)
    assert r['nearer'] and not r['near_tie']
    r = E.feature_nearer({'first': 0.50, 'second': 0.90}, {'first': 1.0, 'second': 1.0}, rnd, 0.038)
    assert not r['nearer'] and r['near_tie']
    assert r['halves']['second']['below_fitted'] and not r['halves']['second']['below_random']


# ---------------------------------------------------------------------------
# the near-tie and the letters

def _part_a(shares):
    rows = []
    for (s, p, lab, d), sh in shares.items():
        for draws in E.DRAWS:
            rows.append(dict(draws=draws, setting=s, pulse=p, direction=d, set=lab, size=lab.count('+') + 1,
                             megamat=1.0, megamat_perfect=0.9, fall=0.1, share=sh, lo=0.0, hi=0.2,
                             passes=sh > 0.5, beyond_on_split=True))
    return pd.DataFrame(rows)


def test_set_records_name_a_near_tie():
    a = _part_a({('fitted', 'flies', 'pn_bouton', 'record'): 0.6, ('fitted', 'flies', 'pn_bouton', 'exchanged'): 0.2,
                 ('fitted', 'flies', 'kc_claw', 'record'): 0.7, ('fitted', 'flies', 'kc_claw', 'exchanged'): 0.8})
    rec = E.set_records(a, 'fitted', 'flies')
    assert rec['pn_bouton']['near_tie'] and not rec['pn_bouton']['passes']
    assert rec['kc_claw']['passes'] and not rec['kc_claw']['near_tie']


def _rec(passing=()):
    return {E.set_label(s): dict(passes=E.set_label(s) in passing) for s in E.stage_sets()}


def test_outcome_letters_planted():
    z = E.outcome_letters(False, {}, {}, {}, {})
    assert z['z'] and z['given'] == ['z'] and z['a'] is None
    out = E.outcome_letters(True, _rec(), _rec(('pn_bouton',)), {'validation2/k': 5.5},
                            {'validation2/k': {'summed': dict(nearer=False)}})
    assert out['a'] and out['b'] and out['c'] and out['d'] and not out['e']
    out = E.outcome_letters(True, _rec(('kc_soma', 'pn_bouton+kc_claw')), _rec(), {'validation2/k': 4.0},
                            {'validation2/k': {'claw_weighted': dict(nearer=True)}})
    assert not out['a'] and not out['b'] and not out['c'] and not out['d'] and out['e']
    assert out['given'] == ['e']
    # (b) reads pairs only: a set of three passing leaves (b)
    out = E.outcome_letters(True, _rec(('pn_dendrite+pn_bouton+kc_claw',)), _rec(), {}, {})
    assert out['a'] and out['b'] and not out['d']


# ---------------------------------------------------------------------------
# step 0's helpers on planted tables

def test_quoted_rows_read_the_t_means():
    rows = []
    for s in E.SETTINGS:
        for p in E.PULSES:
            q = E.QUOTED[f'{s}@{p}']
            for w in E.T_WIRINGS + ('real',):
                rows.append(dict(name=E.NAMES[(s, p)], half='held', views='measure', wiring=w,
                                 **{k: q[k] + (0.0004 if w == 'P3' else -0.0004 if w == 'P4' else 0.0) for k in q}))
    t = E.quoted_rows(pd.DataFrame(rows))
    assert len(t) == 30 and t.ok.all() and (t.n_wirings == 4).all()
    rows[0]['pn_dendrite'] += 0.01                     # family@half on P3
    t = E.quoted_rows(pd.DataFrame(rows))
    assert not t.ok.all() and int((~t.ok).sum()) == 1


def test_flies_row_is_the_fit_half_against_the_held_half():
    sides = {}
    for st in E.STAGES:
        X = {q: np.array([[1.0, 2.0], [1.0, 2.0], [2.0, 2.0], [2.0, 2.0]]) for q in E.STRENGTH_PARTS}
        sides[st] = E.Side(flies=list('abcd'), odors=['x', 'y'], parts=X, units={q: 0.5 for q in E.STRENGTH_PARTS},
                           halves={'fit': np.array([0, 1]), 'held': np.array([2, 3])})
    r = E.flies_row(sides)
    want = np.sqrt(0.5) / 0.5
    assert all(np.isclose(r[st], want) for st in E.STAGES) and np.isclose(r['stage'], want)


# ---------------------------------------------------------------------------
# the lock

def test_open_points_and_constants_are_consistent():
    ids = [p['id'] for p in E.OPEN_POINTS]
    assert len(ids) == len(set(ids))
    for p in E.OPEN_POINTS:
        assert set(p) == {'id', 'point', 'chosen', 'why'}
    assert set(E.QUOTED) == {'flies'} | {f'{s}@{p}' for s in E.SETTINGS for p in E.PULSES}
    assert E.BAR == 0.063 and E.QUARTER == pytest.approx(0.01575)
    assert set(E.PANEL_SPREADS) == set(E.PANEL_KEYS)
    assert set(E.OUTCOMES) == {'z', 'a', 'b', 'c', 'd', 'e'}


def test_committed_lock_is_the_codes():
    if not E.LOCK_COPY.exists():
        pytest.skip('no committed lock')
    lock = json.loads(E.LOCK_COPY.read_text())
    assert lock['sha256'] == E._lock_sha(lock)
    E.check_lock_constants(lock)
    assert lock['bar'] == 0.063
