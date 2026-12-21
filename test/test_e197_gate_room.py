"""Tests of experiments/E197_gate_room.py (E197, what megamat's gate can still tell at its bar, and where room is left),
on planted values, with no saved run read: the 15 sets, the resamples within each half and E143's split by position,
the weighted means and the errors against kcq.population_fit's own scorer, megamat's stage error, the stage-perfect
and entry-perfect falls against a brute-force recomputation, the shares, the room, the input's features, the lines,
"a feature is nearer", the near-tie and the letters; step 0's helpers on planted tables; and, where the shared
directory is on hand, the committed lock against the code's constants. Amendment a1 (the planner's rulings): the
two-sided letters, (d) on both like-for-like rooms, the draws of record, the amended lock kept byte for byte with its
sha256, the score as locked kept, part A's columns as at a52e889, the lean rows, and the score and write-up on planted
tables."""
import hashlib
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


# ---------------------------------------------------------------------------
# amendment a1: the letters as ruled

def _rec2(record=(), exchanged=()):
    """Per set label the fields `outcome_letters` reads under a1: the sets passing in the record direction and in the
    exchanged one."""
    out = {}
    for s in E.stage_sets():
        k = E.set_label(s)
        r, x = k in record, k in exchanged
        out[k] = dict(passes=r and x, near_tie=r != x, no_pass=not r and not x)
    return out


_ROOMS_OK = {'validation2/k': (6.0, 6.0)}


def test_a1_single_stage_on_one_half_makes_a_false_and_names_it():
    for rec, exc in ((('pn_bouton',), ()), ((), ('pn_bouton',))):
        out = E.outcome_letters(True, _rec2(rec, exc), _rec2(), {}, {}, a1=True, rooms_like_for_like=_ROOMS_OK)
        assert not out['a'] and out['near_ties']['a'] == ['pn_bouton']
        # by the lock's reading a near-tie does not pass, so (a) stood
        assert E.outcome_letters(True, _rec2(rec, exc), _rec2(), {}, {})['a']
    out = E.outcome_letters(True, _rec2(), _rec2(), {}, {}, a1=True, rooms_like_for_like=_ROOMS_OK)
    assert out['a'] and out['b'] and out['near_ties']['a'] == [] and out['near_ties']['b'] == []


def test_a1_pair_on_one_half_makes_b_false_and_names_it():
    pair = 'pn_dendrite+pn_bouton'
    out = E.outcome_letters(True, _rec2((), (pair,)), _rec2(), {}, {}, a1=True, rooms_like_for_like=_ROOMS_OK)
    assert out['a'] and not out['b'] and out['near_ties']['b'] == [pair]
    # a set of three on one half reads into no letter
    three = 'pn_dendrite+pn_bouton+kc_claw'
    out = E.outcome_letters(True, _rec2((three,), ()), _rec2(), {}, {}, a1=True, rooms_like_for_like=_ROOMS_OK)
    assert out['a'] and out['b'] and out['near_ties']['b'] == []


def test_a1_c_needs_both_halves():
    out = E.outcome_letters(True, _rec2(), _rec2(('pn_bouton',), ('pn_dendrite',)), {}, {}, a1=True,
                            rooms_like_for_like=_ROOMS_OK)
    assert not out['c'] and out['near_ties']['c'] == ['pn_dendrite', 'pn_bouton']
    out = E.outcome_letters(True, _rec2(), _rec2(('pn_bouton',), ('pn_bouton',)), {}, {}, a1=True,
                            rooms_like_for_like=_ROOMS_OK)
    assert out['c'] and out['near_ties']['c'] == []


@pytest.mark.parametrize('rooms, given, tie', [((8.5, 4.4), False, True), ((4.4, 8.5), False, True),
                                               ((6.0, 6.0), True, False), ((4.0, 4.0), False, False),
                                               ((5.0, 6.0), False, True), ((np.nan, 6.0), False, True)])
def test_a1_d_reads_both_like_for_like_rooms(rooms, given, tie):
    out = E.outcome_letters(True, _rec2(), _rec2(), {'validation2/k': 99.0}, {}, a1=True,
                            rooms_like_for_like={'validation2/k': rooms})
    assert out['d'] is given
    assert bool(out['near_ties']['d']) is tie
    if tie:
        assert [x['against'] for x in out['near_ties']['d']] == ['second', 'first']
    # the locked room alone is not read under a1, and alone without it
    assert E.outcome_letters(True, _rec2(), _rec2(), {'validation2/k': 99.0}, {})['d']


def test_unamended_lock_returns_the_letters_as_now_amended_as_ruled():
    """E197's own case: the dendrites with the boutons pass exchanged only at 0.5 s; at the flies' pulses the boutons
    pass against the held-out half only and the dendrites exchanged only; the rooms 8.5 and 4.4, 4.0 as locked."""
    half = _rec2(('pn_dendrite+pn_bouton+kc_claw',), ('pn_dendrite+pn_bouton', 'pn_dendrite+pn_bouton+kc_claw'))
    flies = _rec2(('pn_bouton', 'pn_dendrite+pn_bouton'), ('pn_dendrite', 'pn_dendrite+pn_bouton'))
    nearer = {'validation2/k': {f: dict(nearer=False, near_tie=False) for f in E.FEATURES}}
    now = E.outcome_letters(True, half, flies, {'validation2/k': 4.0}, nearer)
    assert now == dict(z=False, a=True, b=True, c=False, d=False, e=False, given=['a', 'b'])
    ruled = E.outcome_letters(True, half, flies, {'validation2/k': 4.0}, nearer, a1=True,
                              rooms_like_for_like={'validation2/k': (8.506, 4.384)})
    assert ruled['given'] == ['a']
    assert ruled['near_ties']['b'] == ['pn_dendrite+pn_bouton']
    assert ruled['near_ties']['c'] == ['pn_dendrite', 'pn_bouton']
    assert [x['room'] for x in ruled['near_ties']['d']] == [8.506, 4.384]
    assert ruled['near_ties']['a'] == [] and ruled['near_ties']['e'] == []


def test_set_records_on_the_draws_of_record_with_no_pass_and_beside():
    rows = []
    shares = {('within', 'record'): 0.3, ('within', 'exchanged'): 0.4, ('reference', 'record'): 0.7,
              ('reference', 'exchanged'): 0.2, ('e143', 'record'): 0.9, ('e143', 'exchanged'): 0.95}
    for (dr, d), sh in shares.items():
        rows.append(dict(draws=dr, setting='fitted', pulse='half', direction=d, set='pn_bouton', size=1,
                         megamat=1.0, megamat_perfect=0.95, fall=0.05, share=sh, lo=0.0, hi=0.1, passes=sh > 0.5,
                         beyond_on_split=False, median=0.04, sd=0.01))
    a = pd.DataFrame(rows)
    locked = E.set_records(a, 'fitted', 'half')['pn_bouton']
    assert locked['no_pass'] and not locked['near_tie'] and locked['record']['share'] == 0.3
    assert set(locked['beside']) == {'reference', 'e143'}
    ruled = E.set_records(a, 'fitted', 'half', 'reference')['pn_bouton']
    assert ruled['near_tie'] and not ruled['no_pass'] and not ruled['passes']
    assert ruled['record']['share'] == 0.7 and ruled['exchanged']['share'] == 0.2
    assert ruled['beside'] == {'within': {'record': 0.3, 'exchanged': 0.4}, 'e143': {'record': 0.9, 'exchanged': 0.95}}
    assert ruled['record']['median'] == 0.04 and ruled['draws'] == 'reference'


# ---------------------------------------------------------------------------
# amendment a1: the draws of record

def test_reference_draws_keep_the_perfect_view_at_the_unresampled_half():
    rng = np.random.default_rng(5)
    sides = {}
    for st, (nf, nh) in zip(E.STAGES, ((2, 3), (3, 3), (2, 2), (2, 2))):
        n = nf + nh
        X = {q: rng.normal(1, 0.3, size=(n, 4)) for q in E.STRENGTH_PARTS}
        sides[st] = E.Side(flies=[f'f{i}' for i in range(n)], odors=list('wxyz'), parts=X,
                           units={q: 0.3 for q in E.STRENGTH_PARTS},
                           halves={'fit': np.arange(nf), 'held': np.arange(nf, n)})
    W = E.megamat_draws(sides, 'reference')
    assert W is E.megamat_draws(sides, 'reference')
    for st, sd in sides.items():
        for d, (pred, ref) in E.DIRECTION_HALVES.items():
            rm, pm = E.direction_means(sd, W[st], d, fixed_pred=True)
            for q in E.STRENGTH_PARTS:
                measured = sd.parts[q][sd.halves[pred]].mean(axis=0)
                assert pm[q].shape == (E.N_BOOT + 1, 4)
                assert np.allclose(pm[q], measured[None, :])
                assert np.allclose(rm[q][-1], sd.parts[q][sd.halves[ref]].mean(axis=0))
                assert len(np.unique(np.round(rm[q][:-1], 12), axis=0)) > 1
            # the lock's draws redraw the perfect view too
            _, pw = E.direction_means(sd, W[st], d, fixed_pred=False)
            assert len(np.unique(np.round(pw[E.STRENGTH_PARTS[0]][:-1], 12), axis=0)) > 1


def test_draws_of_record_and_roles():
    assert E.draws_of_record({}) == 'within'
    assert E.draws_of_record({'amendment_a1': {}}) == 'reference'
    assert E.draw_roles({}) == {'within': 'of record', 'reference': 'beside', 'e143': 'beside'}
    assert E.draw_roles({'amendment_a1': {}}) == {'within': 'as locked', 'reference': 'of record', 'e143': 'beside'}


# ---------------------------------------------------------------------------
# amendment a1: the lock

def _lock_before_a1() -> str:
    """The committed lock's text before amendment a1 (its amendments left out; the same bytes as at e54e137)."""
    lock = json.loads(E.LOCK_COPY.read_text())
    return json.dumps({k: v for k, v in lock.items() if not k.startswith(E.AMENDMENT_PREFIX)}, indent=1) + '\n'


def _planted_note(tmp_path):
    p = tmp_path / 'rulings.md'
    p.write_text('# rulings\n\n' + '\n\n'.join(f'### {k}\n\n{v}\n\n- why' for k, v in E.A1_RULINGS.items()) + '\n')
    return p, E._sha256_file(p)


def test_amended_lock_keeps_every_earlier_entry_and_its_sha256(monkeypatch, tmp_path):
    if not E.LOCK_COPY.exists():
        pytest.skip('no committed lock')
    from experiments import E190_glomerulus_apl_site_fits as M
    old_text = _lock_before_a1()
    copy = tmp_path / 'E197_lock.json'
    copy.write_text(old_text)
    E.lock_path().write_text(old_text)
    monkeypatch.setattr(E, 'LOCK_COPY', copy)
    monkeypatch.setattr(E, '_commits', lambda: {})
    monkeypatch.setattr(M, '_commits', lambda: {'queue_commit': 'x', 'queue_dirty': False})
    old = json.loads(old_text)
    assert old['sha256'] == E._lock_sha(old) and not E.has_a1(old)
    note, sha = _planted_note(tmp_path)
    rec = E.write_amendment(E.a1_amendment(note, sha))
    text = copy.read_text()
    assert E.lock_path().read_bytes() == copy.read_bytes()
    assert text.startswith(old_text.rstrip()[:-1].rstrip()) and M.amended_from(text, old_text)
    new = json.loads(text)
    assert list(new)[:len(old)] == list(old) and list(new)[len(old):] == ['amendment_a1']
    assert all(json.dumps(new[k]) == json.dumps(old[k]) for k in old)
    assert new['sha256'] == old['sha256'] == E._lock_sha(new) == rec['sha256']
    am = new['amendment_a1']
    assert am['id'] == 'a1' and am['draws_of_record'] == 'reference' and am['rulings'] == E.A1_RULINGS
    assert am['letters_as_locked'] == ['a', 'b'] and am['provenance'] == E.A1_PROVENANCE
    assert am['note'] == dict(path=E.A1_NOTE, sha256=sha)
    assert am['classes_as_locked']['sha256'] == E.CLASSES_AS_LOCKED_SHA256
    assert am['writing']['previous_lock_sha256'] == hashlib.sha256(old_text.encode()).hexdigest()
    lock = E.require_lock(copy, E.lock_path(), committed=False)
    assert E.has_a1(lock) and E.draws_of_record(lock) == 'reference'
    # a second a1 is refused, and an earlier entry changed is not the lock
    with pytest.raises(RuntimeError):
        E.write_amendment(E.a1_amendment(note, sha))
    bad = dict(new, bar=0.07)
    assert E._lock_sha(bad) != new['sha256']


def test_a1_amendment_checks_the_saved_rulings(tmp_path):
    note, sha = _planted_note(tmp_path)
    with pytest.raises(RuntimeError, match='sha256'):
        E.a1_amendment(note, '0' * 64)
    other = tmp_path / 'other.md'
    other.write_text(note.read_text().replace('nothing else', 'nothing more'))
    with pytest.raises(RuntimeError, match='verbatim'):
        E.a1_amendment(other, E._sha256_file(other))
    with pytest.raises(RuntimeError):
        E.a1_amendment(tmp_path / 'missing.md', sha)


def test_require_lock_refuses_an_a1_that_is_not_the_codes(monkeypatch, tmp_path):
    if not E.LOCK_COPY.exists():
        pytest.skip('no committed lock')
    old = json.loads(_lock_before_a1())
    old['amendment_a1'] = dict(id='a1', draws_of_record='within', rulings=E.A1_RULINGS, letters_as_locked=['a', 'b'])
    copy = tmp_path / 'E197_lock.json'
    copy.write_text(json.dumps(old, indent=1) + '\n')
    E.lock_path().write_text(copy.read_text())
    with pytest.raises(ValueError, match='amendment a1'):
        E.require_lock(copy, E.lock_path(), committed=False)


# ---------------------------------------------------------------------------
# amendment a1: the score as locked, part A's columns, the lean rows

def test_keep_as_locked_copies_the_same_bytes_and_checks_them():
    d = E.out_dir()
    (d / 'classes.json').write_text('{"letters": "as locked"}\n')
    (d / 'writeup.json').write_text('{"w": 1}\n')
    sha = E._sha256_file(d / 'classes.json')
    with pytest.raises(RuntimeError, match='a52e889'):
        E.keep_as_locked('0' * 64)
    assert not (d / 'classes_as_locked.json').exists()
    assert E.keep_as_locked(sha) == sha
    assert (d / 'classes_as_locked.json').read_bytes() == (d / 'classes.json').read_bytes()
    assert (d / 'writeup_as_locked.json').read_bytes() == (d / 'writeup.json').read_bytes()
    # later runs: classes.json rewritten, the kept copy unchanged and checked
    (d / 'classes.json').write_text('{"letters": "as ruled"}\n')
    assert E.keep_as_locked(sha) == sha
    (d / 'classes_as_locked.json').write_text('{}\n')
    with pytest.raises(RuntimeError, match='sha256'):
        E.keep_as_locked(sha)


def _planted_part_a(n=6):
    rng = np.random.default_rng(2)
    return pd.DataFrame(dict(draws=['within'] * n, setting='fitted', pulse='half', direction='record',
                             set=[f's{i}' for i in range(n)], size=1, megamat=rng.uniform(0.8, 1.2, n),
                             megamat_perfect=rng.uniform(0.8, 1.2, n), fall=rng.normal(0, 0.1, n),
                             share=rng.uniform(0, 1, n), lo=rng.normal(0, 0.1, n), hi=[np.nan] + [0.2] * (n - 1),
                             passes=[True, False] * (n // 2), beyond_on_split=False))


def test_part_a_columns_as_locked_are_checked_as_text():
    a = _planted_part_a()
    old_text = a.to_csv(index=False)
    new = a.assign(median=0.1, sd=0.02)
    assert E.same_columns_as_locked(new, old_text)
    changed = new.copy()
    changed.loc[2, 'fall'] = np.nextafter(changed.loc[2, 'fall'], 1.0)
    assert not E.same_columns_as_locked(changed, old_text)
    assert not E.same_columns_as_locked(new.iloc[::-1].reset_index(drop=True), old_text)
    # a file already rewritten with the new columns: its locked columns read the same
    assert E.same_columns_as_locked(new, new.to_csv(index=False))
    assert not E.same_columns_as_locked(changed, new.to_csv(index=False))


def test_median_sd_and_lean_row_planted():
    m, s = E.median_sd(np.array([1.0, 3.0, 2.0, np.nan, 99.0]))
    assert m == 2.0 and s == pytest.approx(1.0)
    model = np.array([1.0, 1.2, 0.9, 1.1, 0.95])          # the last, the split
    perfect = np.array([0.9, 1.0, 1.0, 1.0, 0.85])
    r = E.lean_row(model, perfect)
    assert r['megamat'] == 0.95 and r['perfect'] == 0.85 and r['fall'] == pytest.approx(0.10)
    assert r['megamat_median'] == pytest.approx(1.05) and r['perfect_median'] == 1.0
    falls = model[:-1] - perfect[:-1]                      # 0.1, 0.2, -0.1, 0.1
    assert r['fall_median'] == pytest.approx(np.median(falls)) and r['fall_sd'] == pytest.approx(np.std(falls, ddof=1))
    assert r['share'] == pytest.approx(0.75) and r['n_distinct'] == 3


# ---------------------------------------------------------------------------
# amendment a1: the score and the write-up on planted tables

def _plant_tables(d, half_shares, flies_shares):
    """Part A for every setting, pulse, direction, draws and set (share 0 unless planted, the falls 0.01), part B with
    one entry per stage, part C's rooms (validation2's 8.506 and 4.384 like for like, 4.033 as locked), part D (no
    feature nearer), step 0's record and its quoted table, and part C's and D's other tables."""
    rows = []
    for dr in E.DRAWS:
        for s in E.SETTINGS:
            for p in E.PULSES:
                for dn in E.DIRECTIONS:
                    for st in E.stage_sets():
                        lab = E.set_label(st)
                        planted = (half_shares if p == E.HALF else flies_shares) if s == 'fitted' else {}
                        sh = planted.get((dr, dn, lab), 0.0)
                        rows.append(dict(draws=dr, setting=s, pulse=p, direction=dn, set=lab, size=len(st),
                                         megamat=1.0, megamat_perfect=0.99, fall=0.01, share=sh, lo=0.0, hi=0.02,
                                         passes=sh > 0.5, beyond_on_split=False, median=0.01, sd=0.001))
    pd.DataFrame(rows).to_csv(d / 'part_a.csv', index=False)
    brows = [dict(draws=dr, setting=s, pulse=p, direction=dn, stage=st, odor='aa', fall=0.02, share=0.1, lo=0.0,
                  hi=0.04, passes=False, listed=True)
             for dr in ('within', 'reference') for s in E.SETTINGS for p in E.PULSES for dn in E.DIRECTIONS
             for st in E.STAGES]
    pd.DataFrame(brows).to_csv(d / 'part_b.csv', index=False)
    rooms = [dict(key=k, spread=E.PANEL_SPREADS[k], fitted=1.072, fitted_Sb=1.014, family=1.107, half_to_half=0.919,
                  room=4.033 if k == 'validation2/k' else 10.0, room_Sb=2.5,
                  room_like_for_like=8.506 if k == 'validation2/k' else 11.0,
                  room_like_for_like_exchanged=4.384 if k == 'validation2/k' else 12.0, floor=0.3, orn=1.0,
                  orn_room=2.0) for k in E.PANEL_KEYS]
    pd.DataFrame(rooms).to_csv(d / 'part_c_rooms.csv', index=False)
    drows = [dict(key=k, feature=f, half=h, spread=0.038, n_odors=15, missing_input='', nearer_both=False,
                  near_tie=False, error=1.0, fitted=1.1, change=-0.1, random_q=0.9, below_fitted=True,
                  below_random=False, nearer=False, random_share_below=0.5)
             for k in E.D_PANELS for f in E.FEATURES for h in ('first', 'second')]
    pd.DataFrame(drows).to_csv(d / 'part_d.csv', index=False)
    (d / 'step0.json').write_text(json.dumps(dict(identity=True, quoted_max_abs_diff=1e-4, path_max_abs_diff=1e-16,
                                                  n_quoted=35, n_path=192, halves={})))
    q = [dict(row=r, value=k, saved=0.9) for r in ['flies'] + [f'{s}@{p}' for s in E.SETTINGS for p in E.PULSES]
         for k in (*E.STAGES, 'stage')]
    pd.DataFrame(q).to_csv(d / 'step0_quoted.csv', index=False)
    pd.DataFrame([dict(key=k, row=r, against=h, value=1.0) for k in E.PANEL_KEYS
                  for r, h in (('fitted', 'first'), ('fitted', 'second'), ('half_to_half', 'second'))]
                 ).to_csv(d / 'part_c.csv', index=False)
    pd.DataFrame([dict(feature='summed', part='strength/rate', intercept=0.0, slope=1.0, r=0.5, n_odors=16)]
                 ).to_csv(d / 'part_d_lines.csv', index=False)
    pd.DataFrame([dict(key='validation2/k', half='first', n=1000, q05=0.9)]).to_csv(d / 'part_d_random.csv',
                                                                                     index=False)


E197_HALF = {('reference', 'record', 'pn_dendrite+pn_bouton'): 0.352,
             ('reference', 'exchanged', 'pn_dendrite+pn_bouton'): 0.606,
             ('within', 'record', 'pn_dendrite+pn_bouton'): 0.238,
             ('within', 'exchanged', 'pn_dendrite+pn_bouton'): 0.357}
E197_FLIES = {('reference', 'record', 'pn_bouton'): 0.824, ('reference', 'exchanged', 'pn_bouton'): 0.256,
              ('reference', 'record', 'pn_dendrite'): 0.0, ('reference', 'exchanged', 'pn_dendrite'): 0.555,
              ('within', 'record', 'pn_bouton'): 0.602, ('within', 'exchanged', 'pn_bouton'): 0.194}


def _planted_a1_lock():
    return dict(sha256='3e79', amendment_a1=dict(id='a1', provenance=E.A1_PROVENANCE,
                                                 note=dict(path=E.A1_NOTE, sha256='c2d3')))


def test_part_score_and_writeup_under_a1_on_planted_tables(monkeypatch):
    d = E.out_dir()
    _plant_tables(d, E197_HALF, E197_FLIES)
    locked = dict(z=False, a=True, b=True, c=False, d=False, e=False, given=['a', 'b'])
    (d / 'classes.json').write_text(json.dumps(dict(letters=locked), indent=1) + '\n')
    (d / 'writeup.json').write_text('{}\n')
    monkeypatch.setattr(E, 'CLASSES_AS_LOCKED_SHA256', E._sha256_file(d / 'classes.json'))
    monkeypatch.setattr(E, 'require_lock', _planted_a1_lock)
    monkeypatch.setattr(E, '_commits', lambda: {'queue_commit': 'x'})
    monkeypatch.setattr(E.H, 'code_commits', lambda: {'queue_commit': 'x'})
    rec = E.part_score(log=lambda *a: None)
    assert rec['letters']['given'] == ['a']
    assert rec['letters_as_locked'] == locked
    nt = rec['letters']['near_ties']
    assert nt['b'] == ['pn_dendrite+pn_bouton'] and nt['c'] == ['pn_dendrite', 'pn_bouton']
    assert [x['room'] for x in nt['d']] == [8.506, 4.384]
    assert rec['draws_of_record'] == 'reference' and rec['amendment']['id'] == 'a1'
    assert rec['reading_of_letters'] == E.A1_READING_OF_LETTERS
    assert rec['sets']['fitted@half']['pn_dendrite+pn_bouton']['record']['share'] == 0.352
    assert (d / 'classes_as_locked.json').read_text() == json.dumps(dict(letters=locked), indent=1) + '\n'
    assert (d / 'writeup_as_locked.json').read_text() == '{}\n'
    w = E.part_writeup(log=lambda *a: None)
    assert w['letters_as_ruled']['given'] == ['a'] and w['letters_as_locked']['given'] == ['a', 'b']
    wa = pd.read_csv(d / 'writeup_part_a.csv')
    r = wa[(wa.setting == 'fitted') & (wa.pulse == E.HALF) & (wa.set == 'pn_dendrite+pn_bouton')].iloc[0]
    assert (r.share, r.share_exchanged, r.share_as_locked, r.share_as_locked_exchanged) == (0.352, 0.606, 0.238, 0.357)
    assert r['class'] == 'near-tie'
    assert set(wa['class']) <= {'yes', 'near-tie', 'no'} and 'share_e143_exchanged' in wa
    wc = pd.read_csv(d / 'writeup_part_c.csv').set_index('key')
    assert (wc.loc['validation2/k', 'room_second'], wc.loc['validation2/k', 'room_first'],
            wc.loc['validation2/k', 'room_as_locked']) == (8.506, 4.384, 4.033)
    # the kept score is checked on every later run, and a recomputed score as locked must be the kept one's
    E.part_score(log=lambda *a: None)
    (d / 'classes_as_locked.json').write_text(json.dumps(dict(letters=dict(locked, b=False, given=['a'])),
                                                         indent=1) + '\n')
    monkeypatch.setattr(E, 'CLASSES_AS_LOCKED_SHA256', E._sha256_file(d / 'classes_as_locked.json'))
    with pytest.raises(RuntimeError, match='as locked'):
        E.part_score(log=lambda *a: None)


def test_committed_amendment_is_the_codes():
    if not E.LOCK_COPY.exists():
        pytest.skip('no committed lock')
    lock = json.loads(E.LOCK_COPY.read_text())
    if not E.has_a1(lock):
        pytest.skip('amendment a1 is not committed')
    assert lock['sha256'] == E._lock_sha(lock) == '3e7937ae84a88f7a1446e9d73e3fdedb0c046710262462954d240745794207a3'
    am = lock['amendment_a1']
    assert am['rulings'] == E.A1_RULINGS and am['draws_of_record'] == 'reference'
    assert am['note'] == dict(path=E.A1_NOTE, sha256=E.A1_NOTE_SHA256)
    assert E._lock_sha({k: v for k, v in lock.items() if k != 'amendment_a1'}) == lock['sha256']
