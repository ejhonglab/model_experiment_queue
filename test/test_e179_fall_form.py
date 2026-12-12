"""Tests of experiments/E179_fall_form.py (E179, the form of the flies' fall over the pulse) on planted values: the
pairs fold by fold, the thirds, the thirds' falls over flies and over resampled flies, the form index and its classes,
"an arm has the flies' form", the letter, the planted forms and their sizes, the saturating curve, the noise, E173's
response-rate arithmetic and its draws, the decay, the lock's sha256 and checks, the rulings gate and the identities'
records. No shared data and no saved run is read."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E179_fall_form as M


# ---------------------------------------------------------------------------
# the pairs and the thirds

def test_fold_pairs_reads_the_other_repeats():
    # 3 repeats x 2 units x 2 odors
    early = np.array([[[3.0, 1.0], [5.0, 2.5]],
                      [[1.0, 4.0], [6.0, 0.0]],
                      [[2.5, 3.0], [7.0, np.nan]]])
    late = early * 0.5
    p = M.fold_pairs(early, late)
    assert list(p.columns) == ['fold', 'unit', 'odor', 'strength', 'early', 'late']
    f0 = p[p.fold == 0].set_index(['unit', 'odor'])
    # fold 0: repeat 0 above 2 at (0,0) 3.0, (1,0) 5.0, (1,1) 2.5; reads the means of repeats 1 and 2
    assert sorted(f0.index) == [(0, 0), (1, 0), (1, 1)]
    assert f0.loc[(0, 0), 'strength'] == 3.0 and f0.loc[(0, 0), 'early'] == pytest.approx(1.75)
    assert f0.loc[(1, 1), 'early'] == pytest.approx(0.0)       # NaN-aware mean of 0.0 and NaN
    assert np.allclose(p.late, 0.5 * p.early)
    # fold 2: (1, 1) is NaN on its strength repeat: out
    assert (1, 1) not in set(map(tuple, p[p.fold == 2][['unit', 'odor']].to_numpy()))
    # strictly above the criterion
    q = M.fold_pairs(np.full((3, 1, 1), 2.0), np.ones((3, 1, 1)))
    assert len(q) == 0
    with pytest.raises(ValueError):
        M.fold_pairs(early, late[:, :1])
    with pytest.raises(ValueError):
        M.fold_pairs(early[:1], late[:1])


def test_assign_thirds_ranks_within_folds():
    s = np.array([5.0, 1.0, 9.0, 3.0, 7.0, 2.0, 8.0, 4.0, 6.0, 10.0])
    p = pd.DataFrame(dict(fold=0, strength=s, early=s, late=s))
    th = M.assign_thirds(p)
    # n = 10: the bottom third takes the extra pair (ranks 0 to 3), then 3 and 3
    assert th.value_counts().sort_index().tolist() == [4, 3, 3]
    assert set(th[p.strength <= 4]) == {0} and set(th[p.strength >= 8]) == {2}
    # ties keep the pairs' order (stable)
    t = pd.DataFrame(dict(fold=0, strength=[3.0, 3.0, 3.0], early=1.0, late=1.0))
    assert M.assign_thirds(t).tolist() == [0, 1, 2]
    # a fold with fewer than 3 pairs gives no thirds; folds are ranked apart
    two = pd.DataFrame(dict(fold=[0, 0, 1, 1, 1], strength=[1.0, 2.0, 3.0, 1.0, 2.0], early=1.0, late=1.0))
    assert M.assign_thirds(two).tolist() == [-1, -1, 2, 0, 1]
    assert len(M.assign_thirds(two.iloc[:0])) == 0


def _fly(rng, n_units=40, n_odors=17, form=None, size=None, noise=0.0):
    """A planted fly: early truths lognormal, late truths planted, three repeats with noise."""
    x = rng.lognormal(1.5, 0.8, size=(n_units, n_odors))
    lt = M.plant(x, form, size) if form else x
    z = rng.standard_normal((2, 3, n_units, n_odors))
    return dict(early=x[None] + noise * z[0], late=lt[None] + noise * z[1])


@pytest.mark.parametrize('form,size,want', [('scaling', 0.6, 'eq'), ('compression', 8.0, 'lt'),
                                            ('subtraction', 2.0, 'gt')])
def test_the_index_names_the_planted_forms(form, size, want):
    rng = np.random.default_rng(1)
    fly = _fly(rng, form=form, size=size)
    p = M.fold_pairs(fly['early'], fly['late'])
    t = M.fly_thirds(p)
    falls = M.thirds_fall({'f': t})
    idx = M.form_index(falls)
    if want == 'eq':
        assert idx == pytest.approx(1.0) and falls[0] == pytest.approx(0.6)
    elif want == 'lt':
        assert idx < 0.9 and falls[2] < falls[1] < falls[0]
    else:
        assert idx > 1.1 and falls[0] < falls[1] < falls[2]
    # the noise-free reading of a model gives the same form
    nf = M.noise_free_index(fly['early'][0], fly['late'][0])
    assert (nf == pytest.approx(1.0)) if want == 'eq' else ((nf < 1) if want == 'lt' else (nf > 1))


def test_fly_thirds_and_thirds_fall_weight_flies_equally():
    a = pd.DataFrame(dict(early=[1.0, 2.0, 3.0, 4.0], late=[1.0, 1.0, 1.5, 2.0], n=[2, 1, 1, 1]))
    pa = pd.DataFrame(dict(fold=0, strength=[1, 2, 3, 4.0], early=[1.0, 2.0, 3.0, 4.0], late=[1.0, 1.0, 1.5, 2.0]))
    ta = M.fly_thirds(pa)
    # n = 4: thirds 0, 0, 1, 2 (ranks 0 and 1 to the bottom)
    assert ta.n.tolist() == [2, 1, 1] and ta.loc[0, 'early'] == 1.5 and ta.loc[0, 'late'] == 1.0
    tb = pd.DataFrame(dict(early=[10.0, 20.0, np.nan], late=[5.0, 10.0, np.nan], n=[3, 3, 0]),
                      index=pd.Index([0, 1, 2], name='third'))
    f = M.thirds_fall({'a': ta, 'b': tb})
    # bottom: (1.0 + 5.0) / 2 over (1.5 + 10.0) / 2; top: fly b has none, so fly a alone
    assert f[0] == pytest.approx(6.0 / 11.5) and f[2] == pytest.approx(2.0 / 4.0)
    assert M.form_index(f) == pytest.approx((2.0 / 4.0) / (6.0 / 11.5))
    # a resample may repeat a fly
    f2 = M.thirds_fall({'a': ta, 'b': tb}, ['b', 'b', 'a'])
    assert f2[0] == pytest.approx((5 + 5 + 1.0) / (10 + 10 + 1.5))
    assert np.isnan(M.thirds_fall({'b': tb})[2]) and np.isnan(M.stage_index({'b': tb}))
    # a bottom third's fall at 0 under a top third's above 0 is over every bound (the rulings' edit 1)
    assert M.form_index({0: 0.0, 2: 1.0}) == M.INDEX_OVER and np.isnan(M.form_index({}))
    del a


def test_resampled_index_matches_the_loop():
    rng = np.random.default_rng(3)
    per = {f: M.fly_thirds(M.fold_pairs(**{k: v for k, v in _fly(rng, form='compression', size=s, noise=1.0).items()}))
           for f, s in zip('abcde', (4.0, 6.0, 8.0, 10.0, 12.0))}
    flies = list(per)
    draws = np.random.default_rng(0).integers(0, 5, size=(200, 5))
    r = M.resampled_index(per, flies, draws)
    loop = np.array([M.stage_index(per, [flies[i] for i in d]) for d in draws])
    assert np.allclose(r['values'], loop) and r['n_dropped'] == 0 and r['n_draws'] == 200
    assert r['lo'] == pytest.approx(np.quantile(loop, 0.05)) and r['hi'] == pytest.approx(np.quantile(loop, 0.95))
    # one fly drawn every time: the interval is that fly's index
    one = M.resampled_index(per, flies, np.zeros((10, 5), dtype=int))
    assert one['lo'] == pytest.approx(one['hi']) == pytest.approx(M.stage_index(per, ['a']))
    # a fly without a top third: draws of it alone are dropped and counted
    per['x'] = pd.DataFrame(dict(early=[1.0, 2.0, np.nan], late=[1.0, 2.0, np.nan], n=[1, 1, 0]),
                            index=pd.Index([0, 1, 2], name='third'))
    r = M.resampled_index(per, ['a', 'x'], np.array([[0, 1], [1, 1], [1, 1]]))
    assert r['n_dropped'] == 2


# ---------------------------------------------------------------------------
# the classes and the letter

def test_form_class():
    c = M.form_class(0.9, 1.1, [1.0, 0.95])
    assert c['cls'] == 'scaling' and not c['overlap'] and c['written'] == 'a scaling'
    # within the scaling's bounds and under 1: a scaling, also a compression (OPEN_POINTS 'class_order')
    c = M.form_class(0.85, 0.95, [0.9, 0.92])
    assert c['cls'] == 'scaling' and c['holds'] == ['scaling', 'compression'] and c['overlap']
    assert c['written'] == 'a scaling, also a compression'
    assert M.form_class(0.5, 0.7, [0.6, 0.65])['cls'] == 'compression'
    assert M.form_class(1.3, 1.6, [1.4, 1.5])['cls'] == 'subtraction'
    assert M.form_class(0.7, 1.1, [0.8, 0.9])['cls'] == M.NOT_TOLD
    # the halves must agree
    assert M.form_class(0.5, 0.7, [0.6, 1.05])['cls'] == M.NOT_TOLD
    assert M.form_class(0.9, 1.1, [1.0, 1.3])['cls'] == M.NOT_TOLD
    # the bounds: 0.8 to 1.25 inclusive, 'under 1' and 'over 1' strict
    assert M.form_class(0.8, 1.25, [0.8, 1.25])['cls'] == 'scaling'
    assert M.form_class(0.5, 1.0, [0.7, 0.7])['cls'] == M.NOT_TOLD
    assert M.form_class(1.0, 1.5, [1.2, 1.3])['cls'] == M.NOT_TOLD
    assert M.form_class(np.nan, 0.9, [0.8, 0.8])['cls'] == M.NOT_TOLD
    assert M.form_class(0.5, 0.7, [])['cls'] == M.NOT_TOLD


def test_has_flies_form():
    idx = dict(zip(M.WIRINGS, [0.7, 0.75, 0.8, 0.9, 1.2, 0.72, np.nan, 0.76]))
    h = M.has_flies_form(idx, 0.7, 0.8, fly_range=(0.72, 0.9))
    assert h['inside'] == 5 and h['not_read'] == ['M2'] and not h['has'] and h['near_tie']
    assert h['inside_range'] == 5
    h = M.has_flies_form(idx, 0.7, 0.9)
    assert h['inside'] == 6 and h['has'] and h['near_tie']
    t = {w: 0.75 for w in M.T_WIRINGS}
    h = M.has_flies_form(t, 0.7, 0.8, M.MIN_WIRINGS_T)
    assert h['has'] and h['inside'] == 4 and not h['near_tie']


def _cls(c, holds=None):
    return dict(cls=c, holds=[c] if holds is None and c != M.NOT_TOLD else (holds or []))


def test_outcome():
    both = {s: True for s in M.STAGES}
    cl = {s: _cls('compression') for s in M.STAGES}
    o = M.outcome(True, cl, both)
    assert o['letter'] == 'b' and o['beside'] == [] and o['f_stages'] == [] and not o['letter_is_description']
    assert M.outcome(False, cl, both)['letter'] == 'z'
    # no letter while the planted check with no curve is unread
    assert M.outcome(True, cl, None)['letter'] is None
    assert M.outcome(True, {'pn_bouton': _cls('scaling')}, both)['letter'] is None
    # (e): both told apart, classes differ, (f) at neither
    o = M.outcome(True, {'pn_bouton': _cls('scaling'), 'kc_claw': _cls('subtraction')}, both)
    assert o['letter'] == 'a' and o['beside'] == ['e'] and not o['e_near_tie'] and o['e_not_given'] == []
    # (f) at the claws alone: the letter stands, no (e), the claws' class a description
    o = M.outcome(True, {'pn_bouton': _cls('scaling'), 'kc_claw': _cls('subtraction')},
                  {'pn_bouton': True, 'kc_claw': False})
    assert o['letter'] == 'a' and o['beside'] == ['f'] and o['f_stages'] == ['kc_claw']
    assert o['descriptions'] == ['kc_claw'] and not o['letter_is_description'] and o['e_not_given'] == ['kc_claw']
    # (f) at the boutons: the letter is a description
    o = M.outcome(True, cl, {'pn_bouton': False, 'kc_claw': True})
    assert o['letter'] == 'b' and o['letter_is_description'] and o['beside'] == ['f']
    # (e) with a class shared between the two stages' lists is a near-tie
    o = M.outcome(True, {'pn_bouton': _cls('scaling', ['scaling', 'compression']), 'kc_claw': _cls('compression')},
                  both)
    assert o['beside'] == ['e'] and o['e_near_tie']
    # (a) under an overlap is worded by it
    assert 'strongest falling somewhat more' in o['text']
    # one stage told apart: not (e), named beside; (d) worded by planted_own
    nt = {'pn_bouton': _cls(M.NOT_TOLD), 'kc_claw': _cls('subtraction')}
    o = M.outcome(True, nt, both)
    assert o['letter'] == 'd' and o['beside'] == [] and o['one_stage_told_apart'] == 'kc_claw' and o['d_reading'] is None
    assert M.outcome(True, nt, both, {'pn_bouton': False, 'kc_claw': True})['d_reading'] == \
        'not decided by five and four flies'
    assert M.outcome(True, nt, both, {'pn_bouton': True, 'kc_claw': None})['d_reading'] == 'between the planted forms'
    assert set(M.LETTER_OF_CLASS.values()) == {'a', 'b', 'c', 'd'}
    assert set(M.OUTCOMES) == set(M.OUTCOME_ORDER) | set(M.BESIDE) == set(M.CHANCES)


def test_qualifiers():
    conf = {'q90': {'compression': {'scaling': 3, 'compression': 17}, 'subtraction': {'subtraction': 20}},
            'q99': {'compression': {'scaling': 2, 'compression': 18}}}
    q = M.qualifiers('scaling', conf, {'none': {'compression': {'scaling': 5}, 'subtraction': {'scaling': 2}}})
    assert [(x['curve'], x['form'], x['draws']) for x in q] == [('q90', 'compression', 3), ('none', 'compression', 5)]
    assert 'under a saturation of K at the 90th percentile a planted compression reads as a scaling on 3 of 20' \
        in q[0]['written'] and "not told from a compression at the flies' own size" in q[1]['written']
    assert M.qualifiers(M.NOT_TOLD, conf) == [] and M.PLANT_CONFUSED_MIN == 3


def test_model_classes():
    rows = []
    for arm, v in (('family', 0.75), ('calyx1000-dep0.03', 1.4)):
        for w in M.WIRINGS:
            for s in M.STAGES:
                rows.append(dict(experiment='E175_flies_pulse_stages', arm=arm, wiring=w, stage=s, reading='record',
                                 index=v, noise_free=v))
    for w in M.T_WIRINGS:
        for s in M.STAGES:
            rows.append(dict(experiment='E176', arm='family-a150h', wiring=w, stage=s, reading='record', index=0.72,
                             noise_free=0.7))
    rows.append(dict(experiment='E175_flies_pulse_stages', arm='family', wiring='P3', stage='kc_claw',
                     reading='independent_late_noise', index=9.0, noise_free=np.nan))
    fl = {s: dict(lo=0.7, hi=0.8, fly_range=[0.68, 0.85]) for s in M.STAGES}
    mc = M.model_classes(pd.DataFrame(rows), fl)
    assert mc['E175_flies_pulse_stages|family']['kc_claw']['has']
    assert mc['E175_flies_pulse_stages|family']['kc_claw']['indices']['P3'] == 0.75
    assert not mc['E175_flies_pulse_stages|calyx1000-dep0.03']['pn_bouton']['has']
    e = mc['E176|family-a150h']['pn_bouton']
    assert e['has'] and e['on'] == "T's four" and e['min_wirings'] == M.MIN_WIRINGS_T


# ---------------------------------------------------------------------------
# the planted check

def test_plant_saturate_and_sizes():
    x = np.array([-1.0, 0.0, 1.0, 4.0, 10.0])
    assert np.allclose(M.plant(x, 'scaling', 0.5), 0.5 * x)
    assert np.allclose(M.plant(x, 'compression', 4.0), [-1.0, 0.0, 0.8, 2.0, 10 / 3.5])
    assert np.allclose(M.plant(x, 'subtraction', 2.0), [-1.0, 0.0, 0.0, 2.0, 8.0])
    with pytest.raises(ValueError):
        M.plant(x, 'other', 1.0)
    assert np.allclose(M.saturate(x, 10.0), x / (1 + np.abs(x) / 10.0))
    assert np.allclose(M.saturate(x, None), x)
    rng = np.random.default_rng(5)
    truths = [rng.lognormal(1.5, 0.8, size=(30, 17)) for _ in range(4)]
    for form in M.PLANT_FORMS:
        size = M.solve_size(truths, form, 0.6)
        assert M.planted_fall(truths, form, size) == pytest.approx(0.6, abs=1e-6)
    assert M.solve_size(truths, 'scaling', 0.5) == 0.5
    with pytest.raises(ValueError):
        M.solve_size(truths, 'scaling', 1.2)
    K = M.curve_K(truths, 0.9)
    v = np.concatenate([t[t > 2.0] for t in truths])
    assert K == pytest.approx(np.quantile(v, 0.9)) and M.curve_K(truths, None) is None


def test_residual_sd_is_kcqs_residual():
    a = np.array([[[1.0]], [[2.0]], [[3.0]]])                     # one unit, one odor, residuals 1, 0, 1
    assert M.residual_sd([a]) == pytest.approx(1.0)
    rng = np.random.default_rng(2)
    trials = [rng.normal(size=(3, 6, 4)) for _ in range(2)]
    trials[0][1, 2, 3] = np.nan
    from data_prep import stage_population_data as D
    from kcq import stage_readings as R
    od = ('a', 'b', 'c', 'd')
    tr = {}
    for i, A in enumerate(trials):
        cols = pd.MultiIndex.from_tuples([(o, r) for o in od for r in range(3)], names=['odor', 'repeat'])
        tr[f'f{i}'] = pd.DataFrame(np.concatenate([A[:, :, j].T for j in range(4)], axis=1), columns=cols)
    pop = D.Population(stage='pn_bouton', panel='megamat', cohort='wild_type', odors=od, flies=('f0', 'f1'),
                       tables={f: pd.DataFrame() for f in tr}, criterion=2.0, units='x', trials=tr)
    assert M.residual_sd(trials) == pytest.approx(R.fly_noise(pop, 'residual', list(od)).sd)


def test_planted_pipeline_names_the_forms_without_noise():
    rng = np.random.default_rng(7)
    flies = [f'f{i}' for i in range(4)]
    truth = {f: rng.lognormal(1.5, 0.8, size=(40, 17)) for f in flies}
    draws = np.random.default_rng(0).integers(0, 4, size=(100, 4))
    halves = M.stage_halves(flies)
    zero = np.zeros((3, 40, 17))
    tl = [truth[f] for f in flies]
    got = {}
    for form in M.PLANT_FORMS:
        size = M.solve_size(tl, form, 0.6)
        w = {f: dict(zip((M.EARLY, M.LATE), M.planted_trials(truth[f], M.plant(truth[f], form, size), 0.0, 0.0, zero,
                                                             zero, None))) for f in flies}
        _, th = M.per_fly_thirds(w)
        got[form] = M.stage_reading(th, flies, draws, halves)
    assert got['scaling']['cls']['cls'] == 'scaling' and got['scaling']['index'] == pytest.approx(1.0)
    assert got['compression']['cls']['cls'] == 'compression'
    assert got['subtraction']['cls']['cls'] == 'subtraction'
    # a strong saturating curve turns a planted scaling's index above 1 (the planted check's point)
    form, size = 'scaling', 0.6
    K = M.curve_K(tl, 0.5)
    w = {f: dict(zip((M.EARLY, M.LATE), M.planted_trials(truth[f], M.plant(truth[f], form, size), 0.0, 0.0, zero,
                                                         zero, K))) for f in flies}
    _, th = M.per_fly_thirds(w)
    assert M.stage_reading(th, flies, draws, halves)['index'] > 1.0


def test_planted_named():
    rows = []
    for s in M.STAGES:
        for form in M.PLANT_FORMS:
            for d in range(20):
                ok = not (s == 'kc_claw' and form == 'subtraction' and d < 3)
                rows.append(dict(stage=s, form=form, curve='q90', draw=d, named=ok))
    n = M.planted_named(pd.DataFrame(rows))
    assert not n['passes'] and n['by_stage']['kc_claw']['subtraction']['named_draws'] == 17
    assert n['by_stage']['pn_bouton']['scaling']['named']
    rows = [dict(r, named=True) for r in rows]
    assert M.planted_named(pd.DataFrame(rows))['passes']


# ---------------------------------------------------------------------------
# E173's arithmetic (identity 1)

def test_boot_draws_are_e173s():
    rng = np.random.default_rng(0)
    b, c = rng.integers(0, 5, size=(1000, 5)), rng.integers(0, 4, size=(1000, 4))
    d = M.boot_draws({'pn_bouton': 5, 'kc_claw': 4})
    assert np.array_equal(d['pn_bouton'], b) and np.array_equal(d['kc_claw'], c)


def test_fly_rate_and_rate_fall():
    from data_prep import stage_population_data as D
    rng = np.random.default_rng(4)
    tr = rng.normal(1.5, 1.5, size=(3, 20, 17))
    tr[0, 1, 2] = np.nan
    table = pd.DataFrame(np.nanmean(tr, axis=0))
    assert M.fly_rate(tr) == D.fly_rate(table, 2.0)
    re, rl = np.array([0.4, 0.5, 0.3]), np.array([0.3, 0.2, 0.25])
    draws = np.array([[0, 0, 1], [2, 1, 0], [1, 1, 1]])
    r = M.rate_fall(re, rl, draws)
    assert r['late_over_early'] == pytest.approx(0.75 / 1.2)
    b = rl[draws].mean(axis=1) / re[draws].mean(axis=1)
    assert r['lo'] == np.quantile(b, 0.05) and r['hi'] == np.quantile(b, 0.95)
    assert r['fly_min'] == pytest.approx(0.4) and r['fly_max'] == pytest.approx(0.833333, abs=1e-6)


# ---------------------------------------------------------------------------
# beside

def test_decay_fit_and_carry_share():
    t = M.frame_times()
    tau = 1.5
    trace = np.where(t <= 3.0, np.clip(t, 0, None), 3.0 * np.exp(-(t - 3.0) / tau))
    assert M.decay_fit(t, trace) == pytest.approx(tau)
    c = M.carry_share(t, trace, tau)
    late = (t >= 2.0 - 1e-6) & (t <= 3.0 + 1e-6)
    early = (t >= 0.5 - 1e-6) & (t <= 1.0 + 1e-6)
    assert c['early_level'] == pytest.approx(trace[early].mean())
    assert c['share'] == pytest.approx(trace[early].mean() * np.exp(-(t[late] - 1.0) / tau).mean()
                                       / trace[late].mean())
    assert np.isnan(M.decay_fit(t, -trace)) and np.isnan(M.carry_share(t, trace, np.nan)['share'])


def test_beside_indices_and_odor_rows():
    rng = np.random.default_rng(8)
    wins = {f: _fly(rng, form='scaling', size=0.5) for f in ('a', 'b')}
    pairs, thirds = M.per_fly_thirds(wins)
    b = M.beside_indices(pairs)
    assert all(v == pytest.approx(1.0) for v in b['per_fly'].values()) and b['entries'] == pytest.approx(1.0)
    assert set(b['per_fold']) == {0, 1, 2} and all(v == pytest.approx(1.0) for v in b['per_fold'].values())
    rows = M.odor_rows('pn_bouton', pairs, [f'o{j}' for j in range(17)])
    assert len(rows) == 17 and all(r['fall'] == pytest.approx(0.5) for r in rows if r['n_entries'])


# ---------------------------------------------------------------------------
# the lock, the rulings and the gate

def _lock():
    lock = dict(
        windows={w: dict(seconds=list(v)) for w, v in M.WINDOWS.items()}, scaling_bounds=list(M.SCALING_BOUNDS),
        ci=M.CI, min_wirings=M.MIN_WIRINGS, min_wirings_t=M.MIN_WIRINGS_T, classes=M.CLASSES,
        class_order=list(M.CLASS_ORDER),
        reads=dict(models=dict(arms=list(M.E175_ARMS), wirings=list(M.WIRINGS)),
                   planted=dict(n_draws=M.N_PLANT_DRAWS, named_min=M.PLANT_NAMED_MIN, curve=M.PLANT_CURVE)),
        seeds=dict(boot=M.BOOT_SEED, half=M.HALF_SEED, planted=M.PLANT_SEED), resamples=dict(n_boot=M.N_BOOT),
        open_points=[dict(p) for p in M.OPEN_POINTS], host='atlas', time='2026-12-12 05:00')
    lock = json.loads(json.dumps(M._jsonable(lock)))
    lock['sha256'] = M._lock_sha(lock)
    return lock


def test_lock_sha256_and_its_checks(monkeypatch, tmp_path):
    lock = _lock()
    M.check_lock_constants(lock)
    assert M._lock_sha(dict(lock, time='later', host='hal')) == lock['sha256']
    for change in (dict(open_points=lock['open_points'][:-1]), dict(scaling_bounds=[0.8, 1.3]),
                   dict(min_wirings=5), dict(seeds=dict(lock['seeds'], boot=1)),
                   dict(reads=dict(lock['reads'], models=dict(arms=['family'], wirings=list(M.WIRINGS))))):
        with pytest.raises(ValueError):
            M.check_lock_constants(dict(lock, **change))
    copy, shared = tmp_path / 'E179_lock.json', tmp_path / 'lock.json'
    txt = json.dumps(lock, indent=1) + '\n'
    copy.write_text(txt)
    shared.write_text(txt)
    from kcq import stage_readings as R
    monkeypatch.setattr(R, '_committed', lambda p: False)
    with pytest.raises(PermissionError):
        M.require_lock(copy=copy, shared=shared)
    monkeypatch.setattr(R, '_committed', lambda p: True)
    assert M.require_lock(copy=copy, shared=shared)['sha256'] == lock['sha256']
    shared.write_text(txt.replace('atlas', 'hal'))
    with pytest.raises(PermissionError):
        M.require_lock(copy=copy, shared=shared)
    bad = dict(lock, sha256='0' * 64)
    copy.write_text(json.dumps(bad))
    shared.write_text(json.dumps(bad))
    with pytest.raises(ValueError):
        M.require_lock(copy=copy, shared=shared)
    with pytest.raises(PermissionError):
        M.require_lock(copy=tmp_path / 'none.json', shared=shared)


def test_stats_written_refuses_a_late_lock(monkeypatch, tmp_path):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    assert M.stats_written() == []
    (tmp_path / 'identity_abc.json').write_text('{}')
    with pytest.raises(PermissionError):
        M.make_lock()


def test_open_points_and_constants():
    ids = [p['id'] for p in M.OPEN_POINTS]
    assert len(ids) == len(set(ids)) >= 15
    for p in M.OPEN_POINTS:
        assert set(p) == {'id', 'point', 'chosen', 'why'} and all(p[k] for k in p)
    assert {'folds', 'thirds', 'pooling', 'class_order', 'models_reading', 'planted_forms', 'saturating_curve',
            'decay'} <= set(ids)
    assert M.CODE_FILES[0] == M.SCRIPT and len(M.CODE_FILES) == len(set(M.CODE_FILES))
    assert M.SCALING_BOUNDS == (0.8, 1.25) and M.MIN_WIRINGS == 6 and len(M.WIRINGS) == 8
    assert M.model_tag('family-dep0.01', 'P3') == 'family-dep0.01_megamat_P3'
    assert M.model_files('x_megamat_P3')[0] == 'x_megamat_P3_run.json' and len(M.model_files('t')) == 13
    assert M._n_multisets(5) == 126 and M._n_multisets(4) == 35
    assert M.stage_halves(['a', 'b', 'c', 'd', 'e']) == M.stage_halves(['a', 'b', 'c', 'd', 'e'])
    h = M.stage_halves(['a', 'b', 'c', 'd', 'e'])
    assert len(h['fit']) == 2 and len(h['held']) == 3 and sorted(h['fit'] + h['held']) == list('abcde')


def test_e175_arms_are_e175s():
    from experiments import E175_flies_pulse_stages as P
    assert tuple(a.name for a in P.ARMS) == M.E175_ARMS


def _rulings(lock, **kw):
    rec = dict(planner='a Fable subagent', lock_sha256=lock['sha256'],
               points={p['id']: 'stands as locked' for p in M.OPEN_POINTS})
    rec.update(kw)
    return rec


def test_check_and_require_rulings(monkeypatch, tmp_path):
    lock = _lock()
    M.check_rulings(_rulings(lock), lock)
    for bad in (_rulings(lock, lock_sha256='other'), _rulings(lock, planner=''),
                _rulings(lock, points={p['id']: 'x' for p in M.OPEN_POINTS[1:]}),
                _rulings(lock, points=dict({p['id']: 'x' for p in M.OPEN_POINTS}, extra='y')),
                _rulings(lock, points=dict({p['id']: 'x' for p in M.OPEN_POINTS}, folds=' '))):
        with pytest.raises(PermissionError):
            M.check_rulings(bad, lock)
    copy, shared = tmp_path / 'E179_rulings.json', tmp_path / 'rulings.json'
    with pytest.raises(PermissionError):
        M.require_rulings(lock, copy=copy, shared=shared)
    txt = json.dumps(_rulings(lock), indent=1) + '\n'
    copy.write_text(txt)
    shared.write_text(txt)
    from kcq import stage_readings as R
    monkeypatch.setattr(R, '_committed', lambda p: False)
    with pytest.raises(PermissionError):
        M.require_rulings(lock, copy=copy, shared=shared)
    monkeypatch.setattr(R, '_committed', lambda p: True)
    assert M.require_rulings(lock, copy=copy, shared=shared)['sha256'] == M._sha256_file(copy)
    shared.write_text(txt + ' ')
    with pytest.raises(PermissionError):
        M.require_rulings(lock, copy=copy, shared=shared)


@pytest.mark.parametrize('part', ['planted', 'flies', 'planted_own', 'models', 'decay', 'score'])
def test_the_parts_that_read_the_form_refuse_before_the_rulings(monkeypatch, tmp_path, part):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    monkeypatch.setattr(M, 'RULINGS_COPY', tmp_path / 'E179_rulings.json')
    lock = _lock()
    monkeypatch.setattr(M, 'require_lock', lambda *a, **k: lock)
    fn = M.part_models if part == 'models' else M.PARTS[part]
    with pytest.raises(PermissionError, match='no rulings'):
        fn(log=lambda *a: None)
    # with the rulings committed, they still refuse without the identities of the code as it stands
    txt = json.dumps(_rulings(lock), indent=1) + '\n'
    (tmp_path / 'E179_rulings.json').write_text(txt)
    (tmp_path / 'rulings.json').write_text(txt)
    from kcq import stage_readings as R
    monkeypatch.setattr(R, '_committed', lambda p: True)
    with pytest.raises(PermissionError, match='identities are not made'):
        fn(log=lambda *a: None)


def test_identity_summary_and_records(monkeypatch, tmp_path):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    lock = dict(sha256='L' * 64)
    rows = [M._row('1_e173', 'pn_bouton', 'late_over_early', 0.6782519427728274, 0.6782519427728274),
            M._row('1_e173', 'pn_bouton', 'lo (the entry, two decimals)', 0.62, 0.62, M.QUOTED_TOL),
            M._row('2_e175', 'kc_claw', 'family|P3|ratio', 0.94, 0.94)]
    tab = pd.DataFrame(rows)
    s = M.identity_summary(tab, lock)
    assert s['complete'] and s['exact'] and not s['failed']
    assert not M.identity_summary(tab[tab.identity == '1_e173'], lock)['complete']
    t2 = pd.DataFrame(rows + [M._row('2_e175', 'kc_claw', 'family|P4|ratio', 0.94, 0.95)])
    s = M.identity_summary(t2, lock)
    assert s['complete'] and not s['exact'] and s['failed'][0]['item'] == 'family|P4|ratio'
    # the rounding to the entry's two decimals, and a missing row
    assert M._row('x', 's', 'i', round(0.6249540530143217, 2), 0.62, M.QUOTED_TOL)['differ'] == 0
    assert M._row('x', 's', 'i', np.nan, 1.0)['differ'] == 1
    assert M._row('x', 's', 'i', np.nan, np.nan)['differ'] == 0
    # the record by code state
    d = 'd' * 64
    with pytest.raises(PermissionError):
        M.identity_record(lock, d)
    _, jp = M.identity_paths(d)
    jp.write_text(json.dumps(dict(code_state=dict(digest=d), lock_sha256=lock['sha256'], complete=True, exact=True)))
    assert M.require_identity(lock, dict(digest=d))['exact']
    with pytest.raises(PermissionError):
        M.identity_record(dict(sha256='other'), d)
    jp.write_text(json.dumps(dict(code_state=dict(digest=d), lock_sha256=lock['sha256'], complete=True, exact=False)))
    with pytest.raises(RuntimeError):
        M.require_identity(lock, dict(digest=d))
    assert not M.require_identity(lock, dict(digest=d), exact=False)['exact']
    jp.write_text(json.dumps(dict(code_state=dict(digest=d), lock_sha256=lock['sha256'], complete=False)))
    with pytest.raises(PermissionError):
        M.identity_record(lock, d)


def test_code_state(tmp_path):
    (tmp_path / 'a.py').write_text('x = 1\n')
    (tmp_path / 'b.json').write_text('{}\n')
    s = M.code_state(['a.py', 'b.json'], tmp_path)
    assert set(s['files']) == {'a.py', 'b.json'} and len(s['digest']) == 64
    (tmp_path / 'a.py').write_text('x = 2\n')
    assert M.code_state(['a.py', 'b.json'], tmp_path)['digest'] != s['digest']


def test_external_arm_reads_waits_for_the_lock_and_rulings(monkeypatch):
    from kcq import stage_readings as R
    monkeypatch.setattr(R, '_committed', lambda p: False)
    with pytest.raises(PermissionError, match='E177_lock.json'):
        M.external_arm_reads('E177_bouton_depletion_pulses')


# ---------------------------------------------------------------------------
# the rulings' edits (notes/E179_rulings_draft.md, section 3)

def test_index_of_where_a_third_is_gone():
    assert M.index_of(0.5, -0.1) == M.INDEX_OVER and M.index_of(0.5, 0.0) == M.INDEX_OVER
    assert M.index_of(-0.1, 0.5) == pytest.approx(-0.2)
    assert np.isnan(M.index_of(-0.1, -0.2)) and np.isnan(M.index_of(0.5, np.nan))
    a = M.index_of(np.array([0.5, -0.1, -0.1, 0.4]), np.array([-0.1, 0.5, -0.2, 0.5]))
    assert a[0] == M.INDEX_OVER and a[1] == pytest.approx(-0.2) and np.isnan(a[2]) and a[3] == pytest.approx(0.8)
    # a third whose mean early response is not above 0 has no fall
    E = np.array([[1.0, -0.5, 2.0]])
    L = np.array([[0.5, -0.2, 1.0]])
    f = M.falls_from_arrays(E, L, np.ones_like(E, dtype=bool))
    assert f[0] == 0.5 and np.isnan(f[1]) and f[2] == 0.5
    assert M.fmt_index(M.INDEX_OVER) == M.INDEX_OVER_WORDS and M.fmt_index(0.81234) == '0.812'
    assert M.fmt_index(np.nan) == 'not read'


def test_form_class_over_every_bound_and_negative():
    assert M.form_class(M.INDEX_OVER, M.INDEX_OVER, [M.INDEX_OVER, M.INDEX_OVER])['cls'] == 'subtraction'
    assert M.form_class(1.4, M.INDEX_OVER, [2.0, M.INDEX_OVER])['cls'] == 'subtraction'
    assert M.form_class(-0.5, -0.1, [-0.3, -0.2])['cls'] == 'compression'


def test_the_quantile_between_a_finite_index_and_over_every_bound():
    # numpy's linear quantile between a finite index and INDEX_OVER lies between them, at least 5e7 (fractions are
    # multiples of 0.05), above the display rule's 1e6
    for n in (20, 1000):
        for k in range(1, n):
            v = np.array([1.2] * (n - k) + [M.INDEX_OVER] * k)
            for q in (0.05, 0.95):
                x = np.quantile(v, q)
                assert x == 1.2 or x == M.INDEX_OVER or x >= 5e7 > M.INDEX_OVER_SHOWN


def test_a_planted_subtraction_that_empties_the_bottom_third():
    rng = np.random.default_rng(11)
    flies = [f'f{i}' for i in range(4)]
    halves = M.stage_halves(flies)
    draws = np.random.default_rng(0).integers(0, 4, size=(200, 4))
    th = {}
    for f in flies:
        x = rng.uniform(2.5, 20.0, size=(40, 17))
        late = np.where(x < 8.0, 0.0, x - 8.0)                # the weakest third's late response is gone
        z = rng.standard_normal((2, 3, 40, 17)) * 0.3
        _, t = M.per_fly_thirds({f: dict(early=x[None] + z[0], late=late[None] + z[1])})
        th[f] = t[f]
    rd = M.stage_reading(th, flies, draws, halves)
    assert rd['cls']['cls'] == 'subtraction'
    r = M.resampled_index(th, flies, draws)
    loop = np.array([M.stage_index(th, [flies[i] for i in d]) for d in draws])
    assert np.array_equal(np.nan_to_num(r['values']), np.nan_to_num(loop))


def test_thirds_within_each_odor():
    # each odor falls by its own factor, the strong odors more: of record under 1, within each odor 1
    n_u, n_o = 60, 6
    base = np.array([3.0, 4.0, 5.0, 12.0, 14.0, 16.0])
    fac = np.array([0.9, 0.9, 0.9, 0.5, 0.5, 0.5])
    # the same spread of strengths within every odor, so that each odor's thirds hold the same share of it
    x = base[None, :] * np.linspace(0.8, 1.25, n_u)[:, None]
    early, late = np.repeat(x[None], 3, axis=0), np.repeat((x * fac[None, :])[None], 3, axis=0)
    p = M.fold_pairs(early, late)
    t_rec = M.fly_thirds(p, M.assign_thirds(p))
    t_odor = M.fly_thirds(p, M.assign_thirds(p, by=('fold', 'odor')))
    assert M.stage_index({'f': t_rec}) < 0.8
    assert M.stage_index({'f': t_odor}) == pytest.approx(1.0)


def test_unresponsive_levels_shift_out_and_overall_fall():
    rng = np.random.default_rng(13)
    x = np.concatenate([rng.uniform(3.0, 15.0, size=(40, 10)), np.zeros((40, 7))], axis=1)
    early = np.repeat(x[None], 3, axis=0)
    late = 0.6 * early - 0.3                                  # a planted scaling with a common shift of -0.3
    lv = M.unresponsive_levels(early, late)
    assert lv['early'] == pytest.approx(0.0) and lv['late'] == pytest.approx(-0.3) and lv['n'] == 3 * 40 * 7
    wins = {'f': dict(early=early, late=late)}
    pairs, th = M.per_fly_thirds(wins)
    assert M.stage_index(th) > 1.0
    assert M.stage_index({'f': M.shifted_thirds(th['f'], lv)}) == pytest.approx(1.0)
    # a fly without unresponsive pairs is left as it is
    assert M.shifted_thirds(th['f'], dict(early=np.nan, late=np.nan)).equals(th['f'])
    p2, _ = M.per_fly_thirds({'f': dict(early=early, late=0.6 * early)})
    assert M.overall_fall(p2) == pytest.approx(0.6)


def test_flies_stage_readings_beside():
    rng = np.random.default_rng(14)
    wins = {f: _fly(rng, form='scaling', size=0.5, noise=0.0) for f in ('a', 'b', 'c', 'd')}
    draws = np.random.default_rng(0).integers(0, 4, size=(100, 4))
    r = M.flies_stage('kc_claw', draws, M.stage_halves(list(wins)), wins)['reading']
    for k in ('overall_fall', 'within_odor', 'unresponsive', 'shift_out', 'ordered', 'index_written'):
        assert k in r
    assert r['overall_fall'] == pytest.approx(0.5, abs=0.05)
    assert r['unresponsive']['flies_without'] == list('abcd')    # lognormal truths: no pair at or below 0


def test_planted_confusion_and_passes_by_stage():
    rows = []
    for s in M.STAGES:
        for form in M.PLANT_FORMS:
            for d in range(20):
                cls = form if not (s == 'kc_claw' and form == 'scaling' and d < 4) else 'subtraction'
                rows.append(dict(stage=s, form=form, curve='none', draw=d, cls=cls, named=cls == form))
    tab = pd.DataFrame(rows)
    n = M.planted_named(tab, 'none')
    assert n['passes_by_stage'] == {'pn_bouton': True, 'kc_claw': False} and not n['passes']
    c = M.planted_confusion(tab)
    assert c['kc_claw']['none']['scaling'] == {'scaling': 16, 'subtraction': 4}
    # a stage with no rows (no fall to plant) is None, and does not fail the rest
    n = M.planted_named(tab[tab.stage == 'pn_bouton'], 'none')
    assert n['passes_by_stage'] == {'pn_bouton': True, 'kc_claw': None} and n['passes']
    assert M.own_target(0.7) == 0.7 and M.own_target(1.0) is None and M.own_target(-0.1) is None
    assert M.own_target(np.nan) is None


def _gate_open(monkeypatch, tmp_path):
    monkeypatch.setitem(M.DIRS, 'results', tmp_path)
    lock = _lock()
    lock['reads'] = dict(lock['reads'], flies=dict(stages={s: dict(halves=dict(fit=['a', 'b'], held=['c', 'd']))
                                                           for s in M.STAGES}))
    monkeypatch.setattr(M, '_gate', lambda exact=True: (lock, dict(sha256='r' * 64),
                                                        dict(code_state=dict(digest='d' * 64), exact=True)))
    return lock


def test_planted_own_refuses_before_flies_and_records_no_fall(monkeypatch, tmp_path):
    lock = _gate_open(monkeypatch, tmp_path)
    with pytest.raises(PermissionError, match='part flies'):
        M.part_planted_own(log=lambda *a: None, wins={})
    (tmp_path / 'flies_index.json').write_text(json.dumps(dict(
        lock_sha256=lock['sha256'], stages={s: dict(overall_fall=v) for s, v in zip(M.STAGES, (1.0, 1.2))})))
    rng = np.random.default_rng(15)
    wins = {s: {f: _fly(rng, n_units=10, n_odors=5) for f in 'abcd'} for s in M.STAGES}
    summ = M.part_planted_own(log=lambda *a: None, wins=wins)
    assert all(summ['targets'][s]['status'] == M.NO_FALL_TO_PLANT for s in M.STAGES)
    assert summ['named']['none']['passes_by_stage'] == {s: None for s in M.STAGES}


def test_own_units_index_and_the_record_draws():
    rng = np.random.default_rng(16)
    own_e = rng.uniform(1.0, 30.0, size=(50, 17))
    own_l = 0.6 * own_e
    assert M.own_units_index(own_e, own_l, own_e) == pytest.approx(1.0)
    # through the stage's curve the index is of the signal: a power law keeps a scaling at 1; a curve that bends down
    # (concave, saturating) puts it over 1, one that bends up (convex) under 1; in its own units it stays 1
    for c, cmp in ((lambda x: 10.0 * np.sqrt(x), 0), (lambda x: 40.0 * x / (x + 20.0), 1),
                   (lambda x: np.exp(x / 10.0), -1)):
        nf = M.noise_free_index(c(own_e), c(own_l))
        assert (nf == pytest.approx(1.0)) if cmp == 0 else ((nf > 1.0) if cmp > 0 else (nf < 1.0))
        assert M.own_units_index(own_e, own_l, c(own_e)) == pytest.approx(1.0)
    # the windows' own noise at the record's SD is the record's trials (add_measurement_noise's draws)
    from kcq import stage_readings as R
    V = pd.DataFrame(rng.normal(size=(30, 17)))
    nm = R.NoiseModel('residual', n_trials=3, sd=0.7)
    _, tr = R.add_measurement_noise(V, nm, np.random.default_rng(R.NOISE_SEED + 4), return_trials=True)
    assert np.array_equal(M.window_noise_trials(V.to_numpy(), 0.7, R.NOISE_SEED + 4, 3), tr)


def _model_rows(arm, wiring_values, exp='E175_flies_pulse_stages', reading='record', status='read'):
    rows = []
    for w, (idx, e, l_) in wiring_values.items():
        for s in M.STAGES:
            row = dict(experiment=exp, arm=arm, wiring=w, stage=s, reading=reading, index=idx, status=status,
                       noise_free=idx, own_units=idx)
            for k, nm in M.THIRD_NAMES.items():
                row.update({f'early_{nm}': e[k], f'late_{nm}': l_[k], f'n_{nm}': 10,
                            f'fall_{nm}': l_[k] / e[k]})
            rows.append(row)
    return rows


def test_arm_index_and_model_classes_as_ruled():
    e = [3.0, 6.0, 12.0]
    vals = {w: (0.75, e, [2.4, 4.5, 7.2]) for w in M.WIRINGS}          # falls 0.8, 0.75, 0.6: index 0.75
    rows = pd.DataFrame(_model_rows('family', vals))
    x = rows[rows.stage == 'pn_bouton']
    per = {r.wiring: M.thirds_frame(r._asdict()) for r in x.itertuples()}
    assert M.arm_index(x) == pytest.approx(M.stage_index(per)) == pytest.approx(0.75)
    fl = {s: dict(lo=0.7, hi=0.8, fly_range=[0.68, 0.85]) for s in M.STAGES}
    iv = {s: dict(lo=0.6, hi=0.7) for s in M.STAGES}
    falls = pd.DataFrame([dict(experiment='E175_flies_pulse_stages', arm='family', wiring=w, stage=s, ratio=0.9)
                          for w in M.WIRINGS for s in M.STAGES])
    mc = M.model_classes(rows, fl, 'record', falls, {'E175_flies_pulse_stages': {}}, iv)
    r = mc['E175_flies_pulse_stages|family']['pn_bouton']
    assert r['has'] and r['pooled_inside'] and r['gives_fall'] is False and r['written'] == M.WRITTEN['no_fall']
    assert r['hold_failed'] == [] and not r['near_tie']
    # gives the fall: has the flies' form
    falls2 = falls.assign(ratio=0.65)
    r = M.model_classes(rows, fl, 'record', falls2, {'E175_flies_pulse_stages': {}}, iv)[
        'E175_flies_pulse_stages|family']['pn_bouton']
    assert r['written'] == M.WRITTEN['has'] and r['gives_fall']
    # a failed hold takes the class
    failed = {'E175_flies_pulse_stages': {'family': ['real', 'P1']}}
    r = M.model_classes(rows, fl, 'record', falls, failed, iv)['E175_flies_pulse_stages|family']['pn_bouton']
    from experiments import E175_flies_pulse_stages as P
    assert r['status'] == P.HOLD_FAILS and r['has'] is None and r['inside_held'] == 6 and r['hold_failed'] == ['P1', 'real']
    # does not have it; the arm's index inside the interval while the count is not: a near-tie
    vals = {w: ((1.5 if i < 3 else 0.75), e, [2.4, 4.5, 7.2]) for i, w in enumerate(M.WIRINGS)}
    r = M.model_classes(pd.DataFrame(_model_rows('family', vals)), fl, 'record', falls,
                        {'E175_flies_pulse_stages': {}}, iv)['E175_flies_pulse_stages|family']['pn_bouton']
    assert r['written'] == M.WRITTEN['not'] and r['inside'] == 5 and r['pooled_inside'] and r['near_tie']
    # a table without the hold's columns: hold_failed None
    r = M.model_classes(rows, fl, 'record', falls, {'E175_flies_pulse_stages': None}, iv)[
        'E175_flies_pulse_stages|family']['pn_bouton']
    assert r['hold_failed'] is None and r['status'] == 'read'


def test_megamat_failed_holds_on_a_planted_table():
    base = dict(panel='megamat', pulse=3.0, at_bound_thr=False, at_bound_apl=False, rate_on=0.0915, rate_off=0.18,
                frac_on_target=0.0915, frac_off_target=0.18)
    t = pd.DataFrame([dict(base, arm='a', wiring='P3'), dict(base, arm='a', wiring='P4', at_bound_thr=True),
                      dict(base, arm='b', wiring='P3', rate_on=0.1), dict(base, arm='b', wiring='M2', panel='apl16',
                                                                         at_bound_apl=True)])
    assert M.megamat_failed_holds('x', t) == {'a': ['P4'], 'b': ['P3']}
    assert M.megamat_failed_holds('x', t.drop(columns=['at_bound_apl'])) is None


def test_a_read_with_a_missing_file_is_not_read(tmp_path):
    fall, idx = M.model_reads([('family', 'P3', 'family_megamat_P3')], [tmp_path], None, log=lambda *a: None,
                              with_beside=True, window_sd={s: {M.EARLY: 1.0, M.LATE: 1.0} for s in M.STAGES})
    assert len(fall) == 2 and all(r['status'].startswith('not read: a file') for r in fall)
    assert len(idx) == 6 and all(np.isnan(r['index']) for r in idx)
    assert {r['reading'] for r in idx} == set(M.MODEL_READINGS)


def test_the_committed_lock_passes_its_constants():
    lock = json.loads((M.LOCK_COPY).read_text())
    M.check_lock_constants(lock)
    assert lock['sha256'] == M._lock_sha(lock)
