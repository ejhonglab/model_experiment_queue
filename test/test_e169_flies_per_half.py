"""Tests of experiments/E169_flies_per_half.py (how many flies a soma reading needs to order the calyx) on planted values:
the draws, the consistency and its least, the signal and noise parts and the need (planted flies with a known signal and
noise return the planted need, through the statistics and through the reader's path on a planted table), a planted set
with no signal reading "no gain with number", flies that share noise in pairs, the names and the outcomes' order, and
the lock, the rulings and the parts refusing before their records. No run is read and no model is built."""
import json
import math
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from experiments import E169_flies_per_half as E


def half_means(X, halves):
    """(va, vb) of planted per-fly values X (flies x members): each half's mean."""
    va = np.array([X[list(a)].mean(axis=0) for a, _ in halves])
    vb = np.array([X[list(b)].mean(axis=0) for _, b in halves])
    return va, vb


def planted_flies(n, members, signal, noise_one_fly, seed, pairs=False, centered=False):
    """Planted per-fly values: a member's true value (variance over members exactly `signal`) plus each fly's noise
    (variance `noise_one_fly`); `pairs` flies 2i and 2i+1 share theirs; `centered` the noise sums to zero over the
    flies for each member (no member differs from another in truth or on average)."""
    rng = np.random.default_rng(seed)
    mu = rng.normal(size=members)
    mu = (mu - mu.mean()) / mu.std(ddof=1) * math.sqrt(signal) if signal > 0 else np.zeros(members)
    if pairs:
        e = np.repeat(rng.normal(size=(n // 2, members)), 2, axis=0) * math.sqrt(noise_one_fly)
    else:
        e = rng.normal(size=(n, members)) * math.sqrt(noise_one_fly)
    if centered:
        e = e - e.mean(axis=0, keepdims=True)
    return mu[None, :] + e


def curve_of(X, sizes):
    rows = []
    for k in sizes:
        hv = E.divisions(X.shape[0], k)
        va, vb = half_means(X, hv)
        sm = E.summary(E.consistency_draws(va, vb))
        s, nz = E.signal_noise(va, vb)
        rows.append(dict(half=k, median=sm['median'], least=sm['least'], signal=s, noise=nz))
    return pd.DataFrame(rows)


def test_divisions_and_splits():
    assert E.n_divisions(6, 3) == 10 and E.n_divisions(4, 2) == 3 and E.n_divisions(8, 4) == 35
    assert E.n_divisions(11, 5) == 1386 and E.n_divisions(5, 3) == 0
    d = E.all_divisions(6, 3)
    assert len(d) == 10 and len({(a, b) for a, b in d}) == 10
    assert all(not set(a) & set(b) and a < b for a, b in d)
    assert E.divisions(6, 3) == d                                      # every division where there are fewer
    big = E.divisions(11, 5)
    assert len(big) == E.N_DRAWS and all(len(a) == len(b) == 5 and not set(a) & set(b) for a, b in big)
    assert big == E.divisions(11, 5)                                   # seeded
    own = E.own_splits(11, 5)
    assert len(own) == E.N_OWN_SPLITS == len(set(own))
    assert E.own_splits(6, 3) == d


def test_least_and_summary():
    r = np.linspace(-1, 1, 35)
    assert E.least(r) == pytest.approx(-1.0)                           # the minimum with 35 draws
    r = np.linspace(-1, 1, 36)
    assert E.least(r) == pytest.approx(np.percentile(r, 5.0))          # the 5th percentile with more
    s = E.summary([0.9, 0.85, 0.8, np.nan])
    assert s['n'] == 4 and s['n_finite'] == 3 and s['median'] == pytest.approx(0.85) and s['decided']
    assert not E.summary([0.9, 0.9, 0.4])['decided']


def test_consistency_draws():
    va = np.array([[1, 2, 3, 4], [1, 2, 3, 4], [1, 1, 1, 1]], dtype=float)
    vb = np.array([[1, 2, 3, 4], [4, 3, 2, 1], [1, 2, 3, 4]], dtype=float)
    r = E.consistency_draws(va, vb)
    assert r[0] == pytest.approx(1.0) and r[1] == pytest.approx(-1.0) and np.isnan(r[2])


def test_planted_need_independent_flies():
    """Independent flies with a known signal and noise: the parts return the planted need (4 x noise of one fly /
    signal) and the curve follows the rule and rises with number."""
    planted = 4 * 3.0 / 1.0
    X = planted_flies(8, 300, 1.0, 3.0, seed=101)
    c = curve_of(X, [2, 3, 4])
    two = c[c.half == 2].iloc[0]
    need = E.need_of(two.signal, two.noise)
    assert need == pytest.approx(planted, rel=0.2)
    assert E.follows_rule(c, two.signal, two.noise) is True
    assert E.rises_with_number(c) is True
    pred = E.rule_consistency(two.signal, two.noise, 2, [2, 3, 4])
    assert pred[0] == pytest.approx(two.signal / (two.signal + two.noise))


def test_planted_no_signal():
    """A set with no signal (every member the same in truth, each member's noise summing to zero over the flies): the
    signal is not positive at every size, the need is infinite and megamat's name is "no gain with number"."""
    X = planted_flies(8, 60, 0.0, 2.0, seed=7, centered=True)
    c = curve_of(X, [2, 3, 4])
    assert (c['signal'] <= 0).all()
    needs = [E.need_of(s, n) for s, n in zip(c['signal'], c['noise'])]
    assert all(np.isinf(x) for x in needs)
    assert E.megamat_name(needs, E.lower_bound(-1.0, 1.0), list(c['signal'])) == 'no gain with number'
    assert E.follows_rule(c, float(c['signal'].iloc[0]), float(c['noise'].iloc[0])) is None


def test_planted_pairs_share_noise():
    """Flies that share noise in pairs (two recordings of one fly): averaged over uniform draws of disjoint halves the
    shared noise enters the signal and the noise still falls as 1 / k (the lock's OPEN_POINTS 'pairs_and_the_rule'),
    so the need is biased low against the same noise drawn per fly, and the curve departs from the rule by more than
    independent flies' does (not reliably by more than RULE_TOL)."""
    planted = 4 * 12.0 / 1.0
    dev = {}
    needs = {}
    for pairs in (False, True):
        X = planted_flies(8, 300, 1.0, 12.0, seed=100, pairs=pairs)
        c = curve_of(X, [2, 3, 4])
        two = c[c.half == 2].iloc[0]
        needs[pairs] = E.need_of(two.signal, two.noise)
        pred = E.rule_consistency(two.signal, two.noise, 2, c['half'].to_numpy())
        dev[pairs] = float(np.max(np.abs(pred - c['median'].to_numpy())))
    assert needs[False] == pytest.approx(planted, rel=0.25)
    assert needs[True] < 0.6 * planted
    assert dev[True] > 2 * dev[False]


def test_need_and_names():
    assert E.need_of(1.0, 1.0) == pytest.approx(8.0)                    # 4 x (2 x 1) / 1
    assert E.need_of(2.0, 1.0, k0=1) == pytest.approx(2.0)
    assert np.isinf(E.need_of(0.0, 1.0)) and np.isinf(E.need_of(-0.1, 1.0)) and np.isnan(E.need_of(np.nan, 1.0))
    assert E.need_of(1.0, -0.5) == 0.0
    assert E.lower_bound(4.0, 1.0) == pytest.approx(2.0)
    assert E.need_whole(6.2) == 7 and E.need_whole(7.0) == 7 and np.isinf(E.need_whole(np.inf))
    assert E.within_factor(4, 7.9) and not E.within_factor(4, 8.1) and E.within_factor(np.inf, np.inf)
    assert not E.within_factor(np.inf, 5) and E.within_factor(0, 0) and not E.within_factor(0, 1)
    assert E.four_flies_can_say([5, 6, 7, 8, 30], 6) and not E.four_flies_can_say([5, 6, 7, 30, 30], 6)
    assert E.megamat_name([5, 6, 7], 3.0, [0.1, 0.2]) == 'within reach'
    assert E.megamat_name([5, 6, 8.5], 3.0, [0.1, 0.2]) == 'at the edge'
    assert E.megamat_name([5, 6, 12], 3.0, [0.1, 0.2]) == 'not told by four flies'
    assert E.megamat_name([25, 30], 10.0, [0.1, 0.2]) == 'out of reach'
    assert E.megamat_name([np.inf, 30], 2.0, [-0.1, 0.2]) == 'not told by four flies'
    assert E.megamat_name([np.inf, np.inf], np.inf, [-0.1, 0.0]) == 'no gain with number'
    cur = pd.DataFrame(dict(half=[2, 3], median=[0.5, 0.65]))
    assert E.rises_with_number(cur) is True
    assert E.rises_with_number(cur.iloc[:1]) is None


def test_outcomes_order():
    assert E.outcome(False, 'within reach', {'a': True}) == 'z'
    assert E.outcome(True, 'out of reach', {}) == 'b'
    assert E.outcome(True, 'no gain with number', {}) == 'c'
    assert E.outcome(True, 'within reach', {'apl16/on': True, 'validation2/i': True}) == 'a'
    assert E.outcome(True, 'within reach', {'apl16/on': True, 'validation2/i': False}) == 'd'
    assert E.outcome(True, 'at the edge', {'apl16/on': True}) == 'd'
    assert E.outcome(True, 'not told by four flies', {}) == 'd'
    assert list(E.OUTCOME_ORDER) == ['z', 'b', 'c', 'a', 'd']


# ---------------------------------------------------------------------------
# the reader's path on a planted table (E154's split of planted strength parts)

def planted_table(n_flies=8, members=40, sd_b=0.06, sigma=0.1, seed=3, own_halves=()):
    """A planted reading's table: strength/rate over 2 x `members` odors; each member's row 1 +- B_m on its own two odors
    (B_m = 1 + a planted offset with SD `sd_b`), each fly's row 1 + noise (SD `sigma` per entry); the model rows read
    once ('all') and, for `own_halves`, the same rows saved as each half's own reading. The planted need is
    2 sigma^2 / var(B) (the error is close to sqrt(2) B_m minus the half's noise on the member's two odors)."""
    rng = np.random.default_rng(seed)
    odors = [f'o{i}' for i in range(2 * members)]
    b = rng.normal(size=members)
    b = 1.0 + (b - b.mean()) / b.std(ddof=1) * sd_b
    names = [f'm{i}' for i in range(members)]
    rows = np.ones((members, len(odors)))
    for i in range(members):
        rows[i, 2 * i] += b[i]
        rows[i, 2 * i + 1] -= b[i]
    flies = [f'f{i}' for i in range(n_flies)]
    F = 1.0 + rng.normal(size=(n_flies, len(odors))) * sigma
    halves = ['all'] + [E.sub_name(h) for h in own_halves]
    idx = pd.MultiIndex.from_tuples([(m, 'w', h) for h in halves for m in names], names=['name', 'wiring', 'half'])
    mp = {'strength/rate': pd.DataFrame(np.vstack([rows] * len(halves)), index=idx, columns=odors)}
    fp = {'strength/rate': pd.DataFrame(F, index=flies, columns=odors)}
    planted_need = 2 * sigma ** 2 / float(np.var(b, ddof=1))
    return SimpleNamespace(fly_parts=fp, model_parts=mp, rows=idx, flies=flies, odors=tuple(odors)), names, \
        planted_need


@pytest.fixture
def planted(monkeypatch):
    t, names, need = planted_table(own_halves=[(0, 1), (2, 3)])
    rd = E.Reading('planted', 'planted', 'main', 'kc_soma/planted/on', 'planted', 'planted')
    monkeypatch.setitem(E.READING_BY_NAME, 'planted', rd)
    monkeypatch.setitem(E.SAVED_OWN_OK, 'planted', True)
    monkeypatch.setitem(E.EXTRA_SETS, 'planted_set', (tuple(names), ('w',)))
    orig = E.reading_flies
    monkeypatch.setattr(E, 'reading_flies', lambda r: tuple(t.flies) if r == 'planted' else orig(r))
    saved = dict(E._C)
    E._C[('table', 'planted', 'nine')] = t
    E._C[('saved_halves', 'planted', 'planted_set')] = {(0, 1): 'sub:0-1', (2, 3): 'sub:2-3'}
    yield SimpleNamespace(table=t, names=names, need=need)
    E._C.clear()
    E._C.update(saved)


def test_planted_need_through_the_reader(planted):
    """The planted need returns through `values` (read once, E154's split of the planted parts), `parts_at_two`, the
    curve and the range: the planted need lies within the range of needs with each fly and each pair left out, and the
    estimate is within a quarter of it."""
    p = E.parts_at_two('planted', 'planted_set', 'once')
    assert p['n_draws'] == min(E.N_DRAWS, E.n_divisions(8, 2)) and p['need'] == pytest.approx(planted.need, rel=0.25)
    rg = E.need_range('planted', 'planted_set', 'once')
    assert len(rg) == 8 + 28 and (rg['k0'] == 2).all()
    lo, hi = float(rg['need'].min()), float(rg['need'].max())
    assert lo <= planted.need <= hi
    c = E.curve_rows('planted', 'planted_set', 'once', sizes=[2, 3, 4], views=('strength',))
    assert list(c['half']) == [2, 3, 4] and c['median'].is_monotonic_increasing
    v = E.all_values('planted', 'planted_set')
    assert v.notna().all() and len(v) == len(planted.names)


def test_planted_own_reading_takes_saved_halves(planted):
    """`own_errors` takes a saved half's rows (here the same as read once, so the errors agree) and leaves a half that is
    not saved NaN without reading."""
    a = E.own_errors('planted', 'planted_set', (0, 1), read=False)
    b = E.once_errors('planted', 'planted_set', (0, 1))
    assert np.allclose(a['strength'].to_numpy(), b['strength'].to_numpy())
    missing = E.own_errors('planted', 'planted_set', (4, 5), read=False)
    assert missing['strength'].isna().all()


def test_range_with_three(planted, monkeypatch):
    """Four flies: one left out leaves three, whose parts are taken at halves of 1 (OPEN_POINTS 'range_with_three');
    no pair is left out."""
    t4, names, _ = planted_table(n_flies=4)
    monkeypatch.setattr(E, 'reading_flies', lambda r: tuple(t4.flies))
    E._C[('table', 'planted', 'nine')] = t4
    E._C.pop(('saved_halves', 'planted', 'planted_set'), None)
    for k in [k for k in E._C if isinstance(k, tuple) and k and k[0] in ('once', 'own')]:
        del E._C[k]
    rg = E.need_range('planted', 'planted_set', 'once')
    assert len(rg) == 4 and (rg['k0'] == 1).all() and (rg['n_draws'] == 3).all()


# ---------------------------------------------------------------------------
# the lock, the rulings and the parts' order

def test_lock_records_open_points_and_refuses(tmp_path, monkeypatch):
    ids = [p['id'] for p in E.OPEN_POINTS]
    assert len(ids) == len(set(ids)) and all({'id', 'point', 'code_now', 'alternative'} <= set(p) for p in E.OPEN_POINTS)
    monkeypatch.setitem(E.DIRS, 'results', tmp_path)
    copy = tmp_path / 'E169_lock_copy.json'
    with pytest.raises(PermissionError):
        E.require_lock(copy=copy, shared=tmp_path / 'lock.json')
    copy.write_text('{}\n')
    with pytest.raises(PermissionError):                                # not committed
        E.require_lock(copy=copy, shared=tmp_path / 'lock.json')
    (tmp_path / 'part_s_curves.csv').write_text('x\n')
    assert E.stats_written()


def test_rulings_and_parts_refuse_before_their_records(monkeypatch, tmp_path):
    monkeypatch.setattr(E, 'RULINGS', None)
    with pytest.raises(PermissionError):
        E.part_rulings()
    monkeypatch.setattr(E, 'LOCK_COPY', tmp_path / 'none.json')
    for f in (E.part_s, E.part_v, E.part_k, E.part_m, E.part_o, E.part_score):
        with pytest.raises(PermissionError):
            f()


def test_sets_and_readings_constants():
    s = E.sets()
    assert s['nine'][0] == ('E136:A1', 'E139:F_inhadd1000', 'E139:B_inhadd1000', 'E139:K_inhadd1000',
                            'E141:D1.8_inhadd1000', 'E141:D5.8_inhadd1000', 'E141:N_inhadd1000', 'E141:G_inhadd1000',
                            'E141:S_inhadd1000')
    assert s['nine'][1] == E.T_WIRINGS
    for g in ('grid_a31p4', 'grid_a314', 'grid_a1000'):
        assert len(s[g][0]) == 8 and s[g][1] == E.WIRINGS
    assert 'a1000_k1_b1' in s['grid_a1000'][0] and 'a31p4_k1_b1' in s['grid_a31p4'][0]
    assert E.source_of('grid_a314') == 'grid' and E.source_of('nine') == 'nine' and E.source_of('_family') == 'nine'
    assert set(E.MAIN_READINGS) == {'validation2/k', 'validation2/i', 'validation2/j', 'validation2/all20/scale_per_fly',
                                    'validation2/all20/anchor', 'apl16/on', 'apl16/off'}
    assert set(E.BESIDE_READINGS) == {'cmix', 'kmix'} and not E.SAVED_OWN_OK['apl16/off']
    assert [r for r, *_ in E.TABLE_ROWS] == list(E.MAIN_READINGS[:3]) + list(E.MAIN_READINGS[3:5]) + \
        ['apl16/on', 'apl16/off', 'cmix', 'kmix']
