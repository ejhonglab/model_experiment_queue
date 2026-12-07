"""Tests of experiments/E169_flies_per_half.py (how many flies a soma reading needs to order the calyx) on planted values:
the draws, the consistency and its least, the signal and noise parts and the need (planted flies with a known signal and
noise return the planted need, through the statistics and through the reader's path on a planted table), a planted set
with no signal reading "no gain with number", flies that share noise in pairs, the names and the outcomes' order, and
the lock, the rulings and the parts refusing before their records. No run is read and no model is built."""
import itertools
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


# ---------------------------------------------------------------------------
# the rulings' edits (notes/E169_rulings.md, edit 13)

def test_tied_modes(monkeypatch):
    """megamat's 16 odors take the mode of its somata on 17, all 20 under the anchor rule the mode of a scale per fly;
    each row keeps its own check (ruling check_scope)."""
    own = {'megamat/kc_soma': 'own', 'megamat/kc_soma/no_aa': 'once', 'validation2/all20/scale_per_fly': 'once',
           'validation2/all20/anchor': 'own', 'apl16/on': 'own'}
    monkeypatch.setattr(E, 'read_once_check', lambda r, read=True: dict(reading=r, mode=own[r], passed=own[r] == 'once',
                                                                         diff_a=0.0))
    m = E.modes(['megamat/kc_soma/no_aa', 'validation2/all20/anchor', 'apl16/on']).set_index('reading')
    assert m.loc['megamat/kc_soma/no_aa', 'mode'] == 'own' and m.loc['megamat/kc_soma/no_aa', 'own_mode'] == 'once'
    assert m.loc['megamat/kc_soma/no_aa', 'mode_from'] == 'megamat/kc_soma'
    assert m.loc['validation2/all20/anchor', 'mode'] == 'once' and m.loc['validation2/all20/anchor', 'own_mode'] == 'own'
    assert m.loc['apl16/on', 'mode'] == 'own' and m.loc['apl16/on', 'mode_from'] == 'apl16/on'
    assert m.loc['megamat/kc_soma/no_aa', 'passed'] and not m.loc['validation2/all20/anchor', 'passed']


def test_own_draws(monkeypatch):
    """By own flies, halves of 2 use the draws read once uses; over the nine every other size but the largest takes
    N_OWN_SPLITS_NINE seeded splits whose first N_OWN_SPLITS are the lock's (every division where fewer, the lock's
    first); over the grid the lock's 20 (ruling own_splits_at_largest)."""
    monkeypatch.setattr(E, 'reading_flies', lambda r: tuple(f'f{i}' for i in range(11 if r == 'apl16/on' else 7)))
    monkeypatch.setattr(E, 'largest_own_splits', lambda r: None)
    assert E.draws_at('apl16/on', 2, 'own', 'nine') == E.divisions(11, 2)
    assert E.draws_at('apl16/on', 2, 'own', 'grid_a314') == E.divisions(11, 2)
    nine = E.draws_at('apl16/on', 3, 'own', 'nine')
    assert len(nine) == E.N_OWN_SPLITS_NINE == len(set(nine)) and nine[:E.N_OWN_SPLITS] == E.own_splits(11, 3)
    assert E.draws_at('apl16/on', 3, 'own', 'grid_a1000') == E.own_splits(11, 3)
    assert E.draws_at('apl16/on', 3, 'once', 'nine') == E.divisions(11, 3)
    few = E.draws_at('kmix', 3, 'own', 'nine')                       # 70 divisions of 7 flies into 3 and 3
    assert len(few) == E.n_divisions(7, 3) == len(set(few)) and few[:E.N_OWN_SPLITS] == E.own_splits(7, 3)
    assert set(few) == set(E.all_divisions(7, 3))


def test_largest_own_splits_are_the_tables():
    """At the largest half over the nine the own draws are E150's and E151's splits where they are two halves of
    that size (the six's 10, set i's 35, all 20's 200), not the APL16 control flies' 5 and 6."""
    assert len(E.largest_own_splits('validation2/k')) == 10 and len(E.largest_own_splits('validation2/i')) == 35
    assert len(E.largest_own_splits('validation2/all20/scale_per_fly')) == 200
    assert E.largest_own_splits('apl16/on') is None


def test_part_h_by_fly_returns_the_planted_need():
    """Flies of two recordings sharing all their noise: by recording the need is low, by fly (2k flies, one
    recording each) the planted need returns (part H)."""
    planted = E.NEED_FACTOR * 6.0
    rec, fly = [], []
    groups = [[2 * f, 2 * f + 1] for f in range(8)]
    by_fly = E.draws_by_fly(groups, 2, E.N_DRAWS)
    assert all(len({x // 2 for x in a + b}) == 4 for a, b in by_fly)     # four different flies, one recording each
    for i in range(4):
        X = E._paired_recordings(np.random.default_rng([5, i]), 8, 300, 6.0, 1.0)
        rec.append(E.need_of(*E.signal_noise(*E._means(X, E.divisions(16, 2)))))
        fly.append(E.need_of(*E.signal_noise(*E._means(X, by_fly))))
    assert np.median(fly) == pytest.approx(planted, rel=0.25)
    assert np.median(rec) < 0.8 * planted


def test_fly_groups():
    groups = E.fly_groups('apl16/on')
    assert sum(len(g) for g in groups) == 11 and len(groups) == 8 and sum(len(g) == 2 for g in groups) == 3
    assert E.h_sizes('apl16/on') == [2, 3, 4]
    tnt = E.fly_groups('apl16/off')
    assert len(tnt) == 7 and sum(len(g) == 2 for g in tnt) == 1 and E.h_sizes('apl16/off') == [2, 3]


def test_megamat_both_ways(planted, monkeypatch):
    """Megamat's parts read once and by own pairs (here the saved own pairs are the rows read once, so both ways
    agree), the lower bound from the values against all the flies, and a single fly's own reading that cannot be made
    read once and marked (ruling range_with_three)."""
    t4, names, _ = planted_table(n_flies=4, own_halves=list(itertools.combinations(range(4), 2)))
    monkeypatch.setattr(E, 'reading_flies', lambda r: tuple(t4.flies))
    E._C[('table', 'planted', 'nine')] = t4
    E._C[('saved_halves', 'planted', 'planted_set')] = {tuple(h): E.sub_name(h)
                                                        for h in itertools.combinations(range(4), 2)}
    for k in [k for k in E._C if isinstance(k, tuple) and k and k[0] in ('once', 'own')]:
        del E._C[k]
    monkeypatch.setattr(E, 'member_runs', lambda *a, **k: (_ for _ in ()).throw(RuntimeError('no run')))
    out = {}
    for mode in ('once', 'own'):
        c, rec, rg = E._megamat_parts('planted', 'planted_set', mode, [])
        out[mode] = rec
        assert len(rg) == 4 and (rg['k0'] == 1).all()
    assert out['own']['need'] == pytest.approx(out['once']['need'])
    assert out['own']['lower_bound'] == pytest.approx(out['once']['lower_bound'])
    assert out['own']['single_fly_once'] and rg['fallback_once'].all()
    assert np.isfinite(out['once']['need_k1_all'])


def test_four_of_record():
    pk = pd.DataFrame(dict(reading=['validation2/i', 'validation2/all20/scale_per_fly', 'apl16/on', 'apl16/off',
                                    'validation2/all20/anchor', 'apl16/on'],
                           set=['nine'] * 5 + ['grid_a314'], four_flies_can_say=[True, True, True, True, False, False]))
    f = E.four_of_record(pk)
    assert f == {r: True for r in E.K_RECORD}                              # the anchor rule and the grid enter nothing
    assert E.outcome(True, 'within reach', f) == 'a'
    f2 = E.four_of_record(pk.iloc[1:])
    assert f2['validation2/i'] is False and E.outcome(True, 'within reach', f2) == 'd'


def test_planted_reading_and_paired():
    """Part planted's reading of one planting returns the planted need for ideal flies and gives every name."""
    X = E._planted_flies(np.random.default_rng(3), 11, 300, 3.0)
    r = E.planted_reading(X, True)
    assert r['need'] == pytest.approx(E.NEED_FACTOR * 3.0, rel=0.25)
    assert r['follows'] in (True, False) and r['rises'] in (True, False) and r['four'] in (True, False)


# ---------------------------------------------------------------------------
# the rulings before part M (notes/E169_rulings.md, 'Before part M: two questions of reading', edit 6)

def test_need_by_size_returns_the_planted_need():
    """Ideal flies: the need from the parts taken at each size returns the planted need at every size."""
    planted = E.NEED_FACTOR * 3.0
    X = planted_flies(10, 300, 1.0, 3.0, seed=11)
    c = curve_of(X, [2, 3, 4, 5]).assign(reading='planted', set='s', mode='once')
    rows = pd.DataFrame(E.need_by_size_rows(c))
    assert list(rows['half']) == [2, 3, 4, 5]
    assert all(abs(x / planted - 1) < 0.25 for x in rows['need'])
    rr = pd.DataFrame(E.need_ratio_rows(rows))
    assert rr['ratio_largest_over_two'].iloc[0] == pytest.approx(rows['need'].iloc[-1] / rows['need'].iloc[0])


def _planted_both_ways(monkeypatch, extra: float, n: int = 8, members: int = 300):
    """Planted readings for `both_ways_rows`: read once, a half's value is its flies' mean of X; by own flies, of
    X + Y, Y each fly's own extra noise of variance `extra` (a reading whose noise is planted larger)."""
    X = planted_flies(n, members, 1.0, 3.0, seed=21)
    Y = np.random.default_rng(22).normal(size=X.shape) * math.sqrt(extra)

    def values(reading, set_name, halves, mode, views=('strength',), read=True):
        Z = X if mode == 'once' else X + Y
        va = np.array([Z[list(a)].mean(axis=0) for a, _ in halves])
        vb = np.array([Z[list(b)].mean(axis=0) for _, b in halves])
        return {v: (va, vb) for v in views}

    monkeypatch.setattr(E, 'values', values)
    monkeypatch.setattr(E, 'reading_flies', lambda r: tuple(f'f{i}' for i in range(n)))


def test_both_ways_agree_and_return_the_planted_ratio(monkeypatch):
    _planted_both_ways(monkeypatch, 0.0)
    rows, rg = E.both_ways_rows('planted', 'once', 'nine')
    a, b = rows
    assert a['mode'] == 'once' and a['of_record'] and not b['of_record']
    assert a['need'] == pytest.approx(b['need']) and a['need_own_over_once'] == pytest.approx(1.0)
    assert a['n_draws'] == b['n_draws'] == min(E.N_DRAWS, E.n_divisions(8, 2)) and a['n_dropped'] == 0
    assert set(rg['mode']) == {'once', 'own'} and len(rg) == 2 * (8 + 28)
    _planted_both_ways(monkeypatch, 3.0)
    rows, _ = E.both_ways_rows('planted', 'own', 'nine')
    assert rows[0]['need_own_over_once'] == pytest.approx((3.0 + 3.0) / 3.0, rel=0.25)
    assert rows[1]['of_record'] and rows[1]['mode'] == 'own'


def test_a_pair_that_cannot_be_read_is_dropped_from_both_modes(monkeypatch):
    _planted_both_ways(monkeypatch, 0.0)
    draws = E.divisions(8, 2)
    holding = sum(1 for a, b in draws if (0, 1) in (tuple(a), tuple(b)))
    assert holding > 0
    rows, rg = E.both_ways_rows('planted', 'once', 'nine', exclude={(0, 1)})
    for r in rows:
        assert r['n_dropped'] == holding and r['n_draws'] == len(draws) - holding and r['n_unreadable'] == 1
    assert (rg['n_dropped'] >= 0).all() and (rg[rg['left_out'] == '2']['n_dropped'] > 0).all()


def test_e_three_classes():
    pv = pd.DataFrame(dict(reading=list(E.E_READINGS) + ['validation2/all20/anchor'], set='nine',
                           follows_rule=[True, False, True, np.nan, False, False, True],
                           rises_with_number=[False, True, False, True, False, False, True]))
    e = E.e_classes(pv)
    assert e['follows_rule']['yes'] == ['validation2/k', 'validation2/j']
    assert e['follows_rule']['not read'] == ['validation2/all20/scale_per_fly']
    assert len(e['follows_rule']['no']) == 3 and len(e['rises_with_number']['yes']) == 2
    assert sum(len(v) for v in e['follows_rule'].values()) == 6                      # the anchor rule is beside


def test_rulings_m_refuses_after_part_m(monkeypatch, tmp_path):
    monkeypatch.setitem(E.DIRS, 'results', tmp_path)
    monkeypatch.setattr(E, 'require_lock', lambda *a, **k: dict(sha256='x'))
    monkeypatch.setattr(E, 'require_identity', lambda lock: {})
    monkeypatch.setattr(E, 'require_rulings', lambda: dict(sha256='y'))
    (tmp_path / 'part_m_parts.csv').write_text('x\n')
    with pytest.raises(PermissionError):
        E.part_rulings_m()


def test_parts_refuse_before_the_second_record(monkeypatch, tmp_path):
    monkeypatch.setattr(E, '_require_all', lambda: (dict(sha256='x'), dict(sha256='y')))
    monkeypatch.setattr(E, 'RULINGS_BEFORE_M_COPY', tmp_path / 'none.json')
    for f in (E.part_b, E.part_m, E.part_o, E.part_score):
        with pytest.raises(PermissionError):
            f()
