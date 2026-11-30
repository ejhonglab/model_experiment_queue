"""Tests of experiments/E154_level_margins.py (E154's steps 2 and 5) on planted values (no simulation, no shared
data)."""
import itertools
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E154_level_margins as L
from kcq import population_fit as PF

S, E153m, B, P = L.S, L.E153m, L.B, L.P
T, W8 = L.T_WIRINGS, S.WIRINGS
_NO_RISE = L.no_rise_highest


def _table(rng, n_units, col_counts, nan_cells=()):
    """A planted table of responders with the given number of responders per odor (units drawn at random)."""
    X = np.zeros((n_units, len(col_counts)))
    for j, c in enumerate(col_counts):
        X[rng.choice(n_units, c, replace=False), j] = 1.0
    for i, j in nan_cells:
        X[i, j] = np.nan
    return X


# ---------------------------------------------------------------------------
# the shuffle

def test_shuffle_keeps_both_margins_and_is_deterministic():
    rng = np.random.default_rng(0)
    X = _table(rng, 40, (12, 5, 9, 3, 20, 7), nan_cells=((0, 1), (3, 4), (7, 0)))
    D = np.isfinite(X)
    Y0 = np.where(D, X, 0) > 0.5
    sh = L.margin_shuffle(X, n=30, seed=5, keep=True)
    assert len(sh.tables) == 30 and len(sh.levels) == 30
    for Y in sh.tables:
        assert np.array_equal(Y.sum(axis=0), Y0.sum(axis=0)) and np.array_equal(Y.sum(axis=1), Y0.sum(axis=1))
        assert not (Y & ~D).any()                       # a cell a unit was not given stays missing
    assert any(not np.array_equal(Y, Y0) for Y in sh.tables)
    again = L.margin_shuffle(X, n=30, seed=5)
    assert np.array_equal(again.expected, sh.expected, equal_nan=True) and np.array_equal(again.levels, sh.levels)
    other = L.margin_shuffle(X, n=30, seed=6)
    assert not np.array_equal(other.levels, sh.levels)
    assert sh.n_trades == sh.burn_in + 30 * sh.thin and sh.burn_in == L.BURN_PER_ODOR * 6
    assert L.table_seed('cmix', 'family', 'P3') == L.table_seed('cmix', 'family', 'P3')
    assert L.table_seed('cmix', 'family', 'P3') != L.table_seed('cmix', 'family', 'P4')
    with pytest.raises(ValueError):
        L.margin_shuffle(np.array([[0.5, 1.0], [0.0, 1.0]]))


def _exact_uniform(rows, cols):
    """Every 0/1 table with the given row and column sums."""
    m = len(cols)
    per_row = [list(itertools.combinations(range(m), k)) for k in rows]
    out = []
    for choice in itertools.product(*per_row):
        X = np.zeros((len(rows), m))
        for i, c in enumerate(choice):
            X[i, list(c)] = 1.0
        if np.array_equal(X.sum(axis=0), cols):
            out.append(X)
    return out


def test_shuffle_mixes_to_the_uniform_distribution():
    """On a table small enough to list every table with its margins, the chain's mean level is the exact uniform mean
    and every table is visited about equally often."""
    from scipy import stats
    rows, cols = (2, 1, 1, 2, 1), np.array([2, 2, 2, 1])
    tabs = _exact_uniform(rows, cols)
    assert len(tabs) == 117
    exact = np.mean([L.level_of(X) for X in tabs])
    exact_pairs = np.mean([PF.cosine_pairs(X) for X in tabs], axis=0)
    X0 = tabs[0]
    n = 4000
    sh = L.margin_shuffle(X0, n=n, seed=1, keep=True)
    se = np.std(sh.levels) / np.sqrt(n)
    assert abs(sh.level - exact) < 5 * se + 1e-12
    assert np.allclose(sh.expected, exact_pairs, atol=0.02)
    codes = {X.tobytes(): i for i, X in enumerate(t.astype(float) for t in tabs)}
    counts = np.zeros(len(tabs))
    for Y in sh.tables:
        counts[codes[Y.astype(float).tobytes()]] += 1
    assert (counts > 0).all()                           # every table with the margins is reached
    assert stats.chisquare(counts).pvalue > 1e-3        # about equally often
    assert abs(sh.autocorr1) < 0.2


def test_level_is_all_margins_when_every_odor_has_as_many_responders():
    """With every odor's number of responders equal, the shared responders summed over the pairs are fixed by the
    units' numbers of odors, and so is the level: the level beyond the margins is 0."""
    rng = np.random.default_rng(2)
    X = _table(rng, 60, (15,) * 6)
    sh = L.margin_shuffle(X, n=50, seed=3, keep=True)
    assert np.allclose(sh.levels, L.level_of(X), rtol=0, atol=1e-12)
    assert L.level_of(X) - sh.level == pytest.approx(0.0, abs=1e-12)
    k = X.sum(axis=1)
    for Y in [X] + [t.astype(float) for t in sh.tables]:
        C = Y.T @ Y
        assert C[np.triu_indices(6, 1)].sum() == pytest.approx(np.sum(k * (k - 1) / 2))
    st = L.table_stats(X)
    assert st['shared_per_pair'] == pytest.approx(np.sum(k * (k - 1) / 2) / 15)
    assert st['rate'] == pytest.approx(0.25) and st['breadth'] == pytest.approx(k[k >= 1].mean())


# ---------------------------------------------------------------------------
# the split and the class

def _obs_exp(X, seed):
    return PF.cosine_pairs(X), L.margin_shuffle(X, n=60, seed=seed).expected


def _reading_class(model_tables, fly_tables):
    """Planted settings' class at a planted reading: {name: [tables per wiring]} and the flies' tables."""
    FO = np.array([_obs_exp(X, 100 + i)[0] for i, X in enumerate(fly_tables)])
    FE = np.array([_obs_exp(X, 100 + i)[1] for i, X in enumerate(fly_tables)])
    mu, mu_e, unit = PF._nanmean_rows(FO), PF._nanmean_rows(FE), PF._one_fly_unit(FO)
    summ = []
    for j, (nm, tabs) in enumerate(model_tables.items()):
        rows = []
        for w, X in enumerate(tabs):
            o, e = _obs_exp(X, 10 * j + w)
            rows.append(L.margins_split(o, e, mu, mu_e, unit))
        summ.append(dict(name=nm, **L.setting_summary(pd.DataFrame(rows))))
    return L.breadths_class(pd.DataFrame(summ)), pd.DataFrame(summ)


def test_margins_split_adds_up():
    rng = np.random.default_rng(4)
    o, e, mu, me = rng.uniform(0.3, 0.9, (4, 10))
    o[2], mu[5] = np.nan, np.nan
    e[2] = np.nan
    sp = L.margins_split(o, e, mu, me, 0.2)
    ok = np.isfinite(o) & np.isfinite(mu)
    assert sp['n_pairs'] == ok.sum() == 8
    assert sp['level'] == pytest.approx(np.mean(o[ok] - mu[ok]) / 0.2)
    assert sp['margins'] + sp['rest'] == pytest.approx(sp['level'])
    s = L.setting_summary(pd.DataFrame([sp, dict(sp, level=2 * sp['level'], margins=sp['margins'])]))
    assert s['ml'] + np.mean([sp['rest'] * sp['level'], (2 * sp['level'] - sp['margins']) * 2 * sp['level']]) == \
        pytest.approx(s['l2'])
    with pytest.raises(ValueError):                     # an expected distance missing where one is observed
        L.margins_split(o, np.where(np.arange(10) == 0, np.nan, e), mu, me, 0.2)


def test_the_level_is_breadths_true_on_tables_whose_level_is_all_margins():
    rng = np.random.default_rng(5)
    flies = [_table(rng, 80, (20,) * 6) for _ in range(4)]
    model = {f's{k}': [_table(rng, 120, (c,) * 6) for _ in range(2)] for k, c in enumerate((8, 15, 25, 35, 50, 70))}
    cls, summ = _reading_class(model, flies)
    assert np.allclose(summ['rest'], 0.0, atol=1e-12) and np.allclose(summ['share'], 1.0)
    assert cls['rho'] == pytest.approx(1.0) and cls['holds'] is True and cls['cls'] == "the level is breadth's"
    assert L.breadths_class(summ, identity_ok=False)['cls'] == 'no class (identity failed)'


def test_the_level_is_breadths_false_on_tables_with_one_margin_and_many_levels():
    """Settings with the same margins and different co-responses: their levels differ, the levels expected from the
    margins do not, so the margins' share is near 0."""
    rng = np.random.default_rng(6)
    n, groups = 120, ((0, 1), (2, 3), (4, 5))
    base = np.zeros((n, 6))
    for i in range(n):
        g = groups[i % 3]
        base[i, list(g)] = 1.0 if i % 2 == 0 else 0.0
        if i % 2:
            base[i, g[0]] = 1.0
    model = {}
    for k, trades in enumerate((0, 1, 3, 8, 20, 400)):
        sh = L.margin_shuffle(base, n=2, seed=k, burn_in=trades, thin=1, keep=True)
        model[f's{k}'] = [sh.tables[0].astype(float) if trades else base, sh.tables[1].astype(float)]
    mid = L.margin_shuffle(base, n=4, seed=99, burn_in=6, thin=3, keep=True)
    flies = [t.astype(float) for t in mid.tables]
    cls, summ = _reading_class(model, flies)
    assert abs(summ['margins']).max() < 0.25 * abs(summ['level']).max()
    assert cls['median_share'] < L.BREADTHS_SHARE and cls['holds'] is False
    assert cls['cls'] == "the level is not breadth's"


def test_outcome_e():
    def rd(m, held):
        out = {L.MEGAMAT_SOMA: dict(holds=m, cls='x', rho=0.9, median_share=0.7)}
        out.update({r: dict(holds=h, cls='x', rho=0.9, median_share=0.7) for r, h in zip(L.STEP2_HELDOUT, held)})
        return out
    assert L.outcome_e(rd(True, (True, True, False, False)))[0] == ['e']
    assert L.outcome_e(rd(True, (True, False, False, False)))[0] == []
    assert 'does not hold' in L.outcome_e(rd(False, (True, True, True, True)))[1]
    assert 'undecided' in L.outcome_e(rd(None, (True, True, True, True)))[1]
    assert 'undecided' in L.outcome_e(rd(True, (True, None, False, False)))[1]


# ---------------------------------------------------------------------------
# step 2's tables on a planted reading

def _planted_reading(rng, odors=('o1', 'o2', 'o3', 'o4', 'o5'), names=('family', 'x', 'y'), n_flies=4):
    """A planted held-out reading built from tables of responders: its Table (the flies' parts and the model's rows,
    as the saved parts hold them) and the tables themselves."""
    pairs = PF.odor_pairs(list(odors))
    fly_t = {f'f{i}': _table(rng, 50, rng.integers(3, 20, len(odors))) for i in range(n_flies)}
    mod_t = {(n, w): _table(rng, 90, rng.integers(5, 40, len(odors))) for n in names for w in W8}

    def parts(X):
        V = pd.DataFrame(X * rng.uniform(1, 3, X.shape), columns=list(odors))
        pop = PF.Population(V, pd.DataFrame(X, columns=list(odors)))
        return PF.population_views(pop, list(odors), parts=['strength/rate', 'strength/mean', 'sharing/who',
                                                            'sharing/how_strongly'])
    fv = {f: parts(X) for f, X in fly_t.items()}
    mv = {k: parts(X) for k, X in mod_t.items()}
    qs = ('strength/rate', 'strength/mean', 'sharing/who', 'sharing/how_strongly')
    fp = {q: pd.DataFrame([fv[f][q].to_numpy() for f in fly_t], index=list(fly_t),
                          columns=list(odors) if q.startswith('strength') else pairs) for q in qs}
    idx = pd.MultiIndex.from_tuples([(n, w, 'all') for (n, w) in mod_t], names=['name', 'wiring', 'half'])
    mp = {q: pd.DataFrame([mv[k][q].to_numpy() for k in mod_t], index=idx, columns=fp[q].columns) for q in qs}
    t = P.Table(fly_parts=fp, model_parts=mp, rows=idx, flies=list(fly_t), odors=tuple(odors))
    return t, fly_t, mod_t


def test_step2_tables_on_a_planted_reading(monkeypatch):
    rng = np.random.default_rng(7)
    t, fly_t, mod_t = _planted_reading(rng)
    monkeypatch.setattr(P, 'table_of', lambda reading: t)
    monkeypatch.setattr(P, 'reading_odors', lambda reading: tuple(t.odors))
    monkeypatch.setattr(L, 'SETTINGS', ('family', 'x', 'y'))
    S._C.clear()
    metas, longs = [], []
    for f, X in fly_t.items():
        m, lg = L._shuffle_rows('cmix', 'fly', f, '', X)
        metas.append(m)
        longs.append(lg)
    for (n, w), X in mod_t.items():
        if w in T:
            m, lg = L._shuffle_rows('cmix', 'setting', n, w, X)
            metas.append(m)
            longs.append(lg)
    tabs, pairs = pd.DataFrame(metas), pd.concat(longs, ignore_index=True)
    levels, margins, flies, by = L.step2_tables(tabs, pairs, readings=('cmix',))
    S._C.clear()
    c = by['cmix']
    assert c['identity_ok'] and c['identity_settings_max_abs_diff'] <= 1e-12
    assert c['identity_flies_max_abs_diff'] <= 1e-12 and c['n_settings'] == 3
    per = levels[levels['wiring'] != 'mean_T']
    assert len(per) == 12 and np.allclose(per['margins'] + per['rest'], per['level'])
    mt = levels[levels['wiring'] == 'mean_T'].set_index('name')
    assert set(mt.index) == {'family', 'x', 'y'}
    assert np.allclose(mt['share'], mt['margins_times_level'] / mt['level_sq'])
    assert set(margins['kind']) >= {'class', 'across_flies', 'how_strongly'}
    assert len(flies) == 4 and np.allclose(flies['level'], flies['disco_fly_level'], atol=1e-12)
    assert np.allclose(flies['level_vs_others'], flies['disco_fly_split_level'], atol=1e-12)
    for df in (levels, margins, flies):
        assert df['key'].is_unique and all(str(k).isascii() for k in df['key'])


# ---------------------------------------------------------------------------
# step 5 on planted values

def _ptable(n_flies=4, odors=('o1', 'o2', 'o3', 'o4'), names=('family', 'x', 'y'), halves=('all', 'sub:0-1', 'sub:2-3'),
            seed=0):
    rng = np.random.default_rng(seed)
    pairs = [f'{a}|{b}' for a, b in itertools.combinations(odors, 2)]
    cols = {'strength/rate': list(odors), 'strength/mean': list(odors), 'sharing/who': pairs,
            'sharing/how_strongly': pairs, 'breadth/bins': ['0', '1', '2_3', '4plus']}
    flies = [f'f{i}' for i in range(n_flies)]
    fp = {q: pd.DataFrame(rng.uniform(0.2, 2.0, (n_flies, len(c))), index=flies, columns=c) for q, c in cols.items()}
    idx = pd.MultiIndex.from_tuples([(n, w, h) for n in names for w in W8 for h in halves],
                                    names=['name', 'wiring', 'half'])
    mp = {q: pd.DataFrame(rng.uniform(0.2, 2.0, (len(idx), len(c))), index=idx, columns=c) for q, c in cols.items()}
    return P.Table(fly_parts=fp, model_parts=mp, rows=idx, flies=flies, odors=tuple(odors))


@pytest.mark.parametrize('weights', [np.array([0.5, 0.5, 0.0, 0.0]), np.array([2 / 3, 1 / 3, 0.0, 0.0]),
                                     np.full(4, 0.25)])
def test_draw_columns_reproduce_disco_split(weights):
    t = _ptable()
    mp = E153m._rows_of(t, 'sub:0-1', None, T)
    want = S.part_split(t.fly_parts, mp, t.odors, fly_weights=weights, whole=True)
    got = L.draw_columns(t, mp, weights[None, :], L.SPLIT_COLUMNS, chunk=1)
    for c in L.SPLIT_COLUMNS:
        assert np.allclose(got[c][0], want[c].to_numpy(), rtol=0, atol=1e-12), c
    for g in L.GATES:
        assert np.allclose(L.gate_of_columns(got, g)[0], S.gate_error(want, g).to_numpy(), rtol=0, atol=1e-12), g
    # under E153's gates the columns give E153's `draw_errors`
    for g in S.G3.GATES:
        e = E153m.draw_errors(t, mp, weights[None, :], S.G3.gate_views(g))[0]
        assert np.allclose(L.gate_of_columns(got, g)[0], e, rtol=0, atol=1e-12)


def test_megamat_draws_match_e153_and_disco(monkeypatch):
    tabs = {st: [_ptable(seed=i)] for i, st in enumerate(S.STAGES)}
    monkeypatch.setattr(S.G3, '_split', lambda st: {'a': (0, 1), 'b': (2, 3)})
    names = ['family', 'x', 'y']
    mine = L.megamat_draws('b', names, gates=list(L.GATES), n_boot=30, tables=tabs)
    for g in S.G3.GATES:
        theirs = E153m.megamat_draw_values(g, 'b', names, n_boot=30, tables=tabs)
        assert np.allclose(mine[g], theirs, rtol=0, atol=1e-12, equal_nan=True)
    one = L.megamat_draws('b', names, gates=list(L.GATES), identity=True, tables=tabs)
    for g in L.GATES:
        per = []
        for st in S.STAGES:
            t = tabs[st][0]
            mp = E153m._rows_of(t, 'sub:2-3', None, T)
            per.append(S.gate_error(S.part_split(t.fly_parts, mp, t.odors, fly_weights=np.array([0, 0, 0.5, 0.5]),
                                                 whole=True), g))
        E = pd.Series(np.sqrt(np.mean([x.to_numpy() ** 2 for x in per], axis=0)), index=per[0].index)
        want = [np.mean([E[(n, w)] for w in T]) for n in names]
        assert np.allclose(one[g][0], want, rtol=0, atol=1e-12), g


def _values(changes=None, spread=0.01):
    def jit(w):
        return spread * (W8.index(w) - 3.5) / 2.45
    panels = {}
    for r in L.HELDOUT_READINGS:
        v = {(L.FAMILY, w): 1.0 + jit(w) for w in W8}
        for n in L.SETS['all']:
            d = ((changes or {}).get(r) or {}).get(n, 0.0)
            v.update({(n, w): 1.0 + jit(w) + d for w in W8})
        panels[r] = v
    mega = {h: {k: {} for k in ('stage', 'downstream') + tuple(S.STAGES)} for h in 'ab'}
    return B.Values(mega=mega, panels=panels, guard={r: None for r in panels}, parted=())


def test_step5_agreement_rows_and_read_once():
    rng = np.random.default_rng(0)
    names = list(L.SETS['all'])
    base = np.arange(len(names), dtype=float)

    def mfn(h, nm, gates, n_boot=L.N_BOOT, identity=False):
        return {g: base[None, :] + (0 if identity else rng.normal(0, 0.5, (n_boot, len(base)))) for g in gates}

    def hfn(r, nm, kind, gates, n_boot=L.N_BOOT, identity=False):
        k = 1 if identity else (n_boot if kind == 'resamples' else 6)
        sign = -1.0 if r == 'apl16/off' else 1.0
        return {g: sign * base[None, :] + (0 if identity else rng.normal(0, 0.5, (k, len(base)))) for g in gates}
    ag = L.step5_agreement(('validation2/k',), n_boot=40, megamat_fn=mfn, heldout_fn=hfn)
    n_r = len(L.HELDOUT_READINGS)
    assert len(ag) == len(L.GATES) * 2 * (2 * n_r + n_r * (n_r - 1) // 2)
    x = ag[(ag['kind'] == 'megamat') & (ag['gate'] == 'strength_pattern') & (ag['set'] == 'nine')]
    assert set(x.loc[x['reading'] != 'apl16/off', 'agreement']) == {'agree'}
    assert set(x.loc[x['reading'] == 'apl16/off', 'agreement']) == {'oppose'}
    assert x['wording'].iloc[0] == S.wording('agree', 'strength_pattern')
    assert set(ag.loc[ag['reading'] == 'validation2/k', 'draws_b']) == {'halves'}
    ro = ag[ag['gate'] == 'strength_breadth']
    assert ro['agreement'].isna().all() and ro['read_once'].all() and (ro['n_draws'] == 0).all()
    assert np.isfinite(ro['rho']).all()
    h = ag[(ag['kind'] == 'heldout') & (ag['reading_a'] == 'apl16/on') & (ag['reading'] == 'apl16/off')]
    assert h['same_panel'].all() and set(h.loc[h['gate'] == 'strength', 'agreement']) == {'oppose'}
    assert ag['key'].is_unique and all(str(k).isascii() for k in ag['key'])


def _rec(found_a=True, found_b=True, picks=('E136:A1', 'E136:A1')):
    return {'strength_pattern': dict(picks={'a': picks[0], 'b': picks[1]}, found={'a': found_a, 'b': found_b},
                                     found_wording={'a': 'w', 'b': 'w'}, worse={'a': [], 'b': []},
                                     picks_differ=picks[0] != picks[1])}


def _agree(cls='agree', bad=None):
    rows = []
    for h in L.HALVES:
        for r in L.HELDOUT_READINGS:
            rows.append(dict(kind='megamat', gate='strength_pattern', set='nine', half=h, reading=r,
                             agreement='unrelated' if (h, r) == bad else cls))
    return pd.DataFrame(rows)


def test_outcome_h_and_the_settings_without_a_rise():
    ch = {r: {n: (0.05 + 0.01 * i if n in L.NO_RISE else -0.01) for i, n in enumerate(L.SETS['nine'])}
          for r in L.HELDOUT_READINGS}
    vals = {'strength_pattern': _values(ch)}
    ms = {'strength_pattern': {h: pd.Series({n: (1.1 if n in L.NO_RISE else 1.0) for n in L.NINE})
                               for h in ('all', 'a', 'b')}}
    nr = L.no_rise_highest(vals, gates=['strength_pattern'], megamat_soma=ms)
    assert nr['strength_pattern']['at_every_soma_reading'] is True
    assert set(nr['strength_pattern']['readings']['cmix']['top3']) == set(L.NO_RISE)
    letters, text = L.outcome_h(_rec(), _agree(), nr)
    assert letters == ['h'] and 'three highest' in text
    assert L.outcome_h(_rec(found_b=False), _agree(), nr)[0] == []
    letters, text = L.outcome_h(_rec(), _agree(bad=('b', 'cmix')), nr)
    assert letters == [] and 'cmix against half b' in text
    assert L.outcome_h(_rec(), _agree(bad=('a', 'kmix')), nr)[0] == ['h']     # the kiwi mixtures are beside
    ms2 = {'strength_pattern': dict(ms['strength_pattern'], all=pd.Series({n: 1.0 for n in L.NINE}))}
    nr2 = L.no_rise_highest(vals, gates=['strength_pattern'], megamat_soma=ms2)
    assert nr2['strength_pattern']['at_every_soma_reading'] is False


def _record(table='E139', arm='F_inhadd314', name='E139:F_inhadd314'):
    cmp = dict(complete=True, change=-0.1, se=0.01, spread=0.02)
    rec = dict(megamat=cmp, stages={s: cmp for s in S.STAGES}, panels={k: cmp for k in B.HOLDS_PANELS},
               panels_beside={k: cmp for k in B.BESIDE_PANELS}, cls='holds', reasons=[])
    return B.ClassRecord(table, arm, name, name, tuple(T), 'b', rec)


def test_step5_carries_take_a_missing_low_from_the_ladder(tmp_path):
    res = tmp_path / 'results'
    d = res / 'E139_normalization_ladder'
    d.mkdir(parents=True)
    pd.DataFrame([dict(variant='F_inhadd314', wiring=w, e102_low_on=0.011, e102_low_off=0.046,
                       e102_low_off_over_on=4.44, e102_low_flies_on=0.0499, e102_low_flies_off=0.114,
                       e102_low_class_on='further', e102_low_class_off='about the same') for w in T]).to_csv(
        d / 'step0_e102_ladder.csv', index=False)
    cr, other = _record(), _record('E139', 'K_inhadd1000', 'E139:K_inhadd1000')
    rows = pd.DataFrame([dict(gate=g, table=c.table, arm=c.arm, cls=k) for g, c, k in
                         (('strength', cr, 'holds'), ('strength_pattern', cr, 'holds'),
                          ('pattern', other, 'holds'), ('level', other, 'megamat only'))])
    df = L.step5_carries(rows, [cr, other], E153m.Sources(results=res))
    assert df['gate'].tolist() == ['strength_pattern', 'pattern']
    a = df.set_index('gate')
    assert a.loc['strength_pattern', 'low_on'] == pytest.approx(0.011)
    assert 'step0_e102_ladder.csv' in a.loc['strength_pattern', 'low_source']
    assert a.loc['strength_pattern', 'low_class_on'] == 'further'
    assert str(a.loc['pattern', 'low_source']).startswith(E153m.MISSING)     # not on the ladder: stays missing
    assert a.loc['strength_pattern', 'wording'] == 'would hold under strength with the pattern of sharing'
    assert a.loc['pattern', 'gate_name'] == S.GATE_NAMES['pattern']
    assert df['key'].is_unique and all(str(k).isascii() for k in df['key'])


def test_step5_picks_under_the_new_gates_word_their_classes():
    mm = {}
    for g in L.GATES:
        for h in 'ab':
            v = pd.Series({n: 1.0 for n in L.NINE})
            v[L.FAMILY] = 1.1
            v[L.NINE[1]] = 0.9
            mm[(g, h)] = v
    gv = {g: _values() for g in L.GATES}
    rows = [dict(gate=g, table='E139', arm=f'arm{i}', name=n, cls='holds' if i == 1 else 'megamat only')
            for g in L.GATES for i, n in enumerate(L.NINE)]
    picks, places, rec = L.step5_picks(gv, pd.DataFrame(rows), mm)
    a = picks.set_index(['gate', 'half'])
    assert len(picks) == 2 * len(L.GATES) and a.loc[('strength', 'a'), 'pick_wording'] == 'holds'
    sp = a.loc[('strength_pattern', 'a')]
    assert sp['pick'] == L.NINE[1] and sp['gate_name'] == 'strength with the pattern of sharing'
    assert sp['pick_wording'] == 'would hold under strength with the pattern of sharing'
    assert sp['found_wording'] == S.wording(E153m.FOUND, 'strength_pattern')
    assert a.loc[('level', 'b'), 'pick_wording'] == 'would hold under the level of sharing alone'
    assert rec['strength_level']['found'] == {'a': True, 'b': True}
    assert places['key'].is_unique and picks['key'].is_unique


def test_gate_columns_and_wording():
    assert L.gate_columns(['strength']) == ('strength',)
    assert L.gate_columns(['strength_pattern', 'level']) == ('strength', 'level', 'pattern')
    assert L.gate_columns(L.GATES) == L.SPLIT_COLUMNS
    assert S.wording('agree', 'strength') == 'agree'
    assert S.wording('agree', 'pattern') == 'would be "agree" under the pattern of sharing alone'


def test_check_lock_and_outputs_named():
    lock = dict(gates=list(L.GATES), adopted=L.ADOPTED, soma_readings=[L.MEGAMAT_SOMA] + list(L.STEP2_HELDOUT),
                definitions=dict(margins='the mean level over 200 shuffles that keep ...'),
                classes=dict(level_is_breadths='... is 0.8 or more, and ... is two thirds or more of ...'),
                thresholds=dict(improve_se=float(B._e136().IMPROVE_SE)))
    L.check_lock(lock)
    with pytest.raises(ValueError):
        L.check_lock(dict(lock, gates=list(S.G3.GATES)))
    with pytest.raises(ValueError):
        L.check_lock(dict(lock, definitions=dict(margins='the mean level over 100 shuffles')))
    if S.LOCK_COPY.exists():                      # the committed lock agrees with this module's constants
        L.check_lock(json.loads(S.LOCK_COPY.read_text()))
    assert set(L.OUTPUTS) == {'levels', 'margins', 'flies', 'picks', 'places', 'agreement', 'carries', 'classes',
                              'provenance'}
    assert all(v.isascii() for v in L.OUTPUTS.values())
    assert L.STEP2_HELDOUT == tuple(r for r in S.SOMA_READINGS if not r.startswith('megamat/'))


def test_score_refuses_before_step0(tmp_path, monkeypatch):
    monkeypatch.setitem(S.DIRS, 'results', tmp_path / 'out')
    if hasattr(S, 'require_step0'):
        monkeypatch.setattr(S, 'require_step0', lambda: (_ for _ in ()).throw(RuntimeError('step 0 first')))
    with pytest.raises(RuntimeError):
        L.score_steps_2_5(dict(gates=list(L.GATES), adopted=L.ADOPTED), log=lambda *a: None)


def test_score_steps_2_5_end_to_end_on_planted_values(tmp_path, monkeypatch):
    """The score's whole path on planted values: step 2's tables from planted shuffles, the picks, (h), the agreement
    and the carries, written to a planted results folder."""
    (tmp_path / 'results').mkdir()
    monkeypatch.setitem(S.DIRS, 'results', tmp_path / 'out')
    monkeypatch.setattr(L, 'require_step0', lambda: dict(no_class_records=[], time='planted'))
    recs = [_record('E139', f'a{i}', n) for i, n in enumerate(L.NINE)]
    monkeypatch.setattr(S, 'class_records', lambda tables=None: recs)
    monkeypatch.setattr(S, 'values_under', lambda g, assign=None, src=None: _values())
    rows = [dict(key=f'{cr.key}__{g}', gate=g, table=cr.table, arm=cr.arm, name=cr.name,
                 cls='holds' if cr.name == L.NINE[1] else 'megamat only') for g in L.GATES for cr in recs]
    monkeypatch.setattr(L, 'gate_classes', lambda no_class=(): pd.DataFrame(rows))

    def mse(gate, half, names=None, wirings=T, odors=None):
        v = pd.Series({n: 1.0 + 0.01 * i for i, n in enumerate(L.NINE)})
        v[L.NINE[1]], v[L.FAMILY] = 0.9, 1.1
        return v
    monkeypatch.setattr(S, 'megamat_stage_error', mse)
    rng = np.random.default_rng(0)
    base = np.arange(len(L.SETS['all']), dtype=float)
    monkeypatch.setattr(L, 'megamat_draws', lambda h, names, gates, n_boot=L.N_BOOT, identity=False, **k: {
        g: base[None, :] + (0 if identity else rng.normal(0, 0.5, (n_boot, len(base)))) for g in gates})
    monkeypatch.setattr(L, 'heldout_draws', lambda r, names, kind, gates, n_boot=L.N_BOOT, identity=False, **k: {
        g: base[None, :] + (0 if identity else rng.normal(0, 0.5, (n_boot if kind == 'resamples' else 6, len(base))))
        for g in gates})
    monkeypatch.setattr(E153m, 'read_by_halves', lambda: ('validation2/k',))
    real = E153m.Sources
    monkeypatch.setattr(E153m, 'Sources', lambda: real(results=tmp_path / 'results'))
    ms = {g: {h: pd.Series({n: (1.1 if n in L.NO_RISE else 1.0) for n in L.NINE}) for h in ('all', 'a', 'b')}
          for g in L.GATES}
    monkeypatch.setattr(L, 'no_rise_highest', lambda values: _NO_RISE(values, megamat_soma=ms))
    by = {r: dict(role=L._role(r), holds=(r in (L.MEGAMAT_SOMA, 'cmix', 'apl16/on')), cls='x', rho=0.9,
                  median_share=0.8, identity_ok=True) for r in L.STEP2_READINGS}
    tabs = pd.DataFrame([dict(reading='cmix', kind='setting', name='x', wiring='P3', autocorr1=0.01, n_trades=10)])
    monkeypatch.setattr(L, 'step2_shuffles', lambda jobs=1, log=print: (tabs, pd.DataFrame()))
    lv = pd.DataFrame([dict(key='level_x', reading='cmix')])
    monkeypatch.setattr(L, 'step2_tables', lambda t, p: (lv, lv.rename(columns={}), lv.copy(), by))
    lock = dict(gates=list(L.GATES), adopted=L.ADOPTED, sha256='planted')
    res = L.score_steps_2_5(lock, n_boot=40, log=lambda *a: None)
    assert res['outcomes'] == ['e', 'h'] and res['readings']['e'].startswith('(e) holds')
    assert res['outcome_h'].startswith('(h) holds')
    assert res['classes']['picks']['strength_pattern']['picks'] == {'a': L.NINE[1], 'b': L.NINE[1]}
    out = tmp_path / 'out'
    for k, f in L.OUTPUTS.items():
        assert (out / f).exists(), f
    js = json.loads((out / L.OUTPUTS['classes']).read_text())
    assert js['outcomes'] == ['e', 'h'] and js['lock_sha256'] == 'planted' and js['choices']
    pv = json.loads((out / L.OUTPUTS['provenance']).read_text())
    assert pv['script'] == L.SCRIPT and 'queue_commit' in pv and pv['shuffle_config']['n'] == L.N_SHUFFLES
    for f in ('picks', 'places', 'agreement', 'carries'):
        k = pd.read_csv(out / L.OUTPUTS[f])['key']
        assert k.is_unique and all(str(x).isascii() for x in k)

