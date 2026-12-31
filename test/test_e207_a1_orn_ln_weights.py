"""Tests of experiments/E207_a1_orn_ln_weights.py (E207's amendment a1: the glomeruli's weights in the LN pool's drive) on
planted values: the model's own values return E207's G and the counted weights E208's `run_lobe`, the table and its slopes
against exact runs, planted factors, powers, weights and odor factors recovered, lam's choice blind to the read half and
the read fold, the controls hold what they must, "kept" against each baseline, the lock's refusals, and the lanes with the
score end to end. No model is built and nothing in the shared directory is read or written."""
import dataclasses
import json

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import approx_fprime

from experiments import E135_antennal_lobe_dendrites as AL
from experiments import E207_a1_orn_ln_weights as M
from experiments import E207_antennal_lobe_sensitivity as E207
from experiments import E208_antennal_lobe_terms as L8

SIZE = dict(n_glomeruli=12, n_input=9, n_shared=6, n_odors=17, n_pn_flies=7, n_trials=3)


@pytest.fixture(scope='module', autouse=True)
def small_table():
    """Fewer knots than the lock's."""
    mp = pytest.MonkeyPatch()
    mp.setattr(M, 'N_P', 19)
    mp.setattr(M, 'N_V', 19)
    yield
    mp.undo()


@pytest.fixture(scope='module')
def case():
    c = AL.planted_step1(SIZE, seed=3)
    st = c['stage']
    c['stage'] = AL.PNStage(st.delta, pd.Series(st.spont, index=st.glomeruli), AL.StageParams(dt=0.0025))   # 5 x fewer steps
    odors = list(c['stage'].odors)
    c['lock']['folds'] = [odors[i::3] for i in range(3)]
    rng = np.random.default_rng(4)
    c['profile'] = {g: float(x) for g, x in zip(M.input_names(c['stage']), np.exp(rng.normal(8.0, 0.8, 9)))}
    return c


def _ctx(case, pop=None):
    return AL.Step1(case['stage'], case['pop'] if pop is None else pop, case['orn'], case['orn_partners'],
                    case['partner_names'], case['lock'], n_boot=30, readings=E207.READINGS, verbose=False)


@pytest.fixture(scope='module')
def tables(tmp_path_factory):
    return tmp_path_factory.mktemp('tables')


@pytest.fixture(scope='module')
def fits(case, tables):
    return M.Fits(_ctx(case), case['profile'], tables)


@pytest.fixture(scope='module')
def saved(fits):
    """E207's own G on the planted flies, as its step 1 saves it."""
    cells = E207.Cells(fits.ctx)
    return {n: json.loads(json.dumps(E207._js(E207.run_cross(cells, n, 'G')))) for n in E207.NORM_NAMES}


def _target(case, table, sd=1e-3):
    """Four flies that are an affine map of a table of rates, with next to no noise, on every odor."""
    from data_prep import stage_population_data as D
    gl, odors = case['lock']['glomeruli'], list(case['stage'].odors)
    rng = np.random.default_rng(0)
    x = table.loc[gl, odors].to_numpy()
    rows = [D.long_from_trials(f'f{f}', gl, odors, (0.05 * x + 0.2)[None] + rng.normal(scale=sd, size=(3, *x.shape)))
            for f in range(4)]
    spec = dict(units=D.UNITS_TRIAL, criterion=2.0, window={}, notes=[], recording_site='dendrites (planted)')
    pop = D.population_from_long(AL.PN_KEY, pd.concat(rows, ignore_index=True), spec=spec, trials=True)
    return AL.Target.make(pop, odors, gl)


@pytest.fixture
def planted(case, fits, monkeypatch):
    """A fit to dendrites made at planted terms, at known gains."""
    g = {x: 0.7 + 0.15 * i for i, x in enumerate(case['lock']['glomeruli'])}

    def fit(rung, norm='fitted', **terms):
        t = _target(case, M.run_pool(case['stage'], norm, g, **terms))
        f = M.Fits(fits.ctx, case['profile'])
        monkeypatch.setattr(f, 'real', lambda x: x)
        monkeypatch.setattr(f, 'gains', lambda n, x: g)
        one = f.table(norm, t)
        monkeypatch.setattr(f, 'table', lambda n, x: one)
        return f.fit(norm, rung, t)
    return fit


# the identities

def test_the_models_values_return_e207s_g(fits, saved, monkeypatch):
    st, g = fits.stage, {x: 0.6 + 0.2 * i for i, x in enumerate(fits.gl)}
    for norm in E207.NORM_NAMES:
        own = E207.run_sens(st, E207.NORMS[norm], E207.SensTerms(gains=g))
        for name, kw in M.model_values(fits).items():
            got = M.run_pool(st, norm, g, **kw)
            if name != 'c = 1':
                pd.testing.assert_frame_equal(got, own, check_exact=True)
            assert E207._max_diff(got, own) <= E207.IDENTITY_TOL_HZ
    r = M.identities(fits, {'fitted': saved['fitted']})
    assert r['ok'] and len(r['G']) == 4 * 2 and len(r['run_lobe']) == 12
    assert r['table_against_exact_hz'] < 0.2 and r['one_time_course_hz'] < 1e-9
    off = json.loads(json.dumps(saved['fitted']))
    off['half_a->half_b']['table']['values'][0][0] += 1e-6
    monkeypatch.setattr(M, 'IDENTITY_POWERS', (1.0,))
    monkeypatch.setattr(M, 'IDENTITY_FACTORS', (1.0,))
    assert not M.identities(fits, {'fitted': off})['ok']


def test_wa_is_e208s_term(fits):
    st, w = fits.stage, L8.power_weights(fits.profile, 1.4, fits.stage.glomeruli)
    r = dict(gains={fits.gl[0]: 2.0}, factor=3.0, a=1.4, weights=dict(zip(st.glomeruli, w)))
    assert fits.lobe_difference('family', r) == 0.0
    assert fits.lobe_difference('family', dict(r, a=1.3)) > 1e-3


def test_the_yardstick_scales_the_evoked_part_alone(fits):
    st = fits.stage
    o = st.odors[2]
    sp = st.sp.with_global(E207.NORMS['fitted'])
    m = st.orn().mean(axis=1)
    pre = st.spont.mean()
    want = AL.ln_layer_mean(sp, pre + 2.5 * (m - pre), len(st.glomeruli))[0][2]
    got = M.pool_traces(st, sp, c={o: 2.5})[0]
    np.testing.assert_allclose(got[2], want, atol=1e-8)
    np.testing.assert_allclose(np.delete(got, 2, 0), np.delete(st.ln(sp)[0], 2, 0), atol=1e-8)
    with pytest.raises(KeyError):
        M.run_pool(st, 'fitted', {}, c={'nothing': 1.0})
    with pytest.raises(KeyError):
        M.run_pool(st, 'fitted', {}, weights={'nowhere': 1.0})


# the table, the loss and their slopes

@pytest.mark.parametrize('norm', E207.NORM_NAMES)
def test_the_table_is_the_exact_run(fits, norm):
    t = fits.ctx.fit_t['half_a'](list(fits.ctx.odors))
    T, g = fits.table(norm, t), fits.gains(norm, t)
    assert g == E207.Cells(fits.ctx).gains(norm, t)
    rng = np.random.default_rng(7)
    for _ in range(4):
        phi, u = rng.uniform(-3, 3), rng.uniform(*np.log(M.W_BOUNDS), len(fits.free))
        w = M.weight_vector(fits.stage, dict(zip(fits.free, np.exp(u))))
        exact = M.run_pool(fits.stage, norm, g, np.exp(phi), dict(zip(fits.stage.glomeruli, w)))
        p, v = fits.pool.coordinates(phi, w)
        U, Up, Uv = T.rates(p, v)
        assert np.abs(U - exact.loc[fits.gl]).to_numpy().max() < 0.4
        h = 1e-5
        np.testing.assert_allclose(Up, (T.rates(p + h, v)[0] - T.rates(p - h, v)[0]) / (2 * h), atol=1e-4)
        np.testing.assert_allclose(Uv, (T.rates(p, v + h)[0] - T.rates(p, v - h)[0]) / (2 * h), atol=1e-4)
        lo, hi = fits.pool.ranges()
        assert lo[0] <= p <= lo[1] and (v >= hi[0]).all() and (v <= hi[1]).all()


def test_the_loss_and_its_slope_are_e135s(fits):
    t = fits.ctx.fit_t['half_b'](list(fits.ctx.odors)[:9])
    mf, vf, m, unit = t.loss_terms()
    gap = m.copy()
    gap[[3, 20]] = np.nan
    U = np.random.default_rng(2).uniform(0, 90, (6, 9))
    for mm in (m, gap):
        tt = dataclasses.replace(t, _loss=(mf, vf, mm, unit))
        L, g = M.loss_and_slope(U, tt)
        assert np.isclose(L, AL.matrix_loss_array(U, tt), rtol=1e-12)
        num = approx_fprime(U.ravel(), lambda x: AL.matrix_loss_array(x.reshape(U.shape), tt), 1e-5)
        np.testing.assert_allclose(g.ravel(), num, atol=1e-6)


def test_the_weights_slopes(fits):
    P, e = fits.pool, 1e-6
    for a in (0.0, 0.7, 2.0):
        w, d = P.power(a)
        np.testing.assert_allclose(w, L8.power_weights(fits.profile, a, fits.stage.glomeruli), rtol=1e-12)
        np.testing.assert_allclose(d, (np.log(P.power(a + e)[0]) - np.log(P.power(a - e)[0])) / (2 * e), atol=1e-7)
    w = np.random.default_rng(0).uniform(0.3, 3, 12)
    sp, sv = P.slopes(w)
    up = w.copy()
    up[4] *= np.exp(e)
    p, v = P.coordinates(0.3, w)
    q, x = P.coordinates(0.3, up)
    assert np.isclose((q - p) / e, sp[4], atol=1e-5) and np.allclose((x - v) / e, sv[4], atol=1e-5)
    assert np.isclose(P.coordinates(1.3, w)[0] - p, 1 / 3)


# planted terms come back

def test_planted_level_and_power_come_back(planted, case):
    r = planted('G1', factor=3.0)
    assert abs(np.log(r['factor'] / 3.0)) < 0.05 and r['loss'] < 0.2 * r['loss_base'] and r['weights'] is None
    w = dict(zip(case['stage'].glomeruli, L8.power_weights(case['profile'], 1.2, case['stage'].glomeruli)))
    r = planted('Wa', factor=2.0, weights=w)
    assert abs(r['a'] - 1.2) < 0.1 and abs(np.log(r['factor'] / 2.0)) < 0.15
    assert r['loss'] < 0.2 * r['loss_base'] and r['run_lobe_diff_hz'] == 0.0 and r['at_bounds'] == {}


def test_planted_weights_come_back(planted, fits):
    u = np.array([1.1, -0.9, 0.3, -1.2, 0.8, 0.0, -0.4, 0.9, -0.6])
    r = planted('Wb', weights=dict(zip(fits.free, np.exp(u))))
    got = np.log([r['weights'][g] for g in fits.free])
    assert r['lam'] == min(M.LAMS) and np.corrcoef(got, u)[0, 1] > 0.9 and r['loss'] < 0.4 * r['loss_base']
    assert set(r['weights']) == set(fits.free) and np.abs(got).max() <= np.log(4) + 1e-12
    assert [x['lam'] for x in r['lam_losses']] == [None, *sorted(M.LAMS, reverse=True)]
    flat = planted('Wb')                                            # nothing planted: at most a trace of weights
    assert flat['lam'] is None or np.abs(np.log(list(flat['weights'].values()))).max() < 0.2


def test_planted_odor_factors_come_back(planted, fits):
    c = dict(zip(fits.stage.odors, np.tile([0.5, 1.0, 2.0, 1.4], 5)))
    r = planted('C', c=c)
    got = np.array([r['c'][o] for o in fits.stage.odors])
    assert np.corrcoef(np.log(got), np.log([c[o] for o in fits.stage.odors]))[0, 1] > 0.9 and r['loss'] < 0.5 * r['loss_base']


def test_the_bounds_are_named(planted):
    r = planted('G1', factor=20.0)
    assert r['factor'] <= 20.0 and (r['at_bounds'] == {'factor': 'high'} or r['factor'] > 18)
    assert M.bound_of(0.25, 0.25, 4.0) == 'low' and M.bound_of(4.0, 0.25, 4.0) == 'high' and M.bound_of(1.0, 0.25, 4) == ''


# lam's choice

def _moved(pop, flies, odors, seed=9):
    """The population with the named flies' dendrites replaced on the named odors."""
    rng = np.random.default_rng(seed)
    tables, trials = {}, {}
    for f in pop.flies:
        tables[f], trials[f] = pop.tables[f].copy(), pop.trials[f].copy()
        if f in flies:
            for o in odors:
                x = rng.normal(3, 2, len(tables[f]))
                tables[f][o] = x
                for k in [k for k in trials[f].columns if k[0] == o]:
                    trials[f][k] = x + rng.normal(0, 0.1, len(x))
    return dataclasses.replace(pop, tables=tables, trials=trials)


def test_lam_is_blind_to_the_read_half_and_the_read_fold(case, fits, tables):
    c = fits.ctx
    fold, train = c.folds[1], fits._base.train_of(c.folds[1])
    a, b = c.halves['half_a'], c.halves['half_b']
    own = fits.fit('fitted', 'Wb', c.fit_t['half_a'](train))
    pop = _moved(_moved(case['pop'], b, c.odors), a, fold)
    ctx = _ctx(case, pop)
    other = M.Fits(ctx, case['profile'], tables).fit('fitted', 'Wb', ctx.fit_t['half_a'](train))
    assert own['lam'] == other['lam'] and own['at_bounds'] == other['at_bounds']
    for x, y in zip(own['lam_losses'], other['lam_losses']):
        np.testing.assert_allclose(x['by_fold'], y['by_fold'], rtol=1e-9)
    for k in ('gains', 'weights'):
        assert own[k] == pytest.approx(other[k], rel=1e-9)
    for k in ('factor', 'loss', 'loss_base'):
        assert own[k] == pytest.approx(other[k], rel=1e-9)
    ctx = _ctx(case, _moved(case['pop'], a, train[:1]))             # an odor of the fit's own does enter
    seen = M.Fits(ctx, case['profile'], tables).fit('fitted', 'Wb', ctx.fit_t['half_a'](train))
    assert not np.allclose(seen['lam_losses'][0]['by_fold'], own['lam_losses'][0]['by_fold'], rtol=1e-3)


def test_ties_go_to_the_larger_lam(fits, monkeypatch):
    t = fits.ctx.fit_t['half_a'](fits._base.train_of(fits.ctx.folds[0]))
    order = (None, *sorted(M.LAMS, reverse=True))
    for want, lower in ((None, {}), (0.3, {0.3: 0.9, 0.1: 0.9}), (0.01, {0.01: 0.8, 3.0: 0.9}), (3.0, {3.0: 1.0 - 1e-6})):
        it = iter([lower.get(k, 1.0) for _ in range(2) for k in order])
        monkeypatch.setattr(M, 'left_out_loss', lambda *a: next(it))
        assert fits.choose_lam('fitted', t)[0] == want


def test_the_left_out_loss_uses_the_fits_own_curve(fits):
    c = fits.ctx
    t = c.fit_t['half_a'](list(c.odors))
    fold = c.folds[2]
    ti = c.fit_t['half_a']([o for o in t.odors if o not in fold])
    U = np.random.default_rng(1).uniform(0, 80, (6, 17))
    tab = pd.DataFrame(U, index=c.gl, columns=ti.odors + fold)
    m = pd.DataFrame(t.loss_terms()[2].reshape(6, -1), index=c.gl, columns=t.odors)
    d = AL.fold_map(tab, ti)[fold] - m[fold]
    assert np.isclose(M.left_out_loss(U, ti, t, fold), np.sqrt((d.to_numpy() ** 2).mean()) / t.loss_terms()[3])


# the controls

def test_permuted_fits_hold_the_gains_and_g1s_factor(fits):
    c = fits.ctx
    train = fits._base.train_of(c.folds[0])
    t, tp = c.fit_t['half_a'](train), c.permuted_targets(11)['half_a'](train)
    g1 = fits.fit('fitted', 'G1', t)
    for r in ('Wa', 'Wb'):
        x = fits.fit('fitted', r, tp, control=True)
        assert x['gains'] == g1['gains'] and np.isclose(x['factor'], g1['factor'], rtol=1e-12)
        assert x['loss_interp'] <= x['loss_base'] + 1e-9
    assert fits.fit('fitted', 'G1', tp, control=True)['gains'] == g1['gains']
    rows = M.run_permuted(fits, 'fitted', 'C', [0])
    assert rows[0]['seed'] == E207.permutation_seed(0) and set(rows[0]['points']) == set(E207.READINGS)


def test_an_identity_deal_is_the_rung_and_nothing_is_refitted(fits, monkeypatch):
    c = fits.ctx
    cross = {r: json.loads(json.dumps(E207._js(M.run_piece(fits, E207.Piece('fitted', 'Wa', 'cross'))['cross'])))
             for r in M.DEALT}
    for d in AL._directions_of(cross['Wb']):                        # weights that a deal moves, whatever lam would be
        for f in cross['Wb'][d]['folds']:
            f['weights'] = {g: 0.5 + 0.2 * i for i, g in enumerate(f['weights'])}
    monkeypatch.setattr(M.Fits, 'fit', lambda *a, **k: pytest.fail('a deal is not fitted'))
    monkeypatch.setattr(M, 'deal_of', lambda i, g: dict(zip(g, g)) if i == 0 else dict(zip(g, list(g)[::-1])))
    for r in M.DEALT:
        rows = M.run_deals(fits, 'fitted', r, cross[r], n=2)
        if r == 'Wa':
            assert np.isclose(rows[0]['points'][E207.READINGS[0]], cross[r]['by_reading'][E207.READINGS[0]]['point'],
                              rtol=1e-9)
        else:
            assert rows[0]['points'] != rows[1]['points']


def test_deals_and_dealt_weights(fits):
    g = [f'g{i}' for i in range(36)]
    assert M.deal_of(3, g) == M.deal_of(3, g) != M.deal_of(4, g) and M.deal_of(3, g) != E207.deal_of(3, g)
    deal = M.deal_of(0, fits.free)
    r = dict(gains={}, factor=1.0, a=1.0, weights=dict(zip(fits.free, np.arange(1.0, 10.0))))
    b = M.dealt_record(fits, 'Wb', r, deal)['weights']
    assert b == {x: r['weights'][deal[x]] for x in fits.free}
    a = M.dealt_record(fits, 'Wa', r, deal)['weights']
    n = np.mean(list(fits.profile.values()))
    assert all(np.isclose(a[x], fits.profile[deal[x]] / n) for x in fits.free)


# kept, the outcome, the pieces

def _cross(p, sd=0.01):
    z = np.random.default_rng(0).normal(0, sd, 200)
    out = {d: dict(by_reading={rd: dict(point=p, draws=list(p + z)) for rd in E207.READINGS})
           for d in ('half_a->half_b', 'half_b->half_a')}
    out['by_reading'] = {rd: dict(point=p, draws=list(p + z), directions=dict.fromkeys(list(out), p)) for rd in E207.READINGS}
    return out


def test_kept_with_and_without_deals():
    base = _cross(0.80, 0.0)
    ok, bad = ([dict(points=dict.fromkeys(E207.READINGS, p)) for p in ps] for ps in ([0.79] * 20, [0.79] * 18 + [0.6] * 2))
    k = M.kept(_cross(0.70), base, ok, None)
    assert k['kept'] and k['kept_each_direction'] and k['above_deals'] is None and k['error_base'] == 0.80
    assert not M.kept(_cross(0.70), base, bad, None)['kept'] and M.kept(_cross(0.70), base, ok[:5], None)['kept'] is None
    assert M.kept(_cross(0.70), base, ok, ok)['kept'] and not M.kept(_cross(0.70), base, ok, bad)['kept']
    assert not M.kept(_cross(0.79), base, ok, None)['kept']
    assert M.fall(_cross(0.70), base)[0] == pytest.approx(0.10)


def test_the_outcome():
    def v(**k):
        return {('fitted', r): x for r, x in dict(dict(G1=False, Wa=False, Wb=False), **k).items()}
    assert M.outcome_of(True, v())['letter'] == 'd' and M.outcome_of(False, v(Wb=True))['letter'] == 'z'
    assert M.outcome_of(True, v(Wa=True, G1=True))['letter'] == 'step 2' and M.outcome_of(True, v(G1=True))['letter'] == 'level'
    assert M.outcome_of(True, v(Wb=None))['letter'] is None


def test_the_pieces():
    p = M.planned_pieces()
    assert len(p) == len({x.name for x in p}) == 2 * (3 + 5 + 3 + 16 + 2)
    for n in E207.NORM_NAMES:
        for r in M.RUNGS:
            assert sorted(i for x in p if (x.norm, x.rung, x.kind) == (n, r, 'perm') for i in x.index) == list(range(20))
    assert not any(x.rung == 'C' and x.kind in ('cross', 'all', 'deal') for x in p)


# the lock

@pytest.fixture
def dirs(tmp_path, monkeypatch):
    for k in ('results', 'local', 'shared'):
        monkeypatch.setitem(E207.DIRS, k, tmp_path / k)
    monkeypatch.setattr(M, 'LOCK_COPY', tmp_path / 'E207_a1_lock.json')
    return tmp_path


@pytest.fixture
def locked(dirs, case, fits, monkeypatch):
    """Stand-ins for E207's lock and records and the specification, and a1's lock written over them."""
    e = dict(sha256='e207', glomeruli=fits.gl, halves={}, folds=case['lock']['folds'], directions=[])
    monkeypatch.setattr(E207, 'require_lock', lambda check_git=True: dict(e))
    monkeypatch.setattr(E207, 'load_stage', lambda lock: case['stage'])
    monkeypatch.setattr(L8, 'counted_table', lambda: None)
    monkeypatch.setattr(L8, 'counted_profiles', lambda table, gl: {M.PROFILE: case['profile']})
    for p in M.input_files().values():
        if not p.exists():
            E207._write_text(p, p.name)
    spec = E207._write_text(E207.shared_file(M.SPEC_FILE), 'the specification')
    monkeypatch.setattr(M, 'SPEC_SHA256', E207._sha256(spec))
    M.write_lock()
    return e


def test_the_lock_is_copied_and_refuses_what_it_does_not_name(locked, monkeypatch):
    with pytest.raises(PermissionError, match='copy-lock'):
        M.require_lock(False)
    assert M.copy_lock(False) == E207._sha256(M.LOCK_COPY)
    lock, e = M.require_lock(False)
    assert lock['sha256'] == E207._sha256(M.LOCK_COPY) and lock['spec']['sha256'] == M.SPEC_SHA256 and e['sha256'] == 'e207'
    assert 'amendments.a1' in lock['departure'] and lock['e207_lock']['core_sha256'] == E207.lock_core_sha(e)
    p = E207.out_dir() / 'step1' / 'fitted_G_cross.json'
    for path in (p, E207.shared_file(M.SPEC_FILE), M.a1_dir() / 'lock.json'):
        old = path.read_text()
        path.write_text(old + ' ')
        with pytest.raises(PermissionError):
            M.require_lock(False)
        path.write_text(old)
    M.require_lock(False)
    locked['sha256'] = 'another'
    with pytest.raises(PermissionError, match="E207's lock"):
        M.require_lock(False)
    locked['sha256'] = 'e207'
    monkeypatch.setattr(M, 'TIE', 1e-6)
    with pytest.raises(ValueError, match='tie'):
        M.require_lock(False)
    with pytest.raises(PermissionError):
        M.committed_lock()                                         # not in git


def test_no_fit_before_the_identities_and_no_new_lock_after(locked, monkeypatch):
    M.copy_lock(False)
    get = M.require_lock
    monkeypatch.setattr(M, 'require_lock', lambda: get(False))
    monkeypatch.setattr(E207, 'dirty_files', lambda files: '')
    with pytest.raises(PermissionError, match='identities'):
        M.require_ready('fit')
    sha = M.require_ready('identity')[0]['sha256']
    E207._write_json(M.a1_dir() / 'identity.json', dict(ok=False, lock_sha256=sha))
    with pytest.raises(PermissionError, match=r'outcome \(z\)'):
        M.require_ready('fit')
    E207._write_json(M.a1_dir() / 'identity.json', dict(ok=True, lock_sha256=sha))
    M.require_ready('fit')
    monkeypatch.setattr(E207, 'dirty_files', lambda files: ' M a file')
    with pytest.raises(PermissionError, match='uncommitted'):
        M.require_ready('fit')
    with pytest.raises(RuntimeError, match='records exist'):
        M.write_lock()


def test_the_committed_lock_is_the_codes(monkeypatch):
    if not M.LOCK_COPY.exists():
        pytest.skip('no lock yet')
    lock, e = json.loads(M.LOCK_COPY.read_text()), json.loads(E207.LOCK_COPY.read_text())
    want = json.loads(json.dumps(M.locked_constants()))
    want['table']['knots'] = [25, 25]                              # these tests run on a smaller table
    assert lock['constants'] == want and lock['spec']['sha256'] == M.SPEC_SHA256
    assert lock['e207_lock'] == dict(file='experiments/E207_lock.json', sha256=E207._sha256(E207.LOCK_COPY),
                                     core_sha256=E207.lock_core_sha(e))
    assert lock['folds'] == e['folds'] and lock['glomeruli'] == e['glomeruli'] and len(lock['input_glomeruli']) == 36
    assert lock['definitions'] == M.DEFINITIONS and lock['choices'] == M.CHOICES


# the lanes and the score, end to end

def test_lanes_and_score(dirs, case, fits, saved, monkeypatch, capsys):
    lock, e = dict(sha256='a1', counted=case['profile']), dict(sha256='e207')
    monkeypatch.setattr(M, 'require_ready', lambda part: (lock, e))
    monkeypatch.setattr(M, 'require_lock', lambda: (lock, e))
    monkeypatch.setattr(M, 'make_fits', lambda e, lock=None: fits)
    monkeypatch.setattr(M, 'run_record', lambda *a: dict(lock_sha256='a1', seconds=0.0))
    monkeypatch.setattr(M, 'diagnostic_rows', lambda st, f: [dict(norm=n, rung=r) for n, r in f])
    monkeypatch.setattr(E207, 'load_stage', lambda lock: case['stage'])
    monkeypatch.setattr(E207, 'NORM_NAMES', ('fitted',))
    for k, v in (('N_PERM', 1), ('PERM_CHUNK', 1), ('N_DEAL', 1)):
        monkeypatch.setattr(E207, k, v)
    d = E207.out_dir() / 'step1'
    E207._write_json(d / 'fitted_G_cross.json', dict(cross=saved['fitted']))
    E207._write_json(d / 'fitted_G_all.json', dict(fits=E207.run_all_flies(E207.Cells(fits.ctx), 'fitted', 'G')))
    n = len(M.planned_pieces())
    assert n == 3 + 5 + 3 + 4 + 2
    a = M.part_fit('t-1', ['cross', 'halves'])
    assert a == 8 and M.part_fit('t-2') == n - 8 and M.part_fit('t-3') == 0
    assert (M.a1_dir() / 'claims' / 'fitted_Wb_cross' / 'claim.json').exists()
    rec = M.part_score()
    R = pd.read_csv(M.a1_dir() / 'rungs.csv')
    assert len(R) == 4 + 5 + 5 and rec['outcome']['letter'] in ('d', 'level', 'step 2', None)
    held = R[R.read_on == M.LEFT_OUT].set_index('rung')
    assert np.isclose(held.error['G'], saved['fitted']['by_reading'][E207.READINGS[0]]['point'])
    assert np.isclose(held.fall['Wa'], held.error['G1'] - held.error['Wa'])
    assert np.isclose(held.fall_from_G['Wb'], held.error['G'] - held.error['Wb'])
    assert held.above_deals.notna().tolist() == [False, False, True, True]
    y = rec['yardstick']['fitted']
    assert {'fall', 'se', 'above_permuted', 'fall_on_fit_half'} <= set(y) and 'fitted_C' not in rec['kept']
    F = pd.read_csv(M.a1_dir() / 'fits.csv')
    assert len(F) == 3 * (6 + 2 + 4) + 2 and rec['run_lobe_at_fitted_a']['ok']
    W = pd.read_csv(M.a1_dir() / 'weights.csv')
    assert list(W.glomerulus) == fits.free and {'weight', 'weight_half_a', 'weight_half_b', 'counted_over_mean'} <= set(W)
    assert len(pd.read_csv(M.a1_dir() / 'resting.csv')) == 4 * len(fits.gl)
    assert len(pd.read_csv(M.a1_dir() / 'odors.csv')) == 17 and len(pd.read_csv(M.a1_dir() / 'diagnostics.csv')) == 4
    M.part_list()
    assert 'every piece is done' in capsys.readouterr().out
    lock['sha256'] = 'another'
    with pytest.raises(RuntimeError, match='another lock'):
        M.part_fit('t-4')
