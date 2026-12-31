"""Tests of experiments/E207_antennal_lobe_sensitivity.py (a sensitivity to lateral inhibition per glomerulus at the PN
stage) on planted values: the port with s = 1 and q = 0 against E135's bit for bit, a value moving its own glomerulus
only, the bounds and the grid, planted sensitivities recovered by the fits, step 1's pieces (the permuted labels leave
the gains, the deals refit nothing), "kept" in both readings of the entry, the rung step 2 reads, the order test, rung
H's table, the terminals against planted rates, the read list with its budgets and the mixtures' setting, a read's
table, a read end to end with stand-ins for the model, the gate, "holds", the outcomes in their order, the lock with
its copy and refusals, and the lanes. No model is built and nothing in the shared directory is read or written."""
import json

import numpy as np
import pandas as pd
import pytest

from experiments import E135_antennal_lobe_dendrites as AL
from experiments import E207_antennal_lobe_sensitivity as M

SIZE = dict(n_glomeruli=12, n_input=9, n_shared=6, n_odors=17, n_pn_flies=7, n_trials=3)
FITTED = M.NORMS['fitted']


@pytest.fixture(scope='module')
def case():
    c = AL.planted_step1(SIZE, seed=3)
    odors = list(c['stage'].odors)
    c['lock']['folds'] = [odors[i::4] for i in range(4)]
    return c


@pytest.fixture(scope='module')
def cells(case):
    ctx = AL.Step1(case['stage'], case['pop'], case['orn'], case['orn_partners'], case['partner_names'], case['lock'],
                   n_boot=40, readings=M.READINGS, verbose=False)
    return M.Cells(ctx, {g: 1.0 + 0.1 * i for i, g in enumerate(ctx.gl)})


@pytest.fixture
def dirs(tmp_path, monkeypatch):
    for k in ('results', 'local', 'shared'):
        monkeypatch.setitem(M.DIRS, k, tmp_path / k)
    return tmp_path


# the port

def test_model_values_are_e135s_port_bit_for_bit(case):
    st = case['stage']
    gl = st.glomeruli
    gains = {g: 0.5 + 0.2 * i for i, g in enumerate(case['lock']['glomeruli'])}
    rows = M.port_identity(st, gains, dict(M.NORMS))
    assert len(rows) == 12 and all(r['max_abs_diff_hz'] == 0.0 and r['ok'] for r in rows)
    pd.testing.assert_frame_equal(M.run_sens(st, FITTED), st.run(FITTED), check_exact=True)
    pd.testing.assert_frame_equal(M.run_sens(st, None, M.SensTerms(s=dict.fromkeys(gl, 1.0), q=dict.fromkeys(gl, 0.0))),
                                  st.run(), check_exact=True)


@pytest.mark.parametrize('norm', M.NORM_NAMES)
@pytest.mark.parametrize('which, value', [('s', 0.0), ('s', 3.0), ('q', 0.01)])
def test_a_value_moves_only_its_own_glomerulus(case, norm, which, value):
    st, g = case['stage'], case['lock']['glomeruli'][2]
    a, b = M.run_sens(st, M.NORMS[norm]), M.run_sens(st, M.NORMS[norm], M.SensTerms(**{which: {g: value}}))
    others = [x for x in st.glomeruli if x != g]
    pd.testing.assert_frame_equal(a.loc[others], b.loc[others], check_exact=True)
    assert (a.loc[g] != b.loc[g]).any()


def test_the_two_forms_follow_the_equation(case):
    st = case['stage']
    sp = st.sp.with_global(FITTED)
    A, B = st.ln(sp)
    orn, home = st.orn(), np.array([0])
    got = M.pn_layer_sens(sp, st.spont, orn, A, B, home, np.array([1.3]), np.array([2.0]), np.array([0.004]), full=True)
    L = M.lateral_signal(A, B)[0]
    s0 = st.spont[0]
    pn, inh, spont_pn = s0, 0.0, s0 * sp.pn_inhsc / (st.spont.sum() + sp.pn_inhadd)
    for t in range(1, orn.shape[2]):
        drive = 1.3 * (orn[0, 0, t - 1] - s0)
        target = spont_pn + 200 * np.tanh((drive + sp.pn_offset) * sp.pn_tanhsc / 200 * inh) - 0.004 * L[t - 1]
        inh = sp.pn_inhsc / (sp.pn_inhadd + 2.0 * L[t])
        pn = max(pn + (target - pn) * sp.dt / sp.pn_taum, 0.0)
        assert np.isclose(got[0, 0, t], pn, rtol=1e-9, atol=1e-9)


def test_more_sensitivity_lowers_a_driven_pn(case):
    st, g = case['stage'], case['lock']['glomeruli'][0]
    o = case['stage'].delta.loc[g].idxmax()
    r = [M.run_sens(st, FITTED, M.SensTerms(s={g: v})).loc[g, o] for v in (0.0, 1.0, 4.0)]
    assert r[0] > r[1] > r[2]


def test_resting_rates_follow_the_sensitivity(case):
    st, g = case['stage'], case['lock']['glomeruli'][0]
    a = M.resting_rates(st)
    b = M.resting_rates(st, None, M.SensTerms(s={g: 0.0}))
    assert b[g] > a[g] + 50 and a.drop(g).equals(b.drop(g))
    assert M.resting_rates(st, None, M.SensTerms(q={g: 0.05}))[g] < a[g]


def test_bounds_and_grid():
    for w, lim in M.BOUNDS.items():
        assert M.grid_value(0.0, w) == lim[0] and M.grid_value(1.0, w) == lim[1]
        x = M.grid_value(np.linspace(0, 1, M.N_GRID), w)
        assert (np.diff(x) > 0).all() and np.allclose(M.grid_position(x, w), np.linspace(0, 1, M.N_GRID))
        assert (x == M.MODEL_VALUE[w]).any()
    gl = ['a', 'b']
    for bad in (dict(s={'a': 4.1}), dict(s={'a': -0.1}), dict(q={'a': 0.051}), dict(q={'a': np.nan})):
        with pytest.raises(ValueError):
            M.SensTerms(**bad).vectors(gl)
    with pytest.raises(KeyError):
        M.SensTerms(s={'c': 1.0}).vectors(gl)
    assert M.at_bounds({'a': 0.0, 'b': 4.0, 'c': 1.0}, 's') == {'a': 'low', 'b': 'high'}


# the fits

def _exact_target(case, table, seed=0):
    """A target whose flies are an affine map of `table` with next to no noise."""
    from data_prep import stage_population_data as D
    gl, odors = case['lock']['glomeruli'], list(case['stage'].odors)
    rng = np.random.default_rng(seed)
    x = table.loc[gl, odors].to_numpy()
    rows = [D.long_from_trials(f'f{f}', gl, odors, (0.05 * x + 0.2)[None] + rng.normal(scale=1e-3, size=(3, *x.shape)))
            for f in range(4)]
    spec = dict(units=D.UNITS_TRIAL, criterion=2.0, window={}, notes=[], recording_site='dendrites (planted)')
    pop = D.population_from_long(AL.PN_KEY, pd.concat(rows, ignore_index=True), spec=spec, trials=True)
    return AL.Target.make(pop, odors, gl)


@pytest.mark.parametrize('which, planted', [('s', [0.2, 1.0, 2.5, 0.6, 1.6, 1.0]), ('q', [0, 2e-3, 8e-3, 0, 4e-3, 1e-3])])
def test_planted_values_lower_the_loss_and_come_back(case, which, planted):
    st, gl = case['stage'], case['lock']['glomeruli']
    gains = {g: 1.0 + 0.1 * i for i, g in enumerate(gl)}
    truth = M.terms_with(gains, which, dict(zip(gl, planted)))
    t = _exact_target(case, M.run_sens(st, FITTED, truth))
    r = M.fit_values(st, t, FITTED, gains, which)
    assert r['loss'] < 0.2 * r['loss_start']
    assert all(M.BOUNDS[which][0] <= v <= M.BOUNDS[which][1] for v in r['values'].values())
    assert np.corrcoef([r['values'][g] for g in gl], planted)[0, 1] > 0.9
    assert r['terms'].gains == gains
    pd.testing.assert_frame_equal(r['table'], M.run_sens(st, FITTED, r['terms']), check_exact=True)


def test_published_scale_is_recovered(case):
    st, gl = case['stage'], case['lock']['glomeruli']
    w = dict(zip(gl, [0.1, 0.5, 1.0, 1.4, 2.0, 1.0]))
    t = _exact_target(case, M.run_sens(st, FITTED, M.SensTerms(s={g: 1.5 * v for g, v in w.items()})))
    r = M.fit_scale(st, t, FITTED, {}, w)
    assert abs(r['published_scale'] - 1.5) < 0.1
    assert all(np.isclose(r['values'][g], r['published_scale'] * w[g]) for g in gl)


def test_pieces_cover_every_control_once():
    for h, n in ((False, 2 * (3 + 3) + 4 * 5), (True, 2 * (4 + 4) + 6 * 5)):
        p = M.planned_pieces(h)
        assert len(p) == n == len({x.name for x in p})
        assert any(x.rung == 'H' for x in p) == h
        for norm in M.NORM_NAMES:
            for r in ('S', 'Q'):
                idx = [i for x in p if (x.norm, x.rung, x.kind) == (norm, r, 'perm') for i in x.index]
                assert sorted(idx) == list(range(M.N_PERM))
    assert not any(x.rung == 'G' and x.kind in ('perm', 'deal') for x in M.planned_pieces())


def test_permutations_and_deals_are_seeded():
    g = [f'g{i}' for i in range(28)]
    assert M.deal_of(3, g) == M.deal_of(3, g) != M.deal_of(4, g)
    assert sorted(M.deal_of(0, g).values()) == sorted(g)
    assert len({M.permutation_seed(i) for i in range(20)}) == 20
    assert M.dealt({'a': 1.0, 'b': 2.0}, {'a': 'b', 'b': 'a'}) == {'a': 2.0, 'b': 1.0}


@pytest.fixture(scope='module')
def pieces(cells):
    out = {}
    for r in ('G', 'S'):
        out[r] = json.loads(json.dumps(M._js(M.run_cross(cells, 'fitted', r))))
    return out


def test_cross_fit_holds_out_and_records(cells, pieces):
    s, g = pieces['S'], pieces['G']
    for d in AL._directions_of(s):
        assert len(s[d]['folds']) == len(cells.ctx.folds)
        for a, b in zip(s[d]['folds'], g[d]['folds']):
            assert a['gains'] == b['gains'] and b['values'] == {}
            assert a['loss'] <= a['loss_start'] + 1e-9 and np.isclose(a['loss_start'], b['loss'], rtol=1e-6)
    assert np.isclose(s['by_reading'][M.READINGS[0]]['point'],
                      np.mean([s[d]['by_reading'][M.READINGS[0]]['point'] for d in AL._directions_of(s)]))


def test_identity_deal_is_the_rung_and_nothing_is_refitted(cells, pieces, monkeypatch):
    monkeypatch.setattr(M, 'fit_values', lambda *a, **k: pytest.fail('a deal is not fitted'))
    monkeypatch.setattr(M, 'deal_of', lambda i, g, seed=0: dict(zip(g, g)) if i == 0 else dict(zip(g, list(g)[::-1])))
    rows = M.run_deals(cells, 'fitted', 'S', pieces['S'], n=2)
    for rd in M.READINGS:
        assert np.isclose(rows[0]['points'][rd], pieces['S']['by_reading'][rd]['point'], rtol=1e-9)
        assert rows[1]['points'][rd] != rows[0]['points'][rd]


def test_permuted_labels_leave_the_gains(cells, pieces, monkeypatch):
    seen, fit = [], M.fit_values
    monkeypatch.setattr(M, 'fit_values', lambda st, t, p, g, w, Y=None: seen.append((AL._key(t), dict(g))) or
                        fit(st, t, p, g, w, Y, maxiter=2))
    rows = M.run_permuted(cells, 'fitted', 'S', [0])
    assert [r['index'] for r in rows] == [0] and len(seen) == 2 * len(cells.ctx.folds)
    real = [f['gains'] for d in AL._directions_of(pieces['S']) for f in pieces['S'][d]['folds']]
    assert all(g in real for _, g in seen)


def test_all_flies_fits_scale_to_the_fitted_stage(cells):
    fits = M.run_all_flies(cells, 'family', 'G')
    c = cells.ctx
    assert set(fits) == {'all', *map(str, range(len(c.folds)))}
    assert sorted(o for k, f in fits.items() if k != 'all' for o in f['held_out']) == sorted(c.odors)
    f = fits['all']
    base = M.run_sens(cells.stage, FITTED, reading='preset').loc[c.gl, f['train']].to_numpy()
    x = M.run_sens(cells.stage, M.NORMS['family'], M.SensTerms.from_dict(f['terms']), 'preset').loc[c.gl, f['train']]
    assert np.isclose(np.std(f['scale'] * x.to_numpy()), np.std(base))


def test_rung_h_runs_every_kind_of_piece(cells, dirs, monkeypatch):
    """H's own scale is kept apart from the factor that holds its table at the fitted stage's rate scale."""
    monkeypatch.setattr(M.run_deals, '__defaults__', (2,))
    cross = json.loads(json.dumps(M._js(M.run_piece(cells, M.Piece('fitted', 'H', 'cross')))))
    M._write_json(M.piece_path(M.Piece('fitted', 'H', 'cross')), cross)
    f = M.run_piece(cells, M.Piece('fitted', 'H', 'all'))['fits']['all']
    w = cells.weights
    assert all(np.isclose(f['values'][g], min(f['published_scale'] * w[g], 4.0)) for g in w)
    assert f['scale'] > 0 and set(f['resting_hz']) == set(cells.ctx.gl)
    assert len(M.run_piece(cells, M.Piece('fitted', 'H', 'perm', (0,)))['controls']) == 1
    assert len(M.run_piece(cells, M.Piece('fitted', 'H', 'deal'))['controls']) == 2


# kept

def _cross(point, a, b, draws=None, sd=0.01, seed=0):
    rng = np.random.default_rng(seed)
    z = rng.normal(0, sd, 200)
    out = {}
    for d, p in (('half_a->half_b', a), ('half_b->half_a', b)):
        out[d] = dict(by_reading={rd: dict(point=p, draws=list(p + (z if draws is None else draws))) for rd in M.READINGS})
    out['by_reading'] = {rd: dict(point=point, draws=list(point + (z if draws is None else draws)),
                                  directions={'half_a->half_b': a, 'half_b->half_a': b}) for rd in M.READINGS}
    return out


def _controls(points):
    return [dict(points={rd: p for rd in M.READINGS}) for p in points]


def test_kept_rule():
    G = _cross(0.80, 0.80, 0.80, draws=np.zeros(200))
    S = _cross(0.70, 0.70, 0.70)
    ok = _controls([0.79] * 20)
    k = M.kept_rule(S, G, ok, ok)
    assert k['kept'] and k['kept_each_direction'] and k['above_permuted'] == k['above_deals'] == 20
    one_above, two_above = _controls([0.79] * 19 + [0.60]), _controls([0.79] * 18 + [0.60] * 2)
    assert M.kept_rule(S, G, one_above, one_above)['kept']
    assert not M.kept_rule(S, G, two_above, ok)['kept'] and not M.kept_rule(S, G, ok, two_above)['kept']
    assert not M.kept_rule(_cross(0.79, 0.79, 0.79), G, _controls([0.8] * 20), _controls([0.8] * 20))['kept']
    worse_one_way = _cross(0.70, 0.55, 0.85)
    assert not M.kept_rule(worse_one_way, G, ok, ok)['kept']
    partial = M.kept_rule(S, G, ok[:5], ok)
    assert partial['kept'] is None and partial['beyond_controls'] is None


def test_kept_rule_says_where_the_literal_reading_differs():
    G = _cross(0.80, 0.80, 0.80, draws=np.zeros(200))
    k = M.kept_rule(_cross(0.745, 0.70, 0.79), G, _controls([0.8] * 20), _controls([0.8] * 20))
    assert k['kept'] and not k['kept_each_direction']


def test_step2_choice():
    def v(e, k):
        return dict(error=e, kept=k)
    assert M.step2_choice({('family', 'S'): v(.5, False), ('fitted', 'Q'): v(.4, None)}) is None
    c = M.step2_choice({('family', 'S'): v(.5, True), ('fitted', 'S'): v(.7, True), ('fitted', 'Q'): v(.6, True)})
    assert (c['norm'], c['rung'], c['crosses_normalizations']) == ('fitted', 'Q', False)
    assert c['others'] == ['family_S', 'fitted_S']
    assert M.step2_choice({('family', 'S'): v(.5, True), ('fitted', 'S'): v(.4, False)})['crosses_normalizations']


# the order test and rung H's table

def test_order_test():
    g = [f'x{i}' for i in range(24)]
    base = {k: 1.0 + 0.01 * i for i, k in enumerate(g)}
    v = dict(base, V=0.0, DC4=0.1, VA3=3.9, VM7d=3.0, VM7v=2.5, DL5=0.2)
    r = M.order_test(v, n=2000)
    assert r['n_testable'] == 4 and r['found'] and r['p'] < 0.01
    flipped = dict(base, V=3.9, DC4=3.0, VA3=0.0, VM7d=0.1, VM7v=0.2, DL5=2.5)
    assert not M.order_test(flipped, n=200)['found']
    recorded = {k: x for k, x in v.items() if k not in ('V', 'DC4')}
    r = M.order_test(recorded, n=200)
    assert r['n_testable'] == 2 and [x['testable'] for x in r['rows']] == [False, False, True, True]
    assert M.order_test(base, n=10)['found'] is None
    assert not M.order_test(dict.fromkeys(v, 1.0), n=50)['found']


def test_published_order():
    pub = {f'g{i}': float(i) for i in range(20)}
    r = M.published_order({k: 0.1 * v ** 2 for k, v in pub.items() if k != 'g0'} | {'other': 9.0}, pub, n=500)
    assert np.isclose(r['rho'], 1.0) and r['p'] < 0.01 and r['n_glomeruli'] == 19
    assert M.published_order({k: -v for k, v in pub.items()}, pub, n=200)['p'] > 0.95
    assert M.published_order(dict.fromkeys(pub, 1.0), pub, n=10)['rho'] is None


def test_published_table(dirs):
    gl = [f'g{i}' for i in range(12)]
    assert M.published_values(gl) is None and M.published_record(gl) == (None, None)
    df = pd.DataFrame(dict(glomerulus=gl[:11] + ['other'], sensitivity=np.arange(12.0), source='planted'))
    p = M.published_path()
    p.parent.mkdir(parents=True)
    df.to_csv(p, index=False)
    w, rec = M.published_record(gl)
    assert np.isclose(np.mean([w[g] for g in gl[:11]]), 1.0) and w['g11'] == 1.0 and rec['not_listed'] == ['g11']
    for bad in (df.drop(columns='source'), df.assign(source=''), df.assign(sensitivity=-1.0),
                df.assign(sensitivity=np.nan), pd.concat([df, df]), df.head(4)):
        with pytest.raises(ValueError):
            M.check_published(bad, gl)


def test_rung_h_waits_for_its_table(cells):
    c = M.Cells.__new__(M.Cells)
    c.__dict__.update(cells.__dict__, weights=None)
    with pytest.raises(RuntimeError, match='waits'):
        M.run_cross(c, 'fitted', 'H')


# the terminals

def _terminals(beta, seed=0, n_flies=8, noise=0.05):
    rng = np.random.default_rng(seed)
    gl, od = [f'g{i}' for i in range(12)], [f'o{i}' for i in range(16)]
    X = rng.uniform(5, 200, (12, 16))
    tot = X.sum(0)
    z = (tot - tot.mean()) / tot.std()
    y = 0.01 * X * (1 + np.asarray(beta)[:, None] * z)
    return y[None] + rng.normal(0, noise, (n_flies, 12, 16)), gl, od, pd.DataFrame(X, index=gl, columns=od)


def test_terminals_against_hallem():
    b = np.tile([-0.4, 0.4], 6)
    kw = dict(n_perm=60, n_boot=30, summed='Hallem')
    r = M.terminals_against_hallem(*_terminals(b), **kw)
    assert r['differs'] and r['halves_rho'] > 0.6           # two planted levels: ties hold ρ under 1
    assert np.corrcoef([x['beta'] for x in r['rows']], b)[0, 1] > 0.95
    same = M.terminals_against_hallem(*_terminals(np.full(12, -0.3)), **kw)
    assert not same['differs'] and same['common_p'] < 0.05 and abs(same['common_beta'] + 0.3) < 0.05
    with pytest.raises(ValueError):
        M.terminals_against_hallem(*_terminals(b), n_perm=2, n_boot=2, summed='other')


# the reads

CHOICE = dict(norm='fitted', rung='S')
LOCK = dict(mixtures_panel=dict(allowed=True, authorized=dict(who='x', when='y', words='z')))


def test_read_list_and_budgets():
    assert M.step2_rows(None) == [] and M.step3_rows(CHOICE, None, True) == [] == M.step3_rows(CHOICE, False, True)
    s2 = M.step2_rows(CHOICE)
    assert len(s2) == 6 and {r['wiring'] for r in s2} == {'real', 'M1'} and {r['panel'] for r in s2} == {'megamat'}
    assert {r['arm'] for r in s2} == {'base', 'fitted-S', 'fitted-S_perm'}
    on, off = M.step3_rows(CHOICE, True, True), M.step3_rows(CHOICE, True, False)
    assert len(on) == 60 == M.STEP3_BUDGET and len(off) == 44 and not any(r['panel'] == 'mixtures' for r in off)
    assert len({r['tag'] for r in s2 + on}) == 66
    assert {r['wiring'] for r in on if r['panel'] == 'megamat'} == set(M.T_WIRINGS)


def test_mixtures_setting():
    assert M.mixtures_allowed(LOCK) and not M.mixtures_allowed(None) and not M.mixtures_allowed({})
    assert not M.mixtures_allowed(dict(mixtures_panel=dict(allowed=True)))
    assert not M.mixtures_allowed(dict(mixtures_panel=dict(LOCK['mixtures_panel'], allowed=False)))
    with pytest.raises(PermissionError):
        M.require_no_mixtures('mixtures', {})
    M.require_no_mixtures('mixtures', LOCK)
    M.require_no_mixtures('megamat')

    class Pt:
        panel, wiring = 'mixtures', 'real'
    assert M.loader('base', {})(Pt) is None


def test_allowed_reads_follow_the_records(dirs):
    core = M.lock_core_sha(LOCK)
    assert M.allowed_reads(LOCK) == []
    M._write_json(M.out_dir() / 'step1_score.json', dict(lock_core_sha256=core, step2_choice=CHOICE))
    assert len(M.allowed_reads(LOCK)) == 6
    for cand, n in ((None, 6), (False, 6), (True, 66)):
        M._write_json(M.out_dir() / 'score.json', dict(lock_core_sha256=core, step2=dict(candidate=cand)))
        assert len(M.allowed_reads(LOCK)) == n
    M._write_json(M.out_dir() / 'score.json', dict(lock_core_sha256='another', step2=dict(candidate=True)))
    assert len(M.allowed_reads(LOCK)) == 6
    assert M.allowed_reads(dict(LOCK, constants=dict(bar=1))) == []


@pytest.fixture(scope='module')
def all_fits(cells):
    return json.loads(json.dumps(M._js(M.run_all_flies(cells, 'fitted', 'G'))))


def test_a_reads_table(cells, all_fits):
    st = AL.PNStage(cells.stage.delta, pd.Series(cells.stage.spont, index=cells.stage.glomeruli),
                    cells.stage.sp.with_global(FITTED))
    gl, choice = cells.ctx.gl, dict(norm='fitted', rung='G')
    fold = {o: k for k, f in all_fits.items() if k != 'all' for o in f['held_out']}
    row = dict(panel='megamat', wiring='real', arm='fitted-G')
    tab, rec = M.read_table(st, choice, all_fits, row, gl)
    bare = st.run(reading='preset')
    others = [g for g in st.glomeruli if g not in gl]
    pd.testing.assert_frame_equal(tab.loc[others], bare.loc[others], check_exact=True)
    assert rec['set_glomeruli'] == list(gl) and rec['permuted'] is None
    lo, hi = st.rate_bounds()
    raw = M.rung_table(st, all_fits, 'fitted', 'megamat', gl)
    for o in st.odors[:3]:
        f = all_fits[fold[o]]
        x = f['scale'] * M.run_sens(st, FITTED, M.SensTerms.from_dict(f['terms']), 'preset').loc[gl, o]
        assert np.allclose(raw[o], x)
    from_all = M.rung_table(st, all_fits, 'fitted', 'validation2', gl)
    f = all_fits['all']
    assert np.allclose(from_all, f['scale'] * M.run_sens(st, FITTED, M.SensTerms.from_dict(f['terms']), 'preset').loc[gl])
    perm, prec = M.read_table(st, choice, all_fits, dict(row, arm='fitted-G_perm'), gl)
    assert sorted(prec['permuted'].values()) == sorted(gl) and not np.allclose(perm.loc[gl], tab.loc[gl])
    assert M.permuted_names('real', gl) == M.permuted_names('real', gl) != M.permuted_names('M1', gl)
    pd.testing.assert_frame_equal(perm.loc[others], bare.loc[others], check_exact=True)
    assert np.isfinite(np.asarray(lo, dtype=float)).all() and np.isfinite(np.asarray(hi, dtype=float)).all()


class _Stop(Exception):
    pass


def test_a_read_releases_its_claim_when_it_fails(dirs, monkeypatch):
    from experiments import E142_imposed_calyx_runs as E142
    monkeypatch.setattr(E142, 'a1_stage', lambda *a, **k: (_ for _ in ()).throw(_Stop()))
    row = M.step2_rows(CHOICE)[0]
    lock = dict(LOCK, glomeruli=[], sha256='s')
    with pytest.raises(_Stop):
        M.run_read(row, 'h-1', lock, CHOICE, {}, dict(pn_kws=FITTED, z={}))
    assert not list((M.out_dir() / 'claims').glob('*'))
    assert M._claim(row['tag'], 'h-2')
    assert M.run_read(row, 'h-1', lock, CHOICE, {}, dict(pn_kws=FITTED, z={})) is None
    with pytest.raises(PermissionError):
        M.run_read(M._row(3, 'base', 'mixtures', 'real'), 'h-1', dict(lock, mixtures_panel={}), CHOICE, {}, {})


@pytest.mark.parametrize('arm', ['base', 'fitted-G', 'fitted-G_perm'])
def test_a_read_end_to_end_with_stand_ins(case, cells, all_fits, dirs, monkeypatch, arm):
    """What a read hands the model and records, the model's build, hold and run replaced: the base imposes nothing; an
    arm imposes its table on the shared glomeruli alone, in the input's own columns; the claim stays with the row."""
    from types import SimpleNamespace

    from experiments import E142_imposed_calyx_runs as E142
    from kcq import stage_readings as R
    st = AL.PNStage(case['stage'].delta, pd.Series(case['stage'].spont, index=case['stage'].glomeruli),
                    case['stage'].sp.with_global(FITTED))
    orn, seen, saved = case['stage'].delta.copy(), {}, []
    p0 = dict(fixed_thr=1.0, **{n: 2.0 for n in E142.FACTOR_PARAMS.values()})
    x = pd.DataFrame(np.eye(17), columns=st.odors)

    def hold(wiring, panel, extra, point, label):
        seen.update(extra)
        h = dict(params=p0, params_off=p0, thr_factor=1.0, apl_factor=1.0, at_bound_thr=False, at_bound_apl=False,
                 n_sims=3)
        return dict(hold=h, p0=p0, kws=dict(point['pn_kws'], **extra), targets=(9, 5, 0.2, 0.1))
    monkeypatch.setattr(E142, 'a1_stage', lambda *a: (st, dict(sim=None, identity=dict(ok=True))))
    monkeypatch.setattr(E142, 'a1_identity', lambda *a: dict(exact=True))
    monkeypatch.setattr(E142, 'hold_a1', hold)
    monkeypatch.setattr(AL, 'panel_orn', lambda p: orn)
    monkeypatch.setattr(AL, '_build', lambda *a: SimpleNamespace(stages=['pn'], orn=orn, meta={}))
    monkeypatch.setattr(AL, '_run', lambda *a: {c: dict(responses=x, spike_counts=x) for c in ('on', 'off')})
    monkeypatch.setattr(AL, '_hold_identity', lambda *a: dict(exact=True))
    monkeypatch.setattr(AL, 'run_pn_check', lambda *a, **k: dict(max_abs_diff_set=0.0, max_abs_diff_unset=0.0))
    monkeypatch.setattr(AL, 'e134_pn_rates', lambda c: None)
    monkeypatch.setattr(AL, 'imposed_run_check', lambda *a: dict(max_abs_diff_hz=0.0))
    monkeypatch.setattr(AL, 'save_point', lambda tag, *a, **k: saved.append((tag, a[3])))
    monkeypatch.setattr(R, 'save_step3_run', lambda tag, *a, **k: saved.append((tag, None)))
    monkeypatch.setattr(M.H, 'model_provenance', lambda **k: {})
    row = M._row(2, arm, 'megamat', 'real')
    lock = dict(LOCK, glomeruli=cells.ctx.gl, sha256='s')
    point = dict(pn_kws=dict(FITTED), z={})
    rec = M.run_read(row, 'h-1', lock, dict(norm='fitted', rung='G'), all_fits, point)
    assert rec['tag'] == row['tag'] == saved[0][0] and rec['lane_identity_exact'] and rec['rate_on'] == 1 / 17
    if arm == 'base':
        assert seen == {} and rec['n_set_glomeruli'] == 0 and rec['rung'] is None
    else:
        t = seen['pn_rates']
        assert sorted(t.index[t.notna().any(axis=1)]) == sorted(cells.ctx.gl) and list(t.columns) == list(orn.columns)
        want, _ = M.read_table(st, dict(norm='fitted', rung='G'), all_fits, row, cells.ctx.gl)
        assert np.allclose(t.loc[cells.ctx.gl], want.loc[cells.ctx.gl]) and rec['n_set_odors'] == 17
        pd.testing.assert_frame_equal(saved[0][1], want)
    assert list(M.runs_table()['tag']) == [row['tag']]
    assert M.run_read(row, 'h-2', lock, dict(norm='fitted', rung='G'), all_fits, point) is None
    v = M.part_variants()
    assert list(v['tag']) == [row['tag']] and v['pn_inhadd'].iloc[0] == FITTED['pn_inhadd'] and 'fixed_thr' in v


# the gate, "holds" and the outcomes

SPREAD = dict(pn_dendrite=0.045, pn_bouton=0.015, kc_claw=0.017, kc_soma=0.057)
PBARS = {'validation2/validation2/on': 0.038, 'mixtures/cmix/on': 0.027, 'apl16/apl16/on': 0.051,
         'apl16/apl16/off': 0.090}


def _ch(**k):
    return M.changes_of({w: v for w, v in k.items()}, dict.fromkeys(k, 0.0), list(k))


def test_changes_need_every_wiring():
    c = M.changes_of(dict(real=.8, M1=.9), dict(real=1., M1=1.), ('real', 'M1'))
    assert np.isclose(c['change'], -0.15) and np.isclose(c['se'], np.std([-.2, -.1], ddof=1) / np.sqrt(2))
    assert M.changes_of(dict(real=.8), dict(real=1., M1=1.), ('real', 'M1')) is None


def test_megamat_gate():
    flat = {s: _ch(real=0.0, M1=0.0) for s in M.STAGES}
    g = M.megamat_gate(_ch(real=-0.10, M1=-0.10), flat, SPREAD)
    assert g['passes'] and not g['near_tie']
    assert not M.megamat_gate(_ch(real=-0.063, M1=-0.063), flat, SPREAD)['passes']
    split = M.megamat_gate(_ch(real=-0.10, M1=-0.05), flat, SPREAD)
    assert split['passes'] and split['near_tie']
    worse = M.megamat_gate(_ch(real=-0.10, M1=-0.10), dict(flat, pn_bouton=_ch(real=0.02, M1=0.02)), SPREAD)
    assert worse['falls'] and not worse['passes'] and worse['stages_worse'] == ['pn_bouton']
    assert M.megamat_gate(_ch(real=-0.1, M1=-0.1), dict(flat, kc_soma=_ch(real=0.057, M1=0.057)), SPREAD)['passes']
    assert M.megamat_gate(None, flat, SPREAD)['passes'] is None


def test_holds_verdict():
    t = dict(passes=True, read=True)
    flat = {k: dict(change=0.0) for k in PBARS}
    assert M.holds_verdict(t, flat, PBARS, [], True)['holds'] is True
    for on_t, panels, left in ((dict(passes=False, read=True), flat, []), (t, flat, ['P1']),
                               (t, dict(flat, **{'apl16/apl16/on': dict(change=0.06)}), []),
                               (t, dict(flat, **{'mixtures/cmix/on': None, 'validation2/validation2/on':
                                                 dict(change=0.05)}), [])):
        assert M.holds_verdict(on_t, panels, PBARS, left, True)['holds'] is False
    unread = M.holds_verdict(t, dict(flat, **{'mixtures/cmix/on': None}), PBARS, [], False)
    assert unread['holds'] is None and unread['waits'] == ['mixtures/cmix/on']
    assert M.holds_verdict(t, flat, PBARS, None, True)['holds'] is None
    assert M.holds_verdict(dict(passes=None, read=False), flat, PBARS, [], True)['holds'] is None


def test_bands_left():
    ok = {w: dict(realism_flag='') for w in M.ALL_WIRINGS}
    bad = dict(ok, P1=dict(realism_flag='rate'))
    assert M.bands_left(ok, ok) == [] and M.bands_left(bad, ok) == ['P1'] and M.bands_left(bad, bad) == []
    assert M.bands_left({}, ok) is None


@pytest.mark.parametrize('args, letter', [
    ((False, True, True, True), 'z'), ((False, None, None, None), 'z'), ((True, False, None, None), 'd'),
    ((True, False, True, True), 'd'), ((True, True, False, None), 'c'), ((True, True, False, True), 'c'),
    ((True, True, True, False), 'b'), ((True, True, True, True), 'a'), ((None, None, None, None), None),
    ((True, None, None, None), None), ((True, True, None, None), None), ((True, True, True, None), None)])
def test_outcomes_in_their_order(args, letter):
    r = M.outcome_letter(*args)
    assert r['letter'] == letter and (r['waits_for'] is None) == (letter is not None)


# the lock and the lanes

def _lock(case=None, **k):
    c = dict(status=M.STATUS_FINAL, constants=M.locked_constants(), mixtures_panel=M._js(M.MIXTURES_SETTING),
             stage_spreads=SPREAD, panel_spreads=PBARS, **k)
    if case is not None:
        c.update({x: case['lock'][x] for x in ('glomeruli', 'halves', 'folds')})
    return M._js(c)


@pytest.fixture
def lock_file(dirs, monkeypatch):
    p = dirs / 'E207_lock.json'
    monkeypatch.setattr(M, 'LOCK_COPY', p)

    def write(**k):
        p.write_text(json.dumps(_lock(**k)))
        return p
    return write


def test_lock_copy_and_refusals(lock_file, monkeypatch):
    with pytest.raises(PermissionError, match='no lock'):
        M.require_lock(check_git=False)
    lock_file()
    with pytest.raises(PermissionError, match='copy-lock'):
        M.require_lock(check_git=False)
    M.copy_lock(check_git=False)
    lock = M.require_lock(check_git=False)
    assert M.mixtures_allowed(lock) and lock['sha256']
    core = M.lock_core_sha(lock)
    lock_file(definitions='another')
    M.copy_lock(check_git=False)
    M._write_json(M.out_dir() / 'step0.json', dict(x=1))
    p = lock_file(definitions='a third')
    with pytest.raises(PermissionError, match='not replaced'):
        M.copy_lock(check_git=False)
    lock_file(definitions='another')
    d = json.loads(p.read_text())
    d['mixtures_panel']['allowed'] = False
    p.write_text(json.dumps(d))
    M.copy_lock(check_git=False)
    assert not M.mixtures_allowed(M.require_lock(check_git=False)) and M.lock_core_sha(d) != core
    d['constants']['bar'] = 0.02
    p.write_text(json.dumps(d))
    with pytest.raises(ValueError, match='bar'):
        M.committed_lock(check_git=False)
    d['status'] = 'stub'
    p.write_text(json.dumps(d))
    with pytest.raises(PermissionError, match='stub'):
        M.committed_lock(check_git=False)


def test_parts_refuse_a_dirty_checkout_and_a_missing_step0(lock_file, monkeypatch):
    lock_file()
    M.copy_lock(check_git=False)
    full = M.require_lock
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: full(check_git=False))
    monkeypatch.setattr(M, 'dirty_files', lambda *a: ' M kcq/harness.py')
    with pytest.raises(PermissionError, match='uncommitted'):
        M.require_ready('step0')
    monkeypatch.setattr(M, 'dirty_files', lambda *a: '')
    lock = M.require_ready('step0')
    with pytest.raises(PermissionError, match='step 0'):
        M.require_ready('step1')
    rec = dict(lock_core_sha256=M.lock_core_sha(lock), identities=dict(ok=False))
    M._write_json(M.out_dir() / 'step0.json', rec)
    with pytest.raises(PermissionError, match=r'\(z\)'):
        M.require_ready('step1')
    M.require_ready('score')
    M._write_json(M.out_dir() / 'step0.json', dict(rec, identities=dict(ok=True)))
    M.require_ready('step1')
    M._write_json(M.out_dir() / 'step0.json', dict(rec, identities=dict(ok=True), lock_core_sha256='x'))
    with pytest.raises(PermissionError, match='another lock'):
        M.require_ready('read')


def test_stage_record_round_trips(case):
    rec = json.loads(json.dumps(M._js(M.stage_record(case['stage']))))
    st = M.stage_from(rec)
    pd.testing.assert_frame_equal(st.run(FITTED), case['stage'].run(FITTED), check_exact=True)
    assert M.same_stage(st, case['stage'])['ok']
    rec['spont'][0] += 1e-9
    with pytest.raises(ValueError):
        M.stage_from(rec)


def test_lanes_of_step1_and_its_score(case, cells, pieces, all_fits, lock_file, monkeypatch):
    """Two lanes share the pieces, a finished piece is not run again, and the score reads them all."""
    lock_file(case=case)
    M.copy_lock(check_git=False)
    full = M.require_lock
    monkeypatch.setattr(M, 'require_lock', lambda check_git=True: full(check_git=False))
    monkeypatch.setattr(M, 'dirty_files', lambda *a: '')
    monkeypatch.setattr(AL, 'read_lock', lambda *a, **k: case['lock'])
    monkeypatch.setattr(M, 'step1_context', lambda stage, *a, **k: cells.ctx)
    monkeypatch.setattr(M, 'Cells', lambda ctx, w=None: cells)
    values = {k: dict(f, values={g: 1.0 + 0.1 * i for i, g in enumerate(cells.ctx.gl)}) for k, f in all_fits.items()}
    monkeypatch.setattr(M, 'run_cross', lambda c, n, r: pieces['G' if r == 'G' else 'S'])
    monkeypatch.setattr(M, 'run_all_flies', lambda c, n, r: all_fits if r == 'G' else values)
    monkeypatch.setattr(M, 'run_permuted', lambda c, n, r, index: [dict(x, index=i) for i, x in
                                                                   zip(index, _controls([9.0] * len(index)))])
    monkeypatch.setattr(M, 'run_deals', lambda c, n, r, cross: _controls([9.0] * M.N_DEAL))
    ran = []
    piece = M.run_piece
    monkeypatch.setattr(M, 'run_piece', lambda c, p: ran.append(p.name) or piece(c, p))
    sr = M.stage_record(case['stage'])
    M._write_json(M.out_dir() / M.STAGE_FILE, sr)
    lock = M.require_lock()
    M._write_json(M.out_dir() / 'step0.json', dict(lock_core_sha256=M.lock_core_sha(lock), stage_sha256=sr['sha256'],
                                                   identities=dict(ok=True)))
    assert M.part_step1('h-1', ['deal']) == 0
    assert M._claim('step1_family_G_all', 'h-9')
    n = M.part_step1('h-1', ['cross', 'all'])
    assert n == 11 and 'family_G_all' not in ran
    with pytest.raises(RuntimeError, match='pieces to run'):
        M.part_step1_score()
    M._release('step1_family_G_all')
    assert M.part_step1('h-2') == 32 - 11 and len(ran) == len(set(ran)) == 32
    assert M.part_step1('h-3') == 0
    rec = M.part_step1_score()
    assert set(rec['kept']) == {'family_S', 'family_Q', 'fitted_S', 'fitted_Q'} and rec['rung_h'].startswith('off')
    assert all(k[M.READINGS[0]]['above_permuted'] == M.N_PERM for k in rec['kept'].values())
    v = pd.read_csv(M.out_dir() / 'step1_values.csv')
    assert len(v) == 4 * len(case['lock']['glomeruli']) and v.value.notna().all()
    P, _ = M.load_pieces(lock)
    P.update({f'{n}_H_{k}': P[f'{n}_S_{k}'] for n in M.NORM_NAMES for k in ('cross', 'all', 'deal', 'perm00-04', 'perm05-09',
                                                                         'perm10-14', 'perm15-19')})
    with_h, rows, vals = M.score_step1(P, case['lock']['glomeruli'],
                                       dict(values={g: float(i) for i, g in enumerate(case['lock']['glomeruli'])}))
    assert len(rows) == 8 and with_h['published_order']['fitted']['value']['rho'] > 0.99
    assert {v['rung'] for v in vals} == {'S', 'Q', 'H'} and all(v['published'] is not None for v in vals)
    p = M.piece_path(M.Piece('fitted', 'S', 'cross'))
    M._write_json(p, dict(json.loads(p.read_text()), stage_sha256='another'))
    with pytest.raises(RuntimeError, match='another'):
        M.part_step1('h-1')


def test_the_committed_lock_is_the_codes():
    """The lock beside the script holds the code's constants; where it is final, the mixtures' setting names its ruling."""
    lock = json.loads((M.H.HERE / 'experiments' / 'E207_lock.json').read_text())
    M.check_lock(lock)
    assert len(lock['glomeruli']) == 28 and set(lock['panel_spreads']) == set(PBARS)
    assert lock['stage_spreads'] == SPREAD and lock['panel_spreads'] == PBARS
    assert {p['id'] for p in lock['open_points']} >= {'kept_in_both_directions', 'named_extremes_not_recorded'}


def test_command_line_needs_a_lane():
    for a in (['--part', 'step1'], ['--part', 'read'], ['--part', 'score', '--dry'], []):
        with pytest.raises(SystemExit):
            M.main(a)
